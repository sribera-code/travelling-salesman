#pragma once
// =============================================================================
// Strategies "advanced" (adv0..adv8) : moteur autonome bien plus pousse que le
// coeur de solver.hpp. Pipeline : enveloppe convexe -> insertion regret-3 ->
// alternance recherche locale 3-opt (listes de voisins issues d'une
// triangulation de Delaunay) + recuit simule. Les variantes ne different que
// par leur planning de temperature / nombre de redemarrages a chaud.
//
// Fragment de solver.hpp : inclus par lui APRES la definition de Instance.
// Tout vit dans le namespace tsp::adv (modele de donnees totalement distinct du
// coeur : Point, Tour a tableaux fixes, RNG Xoroshiro), branche sur solve() via
// l'adaptateur solveAdvanced() en bas de fichier. Requiert C++20 (operator<=>,
// std::erase_if, parametre `auto` de fonction).
// =============================================================================

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <compare>
#include <cstdint>
#include <memory>
#include <random>
#include <set>
#include <tuple>
#include <vector>

namespace tsp {
namespace adv {

using namespace std;

constexpr int max_seed_count = 15;
constexpr int max_points_count = 300;
constexpr int max_neighbors_count = 64;
constexpr int max_common_direct_neighbors_count = 5;
constexpr int log_lut_size = 8192;  // 2 ^ 13

constexpr int random_sub_buffer_size = 512;
constexpr int random_buffer_size = 512 * random_sub_buffer_size;

struct Point { double x, y; };

static inline double distance(const Point& a, const Point& b)
{
    double dx = a.x - b.x, dy = a.y - b.y;
    return sqrt(dx * dx + dy * dy);
}

static double cross(const Point& O, const Point& A, const Point& B)
{
    return (A.x - O.x) * (B.y - O.y) - (A.y - O.y) * (B.x - O.x);
}

// -----------------------------------------------------------------------------
// RNG Xoroshiro128 avec buffer pre-genere (debit eleve pour le recuit).
// -----------------------------------------------------------------------------
struct Xoroshiro128
{
    template <int k>
    static inline uint64_t rotl(uint64_t x) {
        return (x << k) | (x >> (64 - k));
    }

    static inline uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    explicit Xoroshiro128(uint64_t seed = 1)
        : m_s0(splitmix64(seed))
        , m_s1(splitmix64(seed))
        , m_currentIndex(0)
        , m_shifted(0)
        , m_shifted2(0)
    {
        for (int i = 0; i < random_buffer_size; ++i)
            m_buffer[i] = next();
        m_currentSub = next();
        m_current2 = m_currentSub;
    }

    uint64_t next()
    {
        m_s1 ^= m_s0;
        m_s0 = rotl<55>(m_s0) ^ m_s1 ^ (m_s1 << 14);
        m_s1 = rotl<36>(m_s1);
        m_shifted = 0;
        return m_current = m_s0 + m_s1;
    }

    double dbl()
    {
        static constexpr double inv = 1. / 1000000;
        return uint(1000000, 20) * inv;
    }

    uint64_t uint(uint64_t max, unsigned shift)
    {
        m_shifted += shift;
        if (m_shifted >= 64)
        {
            next();
            m_shifted = shift;
        }
        uint64_t result = m_current % max;
        m_current >>= shift;
        return result;
    }

    void chunk(unsigned shift)
    {
        m_shifted2 += shift;
        if (m_shifted2 >= 55)
        {
            if (!((++m_currentIndex) & (random_sub_buffer_size - 1)))
            {
                m_currentIndex = random_sub_buffer_size * (next() & (random_sub_buffer_size - 1));
                m_currentSub = next();
            }
            m_current2 = m_buffer[m_currentIndex] ^ m_currentSub;
            m_shifted2 = shift;
        }
    }

    double dbl2()
    {
        chunk(20);
        static constexpr uint64_t max = 1024 * 1024;
        static constexpr double inv = 1. / max;
        uint64_t result = m_current2 & (max - 1);
        m_current2 >>= 20;
        return result * inv;
    }

    uint64_t uint2(uint64_t max, unsigned shift)
    {
        chunk(shift);
        uint64_t result = m_current2 % max;
        m_current2 >>= shift;
        return result;
    }

    uint64_t uint2pow2(uint64_t max, unsigned shift)
    {
        chunk(shift);
        uint64_t result = m_current2 & (max - 1);
        m_current2 >>= shift;
        return result;
    }

private:
    uint64_t m_s0;
    uint64_t m_s1;
    uint64_t m_current;
    uint64_t m_current2;
    uint64_t m_currentSub;
    int m_currentIndex;
    unsigned m_shifted;
    unsigned m_shifted2;
    uint64_t m_buffer[random_buffer_size];
};

// -----------------------------------------------------------------------------
// Triangulation de Delaunay (Bowyer-Watson) -> listes de voisins candidats.
// -----------------------------------------------------------------------------
struct Edge
{
    int u = 0, v = 0;
    Edge() = default;
    Edge(int u_, int v_) : u(std::min(u_, v_)), v(std::max(u_, v_)) {}
    auto operator<=>(Edge const&) const = default;
};

struct Triangle
{
    int a = 0, b = 0, c = 0;
    Triangle() = default;
    Triangle(int a_, int b_, int c_)
        : a(std::min(std::min(a_, b_), c_)), b(0), c(std::max(std::max(a_, b_), c_))
    {
        b = a_ + b_ + c_ - a - c;
    }
    auto operator<=>(Triangle const&) const = default;
};

struct TaggedTriangle
{
    int a, b, c;
    bool bad = false;
};

static inline double orient(const Point& a, const Point& b, const Point& c)
{
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

static bool circumcircle_contains(TaggedTriangle const& triangle, vector<Point> const& pts, int p)
{
    const Point& a = pts[triangle.a];
    const Point& b = pts[triangle.b];
    const Point& c = pts[triangle.c];
    const Point& d = pts[p];

    double ax = a.x - d.x, ay = a.y - d.y;
    double bx = b.x - d.x, by = b.y - d.y;
    double cx = c.x - d.x, cy = c.y - d.y;

    double det =
        (ax * ax + ay * ay) * (bx * cy - cx * by) -
        (bx * bx + by * by) * (ax * cy - cx * ay) +
        (cx * cx + cy * cy) * (ax * by - bx * ay);

    double ori = orient(a, b, c);
    return ori > 0 ? det > 1e-12 : det < -1e-12;
}

static set<Triangle> make_delaunay_triangulation(int points_count, Point const points[max_points_count])
{
    vector<Point> pts(points, points + points_count);

    double minx = pts[0].x, maxx = pts[0].x;
    double miny = pts[0].y, maxy = pts[0].y;
    for (int i = 1; i < points_count; i++) {
        minx = min(minx, pts[i].x);
        maxx = max(maxx, pts[i].x);
        miny = min(miny, pts[i].y);
        maxy = max(maxy, pts[i].y);
    }
    double delta = max(maxx - minx, maxy - miny) * 100.0;

    pts.push_back(Point{ minx - delta, miny - delta });
    pts.push_back(Point{ minx + 2 * delta, miny - delta });
    pts.push_back(Point{ minx - delta, miny + 2 * delta });

    vector<TaggedTriangle> triangles;
    triangles.push_back({ points_count, points_count + 1, points_count + 2 });

    for (int p = 0; p < points_count; ++p)
    {
        set<Edge> edges;
        auto addEdge = [&](int u, int v) {
            auto [insertion, inserted] = edges.emplace(u, v);
            if (!inserted)
                edges.erase(insertion);
            };
        for (size_t t = 0; t < triangles.size(); ++t)
        {
            auto& triangle = triangles[t];
            if (circumcircle_contains(triangle, pts, p))
            {
                triangle.bad = true;
                addEdge(triangle.a, triangle.b);
                addEdge(triangle.b, triangle.c);
                addEdge(triangle.c, triangle.a);
            }
        }
        erase_if(triangles, [](auto const& triangle) { return triangle.bad; });

        for (const auto e : edges)
            triangles.push_back(TaggedTriangle{ e.u, e.v, p });
    }

    set<Triangle> filtered_triangles;
    for (auto const& triangle : triangles)
    {
        if (triangle.a >= points_count) continue;
        if (triangle.b >= points_count) continue;
        if (triangle.c >= points_count) continue;
        filtered_triangles.emplace(triangle.a, triangle.b, triangle.c);
    }
    return filtered_triangles;
}

static void compute_delaunay_distance_matrix(int points_count, set<Edge> const& edges, int delaunay_distance_matrix[max_points_count][max_points_count])
{
    vector<int> adj[max_points_count];
    for (auto& e : edges)
    {
        adj[e.u].push_back(e.v);
        adj[e.v].push_back(e.u);
    }

    int q[max_points_count];
    for (int src = 0; src < points_count; src++)
    {
        auto* delaunay_distances = delaunay_distance_matrix[src];
        for (int i = 0; i < points_count; i++)
            delaunay_distances[i] = -1;
        delaunay_distances[src] = 0;

        int qh = 0, qt = 0;
        q[qt++] = src;
        while (qh < qt)
        {
            int u = q[qh++];
            for (int v : adj[u])
            {
                if (delaunay_distances[v] == -1)
                {
                    delaunay_distances[v] = delaunay_distances[u] + 1;
                    q[qt++] = v;
                }
            }
        }
    }
}

struct CommonDirectNeighbors
{
    int size = 0;
    int indexes[max_common_direct_neighbors_count] = { 0 };
};

// -----------------------------------------------------------------------------
// Game : precalcul (matrice de distances, voisins, LUT log) + budget temps.
// Adapte au framework : prend une Instance, un budget (secondes) et une graine.
// -----------------------------------------------------------------------------
struct Game
{
    Game(int points_count_, const Instance& inst, double given_time_, uint64_t seed)
        : start_time(chrono::steady_clock::now())
        , points_count(points_count_)
        , given_time(given_time_)
        , neighbors_count(std::min(max_neighbors_count, points_count - 1))
        , rng(seed)
    {
        for (int i = 0; i < points_count; ++i) { points[i].x = inst.x[i]; points[i].y = inst.y[i]; }
        build_distance_matrix();
        build_neighbors();
        build_common_direct_neighbors();
        build_log_lut();
    }

    chrono::time_point<chrono::steady_clock> start_time;
    int points_count;
    double given_time;
    Point points[max_points_count];
    double distance_matrix[max_points_count][max_points_count] = { 0. };
    int delaunay_triangles_count = 0;
    Triangle delaunay_triangles[2 * max_points_count];
    int delaunay_edges_count = 0;
    Edge delaunay_edges[3 * max_points_count];
    int neighbors_count;
    int neighbors[max_points_count][max_neighbors_count] = { 0 };
    int direct_neighbors_count[max_points_count] = { 0 };
    CommonDirectNeighbors common_direct_neighbors[max_points_count][max_points_count] = { 0 };
    Xoroshiro128 rng;
    double log_lut[log_lut_size] = { 0 };

    double remaining_time(double margin = 0, int step = 1)
    {
        return (given_time - chrono::duration<double>(chrono::steady_clock::now() - start_time).count() - margin) / step;
    }

    double random_log()
    {
        return log_lut[rng.uint2pow2(log_lut_size, 13)];
    }

private:
    void build_distance_matrix()
    {
        for (int i = 0; i < points_count; ++i)
            for (int j = 0; j < i; ++j) {
                double d = distance(points[i], points[j]);
                distance_matrix[i][j] = d;
                distance_matrix[j][i] = d;
            }
    }

    void build_neighbors()
    {
        auto delaunay_triangles_set = make_delaunay_triangulation(points_count, points);
        delaunay_triangles_count = (int)delaunay_triangles_set.size();
        copy(delaunay_triangles_set.begin(), delaunay_triangles_set.end(), delaunay_triangles);

        set<Edge> delaunay_edges_set;
        for (auto const& triangle : delaunay_triangles_set)
        {
            delaunay_edges_set.emplace(triangle.a, triangle.b);
            delaunay_edges_set.emplace(triangle.b, triangle.c);
            delaunay_edges_set.emplace(triangle.c, triangle.a);
        }
        delaunay_edges_count = (int)delaunay_edges_set.size();
        copy(delaunay_edges_set.begin(), delaunay_edges_set.end(), delaunay_edges);

        static int delaunay_distance_matrix[max_points_count][max_points_count];
        compute_delaunay_distance_matrix(points_count, delaunay_edges_set, delaunay_distance_matrix);

        tuple<int, double, int> tmp[max_points_count];
        for (int i = 0; i < points_count; ++i)
        {
            for (int j = 0; j < points_count; ++j)
                tmp[j] = { delaunay_distance_matrix[i][j], distance_matrix[i][j], j };
            sort(tmp, tmp + points_count);

            for (int k = 0; k < neighbors_count; ++k)
            {
                auto [delaunay_distance, euclid, index] = tmp[k + 1];
                neighbors[i][k] = index;
                if (!direct_neighbors_count[i] && delaunay_distance > 1)
                    direct_neighbors_count[i] = k;
            }
        }
    }

    void build_common_direct_neighbors()
    {
        bool mark[max_points_count];
        for (int i = 0; i < points_count; ++i)
        {
            fill(mark, mark + points_count, false);
            for (int a = 0; a < direct_neighbors_count[i]; ++a)
                mark[neighbors[i][a]] = true;

            for (int j = 0; j < i; ++j)
            {
                auto& cdn = common_direct_neighbors[i][j];
                for (int b = 0; b < direct_neighbors_count[j]; ++b)
                {
                    int v = neighbors[j][b];
                    if (mark[v])
                        cdn.indexes[cdn.size++] = v;
                }
                common_direct_neighbors[j][i] = cdn;
            }
        }
    }

    void build_log_lut()
    {
        for (int i = 0; i < log_lut_size; ++i)
            log_lut[i] = log((i + 1.) / log_lut_size);
    }
};

struct Tour
{
    int tour[max_points_count + 1] = { 0 };
    int size = 0;

    double length(Game const& game) const
    {
        double sum = 0;
        for (int i = 0; i < size; ++i)
            sum += game.distance_matrix[tour[i]][tour[i + 1]];
        return sum;
    }
};

struct Tours
{
    Tour tours[max_seed_count] = { };
    int size = 0;

    void for_each(auto fct)
    {
        for (int i = 0; i < size; ++i)
            if (tours[i].size)
                fct(tours[i]);
    }
};

// -----------------------------------------------------------------------------
// Mouvements 3-opt : 7 reconnexions possibles d'un triplet d'aretes.
// -----------------------------------------------------------------------------
static void apply_tour2(int type, int i01, int i12, int i20, Tour& tour, int positions[max_points_count])
{
    if (type == 0) {
        reverse(tour.tour + i01 + 1, tour.tour + i12 + 1);
        for (int t = i01 + 1; t <= i12; ++t) positions[tour.tour[t]] = t;
    }
    else if (type == 1) {
        reverse(tour.tour + i12 + 1, tour.tour + i20 + 1);
        for (int t = i12 + 1; t <= i20; ++t) positions[tour.tour[t]] = t;
    }
    else if (type == 2) {
        reverse(tour.tour + i01 + 1, tour.tour + i20 + 1);
        for (int t = i01 + 1; t <= i20; ++t) positions[tour.tour[t]] = t;
    }
    else if (type == 3) {
        reverse(tour.tour + i01 + 1, tour.tour + i12 + 1);
        reverse(tour.tour + i12 + 1, tour.tour + i20 + 1);
        for (int t = i01 + 1; t <= i20; ++t) positions[tour.tour[t]] = t;
    }
    else {
        if (type == 4) {
            rotate(tour.tour + i01 + 1, tour.tour + i12 + 1, tour.tour + i20 + 1);
        }
        else if (type == 5) {
            reverse(tour.tour + i12 + 1, tour.tour + i20 + 1);
            rotate(tour.tour + i01 + 1, tour.tour + i12 + 1, tour.tour + i20 + 1);
        }
        else if (type == 6) {
            reverse(tour.tour + i01 + 1, tour.tour + i12 + 1);
            rotate(tour.tour + i01 + 1, tour.tour + i12 + 1, tour.tour + i20 + 1);
        }
        for (int t = i01 + 1; t <= i20; ++t) positions[tour.tour[t]] = t;
    }
}

// -----------------------------------------------------------------------------
// Recuit simule : 2-opt (variante adv8) et 3-opt (adv0..adv7) sur voisins.
// -----------------------------------------------------------------------------
static void simulated_annealing_2opt9(Tour& tour, Game& game, Tours& tours, int tours_count, double T_min, double T_max = 35, double time_limit = 0., int neighbors_count = 24)
{
    neighbors_count = neighbors_count ? std::min(neighbors_count, game.neighbors_count) : game.neighbors_count;
    if (time_limit < 0.)
        return;

    double local_time_limit = time_limit / tours_count;
    auto& distance_matrix = game.distance_matrix;
    for (int tour_index = 0; tour_index < tours_count; ++tour_index)
    {
        if (tours.size > tour_index && tours.tours[tour_index].size)
            tour = tours.tours[tour_index];

        auto start_time = chrono::steady_clock::now();
        double current_length = tour.length(game);
        double best_length = current_length;
        auto best_tour = tour;

        int positions[max_points_count];
        for (int i = 0; i < tour.size; ++i) positions[tour.tour[i]] = i;

        while (true)
        {
            double time_ratio = chrono::duration<double>(chrono::steady_clock::now() - start_time).count() / local_time_limit;
            if (time_ratio >= 1.)
                break;
            double T = T_max * pow(T_min / T_max, time_ratio);
            for (int test = 0; test < 1000; ++test)
            {
                int i01 = game.rng.uint2(tour.size, 9);
                int r0 = tour.tour[i01];

                int r0_neighbor_index = game.rng.uint2(neighbors_count, 6);
                int r1 = game.neighbors[r0][r0_neighbor_index];
                int i10 = positions[r1];

                if (i10 < i01)
                    std::swap(i01, i10);

                r0 = tour.tour[i01];
                r1 = tour.tour[i10];
                int l0 = tour.tour[i10 + 1];
                int l1 = tour.tour[i01 + 1];

                double best_gain = distance_matrix[r0][l1] + distance_matrix[r1][l0] - distance_matrix[r0][r1] - distance_matrix[l1][l0];
                bool accept = best_gain > 0. || best_gain > T * game.random_log();

                if (accept)
                {
                    reverse(tour.tour + i01 + 1, tour.tour + i10 + 1);
                    for (int t = i01 + 1; t <= i10; ++t)
                        positions[tour.tour[t]] = t;

                    current_length -= best_gain;
                    if (current_length < best_length)
                    {
                        best_length = current_length;
                        best_tour = tour;
                    }
                }
            }
        }
        tours.tours[tour_index] = best_tour;
        tours.size = max(tours.size, tour_index + 1);
    }
    sort(tours.tours, tours.tours + tours.size, [&game](auto const& lhs, auto const& rhs) { return lhs.length(game) < rhs.length(game); });
    tour = tours.tours[0];
}

static void simulated_annealing_3opt9(Tour& tour, Game& game, Tours& tours, int tours_count, double T_min, double T_max = 35, double time_limit = 0., int neighbors_count = 24)
{
    neighbors_count = neighbors_count ? std::min(neighbors_count, game.neighbors_count) : game.neighbors_count;
    if (time_limit < 0.)
        return;

    double local_time_limit = time_limit / tours_count;
    auto& distance_matrix = game.distance_matrix;
    for (int tour_index = 0; tour_index < tours_count; ++tour_index)
    {
        if (tours.size > tour_index && tours.tours[tour_index].size)
            tour = tours.tours[tour_index];

        auto start_time = chrono::steady_clock::now();
        double current_length = tour.length(game);
        double best_length = current_length;
        auto best_tour = tour;

        int positions[max_points_count];
        for (int i = 0; i < tour.size; ++i) positions[tour.tour[i]] = i;

        while (true)
        {
            double time_ratio = chrono::duration<double>(chrono::steady_clock::now() - start_time).count() / local_time_limit;
            if (time_ratio >= 1.)
                break;
            double T = T_max * pow(T_min / T_max, time_ratio);
            for (int test = 0; test < 1000; ++test)
            {
                int i01 = game.rng.uint2(tour.size, 9);
                int r0 = tour.tour[i01];

                int r0_neighbor_index = game.rng.uint2(neighbors_count, 6);
                int r1 = game.neighbors[r0][r0_neighbor_index];
                int i12 = positions[r1];

                int r1_neighbor_index = game.rng.uint2(neighbors_count - 1, 6);
                r1_neighbor_index += static_cast<int>(r1_neighbor_index >= r0_neighbor_index);
                int r2 = game.neighbors[r0][r1_neighbor_index];
                int i20 = positions[r2];

                if (i12 < i01) std::swap(i01, i12);
                if (i20 < i12) std::swap(i12, i20);
                if (i12 < i01) std::swap(i01, i12);

                r0 = tour.tour[i01];
                r1 = tour.tour[i12];
                r2 = tour.tour[i20];
                int l0 = tour.tour[i20 + 1];
                int l1 = tour.tour[i01 + 1];
                int l2 = tour.tour[i12 + 1];

                double const* d_r0 = distance_matrix[r0];
                double const* d_r1 = distance_matrix[r1];
                double const* d_l1 = distance_matrix[l1];
                double const* d_l0 = distance_matrix[l0];

                double r0l1 = d_r0[l1];
                double r0r1 = d_r0[r1];
                double r0r2 = d_r0[r2];
                double r0l2 = d_r0[l2];
                double r1l2 = d_r1[l2];
                double r1r2 = d_r1[r2];
                double r1l0 = d_r1[l0];
                double l1l0 = d_l1[l0];
                double l1l2 = d_l1[l2];
                double l1r2 = d_l1[r2];
                double l2l0 = d_l0[l2];
                double r2l0 = d_l0[r2];

                double cost[7] = {
                    r0r1 + l1l2 + r2l0,
                    r0l1 + r1r2 + l2l0,
                    r0r2 + r1l2 + l1l0,
                    r0r1 + l1r2 + l2l0,
                    r0l2 + l1r2 + r1l0,
                    r0r2 + l1l2 + r1l0,
                    r0l2 + r1r2 + l1l0,
                };

                double best_cost = cost[0];
                int best_type = 0;
                bool better;

#define STEP(type) \
            better = cost[type] < best_cost; \
            best_cost = better ? cost[type] : best_cost; \
            best_type = better ? type : best_type;

                STEP(1);
                STEP(2);
                STEP(3);
                STEP(4);
                STEP(5);
                STEP(6);

                double best_gain = r0l1 + r1l2 + r2l0 - best_cost;
                bool accept = best_gain > 0. || best_gain > T * game.random_log();

                if (accept)
                {
                    apply_tour2(best_type, i01, i12, i20, tour, positions);
                    current_length -= best_gain;
                    if (current_length < best_length)
                    {
                        best_length = current_length;
                        best_tour = tour;
                    }
                }
            }
        }
        tours.tours[tour_index] = best_tour;
        tours.size = max(tours.size, tour_index + 1);
    }
    sort(tours.tours, tours.tours + tours.size, [&game](auto const& lhs, auto const& rhs) { return lhs.length(game) < rhs.length(game); });
    tour = tours.tours[0];
}

static Tour get_best(Game& game, Tours& tours)
{
    sort(tours.tours, tours.tours + tours.size, [&game](auto const& lhs, auto const& rhs) { return lhs.length(game) < rhs.length(game); });
    return tours.tours[0];
}

// -----------------------------------------------------------------------------
// Constructions : enveloppe convexe + insertion par regret-3.
// -----------------------------------------------------------------------------
static Tour make_convex_hull(const Point points[max_points_count], int points_count)
{
    Tour tour;
    tour.size = 0;
    if (points_count == 0)
        return tour;
    int idx[max_points_count];
    for (int i = 0; i < points_count; ++i) idx[i] = i;
    sort(idx, idx + points_count, [&](int a, int b) {
        if (points[a].x == points[b].x) return points[a].y < points[b].y;
        return points[a].x < points[b].x;
        });
    int hull_size = 0;
    for (int ii = 0; ii < points_count; ++ii) {
        int i = idx[ii];
        while (hull_size >= 2 && cross(points[tour.tour[hull_size - 2]], points[tour.tour[hull_size - 1]], points[i]) <= 0)
            --hull_size;
        tour.tour[hull_size++] = i;
    }
    int lower_size = hull_size;
    for (int ii = points_count - 2; ii >= 0; --ii) {
        int i = idx[ii];
        while (hull_size > lower_size && cross(points[tour.tour[hull_size - 2]], points[tour.tour[hull_size - 1]], points[i]) <= 0)
            --hull_size;
        tour.tour[hull_size++] = i;
    }
    if (hull_size > 1)
        --hull_size;  // last == first
    tour.tour[hull_size] = tour.tour[0];
    tour.size = hull_size;
    return tour;
}

static void insert_index(Tour& tour, int tour_index, int index)
{
    for (int k = tour.size + 1; k > tour_index + 1; --k)
        tour.tour[k] = tour.tour[k - 1];
    tour.tour[tour_index + 1] = index;
    ++tour.size;
}

static void fill_with_regret3_2(Game& game, Tour& tour)
{
    if (tour.size == game.points_count)
        return;

    bool in_tour[max_points_count] = { false };
    for (int i = 0; i < tour.size; ++i)
        in_tour[tour.tour[i]] = true;

    auto& dist = game.distance_matrix;

    while (tour.size < game.points_count)
    {
        int best_index = -1;
        int best_tour_index = -1;
        double best_regret = -1e18;

        for (int index = 0; index < game.points_count; ++index)
        {
            if (in_tour[index])
                continue;

            double c0 = 1e18, c1 = 1e18, c2 = 1e18;
            int best_pos = -1;

            for (int i = 0; i < tour.size; ++i)
            {
                int a = tour.tour[i];
                int b = tour.tour[i + 1];
                double inc = dist[a][index] + dist[index][b] - dist[a][b];

                if (inc < c0) { c2 = c1; c1 = c0; c0 = inc; best_pos = i; }
                else if (inc < c1) { c2 = c1; c1 = inc; }
                else if (inc < c2) { c2 = inc; }
            }

            if (c2 > 1e17)
                continue;

            double regret = (c1 + c2) - 2.0 * c0 - 0.1 * c0;

            if (regret > best_regret)
            {
                best_regret = regret;
                best_index = index;
                best_tour_index = best_pos;
            }
        }

        insert_index(tour, best_tour_index, best_index);
        in_tour[best_index] = true;
    }
}

// -----------------------------------------------------------------------------
// Recherche locale 3-opt deterministe restreinte aux voisins candidats.
// -----------------------------------------------------------------------------
static void three_opt3(Tour& tour, Game const& game, int neighbors_count)
{
    int positions[max_points_count];
    for (int i = 0; i < tour.size; ++i)
        positions[tour.tour[i]] = i;

    auto& distance_matrix = game.distance_matrix;
    while (true)
    {
        for (int a = 0; a < game.points_count; ++a)
        {
            int n_end = std::max(game.direct_neighbors_count[a], neighbors_count);
            for (int k_a = 0; k_a < 2; ++k_a)
            {
                int i01 = k_a ? positions[a] : (tour.size + positions[a] - 1) % tour.size;
                if (i01 >= tour.size - 2)
                    continue;
                int r0 = tour.tour[i01];
                int l1 = tour.tour[i01 + 1];

                for (int n0 = 0; n0 < n_end - 1; ++n0)
                {
                    int b = game.neighbors[a][n0];
                    for (int k_b = 0; k_b < 2; ++k_b)
                    {
                        int i12 = k_b ? positions[b] : (tour.size + positions[b] - 1) % tour.size;
                        if (i12 <= i01 || i12 >= tour.size - 1)
                            continue;
                        int r1 = tour.tour[i12];
                        int l2 = tour.tour[i12 + 1];

                        for (int n1 = n0 + 1; n1 < n_end; ++n1)
                        {
                            int c = game.neighbors[a][n1];
                            for (int k_c = 0; k_c < 2; ++k_c)
                            {
                                int i20 = k_c ? positions[c] : (tour.size + positions[c] - 1) % tour.size;
                                if (i20 <= i12)
                                    continue;
                                int r2 = tour.tour[i20];
                                int l0 = tour.tour[i20 + 1];

                                double const* d_r0 = distance_matrix[r0];
                                double const* d_r1 = distance_matrix[r1];
                                double const* d_l1 = distance_matrix[l1];
                                double const* d_l0 = distance_matrix[l0];

                                double r0l1 = d_r0[l1];
                                double r0r1 = d_r0[r1];
                                double r0r2 = d_r0[r2];
                                double r0l2 = d_r0[l2];
                                double r1l2 = d_r1[l2];
                                double r1r2 = d_r1[r2];
                                double r1l0 = d_r1[l0];
                                double l1l0 = d_l1[l0];
                                double l1l2 = d_l1[l2];
                                double l1r2 = d_l1[r2];
                                double l2l0 = d_l0[l2];
                                double r2l0 = d_l0[r2];

                                double cost[7] = {
                                    r0r1 + l1l2 + r2l0,
                                    r0l1 + r1r2 + l2l0,
                                    r0r2 + r1l2 + l1l0,
                                    r0r1 + l1r2 + l2l0,
                                    r0l2 + l1r2 + r1l0,
                                    r0r2 + l1l2 + r1l0,
                                    r0l2 + r1r2 + l1l0,
                                };

                                double best_cost = cost[0];
                                int best_type = 0;
                                bool better;

                                STEP(1);
                                STEP(2);
                                STEP(3);
                                STEP(4);
                                STEP(5);
                                STEP(6);

                                if (r0l1 + r1l2 + r2l0 - best_cost - 1e-9 > 0.)
                                {
                                    apply_tour2(best_type, i01, i12, i20, tour, positions);
                                    goto restart;
                                }
                            }
                        }
                    }
                }
            }
        }
        break;
    restart:
        continue;
    }
}

// -----------------------------------------------------------------------------
// Plannings : chaque variante alterne polissage 3-opt et recuit, avec des
// temperatures decroissantes et des redemarrages a chaud de plus en plus longs.
// -----------------------------------------------------------------------------
static void schedule_3opt(Game& game, Tour& tour, Tours& tours,
                          std::initializer_list<std::pair<double, int>> steps)
{
    tour = make_convex_hull(game.points, game.points_count);
    fill_with_regret3_2(game, tour);
    tours.tours[tours.size++] = tour;
    for (auto [tmax, div] : steps)
    {
        three_opt3(tour, game, 0);
        three_opt3(tour, game, 40);
        simulated_annealing_3opt9(tour, game, tours, 5, 5., tmax, game.remaining_time(.2, div), 24);
    }
    three_opt3(tour, game, 40);
}

static void run_variant(int variant, Game& game, Tour& tour)
{
    Tours tours;
    switch (variant)
    {
    case 0: {
        // Re-optimise tout le pool de tournees a chaque palier (plus couteux).
        tour = make_convex_hull(game.points, game.points_count);
        fill_with_regret3_2(game, tour);
        tours.tours[tours.size++] = tour;
        const std::pair<double, int> steps[] = { {35.,7},{35.,6},{31.,5},{27.,4},{23.,3},{19.,2},{15.,1} };
        for (auto [tmax, div] : steps)
        {
            tours.for_each([&game](auto& t) { three_opt3(t, game, 0); });
            tours.for_each([&game](auto& t) { three_opt3(t, game, 40); });
            simulated_annealing_3opt9(tour, game, tours, 5, 5., tmax, game.remaining_time(.2, div), 24);
        }
        tours.for_each([&game](auto& t) { three_opt3(t, game, 40); });
        tour = get_best(game, tours);
        break;
    }
    case 1: schedule_3opt(game, tour, tours, { {35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} }); break;
    case 2: schedule_3opt(game, tour, tours, { {35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} }); break;
    case 3: schedule_3opt(game, tour, tours, { {35.,9},{35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} }); break;
    case 4: schedule_3opt(game, tour, tours, { {35.,10},{35.,9},{35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} }); break;
    case 5: schedule_3opt(game, tour, tours, { {35.,11},{35.,10},{35.,9},{35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} }); break;
    case 6: schedule_3opt(game, tour, tours, { {35.,12},{35.,11},{35.,10},{35.,9},{35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} }); break;
    case 7: schedule_3opt(game, tour, tours, { {35.,12},{35.,11},{35.,10},{35.,9},{35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} }); break;
    case 8: {
        // Recuit 2-opt (au lieu de 3-opt), 6 tournees, voisinage reduit a 12.
        tour = make_convex_hull(game.points, game.points_count);
        fill_with_regret3_2(game, tour);
        tours.tours[tours.size++] = tour;
        const int nb = 12;
        const std::pair<double, int> steps[] = { {35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} };
        for (auto [tmax, div] : steps)
        {
            three_opt3(tour, game, 0);
            three_opt3(tour, game, 40);
            simulated_annealing_2opt9(tour, game, tours, 6, 5., tmax, game.remaining_time(.2, div), nb);
        }
        three_opt3(tour, game, 40);
        break;
    }
    default:
        schedule_3opt(game, tour, tours, { {35.,12},{35.,11},{35.,10},{35.,9},{35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} });
        break;
    }
}

// -----------------------------------------------------------------------------
// Adaptateur framework : Instance -> moteur adv -> tournee (0 en tete).
// -----------------------------------------------------------------------------
inline std::vector<int> solveAdvanced(const Instance& I, int variant, unsigned seed,
                                      std::chrono::steady_clock::time_point deadline)
{
    double budget = std::chrono::duration<double>(deadline - std::chrono::steady_clock::now()).count();
    if (budget < 0.) budget = 0.;

    auto game = std::make_unique<Game>(I.n, I, budget, (uint64_t)seed);
    Tour tour;
    run_variant(variant, *game, tour);

    std::vector<int> out;
    out.reserve(tour.size);
    int pos0 = 0;
    for (int k = 0; k < tour.size; ++k)
        if (tour.tour[k] == 0) { pos0 = k; break; }
    for (int k = 0; k < tour.size; ++k)
        out.push_back(tour.tour[(pos0 + k) % tour.size]);
    return out;
}

}  // namespace adv
}  // namespace tsp

#undef STEP
