// =============================================================================
// Main CodinGame : lit l'instance sur stdin, lance advc6 (moteur avancé :
// Delaunay + regret-3 + 3-opt/recuit, variante corrigee DLB+float) avec un
// budget de 4,3 s (limite CodinGame : 5 s) et écrit la tournée sur stdout.
// advc6 retenu apres sweep : ~0,05 % d'ecart (vs ~0,12 % pour ils), le plus
// regulier sur le pire cas. Voir README "Journal des decisions & experiences".
//
// Ne pas coller ce fichier tel quel sur CodinGame : utiliser
// codingame/solution.cpp, généré par scripts/bundle.ps1 (fichier autonome).
// =============================================================================

// CodinGame (g++ 11.2, mode C++20) ne passe PAS -O2/-O3 par defaut : on force
// l'optimisation depuis le code. Doit rester en tete du bundle (s'applique aux
// fonctions definies ensuite, donc a tout le solveur inline plus bas).
#pragma GCC optimize("O3", "unroll-loops")

#include <iostream>

// =============================================================================
// Solveur TSP — CodinGame "The Travelling Salesman Problem"
// -----------------------------------------------------------------------------
// Tout le solveur tient dans ce header pour permettre la génération d'un
// fichier unique à coller sur CodinGame (voir scripts/bundle.ps1).
//
// Stratégies disponibles (voir solve()) :
//   nn          : plus proche voisin depuis 0
//   greedy      : glouton sur les arêtes (union-find)
//   nn2opt      : nn + 2-opt
//   greedy2opt  : greedy + 2-opt
//   local       : meilleure construction + 2-opt + Or-opt (optimum local)
//   sa          : recuit simulé + polissage 2-opt/Or-opt (budget temps)
//   ils         : iterated local search avec double-bridge (budget temps)
// =============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace tsp {

using Clock = std::chrono::steady_clock;
using TimePoint = Clock::time_point;

inline TimePoint now() { return Clock::now(); }

// -----------------------------------------------------------------------------
// Instance : points + matrice des distances précalculée
// -----------------------------------------------------------------------------
struct Instance {
    int n = 0;
    std::vector<double> x, y;
    std::vector<double> dmat;  // n*n, ligne par ligne

    double d(int a, int b) const { return dmat[(size_t)a * n + b]; }

    void precompute() {
        dmat.assign((size_t)n * n, 0.0);
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                double dx = x[i] - x[j], dy = y[i] - y[j];
                double e = std::sqrt(dx * dx + dy * dy);
                dmat[(size_t)i * n + j] = e;
                dmat[(size_t)j * n + i] = e;
            }
    }
};

// Une tournée est une permutation des n villes ; le retour au départ est
// implicite. L'indice 0 (ville de départ) reste toujours en première position.
using Tour = std::vector<int>;

inline double tourLength(const Instance& I, const Tour& t) {
    double len = 0;
    for (size_t i = 0; i + 1 < t.size(); ++i) len += I.d(t[i], t[i + 1]);
    len += I.d(t.back(), t.front());
    return len;
}

// Fait commencer le cycle par la ville 0 (rotation, longueur inchangée).
inline void rotateToStart(Tour& t) {
    auto it = std::find(t.begin(), t.end(), 0);
    std::rotate(t.begin(), it, t.end());
}

// -----------------------------------------------------------------------------
// Constructions
// -----------------------------------------------------------------------------

inline Tour nearestNeighbor(const Instance& I, int start = 0) {
    int n = I.n;
    Tour t;
    t.reserve(n);
    std::vector<char> used(n, 0);
    int cur = start;
    used[cur] = 1;
    t.push_back(cur);
    for (int k = 1; k < n; ++k) {
        int best = -1;
        double bd = 1e18;
        for (int j = 0; j < n; ++j)
            if (!used[j] && I.d(cur, j) < bd) { bd = I.d(cur, j); best = j; }
        used[best] = 1;
        t.push_back(best);
        cur = best;
    }
    rotateToStart(t);
    return t;
}

// Glouton sur les arêtes : on ajoute les arêtes les plus courtes tant qu'elles
// ne créent ni sommet de degré 3 ni sous-cycle prématuré (union-find).
inline Tour greedyEdge(const Instance& I) {
    int n = I.n;
    if (n <= 3) {
        Tour t(n);
        std::iota(t.begin(), t.end(), 0);
        return t;
    }
    struct Edge { double d; int a, b; };
    std::vector<Edge> edges;
    edges.reserve((size_t)n * (n - 1) / 2);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) edges.push_back({I.d(i, j), i, j});
    std::sort(edges.begin(), edges.end(),
              [](const Edge& l, const Edge& r) { return l.d < r.d; });

    std::vector<int> deg(n, 0), uf(n);
    std::iota(uf.begin(), uf.end(), 0);
    auto find = [&uf](int v) {
        while (uf[v] != v) { uf[v] = uf[uf[v]]; v = uf[v]; }
        return v;
    };
    std::vector<std::vector<int>> adj(n);
    int added = 0;
    for (const Edge& e : edges) {
        if (added == n) break;
        if (deg[e.a] >= 2 || deg[e.b] >= 2) continue;
        int ra = find(e.a), rb = find(e.b);
        if (ra == rb && added != n - 1) continue;  // fermerait un sous-cycle
        uf[ra] = rb;
        ++deg[e.a];
        ++deg[e.b];
        adj[e.a].push_back(e.b);
        adj[e.b].push_back(e.a);
        ++added;
    }
    // Parcours du cycle hamiltonien à partir de 0.
    Tour t;
    t.reserve(n);
    int prev = -1, cur = 0;
    for (int k = 0; k < n; ++k) {
        t.push_back(cur);
        int nxt = (adj[cur][0] != prev) ? adj[cur][0] : adj[cur][1];
        prev = cur;
        cur = nxt;
    }
    return t;
}

// Meilleure des deux constructions.
inline Tour bestConstruction(const Instance& I) {
    Tour a = nearestNeighbor(I);
    Tour b = greedyEdge(I);
    return tourLength(I, a) <= tourLength(I, b) ? a : b;
}

// -----------------------------------------------------------------------------
// Recherches locales
// -----------------------------------------------------------------------------

// Une passe de 2-opt « first improvement ». Renvoie true si amélioration.
inline bool twoOptPass(const Instance& I, Tour& t) {
    int n = (int)t.size();
    if (n < 4) return false;
    bool improved = false;
    for (int i = 0; i < n - 1; ++i) {
        int a = t[i], b = t[i + 1];
        double dab = I.d(a, b);
        for (int j = i + 2; j < n; ++j) {
            if (i == 0 && j == n - 1) continue;  // arêtes adjacentes sur le cycle
            int c = t[j], e = t[(j + 1) % n];
            double delta = I.d(a, c) + I.d(b, e) - dab - I.d(c, e);
            if (delta < -1e-9) {
                std::reverse(t.begin() + i + 1, t.begin() + j + 1);
                b = t[i + 1];
                dab = I.d(a, b);
                improved = true;
            }
        }
    }
    return improved;
}

inline void twoOpt(const Instance& I, Tour& t, TimePoint deadline) {
    while (twoOptPass(I, t) && now() < deadline) {}
}

// Une passe d'Or-opt : déplacement de segments de 1 à 3 villes (les segments
// ne contiennent jamais la position 0, donc la ville 0 reste en tête).
inline bool orOptPass(const Instance& I, Tour& t) {
    int n = (int)t.size();
    bool improved = false;
    for (int len = 1; len <= 3; ++len) {
        if (n < len + 3) break;
        for (int i = 1; i + len <= n - 1; ++i) {
            int p = t[i - 1], s0 = t[i], s1 = t[i + len - 1], q = t[i + len];
            double gain = I.d(p, s0) + I.d(s1, q) - I.d(p, q);
            if (gain < 1e-9) continue;
            for (int j = 0; j < n; ++j) {
                if (j >= i - 1 && j <= i + len - 1) continue;  // arête touchant le segment
                int u = t[j], v = t[(j + 1) % n];
                double duv = I.d(u, v);
                double costF = I.d(u, s0) + I.d(s1, v) - duv;
                double costR = I.d(u, s1) + I.d(s0, v) - duv;
                bool rev = costR < costF;
                double cost = rev ? costR : costF;
                if (cost < gain - 1e-9) {
                    std::vector<int> seg(t.begin() + i, t.begin() + i + len);
                    if (rev) std::reverse(seg.begin(), seg.end());
                    t.erase(t.begin() + i, t.begin() + i + len);
                    int jj = (j < i) ? j : j - len;  // position de u après retrait
                    t.insert(t.begin() + jj + 1, seg.begin(), seg.end());
                    improved = true;
                    break;
                }
            }
        }
    }
    return improved;
}

// Optimum local combiné 2-opt + Or-opt.
inline void localOpt(const Instance& I, Tour& t, TimePoint deadline) {
    for (;;) {
        bool any = false;
        while (twoOptPass(I, t)) {
            any = true;
            if (now() >= deadline) return;
        }
        if (now() >= deadline) return;
        if (orOptPass(I, t)) any = true;
        if (!any || now() >= deadline) return;
    }
}

// -----------------------------------------------------------------------------
// Métaheuristiques (une par fichier dans src/strategies/).
// Incluses ICI, apres le coeur dont elles dependent, et avant solve() qui les
// appelle. Pour ajouter une strategie : creez src/strategies/xxx.hpp puis
// ajoutez l'#include ci-dessous et une branche dans solve(). bundle.ps1 inline
// ces headers automatiquement (inclusions locales resolues recursivement).
// -----------------------------------------------------------------------------
}  // namespace tsp

// =============================================================================
// Strategie : recuit simule (simulated annealing).
//
// Fragment de solver.hpp : inclus par lui APRES le coeur (Instance, Tour,
// localOpt, tourLength, now...). Ne fait donc PAS #include "solver.hpp" : ce
// dernier inclut deja ce fichier, l'inclusion inverse creerait un cycle (ou un
// solve() appelant anneal() pas encore defini). Les types du coeur sont supposes
// deja definis. Les inclusions <...> ci-dessous, elles, sont propres a ce
// header (re-incluses sans risque : idempotentes).
// =============================================================================

#include <algorithm>  // std::reverse, std::swap
#include <chrono>     // std::chrono::duration
#include <cmath>      // std::pow, std::exp
#include <random>     // std::mt19937, std::uniform_int_distribution, std::uniform_real_distribution
#include <vector>     // (Tour = std::vector<int>)

namespace tsp {

// Recuit simule sur mouvements 2-opt aleatoires, refroidissement geometrique
// cale sur le temps. La ville 0 reste fixee en position 0.
inline Tour anneal(const Instance& I, std::mt19937& rng, TimePoint deadline, Tour t) {
    int n = (int)t.size();
    if (n < 5) return t;
    double len = tourLength(I, t);
    Tour best = t;
    double bestLen = len;

    double avgEdge = len / n;
    const double T0 = avgEdge * 0.7, Tend = avgEdge * 0.001;
    TimePoint start = now();
    double total = std::chrono::duration<double>(deadline - start).count();
    if (total <= 0) return t;

    std::uniform_int_distribution<int> pick(1, n - 1);
    std::uniform_real_distribution<double> unif(0.0, 1.0);
    double T = T0;
    for (long iter = 0;; ++iter) {
        if ((iter & 1023) == 0) {
            double el = std::chrono::duration<double>(now() - start).count();
            if (el >= total) break;
            T = T0 * std::pow(Tend / T0, el / total);  // refroidissement geometrique
        }
        int i = pick(rng), j = pick(rng);
        if (i > j) std::swap(i, j);
        if (i == j || (i == 1 && j == n - 1)) continue;
        int a = t[i - 1], b = t[i], c = t[j], e = t[(j + 1) % n];
        double delta = I.d(a, c) + I.d(b, e) - I.d(a, b) - I.d(c, e);
        if (delta < 0 || unif(rng) < std::exp(-delta / T)) {
            std::reverse(t.begin() + i, t.begin() + j + 1);
            len += delta;
            if (len < bestLen - 1e-9) {
                bestLen = len;
                best = t;
            }
        }
    }
    return best;
}

}  // namespace tsp
// =============================================================================
// Strategie : Iterated Local Search (ILS) avec perturbation double-bridge.
// C'est la strategie par defaut et celle retenue pour le bundle CodinGame.
//
// Fragment de solver.hpp : inclus par lui APRES le coeur (Instance, Tour,
// localOpt, tourLength, now...). Ne fait donc PAS #include "solver.hpp" : ce
// dernier inclut deja ce fichier, l'inclusion inverse creerait un cycle (ou un
// solve() appelant ils() pas encore defini). Les types du coeur sont supposes
// deja definis. Les inclusions <...> ci-dessous, elles, sont propres a ce
// header (re-incluses sans risque : idempotentes).
// =============================================================================

#include <algorithm>  // std::sort
#include <random>     // std::mt19937, std::uniform_int_distribution
#include <utility>    // std::move
#include <vector>     // (Tour = std::vector<int>)

namespace tsp {

// Perturbation double-bridge (4-opt) : casse les optima locaux du 2-opt
// sans detruire la structure globale de la tournee. Garde 0 en tete.
inline Tour doubleBridge(const Tour& t, std::mt19937& rng) {
    int n = (int)t.size();
    if (n < 8) return t;
    std::uniform_int_distribution<int> dist(1, n - 1);
    int p[3] = {dist(rng), dist(rng), dist(rng)};
    std::sort(p, p + 3);
    if (p[0] == p[1] || p[1] == p[2]) return t;
    Tour r;
    r.reserve(n);
    r.insert(r.end(), t.begin(), t.begin() + p[0]);
    r.insert(r.end(), t.begin() + p[1], t.begin() + p[2]);
    r.insert(r.end(), t.begin() + p[0], t.begin() + p[1]);
    r.insert(r.end(), t.begin() + p[2], t.end());
    return r;
}

// Iterated Local Search : optimum local -> perturbation -> re-optimisation,
// en gardant la meilleure tournee rencontree, jusqu'a epuisement du budget.
inline Tour ils(const Instance& I, std::mt19937& rng, TimePoint deadline, Tour init) {
    Tour best = std::move(init);
    localOpt(I, best, deadline);
    double bestLen = tourLength(I, best);
    Tour cur = best;
    double curLen = bestLen;
    int stagnation = 0;
    while (now() < deadline) {
        Tour cand = doubleBridge(cur, rng);
        localOpt(I, cand, deadline);
        double len = tourLength(I, cand);
        if (len < curLen - 1e-9) {
            cur = std::move(cand);
            curLen = len;
            stagnation = 0;
        } else if (++stagnation >= 30) {
            cur = best;  // redemarre depuis le meilleur connu
            curLen = bestLen;
            stagnation = 0;
        }
        if (curLen < bestLen - 1e-9) {
            best = cur;
            bestLen = curLen;
        }
    }
    return best;
}

}  // namespace tsp
// =============================================================================
// advanced_original.hpp — PORT FIDELE de temp/original.cpp (moteur d'origine).
// Strategies adv0..adv8.
//
//   >>> NE PAS "nettoyer" / reecrire ce fichier. <<<
// Il doit rester le miroir exact du moteur d'origine. Les micro-optimisations
// (RNG bufferise Xoroshiro, matrice de distances en double, listes de voisins
// Delaunay, 3-opt en `goto restart`, precalculs meme inutilises comme
// common_direct_neighbors / delaunay_triangles) sont VOLONTAIRES et conservees
// telles quelles. Toute optimisation se teste dans advanced_corrected.hpp.
//
// SEULES adaptations au framework (et rien d'autre) :
//   (A) Tout est place dans le namespace tsp::adv ; `using namespace std;` y est
//       confine (l'original avait un `using namespace std;` global).
//   (B) Game(int, const Instance&, double given_time, uint64_t seed) : prend une
//       Instance + un budget (s) + une graine, au lieu de Point[] + un
//       `given_time` global + la graine 123456789 codee en dur. Les points sont
//       copies dans un membre `points[]`.
//   (C) Adaptateur solveAdvanced() en bas : Instance -> moteur -> std::vector<int>
//       (tournee, 0 en tete). Game est alloue SUR LA PILE comme dans l'original
//       (aucun new / make_unique). NB : Game fait ~5 Mo ; CodinGame (pile Linux
//       ~8 Mo) l'encaisse, et build.ps1 agrandit la pile sous Windows.
//   (D) Retrait du seul code HORS solveur : main/solve_tsp/publish, find_tour
//       (ses variantes i==0..8 sont reproduites a l'identique dans run_variant),
//       fill_with_random_points, print_statistics, get_lengths, blocs
//       #ifdef TEST_SEB / CSV, traces cerr + compteurs `iterations` de debug ;
//       et les fonctions jamais appelees par le pipeline retenu (two_opt,
//       apply_tour, neighbor_rank, ThreeOptChange, Indexes,
//       simulated_annealing_3opt82, fill_with_insertions, fill_with_regret3).
//   (E) Cosmetique pour un build -Wall -Wextra propre, logique inchangee :
//       casts (int) sur des .size() compares a des int.
//
// Fragment de solver.hpp : inclus APRES la definition de Instance. C++20.
// Variante optimisee (don't-look bits, float, precalcul allege) : voir
// advanced_corrected.hpp (advc0..advc8).
// =============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <compare>
#include <cstdint>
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

// RNG Xoroshiro128 avec buffer pre-genere (debit eleve pour le recuit).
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
        for (int t = 0; t < (int)triangles.size(); ++t)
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

// Game : precalcul (matrice de distances double, voisins Delaunay, LUT log) +
// budget temps. ADAPTATION (B) : prend une Instance + budget + graine.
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
    double distance_matrix[max_points_count][max_points_count] = { { 0. } };
    int delaunay_triangles_count = 0;
    Triangle delaunay_triangles[2 * max_points_count];
    int delaunay_edges_count = 0;
    Edge delaunay_edges[3 * max_points_count];
    int neighbors_count;
    int neighbors[max_points_count][max_neighbors_count] = { { 0 } };
    int direct_neighbors_count[max_points_count] = { 0 };
    CommonDirectNeighbors common_direct_neighbors[max_points_count][max_points_count] = {};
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

        int delaunay_distance_matrix[max_points_count][max_points_count];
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
    Tour tours[max_seed_count] = {};
    int size = 0;

    void for_each(auto fct)
    {
        for (int i = 0; i < size; ++i)
            if (tours[i].size)
                fct(tours[i]);
    }
};

// Applique une des 7 reconnexions 3-opt et met a jour positions[].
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

// Recuit simule 2-opt (variante adv8) sur voisins candidats.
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

// Recuit simule 3-opt (adv0..adv7) sur voisins candidats.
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

// Recherche locale 3-opt deterministe (voisins candidats), `goto restart`
// d'origine : rescan complet apres chaque amelioration (volontairement conserve).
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

// run_variant : reproduit a l'identique les variantes i==0..8 de find_tour.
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
        // i==0 : re-optimise tout le pool a chaque palier (for_each), get_best.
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
        // i==8 : recuit 2-opt, 6 tournees, voisinage reduit a 12.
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

// ADAPTATION (C) : Instance -> moteur adv -> tournee (0 en tete). Game SUR LA
// PILE comme l'original (pas de new / make_unique).
inline std::vector<int> solveAdvanced(const Instance& I, int variant, unsigned seed,
                                      std::chrono::steady_clock::time_point deadline)
{
    double budget = std::chrono::duration<double>(deadline - std::chrono::steady_clock::now()).count();
    if (budget < 0.) budget = 0.;

    Game game(I.n, I, budget, (uint64_t)seed);
    Tour tour;
    run_variant(variant, game, tour);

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
// =============================================================================
// advanced_corrected.hpp — DERIVE de advanced_original.hpp (port fidele), avec
// 3 optimisations, a comparer a adv0..adv8 via scripts/stress.ps1 (adv6 vs
// advc6). Strategies advc0..advc8 : memes plannings, memes mouvements, meme RNG.
// Game alloue SUR LA PILE (pas de new / make_unique), comme l'original.
//
//   >>> Seules differences avec advanced_original.hpp (pour ne pas refaire) : <<<
//   (1) Precalcul mort supprime : common_direct_neighbors (~2,16 Mo, ecrit mais
//       jamais relu) + les tableaux membres delaunay_triangles/delaunay_edges
//       (le BFS n'utilise que le `set` local). Game ~5 Mo -> ~2,9 Mo, et le
//       O(n^2) de build_common_direct_neighbors disparait -> plus de budget.
//   (3) Don't-look bits dans three_opt3 : on ne reexamine que les noeuds dont
//       une arete a change, au lieu du `goto restart` (rescan complet apres
//       chaque amelioration). Meme optimum local, beaucoup moins de scans.
//   (4) distance_matrix en float (720 Ko -> 360 Ko, meilleur cache). Longueurs
//       et gains restent accumules en double (cast (double) sur le 1er terme).
//
//   >>> Decision double/float (question tranchee) : on ne passe PAS tout en
//   float. La matrice reste en float (cache), mais TOUT calcul de
//   gain/longueur reste en double (promotion (double) avant soustraction)
//   -> pas de cancellation catastrophique sur les criteres de gain (critique
//   pour des mouvements enchaines type LK). Double ne coute rien cote empreinte.
//
//   >>> NON RETENU (teste le 2026-06-13, ne pas refaire) : listes de candidats
//   par alpha-nearness (MST), alpha(i,j)=c(i,j)-beta(i,j), tri (alpha, euclid)
//   au lieu de (distance-graphe Delaunay, euclid). Mesure a 1,2 s sur 30
//   instances N=300 : LEGEREMENT NEGATIF (baseline adv 20 victoires / advc 10 ;
//   +0,02 % de longueur moyenne), neutre a plein budget. Raison : pour N<=300
//   euclidien, MST ⊆ Delaunay, donc les bonnes aretes sont DEJA dans les 64
//   candidats Delaunay ; reordonner n'ajoute aucune arete utile et ne fait que
//   perturber l'echantillonnage SA regle sur l'ordre Delaunay. L'alpha-nearness
//   ne paie que pour des listes COURTES (~5-10), qu'on n'utilise pas : le moteur
//   n'est PAS limite par la qualite des candidats. (Le 1-tree complet + sous-
//   gradient pi de LKH ameliorerait l'ordre mais pour le meme constat : aretes
//   deja presentes -> gain attendu marginal pour un cout/risque eleve.)
//
// Tout le reste est identique a advanced_original.hpp ; voir ce fichier pour la
// liste des adaptations framework (A-E). Fragment de solver.hpp, C++20.
// =============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <compare>
#include <cstdint>
#include <set>
#include <tuple>
#include <vector>

namespace tsp {
namespace advc {

using namespace std;

constexpr int max_seed_count = 15;
constexpr int max_points_count = 300;
constexpr int max_neighbors_count = 64;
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

// RNG Xoroshiro128 avec buffer pre-genere (debit eleve pour le recuit).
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
        for (int t = 0; t < (int)triangles.size(); ++t)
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

// Game. (1) common_direct_neighbors et les tableaux delaunay_* membres retires
// (morts). (4) distance_matrix en float. Le reste identique a l'original.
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
        build_log_lut();
    }

    chrono::time_point<chrono::steady_clock> start_time;
    int points_count;
    double given_time;
    Point points[max_points_count];
    float distance_matrix[max_points_count][max_points_count] = { { 0.f } };  // (4) float
    int neighbors_count;
    int neighbors[max_points_count][max_neighbors_count] = { { 0 } };
    int direct_neighbors_count[max_points_count] = { 0 };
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
                float d = (float)distance(points[i], points[j]);
                distance_matrix[i][j] = d;
                distance_matrix[j][i] = d;
            }
    }

    void build_neighbors()
    {
        auto delaunay_triangles_set = make_delaunay_triangulation(points_count, points);

        set<Edge> delaunay_edges_set;
        for (auto const& triangle : delaunay_triangles_set)
        {
            delaunay_edges_set.emplace(triangle.a, triangle.b);
            delaunay_edges_set.emplace(triangle.b, triangle.c);
            delaunay_edges_set.emplace(triangle.c, triangle.a);
        }

        int delaunay_distance_matrix[max_points_count][max_points_count];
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
    Tour tours[max_seed_count] = {};
    int size = 0;

    void for_each(auto fct)
    {
        for (int i = 0; i < size; ++i)
            if (tours[i].size)
                fct(tours[i]);
    }
};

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

                double best_gain = (double)distance_matrix[r0][l1] + distance_matrix[r1][l0] - distance_matrix[r0][r1] - distance_matrix[l1][l0];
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

                const float* d_r0 = distance_matrix[r0];
                const float* d_r1 = distance_matrix[r1];
                const float* d_l1 = distance_matrix[l1];
                const float* d_l0 = distance_matrix[l0];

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
                double inc = (double)dist[a][index] + dist[index][b] - dist[a][b];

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

// (3) Recherche locale 3-opt avec DON'T-LOOK BITS : on n'examine que les noeuds
// "actifs". Un noeud sans mouvement ameliorant est endormi jusqu'a ce qu'une
// arete adjacente change. Remplace le `goto restart` (rescan complet) de
// l'original ; meme optimum local, beaucoup moins de scans.
static void three_opt3(Tour& tour, Game const& game, int neighbors_count)
{
    int positions[max_points_count];
    for (int i = 0; i < tour.size; ++i)
        positions[tour.tour[i]] = i;

    auto& distance_matrix = game.distance_matrix;
    char dontlook[max_points_count] = { 0 };

    // Mouvement 3-opt ameliorant ancre en `a` ? Si oui : applique, reveille les
    // 6 extremites des aretes modifiees, renvoie true.
    auto tryAnchor = [&](int a) -> bool {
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

                            const float* d_r0 = distance_matrix[r0];
                            const float* d_r1 = distance_matrix[r1];
                            const float* d_l1 = distance_matrix[l1];
                            const float* d_l0 = distance_matrix[l0];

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
                                dontlook[r0] = 0; dontlook[l1] = 0;
                                dontlook[r1] = 0; dontlook[l2] = 0;
                                dontlook[r2] = 0; dontlook[l0] = 0;
                                return true;
                            }
                        }
                    }
                }
            }
        }
        return false;
    };

    bool improvedAny = true;
    while (improvedAny)
    {
        improvedAny = false;
        for (int a = 0; a < game.points_count; ++a)
        {
            if (dontlook[a])
                continue;
            if (tryAnchor(a))
                improvedAny = true;
            else
                dontlook[a] = 1;
        }
    }
}

// Parametres scalaires du planning 3-opt+recuit. Les VALEURS PAR DEFAUT
// reproduisent EXACTEMENT adv6 -> advc0..advc8 (qui appellent schedule_3opt sans
// p) restent identiques au port. Sert au sweep advs* (voir solveSweep plus bas).
struct SweepParams
{
    double t_min = 5.;        // T_min du recuit (arg `5.` d'origine)
    int    sa_neighbors = 24; // voisins echantillonnes par le recuit
    int    tours_count = 5;   // nb de tournees maintenues par le recuit
    int    ls_neighbors = 40; // voisins de la passe 3-opt "large"
};

// run_variant : reproduit a l'identique les variantes i==0..8 de find_tour.
static void schedule_3opt(Game& game, Tour& tour, Tours& tours,
                          std::initializer_list<std::pair<double, int>> steps,
                          SweepParams p = {})
{
    tour = make_convex_hull(game.points, game.points_count);
    fill_with_regret3_2(game, tour);
    tours.tours[tours.size++] = tour;
    for (auto [tmax, div] : steps)
    {
        three_opt3(tour, game, 0);
        three_opt3(tour, game, p.ls_neighbors);
        simulated_annealing_3opt9(tour, game, tours, p.tours_count, p.t_min, tmax, game.remaining_time(.2, div), p.sa_neighbors);
    }
    three_opt3(tour, game, p.ls_neighbors);
}

static void run_variant(int variant, Game& game, Tour& tour)
{
    Tours tours;
    switch (variant)
    {
    case 0: {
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

// Instance -> moteur advc -> tournee (0 en tete). Game SUR LA PILE.
inline std::vector<int> solveAdvanced(const Instance& I, int variant, unsigned seed,
                                      std::chrono::steady_clock::time_point deadline)
{
    double budget = std::chrono::duration<double>(deadline - std::chrono::steady_clock::now()).count();
    if (budget < 0.) budget = 0.;

    Game game(I.n, I, budget, (uint64_t)seed);
    Tour tour;
    run_variant(variant, game, tour);

    std::vector<int> out;
    out.reserve(tour.size);
    int pos0 = 0;
    for (int k = 0; k < tour.size; ++k)
        if (tour.tour[k] == 0) { pos0 = k; break; }
    for (int k = 0; k < tour.size; ++k)
        out.push_back(tour.tour[(pos0 + k) % tour.size]);
    return out;
}

// =============================================================================
// SWEEP DE PARAMETRES — strategies advs0..advs6 (EXPERIMENTAL, hors --list).
// -----------------------------------------------------------------------------
// Meme moteur que advc, MEME planning que adv6/advc6 (case 6 : les 12 etapes
// {35.,12}..{15.,1}), mais on fait varier UN parametre scalaire a la fois (OFAT)
// autour du reglage de production, pour chercher mieux a PLEIN budget (4,3 s) ou
// le moteur converge deja. advs0 = clone du baseline (doit coller a advc6 : sert
// de temoin de non-regression du parametrage). Lance par scripts/sweep.ps1
// contre adv6/advc6. Volontairement HORS de registeredStrategies() pour ne pas
// alourdir `--strategy all`. Pour explorer d'autres valeurs : editer la table.
// =============================================================================
static const SweepParams sweep_table[] = {
    /* advs0 */ { 5., 24, 5, 40 },  // baseline = adv6/advc6 (temoin)
    /* advs1 */ { 2., 24, 5, 40 },  // T_min   5 -> 2  (recuit plus froid)
    /* advs2 */ { 8., 24, 5, 40 },  // T_min   5 -> 8  (recuit plus chaud)
    /* advs3 */ { 5., 16, 5, 40 },  // voisins recuit 24 -> 16
    /* advs4 */ { 5., 32, 5, 40 },  // voisins recuit 24 -> 32
    /* advs5 */ { 5., 24, 3, 40 },  // tournees 5 -> 3 (moins de diversite, +iter/tour)
    /* advs6 */ { 5., 24, 8, 40 },  // tournees 5 -> 8 (plus de diversite)
};
constexpr int sweep_count = (int)(sizeof(sweep_table) / sizeof(sweep_table[0]));

// Instance -> moteur advc avec le jeu de parametres advs<id> -> tournee.
inline std::vector<int> solveSweep(const Instance& I, int sweep_id, unsigned seed,
                                   std::chrono::steady_clock::time_point deadline)
{
    double budget = std::chrono::duration<double>(deadline - std::chrono::steady_clock::now()).count();
    if (budget < 0.) budget = 0.;
    if (sweep_id < 0 || sweep_id >= sweep_count) sweep_id = 0;

    Game game(I.n, I, budget, (uint64_t)seed);
    Tour tour;
    Tours tours;
    schedule_3opt(game, tour, tours,
                  { {35.,12},{35.,11},{35.,10},{35.,9},{35.,8},{35.,7},{31.,6},{27.,5},{24.,4},{21.,3},{18.,2},{15.,1} },
                  sweep_table[sweep_id]);

    std::vector<int> out;
    out.reserve(tour.size);
    int pos0 = 0;
    for (int k = 0; k < tour.size; ++k)
        if (tour.tour[k] == 0) { pos0 = k; break; }
    for (int k = 0; k < tour.size; ++k)
        out.push_back(tour.tour[(pos0 + k) % tour.size]);
    return out;
}

}  // namespace advc
}  // namespace tsp

#undef STEP

namespace tsp {

// Liste des stratégies enregistrées (source unique de vérité, ex. --strategy all).
inline const std::vector<std::string>& registeredStrategies() {
    static const std::vector<std::string> names = {
        "nn", "greedy", "nn2opt", "greedy2opt", "local", "sa", "ils",
        "adv0", "adv1", "adv2", "adv3", "adv4", "adv5", "adv6", "adv7", "adv8",
        "advc0", "advc1", "advc2", "advc3", "advc4", "advc5", "advc6", "advc7", "advc8",
    };
    return names;
}

// -----------------------------------------------------------------------------
// Point d'entrée commun
// -----------------------------------------------------------------------------
inline Tour solve(const Instance& I, const std::string& strategy,
                  TimePoint deadline, unsigned seed) {
    if (I.n <= 3) {
        Tour t(I.n);
        std::iota(t.begin(), t.end(), 0);
        return t;
    }
    std::mt19937 rng(seed);
    if (strategy == "nn") return nearestNeighbor(I);
    if (strategy == "greedy") return greedyEdge(I);
    if (strategy == "nn2opt") {
        Tour t = nearestNeighbor(I);
        twoOpt(I, t, deadline);
        return t;
    }
    if (strategy == "greedy2opt") {
        Tour t = greedyEdge(I);
        twoOpt(I, t, deadline);
        return t;
    }
    if (strategy == "local") {
        Tour t = bestConstruction(I);
        localOpt(I, t, deadline);
        return t;
    }
    if (strategy == "sa") {
        Tour t = bestConstruction(I);
        // 90 % du budget pour le recuit, le reste pour un polissage local.
        TimePoint start = now();
        auto budget = deadline - start;
        TimePoint saEnd = start + budget * 9 / 10;
        t = anneal(I, rng, saEnd, std::move(t));
        localOpt(I, t, deadline);
        return t;
    }
    // Stratégies "advanced" : adv0..adv8 (moteur Delaunay + 3-opt + recuit).
    if (strategy.size() == 4 && strategy.compare(0, 3, "adv") == 0 &&
        strategy[3] >= '0' && strategy[3] <= '8') {
        return adv::solveAdvanced(I, strategy[3] - '0', seed, deadline);
    }
    // Variante corrigée (don't-look bits, float, précalcul allégé) : advc0..advc8.
    if (strategy.size() == 5 && strategy.compare(0, 4, "advc") == 0 &&
        strategy[4] >= '0' && strategy[4] <= '8') {
        return advc::solveAdvanced(I, strategy[4] - '0', seed, deadline);
    }
    // Sweep de paramètres (EXPÉRIMENTAL, hors registre/--list) : advs0..advs6.
    // Moteur advc + planning adv6, un paramètre scalaire varié par variante.
    // Table dans advanced_corrected.hpp ; lancé par scripts/sweep.ps1.
    if (strategy.size() == 5 && strategy.compare(0, 4, "advs") == 0 &&
        strategy[4] >= '0' && strategy[4] <= '6') {
        return advc::solveSweep(I, strategy[4] - '0', seed, deadline);
    }
    // défaut : ILS (stratégie retenue pour CodinGame)
    return ils(I, rng, deadline, bestConstruction(I));
}

}  // namespace tsp

int main() {
    auto start = tsp::now();

    tsp::Instance I;
    std::cin >> I.n;
    I.x.resize(I.n);
    I.y.resize(I.n);
    for (int i = 0; i < I.n; ++i) std::cin >> I.x[i] >> I.y[i];
    I.precompute();

    auto deadline = start + std::chrono::milliseconds(4300);
    tsp::Tour t = tsp::solve(I, "advc6", deadline, 0xC0FFEE);

    for (int c : t) std::cout << c << ' ';
    std::cout << 0 << std::endl;
    return 0;
}
