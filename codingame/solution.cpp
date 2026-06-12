// =============================================================================
// Main CodinGame : lit l'instance sur stdin, lance ILS avec un budget de
// 4,3 s (limite CodinGame : 5 s) et Ã©crit la tournÃ©e sur stdout.
//
// Ne pas coller ce fichier tel quel sur CodinGame : utiliser
// codingame/solution.cpp, gÃ©nÃ©rÃ© par scripts/bundle.ps1 (fichier autonome).
// =============================================================================

#include <iostream>

// =============================================================================
// Solveur TSP â€” CodinGame "The Travelling Salesman Problem"
// -----------------------------------------------------------------------------
// Tout le solveur tient dans ce header pour permettre la gÃ©nÃ©ration d'un
// fichier unique Ã  coller sur CodinGame (voir scripts/bundle.ps1).
//
// StratÃ©gies disponibles (voir solve()) :
//   nn          : plus proche voisin depuis 0
//   greedy      : glouton sur les arÃªtes (union-find)
//   nn2opt      : nn + 2-opt
//   greedy2opt  : greedy + 2-opt
//   local       : meilleure construction + 2-opt + Or-opt (optimum local)
//   sa          : recuit simulÃ© + polissage 2-opt/Or-opt (budget temps)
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
// Instance : points + matrice des distances prÃ©calculÃ©e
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

// Une tournÃ©e est une permutation des n villes ; le retour au dÃ©part est
// implicite. L'indice 0 (ville de dÃ©part) reste toujours en premiÃ¨re position.
using Tour = std::vector<int>;

inline double tourLength(const Instance& I, const Tour& t) {
    double len = 0;
    for (size_t i = 0; i + 1 < t.size(); ++i) len += I.d(t[i], t[i + 1]);
    len += I.d(t.back(), t.front());
    return len;
}

// Fait commencer le cycle par la ville 0 (rotation, longueur inchangÃ©e).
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

// Glouton sur les arÃªtes : on ajoute les arÃªtes les plus courtes tant qu'elles
// ne crÃ©ent ni sommet de degrÃ© 3 ni sous-cycle prÃ©maturÃ© (union-find).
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
    // Parcours du cycle hamiltonien Ã  partir de 0.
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

// Une passe de 2-opt Â« first improvement Â». Renvoie true si amÃ©lioration.
inline bool twoOptPass(const Instance& I, Tour& t) {
    int n = (int)t.size();
    if (n < 4) return false;
    bool improved = false;
    for (int i = 0; i < n - 1; ++i) {
        int a = t[i], b = t[i + 1];
        double dab = I.d(a, b);
        for (int j = i + 2; j < n; ++j) {
            if (i == 0 && j == n - 1) continue;  // arÃªtes adjacentes sur le cycle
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

// Une passe d'Or-opt : dÃ©placement de segments de 1 Ã  3 villes (les segments
// ne contiennent jamais la position 0, donc la ville 0 reste en tÃªte).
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
                if (j >= i - 1 && j <= i + len - 1) continue;  // arÃªte touchant le segment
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
                    int jj = (j < i) ? j : j - len;  // position de u aprÃ¨s retrait
                    t.insert(t.begin() + jj + 1, seg.begin(), seg.end());
                    improved = true;
                    break;
                }
            }
        }
    }
    return improved;
}

// Optimum local combinÃ© 2-opt + Or-opt.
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
// MÃ©taheuristiques
// -----------------------------------------------------------------------------

// Perturbation double-bridge (4-opt) : casse les optima locaux du 2-opt
// sans dÃ©truire la structure globale de la tournÃ©e. Garde 0 en tÃªte.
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

// Iterated Local Search : optimum local -> perturbation -> rÃ©-optimisation,
// en gardant la meilleure tournÃ©e rencontrÃ©e, jusqu'Ã  Ã©puisement du budget.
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
            cur = best;  // redÃ©marre depuis le meilleur connu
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

// Recuit simulÃ© sur mouvements 2-opt alÃ©atoires, refroidissement gÃ©omÃ©trique
// calÃ© sur le temps. La ville 0 reste fixÃ©e en position 0.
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
            T = T0 * std::pow(Tend / T0, el / total);  // refroidissement gÃ©omÃ©trique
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

// -----------------------------------------------------------------------------
// Point d'entrÃ©e commun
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
    // dÃ©faut : ILS (stratÃ©gie retenue pour CodinGame)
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
    tsp::Tour t = tsp::solve(I, "ils", deadline, 0xC0FFEE);

    for (int c : t) std::cout << c << ' ';
    std::cout << 0 << std::endl;
    return 0;
}

