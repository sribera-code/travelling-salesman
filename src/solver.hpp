#pragma once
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

#include "strategies/sa.hpp"
#include "strategies/ils.hpp"
#include "strategies/advanced_original.hpp"
#include "strategies/advanced_corrected.hpp"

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
