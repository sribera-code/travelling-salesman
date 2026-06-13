#pragma once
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
