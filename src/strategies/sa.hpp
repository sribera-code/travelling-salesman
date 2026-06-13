#pragma once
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
