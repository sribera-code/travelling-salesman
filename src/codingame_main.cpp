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

#include "solver.hpp"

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
