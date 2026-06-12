// =============================================================================
// Main CodinGame : lit l'instance sur stdin, lance ILS avec un budget de
// 4,3 s (limite CodinGame : 5 s) et écrit la tournée sur stdout.
//
// Ne pas coller ce fichier tel quel sur CodinGame : utiliser
// codingame/solution.cpp, généré par scripts/bundle.ps1 (fichier autonome).
// =============================================================================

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
    tsp::Tour t = tsp::solve(I, "ils", deadline, 0xC0FFEE);

    for (int c : t) std::cout << c << ' ';
    std::cout << 0 << std::endl;
    return 0;
}
