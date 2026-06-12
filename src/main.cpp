// =============================================================================
// Harnais local : permet de comparer les stratégies sur des instances de test.
//
// Usage : tsp [--strategy nn|greedy|nn2opt|greedy2opt|local|sa|ils]
//             [--time <ms>] [--seed <s>] [--stats] < instance.txt
//
// Entrée  (stdin)  : N puis N lignes "X Y" (format CodinGame).
// Sortie  (stdout) : la tournée, indices séparés par des espaces, 0 ... 0.
// Stats   (stderr) : "strategy;n;length;ms" si --stats (parsé par bench.ps1).
// =============================================================================

#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "solver.hpp"

int main(int argc, char** argv) {
    auto start = tsp::now();
    std::string strategy = "ils";
    int timeMs = 4500;
    unsigned seed = 12345;
    bool stats = false;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--strategy" && i + 1 < argc) strategy = argv[++i];
        else if (a == "--time" && i + 1 < argc) timeMs = std::stoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = (unsigned)std::stoul(argv[++i]);
        else if (a == "--stats") stats = true;
        else if (a == "--help" || a == "-h") {
            std::cout
                << "Usage : tsp [options] < instance.txt\n"
                << "  --strategy nn|greedy|nn2opt|greedy2opt|local|sa|ils  (defaut: ils)\n"
                << "  --time <ms>   budget temps pour sa/ils              (defaut: 4500)\n"
                << "  --seed <s>    graine aleatoire                      (defaut: 12345)\n"
                << "  --stats       ecrit 'strategy;n;length;ms' sur stderr\n";
            return 0;
        } else {
            std::cerr << "option inconnue : " << a << "\n";
            return 1;
        }
    }

    tsp::Instance I;
    if (!(std::cin >> I.n) || I.n <= 0) {
        std::cerr << "entree invalide : N attendu\n";
        return 1;
    }
    I.x.resize(I.n);
    I.y.resize(I.n);
    for (int i = 0; i < I.n; ++i) std::cin >> I.x[i] >> I.y[i];
    I.precompute();

    auto deadline = start + std::chrono::milliseconds(timeMs);
    tsp::Tour t = tsp::solve(I, strategy, deadline, seed);

    std::ostringstream out;
    for (int c : t) out << c << ' ';
    out << 0;
    std::cout << out.str() << "\n";

    if (stats) {
        double ms = std::chrono::duration<double, std::milli>(tsp::now() - start).count();
        std::cerr << std::fixed << std::setprecision(3)
                  << strategy << ";" << I.n << ";" << tsp::tourLength(I, t)
                  << ";" << ms << "\n";
    }
    return 0;
}
