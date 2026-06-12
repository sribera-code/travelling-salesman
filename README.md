# Travelling Salesman — CodinGame

Solveur C++ pour le puzzle d'optimisation [The Travelling Salesman Problem](https://www.codingame.com/training/medium/the-travelling-salesman-problem) :
visiter tous les points une fois depuis le point 0 et revenir au point 0, en
minimisant la distance euclidienne totale (N ≤ 300, ≤ 5 s).

## Structure

```
src/solver.hpp           Tout le solveur (constructions, recherches locales, métaheuristiques)
src/main.cpp             Harnais local : choix de stratégie, budget temps, stats
src/codingame_main.cpp   Main minimal pour CodinGame (ILS, budget 4,3 s)
codingame/solution.cpp   Fichier UNIQUE généré, à coller dans l'éditeur CodinGame
scripts/build.ps1        Compile build/tsp.exe (+ vérifie le bundle)
scripts/gen.ps1          Génère une instance aléatoire
scripts/bench.ps1        Compare les stratégies sur tests/*.txt
scripts/bundle.ps1       Régénère codingame/solution.cpp depuis src/
tests/                   Instances de test (exemple du puzzle + aléatoires)
```

## Stratégies

| Nom          | Description                                                        |
|--------------|--------------------------------------------------------------------|
| `nn`         | Plus proche voisin depuis 0                                        |
| `greedy`     | Glouton sur les arêtes (union-find, pas de sous-cycle)             |
| `nn2opt`     | `nn` + 2-opt jusqu'à l'optimum local                               |
| `greedy2opt` | `greedy` + 2-opt                                                   |
| `local`      | Meilleure construction + 2-opt + Or-opt (segments de 1 à 3 villes) |
| `sa`         | Recuit simulé (mouvements 2-opt, refroidissement géométrique)      |
| `ils`        | **Iterated Local Search** : optimum local → double-bridge → ré-optimisation. Stratégie par défaut et celle du bundle CodinGame. |

Benchmark indicatif (budget 2 s, écart à la meilleure) : `ils` gagne sur toutes
les instances ; `sa` suit à ~0–1,5 % ; `local` à ~2–3,5 % ; `nn` seul est à
20–30 % de la meilleure.

## Utilisation

```powershell
# Compiler (g++ requis, voir plus bas)
.\scripts\build.ps1

# Résoudre une instance (stratégie par défaut : ils, 4,5 s)
Get-Content tests\n100_s3.txt | build\tsp.exe

# Comparer des stratégies
build\tsp.exe --strategy sa --time 1000 --seed 7 --stats < tests\n300_s5.txt
.\scripts\bench.ps1 -TimeMs 2000                  # tableau comparatif complet
.\scripts\bench.ps1 -Strategies ils,sa -TimeMs 4300

# Générer de nouvelles instances
.\scripts\gen.ps1 -N 250 -Seed 99 -Out tests\n250_s99.txt
```

## Soumettre sur CodinGame

1. Si `src/` a changé : `.\scripts\bundle.ps1` puis `.\scripts\build.ps1` (vérifie que le bundle compile).
2. Coller le contenu de `codingame/solution.cpp` dans l'éditeur (langage C++).
3. Lancer les cas de test, puis soumettre.

Le bundle utilise un budget de **4,3 s** (`steady_clock`, mesuré dès l'entrée
dans `main`) pour rester sous la limite des 5 s.

## Compilateur

Le projet utilise C++17, sans dépendance. Sous Windows :

```powershell
winget install -e --id BrechtSanders.WinLibs.POSIX.UCRT --source winget
```

`scripts/build.ps1` trouve g++ tout seul (PATH ou dossier d'installation
WinGet/WinLibs). Un `CMakeLists.txt` est fourni pour les IDE, mais n'est pas
nécessaire.

## Pistes d'amélioration

- Listes de voisins candidats (K plus proches) + don't-look bits pour accélérer
  le 2-opt → plus d'itérations ILS dans le budget.
- Or-2opt combinés en une seule passe ; segments Or-opt plus longs.
- Lin-Kernighan (3-opt séquentiel) pour gratter les derniers pourcents.
