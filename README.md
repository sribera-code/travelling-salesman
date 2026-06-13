# Travelling Salesman — CodinGame

Solveur C++ pour le puzzle d'optimisation [The Travelling Salesman Problem](https://www.codingame.com/training/medium/the-travelling-salesman-problem) :
visiter tous les points une fois depuis le point 0 et revenir au point 0, en
minimisant la distance euclidienne totale (N ≤ 300, ≤ 5 s).

## Structure

```
src/solver.hpp                  Coeur partagé : Instance, constructions, 2-opt/Or-opt, dispatcher solve()
src/strategies/                 Une métaheuristique par fichier (incluses par solver.hpp)
  ils.hpp                       Iterated Local Search + double-bridge (repli du harnais local)
  sa.hpp                        Recuit simulé
  advanced_original.hpp         Moteur adv0..adv8 — PORT FIDÈLE de temp/original.cpp (baseline figée)
  advanced_corrected.hpp        Moteur advc0..advc8 (original + optis : DLB, float) + advs0..advs6 (sweep)
src/main.cpp                    Harnais local : choix de stratégie, budget temps, stats
src/codingame_main.cpp          Main minimal pour CodinGame (advc6, budget 4,3 s)
codingame/solution.cpp          Fichier UNIQUE généré, à coller dans l'éditeur CodinGame
scripts/build.ps1               Compile build/tsp.exe + solution.exe (vérif bundle) ; libère les exe verrouillés
scripts/gen.ps1                 Génère une instance aléatoire
scripts/bench.ps1               Compare les stratégies sur tests/*.txt (instances figées)
scripts/stress.ps1              Compare sur N instances aléatoires (agrégat progressif + barre), vérifie le temps réel
scripts/sweep.ps1               Sweep de paramètres : adv6 vs advs0..advs6 (réglage du moteur avancé)
scripts/bundle.ps1              Régénère codingame/solution.cpp (inline récursif des #include locaux)
tests/                          Instances de test (exemple du puzzle + aléatoires)
```

## Ajouter une stratégie

1. Créez `src/strategies/ma_strat.hpp` (modèle : `ils.hpp`). Le header est inclus
   par `solver.hpp` *après* le cœur dont il dépend ; il ne s'inclut donc pas
   lui-même `solver.hpp` et n'a pas de `#pragma once` à gérer côté bundle.
2. Dans `src/solver.hpp` : ajoutez `#include "strategies/ma_strat.hpp"` (avec les
   autres) puis une branche `if (strategy == "ma_strat") ...` dans `solve()`.
3. `.\scripts\bundle.ps1` la récupère automatiquement (résolution récursive des
   inclusions locales) — aucun script à modifier.

## Stratégies

| Nom          | Description                                                        |
|--------------|--------------------------------------------------------------------|
| `nn`         | Plus proche voisin depuis 0                                        |
| `greedy`     | Glouton sur les arêtes (union-find, pas de sous-cycle)             |
| `nn2opt`     | `nn` + 2-opt jusqu'à l'optimum local                               |
| `greedy2opt` | `greedy` + 2-opt                                                   |
| `local`      | Meilleure construction + 2-opt + Or-opt (segments de 1 à 3 villes) |
| `sa`         | Recuit simulé (mouvements 2-opt, refroidissement géométrique)      |
| `ils`        | **Iterated Local Search** : optimum local → double-bridge → ré-optimisation. Stratégie de repli par défaut du harnais local. |
| `adv0`–`adv8` | **Moteur avancé** (`advanced_original.hpp`, port fidèle) : enveloppe convexe → insertion regret-3 → alternance 3-opt (voisins via triangulation de Delaunay) + recuit. Les variantes diffèrent par leur planning de température / redémarrages ; `adv8` utilise du 2-opt. `adv6` est la variante de production. **Baseline figée** pour comparer. |
| `advc0`–`advc8` | **Moteur corrigé** (`advanced_corrected.hpp`) : même algo que `adv*` + 3 optis — (1) précalcul mort retiré, (3) don't-look bits dans le 3-opt, (4) matrice de distances en `float`. Quasi à égalité avec `adv*` à plein budget, plus régulier sur le pire cas. **`advc6` est la stratégie du bundle CodinGame** (basculée depuis `ils` après le sweep). |
| `advs0`–`advs6` | **Sweep de paramètres** (expérimental, hors `--list`) : moteur `advc` + planning `adv6`, un paramètre scalaire varié par variante (voir `sweep_table` dans `advanced_corrected.hpp`). Lancé par `scripts\sweep.ps1`. |

Benchmark indicatif (budget 4,3 s, écart moyen sur N=300 aléatoires) : les
`adv*` mènent (~0,05–0,10 %), `ils` suit de près (~0,15 %), `sa` à ~0,8 %,
`local` à ~3 %, `nn`/`greedy` seuls à 20–30 % de la meilleure. À budget plus
court l'avantage des `adv*` se creuse.

## Utilisation

```powershell
# Compiler (g++ requis, voir plus bas)
.\scripts\build.ps1

# Résoudre une instance (stratégie par défaut : ils, 4,5 s)
Get-Content tests\n100_s3.txt | build\tsp.exe

# Comparer des stratégies sur les instances figées de tests/
build\tsp.exe --strategy sa --time 1000 --seed 7 --stats < tests\n300_s5.txt
.\scripts\bench.ps1 -TimeMs 2000                  # tableau comparatif complet
.\scripts\bench.ps1 -Strategies ils,adv6 -TimeMs 4300

# Stress test : N=300 sur beaucoup d'instances aléatoires, au budget CodinGame,
# en vérifiant que chaque réponse reste sous la limite des 5 s (temps réel).
.\scripts\stress.ps1 -N 300 -Count 30 -TimeMs 4300
.\scripts\stress.ps1 -Strategies ils,adv6 -Count 50
.\scripts\stress.ps1 -Strategies all -Count 20      # toutes les strategies (via --list)

# Générer de nouvelles instances
.\scripts\gen.ps1 -N 250 -Seed 99 -Out tests\n250_s99.txt
```

## Lire le tableau du stress

`stress.ps1` réaffiche l'agrégat après **chaque** instance (donc des résultats
avant la fin du run), précédé d'une barre de progression. Le tableau est trié
par `Ecart%` croissant ; colonnes :

- **AvgLen** — longueur moyenne (tournées valides).
- **Ecart% / MaxEcart%** — écart moyen / pire écart à la meilleure stratégie de
  *chaque* instance (0 % = meilleure). C'est la métrique de qualité clé.
- **AvgMs / MaxMs** — temps de calcul interne du solveur (moyen / max).
- **AvgWall / MaxWall** — temps mur réel du process (moyen / max) ; c'est lui qui
  compte pour la limite des 5 s de CodinGame.
- **Invalid / Overtime** — nombre de tournées invalides / au-delà de `-LimitMs`.
  Doivent rester à **0**.

Suit un bloc « Victoires par instance » (combien de fois chaque stratégie a été
strictement la meilleure). `build\tsp.exe --list` imprime les stratégies
enregistrées — c'est ce que déroule `-Strategies all`.

## Soumettre sur CodinGame

1. Si `src/` a changé : `.\scripts\bundle.ps1` puis `.\scripts\build.ps1` (vérifie que le bundle compile).
2. Coller le contenu de `codingame/solution.cpp` dans l'éditeur (langage C++).
3. Lancer les cas de test, puis soumettre.

Le bundle utilise un budget de **4,3 s** (`steady_clock`, mesuré dès l'entrée
dans `main`) pour rester sous la limite des 5 s.

## Compilateur

Le projet utilise C++20 (le moteur `advanced.hpp` s'appuie sur `operator<=>`,
`std::erase_if`…), sans dépendance. Sous Windows :

```powershell
winget install -e --id BrechtSanders.WinLibs.POSIX.UCRT --source winget
```

`scripts/build.ps1` trouve g++ tout seul (PATH ou dossier d'installation
WinGet/WinLibs). Un `CMakeLists.txt` est fourni pour les IDE, mais n'est pas
nécessaire.

### Alignement avec CodinGame

CodinGame compile en **g++ 11.2, mode C++20**, et **ne passe pas `-O2`/`-O3`**
par défaut : l'optimisation est forcée depuis le code par le
`#pragma GCC optimize("O3", "unroll-loops")` en tête de `codingame_main.cpp`
(donc du bundle). Sans ce pragma, le bundle tournerait non optimisé sur
CodinGame → beaucoup moins d'itérations dans le budget.

Pour refléter fidèlement CodinGame, `build.ps1` compile `solution.exe` (la vérif
du bundle) avec `-g -std=gnu++20 -Werror=return-type -pthread` **sans `-O2`**
(l'opti vient du pragma), tandis que `tsp.exe` (le harnais de benchmark) reste en
`-O2 -std=c++20 -Wall -Wextra` — c'est notre labo local, intentionnellement
optimisé et vérifié. Le g++ local (≥ 13) est plus récent que celui de CodinGame
(11.2) ; les benchmarks restent donc indicatifs.

## Journal des décisions & expériences

Conclusions **mesurées** sur N=300 (budget CodinGame), à ne pas refaire à
l'aveugle. Le détail technique vit dans l'en-tête de
`src/strategies/advanced_corrected.hpp` (pour rester près du code concerné).

- **Or-opt : déjà couvert, non ajouté.** Les types 4/5/6 de `apply_tour2`
  (relocation d'un segment contigu, avec/sans inversion) *sont* des mouvements
  Or-opt, déjà énumérés à chaque pas par le 3-opt. Une passe Or-opt explicite
  serait redondante.
- **float vs double : hybride retenu (on ne passe PAS tout en float).** La
  matrice de distances reste en `float` (empreinte cache ÷2 → plus
  d'itérations/s dans les boucles chaudes), mais tout calcul de gain/longueur
  reste en `double` (promotion avant soustraction) — sinon cancellation
  catastrophique sur les critères de gain (différences de distances quasi
  égales), amplifiée par les mouvements enchaînés.
- **α-nearness (MST) : testée, négative, retirée.** Trier les candidats par
  α(i,j)=c(i,j)−β(i,j) au lieu de (distance-graphe Delaunay, euclidienne) est
  **légèrement négatif** à 1,2 s (baseline 20 victoires / 10 sur 30 instances) et
  neutre à plein budget. Raison : pour N≤300 euclidien, MST ⊆ Delaunay → les
  bonnes arêtes sont *déjà* dans les 64 candidats Delaunay ; réordonner n'ajoute
  rien et perturbe l'échantillonnage du recuit réglé sur l'ordre Delaunay. **Le
  moteur n'est pas limité par la qualité des candidats.**
- **Lin-Kernighan : non implémenté (volontaire).** Le levier « qualité des
  candidats » (au-dessus de LK en théorie) ne paie pas ici, et le moteur converge
  déjà (~0,05 % d'écart à 4,3 s). Greffer un LK (500+ lignes, fort risque de
  régression) pour un gain attendu < 0,1 % est un mauvais rapport. Le levier
  restant est le **réglage** des paramètres → `sweep.ps1`.

## Itérer

1. Modifier une stratégie (`src/strategies/*.hpp`) ou ses paramètres
   (`sweep_table` dans `advanced_corrected.hpp`). Laisser `advanced_original.hpp`
   **figée** (c'est la baseline de comparaison).
2. `.\scripts\build.ps1` — compile `tsp.exe` (lab local, `-O2 -Wall -Wextra`) et
   `solution.exe` (vérif bundle, options alignées CodinGame) ; libère
   automatiquement les `build\*.exe` encore verrouillés.
3. Mesurer au budget 4,3 s sur ≥ 30 instances aléatoires :
   `.\scripts\sweep.ps1` (réglage du moteur avancé) ou
   `.\scripts\stress.ps1 -Strategies …` (comparaison libre). Vérifier `Invalid`
   et `Overtime` à **0**.
4. Si gain confirmé et changement de la stratégie du bundle :
   `.\scripts\bundle.ps1` puis re-`build.ps1`, et coller `codingame/solution.cpp`.
