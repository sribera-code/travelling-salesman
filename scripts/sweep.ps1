# =============================================================================
# Sweep de parametres : compare adv6 (baseline moteur d'origine) aux variantes
# experimentales advs0..advs6 (moteur advc, MEME planning que adv6, mais UN
# parametre scalaire varie a la fois - OFAT). La table des parametres vit dans
# src/strategies/advanced_corrected.hpp (struct SweepParams + sweep_table) :
#   advs0 baseline | advs1/2 T_min 2/8 | advs3/4 voisins-recuit 16/32
#   advs5/6 tournees 3/8
#
# But : voir si on peut regler le moteur pour battre adv6 a PLEIN budget (4,3 s),
# la ou il converge deja. Delegue a stress.ps1 (memes metriques, meme validation
# du temps reel). Editer sweep_table puis rebuild (scripts\build.ps1) pour
# explorer d'autres valeurs ; ajouter une entree advs7+ etend automatiquement la
# dispatch (advanced_corrected.hpp + solver.hpp acceptent advs0..advs6 ; pour
# aller plus loin, elargir la borne '6' dans les deux fichiers).
#
# Usage : .\scripts\build.ps1 ; .\scripts\sweep.ps1
#         .\scripts\sweep.ps1 -Count 50 -TimeMs 4300
# =============================================================================
param(
    [int]$N = 300,
    [int]$Count = 30,
    [int]$TimeMs = 4300,
    [string]$Exe = 'build\tsp.exe'
)
$root = Split-Path $PSScriptRoot -Parent
$strats = @('adv6', 'advs0', 'advs1', 'advs2', 'advs3', 'advs4', 'advs5', 'advs6')
& "$root\scripts\stress.ps1" -N $N -Count $Count -TimeMs $TimeMs -Strategies $strats -Exe $Exe
