# =============================================================================
# Genere codingame/solution.cpp : fichier C++ unique et autonome a coller dans
# l'editeur CodinGame.
#
# Part de src/codingame_main.cpp et inline RECURSIVEMENT toutes les inclusions
# locales (#include "..."), en :
#   - resolvant chaque chemin relativement au fichier qui l'inclut,
#   - n'inlinant chaque fichier qu'une fois (deduplication, remplace les
#     header guards puisque #pragma once disparait apres inlining),
#   - retirant les lignes #pragma once.
# Les inclusions systeme (#include <...>) sont laissees telles quelles.
#
# Ainsi, ajouter une strategie dans src/strategies/xxx.hpp (incluse par
# solver.hpp) suffit : le bundle la recupere sans toucher a ce script.
# =============================================================================
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent

$seen = New-Object System.Collections.Generic.HashSet[string]

function Expand-Includes([string]$Path) {
    $full = [System.IO.Path]::GetFullPath($Path)
    if (-not $seen.Add($full)) { return '' }   # deja inline -> ne pas reinclure
    $dir = Split-Path $full -Parent
    $out = New-Object System.Text.StringBuilder
    foreach ($line in [System.IO.File]::ReadAllLines($full)) {
        if ($line -match '^\s*#pragma\s+once\b') { continue }
        $m = [regex]::Match($line, '^\s*#include\s+"([^"]+)"\s*$')
        if ($m.Success) {
            $inc = Join-Path $dir $m.Groups[1].Value
            if (Test-Path $inc) {
                [void]$out.Append((Expand-Includes $inc))
                continue
            }
            Write-Error "inclusion locale introuvable : '$($m.Groups[1].Value)' (depuis $full)"
        }
        [void]$out.AppendLine($line)
    }
    return $out.ToString()
}

$bundled = Expand-Includes "$root\src\codingame_main.cpp"

New-Item -ItemType Directory -Force "$root\codingame" | Out-Null
Set-Content "$root\codingame\solution.cpp" $bundled -Encoding utf8 -NoNewline
Write-Host "OK -> codingame\solution.cpp ($((Get-Item "$root\codingame\solution.cpp").Length) octets)"
