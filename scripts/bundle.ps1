# =============================================================================
# Génère codingame/solution.cpp : fichier C++ unique et autonome à coller
# dans l'éditeur CodinGame (inline de src/solver.hpp dans codingame_main.cpp).
# =============================================================================
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent

$solver = Get-Content "$root\src\solver.hpp" -Raw
$solver = $solver -replace '#pragma once\r?\n', ''

$main = Get-Content "$root\src\codingame_main.cpp" -Raw
$bundled = $main.Replace('#include "solver.hpp"', $solver.TrimEnd())

New-Item -ItemType Directory -Force "$root\codingame" | Out-Null
Set-Content "$root\codingame\solution.cpp" $bundled -Encoding utf8
Write-Host "OK -> codingame\solution.cpp ($((Get-Item "$root\codingame\solution.cpp").Length) octets)"
