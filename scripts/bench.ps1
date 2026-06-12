# =============================================================================
# Benchmark : compare les stratégies sur toutes les instances de tests/.
#
# Usage : .\scripts\bench.ps1                          # toutes les stratégies, 2 s
#         .\scripts\bench.ps1 -TimeMs 4300             # budget CodinGame
#         .\scripts\bench.ps1 -Strategies ils,sa -TimeMs 1000
#
# Pour chaque (instance, stratégie) : exécute build\tsp.exe, valide la tournée
# (commence/finit par 0, permutation complète) et affiche un tableau trié.
# =============================================================================
param(
    [string[]]$Strategies = @('nn', 'greedy', 'nn2opt', 'greedy2opt', 'local', 'sa', 'ils'),
    [int]$TimeMs = 2000,
    [int]$Seed = 12345,
    [string]$Tests = 'tests\*.txt',
    [string]$Exe = 'build\tsp.exe'
)
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
Set-Location $root

if (-not (Test-Path $Exe)) { Write-Error "$Exe introuvable : lancez d'abord scripts\build.ps1" }
$files = Get-ChildItem $Tests | Sort-Object Name
if (-not $files) { Write-Error "aucune instance dans $Tests : lancez scripts\gen.ps1" }

function Test-TourValid([string]$TourLine, [int]$N) {
    $ids = $TourLine.Trim() -split '\s+'
    if ($ids.Count -ne $N + 1) { return $false }
    if ($ids[0] -ne '0' -or $ids[-1] -ne '0') { return $false }
    $seen = New-Object 'bool[]' $N
    for ($i = 0; $i -lt $N; $i++) {
        $v = [int]$ids[$i]
        if ($v -lt 0 -or $v -ge $N -or $seen[$v]) { return $false }
        $seen[$v] = $true
    }
    return $true
}

$results = New-Object System.Collections.Generic.List[object]
foreach ($f in $files) {
    $n = [int](Get-Content $f.FullName -TotalCount 1)
    Write-Host "`n=== $($f.Name) (N=$n) ===" -ForegroundColor Cyan
    foreach ($s in $Strategies) {
        $errFile = [System.IO.Path]::GetTempFileName()
        $outFile = [System.IO.Path]::GetTempFileName()
        cmd /c "`"$Exe`" --strategy $s --time $TimeMs --seed $Seed --stats < `"$($f.FullName)`" > `"$outFile`" 2> `"$errFile`""
        $tour = (Get-Content $outFile -Raw).Trim()
        $stats = (Get-Content $errFile -Raw).Trim()
        Remove-Item $outFile, $errFile -Force
        $valid = Test-TourValid $tour $n
        $parts = $stats -split ';'
        $results.Add([pscustomobject]@{
            Instance = $f.Name
            N        = $n
            Strategy = $s
            Length   = [math]::Round([double]$parts[2], 1)
            TimeMs   = [math]::Round([double]$parts[3], 0)
            Valid    = $valid
        })
        if (-not $valid) { Write-Host "  !! TOURNEE INVALIDE pour $s" -ForegroundColor Red }
    }
    $group = $results | Where-Object { $_.Instance -eq $f.Name } | Sort-Object Length
    $best = $group[0].Length
    $group | Select-Object Strategy, Length,
        @{ N = 'Ecart%'; E = { [math]::Round(100 * ($_.Length - $best) / $best, 2) } },
        TimeMs, Valid | Format-Table -AutoSize | Out-String | Write-Host
}

Write-Host "=== Victoires par strategie ===" -ForegroundColor Cyan
$results | Group-Object Instance | ForEach-Object {
    ($_.Group | Sort-Object Length)[0]
} | Group-Object Strategy | Sort-Object Count -Descending |
    Select-Object @{ N = 'Strategy'; E = { $_.Name } }, @{ N = 'Wins'; E = { $_.Count } } |
    Format-Table -AutoSize
