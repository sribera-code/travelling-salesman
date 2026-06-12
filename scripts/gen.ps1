# =============================================================================
# Génère une instance aléatoire au format CodinGame.
# Usage : .\scripts\gen.ps1 -N 150 -Seed 7 -Out tests\n150_s7.txt
# Contraintes du puzzle : 0 < N <= 300, 0 < X < 1800, 0 < Y < 1000.
# =============================================================================
param(
    [int]$N = 100,
    [int]$Seed = 42,
    [string]$Out
)
$ErrorActionPreference = 'Stop'
if ($N -lt 1 -or $N -gt 300) { Write-Error "N doit etre dans [1, 300]" }

$rng = [System.Random]::new($Seed)
$seen = @{}
$lines = New-Object System.Collections.Generic.List[string]
$lines.Add("$N")
while ($lines.Count -le $N) {
    $x = $rng.Next(1, 1800)   # 1..1799
    $y = $rng.Next(1, 1000)   # 1..999
    $k = "$x,$y"
    if (-not $seen.ContainsKey($k)) {
        $seen[$k] = $true
        $lines.Add("$x $y")
    }
}
if ($Out) {
    Set-Content $Out $lines -Encoding ascii
    Write-Host "OK -> $Out ($N points, seed $Seed)"
} else {
    $lines
}
