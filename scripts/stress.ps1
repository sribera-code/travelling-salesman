# =============================================================================
# Stress test : compare les strategies sur de NOMBREUSES instances aleatoires,
# au budget reel CodinGame, en verifiant que chaque reponse est rendue a temps.
#
# Contrairement a bench.ps1 (6 fichiers figes de tests/), ce script genere des
# instances a la volee et se concentre sur le cas critique CodinGame : N=300,
# budget 4,3 s, et surtout le respect de la limite des 5 s en temps reel.
#
# Usage : .\scripts\stress.ps1                                  # N=300, 30 instances, 4300 ms
#         .\scripts\stress.ps1 -N 300 -Count 50 -TimeMs 4300
#         .\scripts\stress.ps1 -Strategies ils,sa -Count 20
#         .\scripts\stress.ps1 -Keep                            # garde les instances generees
#
# Pour chaque (instance, strategie) : mesure la longueur (via --stats), le temps
# interne du solveur, ET le temps mur reel (process complet). Signale en rouge
# toute tournee invalide ou tout depassement de la limite CodinGame.
# =============================================================================
param(
    [int]$N = 300,
    [int]$Count = 30,
    [int]$TimeMs = 4300,
    [int]$LimitMs = 5000,                 # limite CodinGame ; depassement = echec
    [int]$BaseSeed = 1000,                # graines instances : BaseSeed..BaseSeed+Count-1
    [int]$SolverSeed = 12345,             # graine interne du solveur
    [string[]]$Strategies = @('local', 'sa', 'ils'),
    [string]$Exe = 'build\tsp.exe',
    [switch]$Keep                         # ne pas supprimer les instances generees
)
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
Set-Location $root

if (-not (Test-Path $Exe)) { Write-Error "$Exe introuvable : lancez d'abord scripts\build.ps1" }
if ($N -lt 1 -or $N -gt 300) { Write-Error "N doit etre dans [1, 300]" }

# -Strategies all : se deroule vers toutes les strategies enregistrees (--list).
if ($Strategies.Count -eq 1 -and $Strategies[0] -eq 'all') {
    $Strategies = @(& $Exe --list | Where-Object { $_.Trim() })
}

# --- Generation d'une instance aleatoire (meme logique que gen.ps1) ----------
function New-Instance([int]$Num, [int]$Seed, [string]$Path) {
    $rng = [System.Random]::new($Seed)
    $seen = @{}
    $lines = New-Object System.Collections.Generic.List[string]
    $lines.Add("$Num")
    while ($lines.Count -le $Num) {
        $x = $rng.Next(1, 1800)
        $y = $rng.Next(1, 1000)
        $k = "$x,$y"
        if (-not $seen.ContainsKey($k)) {
            $seen[$k] = $true
            $lines.Add("$x $y")
        }
    }
    Set-Content $Path $lines -Encoding ascii
}

function Test-TourValid([string]$TourLine, [int]$Num) {
    $ids = $TourLine.Trim() -split '\s+'
    if ($ids.Count -ne $Num + 1) { return $false }
    if ($ids[0] -ne '0' -or $ids[-1] -ne '0') { return $false }
    $seen = New-Object 'bool[]' $Num
    for ($i = 0; $i -lt $Num; $i++) {
        $v = [int]$ids[$i]
        if ($v -lt 0 -or $v -ge $Num -or $seen[$v]) { return $false }
        $seen[$v] = $true
    }
    return $true
}

# Agrege les resultats accumules en un tableau trie par ecart moyen croissant.
# Pur (ne mute pas $res), donc rappelable a chaque instance pour un affichage
# au fur et a mesure. L'ecart % est recalcule depuis la meilleure longueur
# (valide) de chaque instance.
function Get-Summary([System.Collections.Generic.List[object]]$res) {
    $bestBySeed = @{}
    foreach ($g in ($res | Group-Object Seed)) {
        $valids = $g.Group | Where-Object { $_.Valid }
        if ($valids) { $bestBySeed[$g.Name] = ($valids | Measure-Object Length -Minimum).Minimum }
    }
    $summary = foreach ($grp in ($res | Group-Object Strategy)) {
        $rows = $grp.Group
        $validRows = @($rows | Where-Object { $_.Valid })
        $ecarts = @(foreach ($r in $validRows) {
            $best = $bestBySeed["$($r.Seed)"]
            if ($best -and $best -gt 0) { 100 * ($r.Length - $best) / $best }
        })
        [pscustomobject]@{
            Strategy    = $grp.Name
            AvgLen      = if ($validRows.Count) { [math]::Round(($validRows | Measure-Object Length -Average).Average, 0) } else { 'n/a' }
            'Ecart%'    = if ($ecarts.Count)    { [math]::Round(($ecarts | Measure-Object -Average).Average, 2) } else { 'n/a' }
            'MaxEcart%' = if ($ecarts.Count)    { [math]::Round(($ecarts | Measure-Object -Maximum).Maximum, 2) } else { 'n/a' }
            AvgMs       = [math]::Round(($rows | Measure-Object InternalMs -Average).Average, 0)
            MaxMs       = [math]::Round(($rows | Measure-Object InternalMs -Maximum).Maximum, 0)
            AvgWall     = [math]::Round(($rows | Measure-Object WallMs -Average).Average, 0)
            MaxWall     = [math]::Round(($rows | Measure-Object WallMs -Maximum).Maximum, 0)
            Invalid     = @($rows | Where-Object { -not $_.Valid }).Count
            Overtime    = @($rows | Where-Object { $_.Overtime }).Count
        }
    }
    $summary | Sort-Object @{ E = { if ($_.'Ecart%' -eq 'n/a') { [double]::PositiveInfinity } else { $_.'Ecart%' } } }
}

$tmpDir = Join-Path ([System.IO.Path]::GetTempPath()) ("tsp_stress_" + [guid]::NewGuid().ToString('N').Substring(0, 8))
New-Item -ItemType Directory -Force $tmpDir | Out-Null

Write-Host "Stress : $Count instances de N=$N, budget $TimeMs ms (limite $LimitMs ms), strategies: $($Strategies -join ', ')" -ForegroundColor Cyan

# Run d'echauffement JETE (hors mesure) : la 1ere execution d'un exe fraichement
# compile paie le scan antivirus + chargement disque a froid (~1 s sous Windows),
# ce qui gonflait WallMs du 1er run reel et pouvait declencher un faux Overtime.
# On l'absorbe ici avec une strategie instantanee.
$warm = Join-Path $tmpDir "warmup.txt"
New-Instance $N ($BaseSeed - 1) $warm
cmd /c "`"$Exe`" --strategy nn --time 1 < `"$warm`" > nul 2>&1"
Remove-Item $warm -Force -ErrorAction SilentlyContinue
Write-Host "(echauffement effectue)" -ForegroundColor DarkGray

$results = New-Object System.Collections.Generic.List[object]
$totalRuns = $Count * $Strategies.Count
$run = 0
try {
    for ($c = 0; $c -lt $Count; $c++) {
        $seed = $BaseSeed + $c
        $inst = Join-Path $tmpDir "n${N}_s${seed}.txt"
        New-Instance $N $seed $inst

        foreach ($s in $Strategies) {
            $run++
            Write-Progress -Activity "Stress N=$N ($Count instances x $($Strategies.Count) strategies)" `
                -Status ("Instance {0}/{1} (seed {2}) - strategie {3}" -f ($c + 1), $Count, $seed, $s) `
                -PercentComplete ([int](100 * ($run - 1) / $totalRuns))

            $outFile = [System.IO.Path]::GetTempFileName()
            $errFile = [System.IO.Path]::GetTempFileName()
            $sw = [System.Diagnostics.Stopwatch]::StartNew()
            cmd /c "`"$Exe`" --strategy $s --time $TimeMs --seed $SolverSeed --stats < `"$inst`" > `"$outFile`" 2> `"$errFile`""
            $sw.Stop()
            $wallMs = $sw.Elapsed.TotalMilliseconds

            # Get-Content -Raw renvoie $null sur un fichier vide (pas ''), donc on
            # garde-fou : un run sans sortie (solveur plante) -> tournee invalide,
            # comptee et listee dans les alertes, sans interrompre tout le stress.
            $tourRaw  = Get-Content $outFile -Raw
            $statsRaw = Get-Content $errFile -Raw
            Remove-Item $outFile, $errFile -Force
            $tour  = if ($null -ne $tourRaw)  { $tourRaw.Trim() }  else { '' }
            $stats = if ($null -ne $statsRaw) { $statsRaw.Trim() } else { '' }

            $valid = Test-TourValid $tour $N
            $parts = $stats -split ';'
            $len = if ($parts.Count -ge 3) { [double]$parts[2] } else { [double]::PositiveInfinity }
            $internalMs = if ($parts.Count -ge 4) { [double]$parts[3] } else { 0 }

            $results.Add([pscustomobject]@{
                Seed       = $seed
                Strategy   = $s
                Length     = $len
                InternalMs = $internalMs
                WallMs     = $wallMs
                Valid      = $valid
                Overtime   = ($wallMs -ge $LimitMs)
            })
        }

        # Agregat au fur et a mesure : tableau (re)affiche apres chaque instance.
        Write-Host ("`n=== Resultats agreges apres {0}/{1} instances (N={2}) ===" -f ($c + 1), $Count, $N) -ForegroundColor Cyan
        (Get-Summary $results) | Format-Table -AutoSize | Out-String | Write-Host
    }
}
finally {
    Write-Progress -Activity "Stress N=$N ($Count instances x $($Strategies.Count) strategies)" -Completed
    if (-not $Keep) { Remove-Item $tmpDir -Recurse -Force -ErrorAction SilentlyContinue }
    else { Write-Host "Instances conservees dans : $tmpDir" -ForegroundColor Yellow }
}

# --- Alertes ------------------------------------------------------------------
$bad = $results | Where-Object { -not $_.Valid -or $_.Overtime }
if ($bad) {
    Write-Host "!! PROBLEMES DETECTES :" -ForegroundColor Red
    $bad | Select-Object Seed, Strategy, Valid, Overtime,
        @{ N = 'WallMs'; E = { [math]::Round($_.WallMs, 0) } } |
        Format-Table -AutoSize | Out-String | Write-Host
    Write-Host "Une tournee invalide ou un depassement >= $LimitMs ms = echec CodinGame." -ForegroundColor Red
} else {
    Write-Host "OK : toutes les tournees valides, aucune au-dela de $LimitMs ms." -ForegroundColor Green
}

# --- Victoires par strategie --------------------------------------------------
Write-Host "=== Victoires par instance ===" -ForegroundColor Cyan
$results | Where-Object { $_.Valid } | Group-Object Seed | ForEach-Object {
    ($_.Group | Sort-Object Length)[0]
} | Group-Object Strategy | Sort-Object Count -Descending |
    Select-Object @{ N = 'Strategy'; E = { $_.Name } }, @{ N = 'Wins'; E = { $_.Count } } |
    Format-Table -AutoSize
