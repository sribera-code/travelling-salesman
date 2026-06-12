# =============================================================================
# Compile build/tsp.exe (harnais local) avec g++.
# Cherche g++ dans le PATH puis dans les emplacements connus de WinLibs/MinGW.
# =============================================================================
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent

function Find-Gxx {
    $cmd = Get-Command g++ -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    $candidates = @(
        "$env:LOCALAPPDATA\Microsoft\WinGet\Packages\BrechtSanders.WinLibs.POSIX.UCRT*\mingw64\bin\g++.exe",
        "$env:ProgramFiles\WinLibs*\mingw64\bin\g++.exe",
        "C:\mingw64\bin\g++.exe",
        "C:\msys64\ucrt64\bin\g++.exe",
        "C:\msys64\mingw64\bin\g++.exe"
    )
    foreach ($pattern in $candidates) {
        $hit = Get-ChildItem $pattern -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($hit) { return $hit.FullName }
    }
    return $null
}

$gxx = Find-Gxx
if (-not $gxx) {
    Write-Error "g++ introuvable. Installez-le, par exemple : winget install -e --id BrechtSanders.WinLibs.POSIX.UCRT --source winget"
}
Write-Host "Compilateur : $gxx"

New-Item -ItemType Directory -Force "$root\build" | Out-Null

& $gxx -O2 -std=c++17 -Wall -Wextra -static -o "$root\build\tsp.exe" "$root\src\main.cpp"
if ($LASTEXITCODE -ne 0) { Write-Error "echec de compilation de tsp.exe" }
Write-Host "OK -> build\tsp.exe"

if (Test-Path "$root\codingame\solution.cpp") {
    & $gxx -O2 -std=c++17 -static -o "$root\build\solution.exe" "$root\codingame\solution.cpp"
    if ($LASTEXITCODE -ne 0) { Write-Error "echec de compilation de solution.exe" }
    Write-Host "OK -> build\solution.exe (verification du bundle CodinGame)"
}
