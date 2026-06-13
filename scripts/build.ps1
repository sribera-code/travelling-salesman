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

# Libere build\*.exe s'ils tournent encore (un run precedent laisse le fichier
# verrouille -> le linker echoue "cannot open output file ... Permission denied").
# On ne tue QUE nos propres artefacts, identifies par CHEMIN, jamais un
# processus homonyme quelconque.
Get-Process -ErrorAction SilentlyContinue |
    Where-Object { $_.Path -and $_.Path -like "$root\build\*.exe" } |
    Stop-Process -Force -ErrorAction SilentlyContinue

# -Wl,--stack,67108864 (64 Mo) : les moteurs advanced allouent Game (~5 Mo) SUR
# LA PILE (comme l'original). La pile MinGW par defaut (~1-2 Mo) deborderait.
# Local uniquement : CodinGame (pile Linux ~8 Mo) n'en a pas besoin.
& $gxx -O2 -std=c++20 -Wall -Wextra -static '-Wl,--stack,67108864' -o "$root\build\tsp.exe" "$root\src\main.cpp"
if ($LASTEXITCODE -ne 0) { Write-Error "echec de compilation de tsp.exe" }
Write-Host "OK -> build\tsp.exe"

if (Test-Path "$root\codingame\solution.cpp") {
    # Reflète CodinGame (g++ 11.2, mode C++20) : gnu++20, -Werror=return-type,
    # -pthread, et SURTOUT pas de -O2 -> l'optimisation provient du
    # `#pragma GCC optimize` en tete du bundle, exactement comme sur CodinGame.
    # -static est local (exe Windows autonome), sans effet sur le comportement.
    & $gxx -g -std=gnu++20 -Werror=return-type -pthread -static '-Wl,--stack,67108864' -o "$root\build\solution.exe" "$root\codingame\solution.cpp"
    if ($LASTEXITCODE -ne 0) { Write-Error "echec de compilation de solution.exe" }
    Write-Host "OK -> build\solution.exe (verification du bundle CodinGame)"
}
