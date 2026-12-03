# =============================================================================
# 役割: Windows (MSVC ツールチェーン + Ninja) で programs/ を configure/build し、
#       必要なら ctest を実行する。build.sh の Windows 版。
# 使い方: pwsh programs/tools/scripts/build.ps1 [-Test] [-BuildDir build]
# 前提  : setup_cgns.ps1 実行済み (build/cgns-bld/src/cgns.lib)、Ninja
# =============================================================================
param(
  [switch]$Test,
  [string]$BuildDir = 'build'
)
$ErrorActionPreference = 'Stop'

$repo = (Resolve-Path (Join-Path $PSScriptRoot '..\..\..')).Path
$prog = Join-Path $repo 'programs'
$bld = Join-Path $repo $BuildDir
$cgnsLib = Join-Path $repo 'build\cgns-bld\src\cgns.lib'
if (-not (Test-Path $cgnsLib)) {
  throw "CGNS static library not found: $cgnsLib`nRun: pwsh programs/tools/scripts/setup_cgns.ps1"
}

$ninjaDir = Join-Path $env:USERPROFILE '.local\bin'
if (-not (Test-Path (Join-Path $ninjaDir 'ninja.exe'))) {
  throw "ninja.exe not found in $ninjaDir`nRun: uv tool install ninja"
}

$vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
if (-not (Test-Path $vswhere)) { throw "vswhere.exe not found. Install Visual Studio with C++ workload." }
$vsPath = & $vswhere -latest -property installationPath
$vcvars = Join-Path $vsPath 'VC\Auxiliary\Build\vcvars64.bat'

$cmd = "call `"$vcvars`" >nul && set PATH=$ninjaDir;%PATH% && " +
       "cmake -B `"$bld`" -S `"$prog`" -G Ninja -DCMAKE_BUILD_TYPE=Release && " +
       "cmake --build `"$bld`""
cmd /c $cmd
if ($LASTEXITCODE -ne 0) { throw "Build failed (exit $LASTEXITCODE)" }

if ($Test) {
  # libomp (clang) などを解決するため LLVM を PATH に足してから実行する。
  $env:PATH = "$env:PATH;$env:ProgramFiles\LLVM\bin"
  ctest --test-dir $bld --output-on-failure
  if ($LASTEXITCODE -ne 0) { throw "ctest failed (exit $LASTEXITCODE)" }
}
Write-Host "Build succeeded: $bld"
