# =============================================================================
# 役割: Windows で CGNS 4.5.0 (ADF のみ・静的・64bit cgsize_t) を build/ に用意する。
# 使い方: pwsh programs/tools/scripts/setup_cgns.ps1
# 前提  : Visual Studio (C++ ワークロード), CMake, Ninja (uv tool install ninja)
# 出力  : build/CGNS-4.5.0/src/*.h, build/cgns-bld/src/cgns.lib
# =============================================================================
$ErrorActionPreference = 'Stop'

$repo = (Resolve-Path (Join-Path $PSScriptRoot '..\..\..')).Path
$build = Join-Path $repo 'build'
$src = Join-Path $build 'CGNS-4.5.0'
$tar = Join-Path $build 'CGNS-4.5.0.tar.gz'
$cgnsBld = Join-Path $build 'cgns-bld'
$lib = Join-Path $cgnsBld 'src\cgns.lib'

New-Item -ItemType Directory -Force $build | Out-Null

if (-not (Test-Path $src)) {
  if (-not (Test-Path $tar)) {
    Write-Host "Downloading CGNS 4.5.0 ..."
    Invoke-WebRequest -Uri 'https://github.com/CGNS/CGNS/archive/refs/tags/v4.5.0.tar.gz' `
      -OutFile $tar -UseBasicParsing
  }
  tar -xzf $tar -C $build
}

if (Test-Path $lib) {
  Write-Host "CGNS already built: $lib"
  exit 0
}

$vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
if (-not (Test-Path $vswhere)) { throw "vswhere.exe not found. Install Visual Studio with C++ workload." }
$vsPath = & $vswhere -latest -property installationPath
$vcvars = Join-Path $vsPath 'VC\Auxiliary\Build\vcvars64.bat'

$ninjaDir = Join-Path $env:USERPROFILE '.local\bin'
$cmd = "call `"$vcvars`" >nul && set PATH=$ninjaDir;%PATH% && " +
       "cmake -B `"$cgnsBld`" -S `"$src`" -G Ninja -DCMAKE_BUILD_TYPE=Release " +
       "-DCGNS_BUILD_SHARED=OFF -DCGNS_ENABLE_HDF5=OFF -DCGNS_ENABLE_FORTRAN=OFF " +
       "-DCGNS_ENABLE_TESTS=OFF -DCGNS_ENABLE_64BIT=ON -DCGNS_ENABLE_LFS=OFF && " +
       "cmake --build `"$cgnsBld`""
cmd /c $cmd
if ($LASTEXITCODE -ne 0) { throw "CGNS build failed (exit $LASTEXITCODE)" }
Write-Host "CGNS built: $lib"
