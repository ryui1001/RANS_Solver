#!/usr/bin/env bash
# =============================================================================
# 役割: Linux で CGNS 4.5.0 (ADF のみ・静的・64bit cgsize_t) を build/ に用意する。
# 使い方: bash programs/tools/scripts/setup_cgns.sh [build_dir]
# 前提  : curl, tar, gcc, uvx (cmake)
# 出力  : <build_dir>/CGNS-4.5.0/src/*.h, <build_dir>/cgns-bld/src/libcgns.a
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../../.."

BUILD_DIR="${1:-build}"
SRC_DIR="${BUILD_DIR}/CGNS-4.5.0"
TAR_PATH="${BUILD_DIR}/CGNS-4.5.0.tar.gz"
CGNS_BLD="${BUILD_DIR}/cgns-bld"
LIB_PATH="${CGNS_BLD}/src/libcgns.a"

mkdir -p "${BUILD_DIR}"

if [[ -L "${SRC_DIR}" && ! -e "${SRC_DIR}" ]]; then
  rm -f "${SRC_DIR}"
fi
if [[ -L "${CGNS_BLD}" && ! -e "${CGNS_BLD}" ]]; then
  rm -f "${CGNS_BLD}"
fi

if [[ ! -d "${SRC_DIR}" ]]; then
  if [[ ! -f "${TAR_PATH}" ]]; then
    echo "Downloading CGNS 4.5.0 ..."
    curl -fsSL -o "${TAR_PATH}" \
      "https://github.com/CGNS/CGNS/archive/refs/tags/v4.5.0.tar.gz"
  fi
  tar -xzf "${TAR_PATH}" -C "${BUILD_DIR}"
fi

if [[ -f "${LIB_PATH}" ]]; then
  echo "CGNS already built: ${LIB_PATH}"
  exit 0
fi

uvx cmake -B "${CGNS_BLD}" -S "${SRC_DIR}" -G "Unix Makefiles" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCGNS_BUILD_SHARED=OFF -DCGNS_ENABLE_HDF5=OFF -DCGNS_ENABLE_FORTRAN=OFF \
  -DCGNS_ENABLE_TESTS=OFF -DCGNS_ENABLE_64BIT=ON -DCGNS_ENABLE_LFS=OFF
uvx cmake --build "${CGNS_BLD}" -j"$(nproc)"
echo "CGNS built: ${LIB_PATH}"
