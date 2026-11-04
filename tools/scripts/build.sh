#!/usr/bin/env bash
# C++ ビルド: uvx の cmake を使う(システム cmake 不要)。
# 使い方: tools/scripts/build.sh [build_dir]
set -euo pipefail
cd "$(dirname "$0")/../.."
BUILD_DIR="${1:-build}"
if [[ ! -f CMakeLists.txt ]]; then
  echo "SKIP: CMakeLists.txt が無い(ソルバー未実装)" >&2
  exit 2
fi
uvx cmake -B "$BUILD_DIR" -G "Unix Makefiles" -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
uvx cmake --build "$BUILD_DIR" -j"$(nproc)"
