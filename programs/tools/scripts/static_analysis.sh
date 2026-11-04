#!/usr/bin/env bash
# clang-tidy 静的解析(uvx)。compile_commands.json が必要なため build.sh を先に実行すること。
# 使い方: programs/tools/scripts/static_analysis.sh [build_dir]
set -euo pipefail
cd "$(dirname "$0")/../../.."
BUILD_DIR="${1:-build}"
mapfile -t FILES < <(find programs/src programs/main programs/tests -name '*.cpp' -type f 2>/dev/null)
if [[ ${#FILES[@]} -eq 0 ]]; then
  echo "SKIP: 解析対象の C++ ソースが無い"
  exit 2
fi
if [[ ! -f "$BUILD_DIR/compile_commands.json" ]]; then
  echo "SKIP: $BUILD_DIR/compile_commands.json が無い(先に programs/tools/scripts/build.sh)" >&2
  exit 2
fi
# .clang-tidy が無い場合はエラーになるため最低限の設定を用意はしない(実装時に追加)
uvx clang-tidy -p "$BUILD_DIR" "${FILES[@]}"
