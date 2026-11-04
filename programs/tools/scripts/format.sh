#!/usr/bin/env bash
# clang-format 検証/自動修正(uvx)。
# 使い方: programs/tools/scripts/format.sh [check|fix]   (既定 check)
set -euo pipefail
cd "$(dirname "$0")/../../.."
MODE="${1:-check}"
mapfile -t FILES < <(find programs/src programs/main programs/tests \( -name '*.cpp' -o -name '*.hpp' \) -type f 2>/dev/null)
if [[ ${#FILES[@]} -eq 0 ]]; then
  echo "SKIP: 整形対象の C++ ファイルが無い"
  exit 2
fi
if [[ "$MODE" == "fix" ]]; then
  uvx clang-format -i "${FILES[@]}"
  echo "formatted ${#FILES[@]} files"
else
  if uvx clang-format --dry-run -Werror "${FILES[@]}"; then
    echo "format OK (${#FILES[@]} files)"
  else
    echo "format FAIL: programs/tools/scripts/format.sh fix で修正すること" >&2
    exit 1
  fi
fi
