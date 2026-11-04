#!/usr/bin/env bash
# Python 検証テスト: pytest を .venv があればそれで、無ければ uvx で実行。
# 使い方: programs/tools/scripts/test_python.sh [pytest 追加引数...]
set -euo pipefail
cd "$(dirname "$0")/../../.."
if [[ ! -d programs/tests/verification ]]; then
  echo "SKIP: programs/tests/verification が無い" >&2
  exit 2
fi
# git ls-files ではなく find: 未コミットの新作テストも対象に含める必要がある
mapfile -t TESTS < <(find programs/tests/verification -name 'test_*.py' 2>/dev/null)
if [[ ${#TESTS[@]} -eq 0 ]]; then
  echo "SKIP: pytest 収集対象のテストファイルが無い"
  exit 2
fi
if [[ -x .venv/bin/pytest ]]; then
  exec .venv/bin/pytest -c programs/tools/pyproject.toml programs/tests/verification "$@"
else
  exec uvx --with pytest --with numpy pytest -c programs/tools/pyproject.toml programs/tests/verification "$@"
fi
