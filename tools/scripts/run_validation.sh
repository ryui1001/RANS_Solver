#!/usr/bin/env bash
# 検証パイプライン一括実行。詳細: docs/validation-schema.md
# 使い方: tools/scripts/run_validation.sh [run_validation_runner.py の引数...]
#   例: tools/scripts/run_validation.sh --range HEAD~1  (レビュー対象コミット範囲も検査)
set -euo pipefail
cd "$(dirname "$0")/../.."
if [[ -x .venv/bin/python ]]; then PY=.venv/bin/python; else PY=python3; fi
exec "$PY" tools/scripts/validation_runner.py "$@"
