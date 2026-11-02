#!/usr/bin/env bash
# 検証パイプライン一括実行。詳細: validation/schema.md
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -x .venv/bin/python ]]; then PY=.venv/bin/python; else PY=python3; fi
exec "$PY" scripts/validation_runner.py
