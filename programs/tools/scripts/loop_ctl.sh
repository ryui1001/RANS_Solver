#!/usr/bin/env bash
# loopctl CLI の薄ラッパ(run_validation.sh と同じ方針。引数は loopctl main() へそのまま)。
# 使い方: programs/tools/scripts/loop_ctl.sh --repo <repo> --stages <stages.toml> \
#          --state <state.json> <init|status|next|run|restore|human|export-prd> ...
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
if [[ -x "$ROOT/.venv/bin/python" ]]; then PY="$ROOT/.venv/bin/python"; else PY=python3; fi
exec env PYTHONPATH="$ROOT/programs/tools" "$PY" -c \
  'from autonomy.loopctl import main; raise SystemExit(main())' "$@"
