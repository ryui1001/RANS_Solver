#!/usr/bin/env bash
# 検証合格基準(validation/criteria/)の変更検査。
# AGENTS.md のルール「基準変更は開発コードと同じコミットに入れない・緩和は人間承認」を
# 機械的に下検査する。CI/レビュー時に使うこと。
# 使い方: scripts/check_criteria_change.sh [コミット範囲(既定 HEAD)]
set -euo pipefail
cd "$(dirname "$0")/.."
RANGE="${1:-HEAD}"
mapfile -t CRIT < <(git diff --name-only "$RANGE" -- 'validation/criteria/' 2>/dev/null || true)
if [[ ${#CRIT[@]} -eq 0 ]]; then
  echo "criteria 変更なし"
  exit 0
fi
echo "criteria 変更検出:"
printf '  %s\n' "${CRIT[@]}"
mapfile -t DEV < <(git diff --name-only "$RANGE" -- 'src/' 'include/' 'py/' 2>/dev/null || true)
if [[ ${#DEV[@]} -gt 0 ]]; then
  echo "NG: 開発コード変更と同じコミット範囲に criteria 変更がある: ${DEV[*]}" >&2
  echo "    基準変更は人間承認の上、開発コードと分離したコミットにすること(AGENTS.md)" >&2
  exit 1
fi
echo "WARN: criteria のみ変更。緩和であれば人間承認の記録を criteria 内の root-cause に残すこと"
exit 0
