#!/usr/bin/env bash
# 検証合格基準(programs/tests/criteria/)の変更検査。
# AGENTS.md のルール「基準変更は開発コードと同じコミットに入れない・緩和は人間承認」を
# 機械的に下検査する。検証パイプライン(validation_runner の criteria_change step)が
# 毎回実行する。差分取得に失敗した場合は「変更なし」にせず non-zero で失敗する。
# 使い方: programs/tools/scripts/check_criteria_change.sh [コミット範囲(既定 HEAD=未コミット変更)]
set -euo pipefail
cd "$(dirname "$0")/../../.."
RANGE="${1:-HEAD}"

# git diff の失敗は「変更なし」にしない(明示的に fail 化する)
if ! CRIT_OUT=$(git diff --name-only "$RANGE" -- 'programs/tests/criteria/'); then
  echo "NG: 基準変更差分の取得に失敗(git diff --name-only ${RANGE})。変更なしとは扱わない" >&2
  exit 1
fi
if [[ -z "$CRIT_OUT" ]]; then
  echo "criteria 変更なし"
  exit 0
fi
mapfile -t CRIT <<< "$CRIT_OUT"
echo "criteria 変更検出:"
printf '  %s\n' "${CRIT[@]}"
if ! DEV_OUT=$(git diff --name-only "$RANGE" -- 'programs/src/' 'programs/main/' 'programs/tests/' 'programs/tools/' ':(exclude)programs/tests/criteria/**'); then
  echo "NG: 開発コード差分の取得に失敗(git diff --name-only ${RANGE})" >&2
  exit 1
fi
if [[ -n "$DEV_OUT" ]]; then
  mapfile -t DEV <<< "$DEV_OUT"
  echo "NG: 開発コード変更と同じコミット範囲に criteria 変更がある:" >&2
  printf '  %s\n' "${DEV[@]}" >&2
  echo "    基準変更は人間承認の上、開発コードと分離したコミットにすること(AGENTS.md)" >&2
  exit 1
fi
echo "WARN: criteria のみ変更。緩和であれば人間承認の記録を criteria 内の root-cause に残すこと"
exit 0
