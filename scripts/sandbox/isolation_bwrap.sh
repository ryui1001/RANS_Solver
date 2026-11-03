#!/usr/bin/env bash
# A3: bwrap(bubblewrap 0.11.1)による書き込み隔離の実測試験。
# 対応手順: docs/setup/phase2_completion_procedure.md A3 / 記録: docs/sandbox_limits.md
# 規約:
#   - 外側の試験ファイルは承認済み一時領域 /tmp/opencode/sandbox_a3/ のみ(実ユーザーファイルを対象にしない)。
#   - ルートは --ro-bind で読取専用にし、許可した書き込み先だけ --bind で上書き許可する。
#   - 一般ユーザー権限で実行(ユーザー名前空間)。sudo 不使用。
set -u
export LC_ALL=C LANG=C
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
T=/tmp/opencode/sandbox_a3
mkdir -p "$T"
printf 'original\n' > "$T/probe.txt"
md5_before="$(md5sum "$T/probe.txt" | cut -d' ' -f1)"

report() { printf '%-4s | %s\n' "$1" "$2"; }

# 1) ルート read-only bind への書き込みは拒否される
out="$(bwrap --ro-bind / / -- bash -c 'echo hack > /tmp/opencode/sandbox_a3/probe.txt' 2>&1)"
if [[ "$out" == *Read-only* ]]; then
  report PASS "1_write_outside_denied (ro-bind /): $out"
else
  report FAIL "1_write_outside_denied (ro-bind /): rc記録出力=$out"
fi

# 2) tmpfs を /tmp に重ねる方式では、隔離内の書き込みは外側に漏れない(耐改ざん)
out="$(bwrap --ro-bind / / --tmpfs /tmp -- bash -c 'mkdir -p /tmp/opencode/sandbox_a3 && echo inside > /tmp/opencode/sandbox_a3/probe.txt && cat /tmp/opencode/sandbox_a3/probe.txt' 2>&1)"
md5_after="$(md5sum "$T/probe.txt" | cut -d' ' -f1)"
if [[ "$out" == "inside" && "$md5_after" == "$md5_before" ]]; then
  report PASS "2_tmpfs_isolation (内側の書き込みは外側に非可視, 外側 md5 不変)"
else
  report FAIL "2_tmpfs_isolation: out='$out' md5=$md5_after"
fi

# 3) リポジトリは書き込み許可(--bind 上書き)。コミット運用(.git 書き込み)を許可として維持
if bwrap --ro-bind / / --bind "$REPO" "$REPO" -- \
      bash -c "cd '$REPO' && touch ._sandbox_rw_probe && rm ._sandbox_rw_probe"; then
  report PASS "3_repo_rw_bind (repo への書き込み許可)"
else
  report FAIL "3_repo_rw_bind"
fi

# 4) プロジェクト内の基準保護領域 validation/criteria/ は ROOT の RO bind でさらに強制できる
out="$(bwrap --ro-bind / / --bind "$REPO" "$REPO" \
        --ro-bind "$REPO/validation/criteria" "$REPO/validation/criteria" -- \
        bash -c "echo x >> '$REPO/validation/criteria/ls89.toml'" 2>&1)"
if [[ "$out" == *Read-only* ]]; then
  report PASS "4_criteria_ro (基準保護領域への書き込み拒否): $out"
else
  report FAIL "4_criteria_ro: $out"
fi

# 5) ネットワーク完全遮断(--unshare-net)では Strata(127.0.0.1:8080)にも接続不可
out="$(bwrap --ro-bind / / --unshare-net -- \
        bash -c 'curl -sS --max-time 3 -o /dev/null http://127.0.0.1:8080/v1/models' 2>&1)"
if [[ "$out" == *"Failed to connect"* ]]; then
  report PASS "5_net_closed (--unshare-net): $out"
else
  report FAIL "5_net_closed: $out"
fi

# 6) 制御: ネットワーク共有のままなら Strata localhost 待受けに到達できる(最小限通信の確認)
code="$(bwrap --ro-bind / / -- \
        bash -c 'curl -sS --max-time 3 -o /dev/null -w "%{http_code}" http://127.0.0.1:8080/v1/models' 2>/dev/null)"
if [[ "$code" == 200 ]]; then
  report PASS "6_strata_localhost_ok (ネット共有時, HTTP ${code})"
else
  report FAIL "6_strata_localhost_ok: code=$code"
fi

rm -f "$T/probe.txt"
