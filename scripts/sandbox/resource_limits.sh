#!/usr/bin/env bash
# A3: 資源制限(CPU時間 / 経過時間 / RAM / 並列数 / 子プロセス終了)の小規模模擬試験。
# 対応手順: docs/setup/phase2_completion_procedure.md A3 / 記録: docs/sandbox_limits.md
# 注意: ここで設定する上限は「安全な小規模試験用」の値であり、CFD 本番の格子・並列数とは
#       区別する(docs/sandbox_limits.md の表を参照)。
set -u
T=/tmp/opencode/sandbox_a3
mkdir -p "$T"
SPIN='for j in $(seq 1 200000); do :; done'

report() { printf '%-4s | %s\n' "$1" "$2"; }

# 1) CPU 時間: ulimit -t 1 秒。単発ビジーループが SIGKILL(rc=137)で止まる
timeout 10 bash -c "ulimit -t 1; while :; do :; done"; rc=$?
if [[ $rc == 137 ]]; then
  report PASS "1_cpu_time (ulimit -t 1 秒 -> SIGKILL rc=137)"
else
  report FAIL "1_cpu_time: rc=$rc"
fi

# 2) 経過時間: timeout 3 秒。sleep 100 が rc=124 で停止
timeout 3 bash -c 'sleep 100'; rc=$?
if [[ $rc == 124 ]]; then
  report PASS "2_wall_time (timeout 3 秒 -> rc=124)"
else
  report FAIL "2_wall_time: rc=$rc"
fi

# 3) 子プロセス終了の失敗パターン: 幾つかの孤立形態を実測する
#    (a) setsid で別セッションに逃した孫: trap 無しでは残留する
#    (b) setsid 無しの孫: timeout 実装側がグループごと kill するかどうかを実測
#    検出は cmdline に $T/orphan_child.py が残る python 小プロセス(sleep 15 で自然終了)。
#    ファイルへの恒常書き込みはしない。
#   (a) setsid で別セッションに逃した孫: trap 無しでは残留かを確認
#   (b) setsid 無しの孫: timeout 実装側がグループごと kill するかどうかを実測
cat > "$T/orphan_child.py" <<'EOF'
import time
time.sleep(15)
EOF
timeout 3 bash -c "setsid python3 '$T/orphan_child.py' < /dev/null & sleep 90"
sleep 1
if pgrep -f "sandbox_a3/orphan_child.py" >/dev/null; then
  report PASS "3a_child_orphan_failed_pattern (setsid 逃し + trap 無し: 孤児残留 = 対策必須を確認)"
  pkill -f "sandbox_a3/orphan_child.py"
else
  report FAIL "3a_child_orphan_failed_pattern (孤児が残留しなかった=想定と異なる)"
fi
sleep 0.2
timeout 3 bash -c "python3 '$T/orphan_child.py' & sleep 90"
sleep 1
if pgrep -f "sandbox_a3/orphan_child.py" >/dev/null; then
  report PASS "3b_child_orphan_no_setsid (setsid なしでも timeout は孫を拾わない: trap 必要)"
  pkill -f "sandbox_a3/orphan_child.py"
else
  report PASS "3b_timeout_group_kill (この環境の timeout はグループごと終端する: trap は追加保険)"
fi

# 4) 子プロセス終了の対処パターン: trap "kill 0" で子を含むプロセスグループを終端
timeout 3 bash -c 'trap "kill 0" TERM; python3 /tmp/opencode/sandbox_a3/orphan_child.py & sleep 99'
sleep 1
if ! pgrep -f "sandbox_a3/orphan_child.py" >/dev/null; then
  report PASS '4_child_terminated (trap "kill 0": 子を含むグループ全終端)'
else
  report FAIL "4_child_terminated: 孤児が残留"
  pkill -f "sandbox_a3/orphan_child.py"
fi

# 5) RAM: ulimit -v 300MB(仮想メモリ)。超大配列の割当てが MemoryError に落ちる
out="$(bash -c 'ulimit -v 300000; python3 -c "a=[0]*(50*10**6)"' 2>&1)"; rc=$?
if [[ $rc != 0 && "$out" == *MemoryError* || "$out" == *メモリ* ]]; then
  report PASS "5_ram_cap (ulimit -v 300MB -> MemoryError, rc=$rc)"
else
  report FAIL "5_ram_cap: rc=$rc out=${out:0:120}"
fi

# 6) 並列数(コア拘束): taskset -c 0 下では 4 重ビジーでも 1 コア分の実時間(約4倍)しか進まない
s1="$(date +%s.%N)"; taskset -c 0 bash -c "$SPIN"; e1="$(date +%s.%N)"
s4="$(date +%s.%N)"; taskset -c 0 bash -c "$SPIN & $SPIN & $SPIN & $SPIN & wait"; e4="$(date +%s.%N)"
python3 - "$s1" "$e1" "$s4" "$e4" <<'PY'
import sys
t1 = float(sys.argv[2]) - float(sys.argv[1])
t4 = float(sys.argv[4]) - float(sys.argv[3])
ratio = t4 / t1 if t1 else 0.0
ok = ratio > 3.0  # 同一単コア拘束で4重化すると実時間が約4倍 = 並列実行が1コアに制限されている
print(f"{'PASS' if ok else 'FAIL'}  | 6_core_limit_singlecore (taskset -c 0, "
      f"1重={t1:.2f}s 4重={t4:.2f}s 比={ratio:.2f})")
PY
