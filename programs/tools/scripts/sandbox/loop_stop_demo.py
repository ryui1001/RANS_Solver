#!/usr/bin/env python3
"""A3: 自律ループ停止機構の模擬試験(手順書 docs/setup/phase2_completion_procedure.md A3)。

タイムアウト / 連続失敗 / 進展なし / 反復上限 の 4 種類の停止条件を、
小規模な模擬タスクで実測し、停止理由・再試行回数・進展の定義を JSON で出力する。
Strata や ralph-tui は呼び出さない(実コード・外周接続は含まない)。

進展の定義(progress metric):
  各反復の「指標値」があり、暫定最良値から window 反連続で
  0.1 未満の改善しかない状態を「進展なし」とする。

使い方:
  python3 tools/scripts/sandbox/loop_stop_demo.py [--budget-walls 5] [--per-timeout 2]
出力: results/sandbox/ に向けた stdout(JSON)。ログ化は呼び出し側で行う。
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time

MAX_ITERATIONS = 10        # 反復上限(ralph-tui 既定値 maxIterations=10 に合わせた模擬値)
CONSECUTIVE_FAIL_LIMIT = 3  # 連続失敗の許容回数
NO_PROGRESS_WINDOW = 4      # 進展なしとみなす連続反復数
NO_PROGRESS_EPS = 0.1       # 進展とみなす最小改善幅


def run_iteration(cmd: list[str], timeout_s: float) -> tuple[float, str, float]:
    """1 回の模擬学子プロセスを実行し、(指標値, 状態, 所要秒)を返す。"""
    t0 = time.monotonic()
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
    except subprocess.TimeoutExpired:
        return float("inf"), "timeout", time.monotonic() - t0
    wall = time.monotonic() - t0
    try:
        metric = float(proc.stdout.strip())
    except ValueError:
        metric = float("inf")
    state = "ok" if proc.returncode == 0 else "fail"
    return metric, state, wall


def stop_demo(name: str, mk_cmd, budget_iter: int) -> dict:
    attempts = []
    fail_streak = 0
    no_progress = 0
    best = None
    reason = None
    timeout_count = 0

    for i in range(budget_iter):
        cmd = mk_cmd(i)
        metric, state, wall = run_iteration(cmd, timeout_s=2.0)
        attempts.append({
            "iteration": i + 1,
            "metric": None if metric == float("inf") else metric,
            "state": state,
            "wall_s": round(wall, 2),
        })

        # 停止条件 1: タイムアウト(subprocess.TimeoutExpired 相当)
        if state == "timeout":
            timeout_count += 1
            if timeout_count >= CONSECUTIVE_FAIL_LIMIT:
                reason = "timeout_consecutive"
                break
            continue
        # 停止条件 2: 連続失敗
        if state == "fail":
            fail_streak += 1
            if fail_streak >= CONSECUTIVE_FAIL_LIMIT:
                reason = "consecutive_failures"
                break
            continue
        fail_streak = 0
        # 進展の定義: 暫定最良値からの改善幅
        improved = best is None or (best - metric) > NO_PROGRESS_EPS
        best = metric if improved or best is None else best
        if improved:
            no_progress = 0
            continue
        no_progress += 1
        # 停止条件 3: 進展なし
        if no_progress >= NO_PROGRESS_WINDOW:
            reason = "no_progress"
            break
    else:
        # 停止条件 4: 反復上限
        reason = "max_iterations"

    return {
        "scenario": name,
        "stop_reason": reason,
        "iterations_attempted": len(attempts),
        "max_iterations": budget_iter,
        "retry_counts": {
            "consecutive_failures": fail_streak if state == "fail" else 0,
            "timeouts": timeout_count,
        },
        "progress_definition": {
            "metric": "実行コマンドの stdout 数値",
            "window": NO_PROGRESS_WINDOW,
            "eps": NO_PROGRESS_EPS,
        },
        "attempts": attempts,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="停止機構の模擬試験")
    ap.add_argument("--budget-walls", type=int, default=10, help="反復上限")
    args = ap.parse_args()
    n = args.budget_walls

    scenarios = {
        # 反復上限: 反復ごとにしきい値 eps=0.1 を超える損失低減(2.0/反復)が続く →
        # no_progress に捕まらず反復上限で停止する
        "max_iterations": lambda i: (["bash", "-c", f"echo $((10 - 2 * {i}))"]),
        # 連続失敗: 常に exit 1。3 連続失敗で停止
        "consecutive_failures": lambda i: (["bash", "-c", "exit 1"]),
        # タイムアウト: 2 秒を超える実行を 3 回連続で繰り返す
        "timeout_consecutive": lambda i: (["bash", "-c", "sleep 99"]),
        # 進展なし: 安定成功だが値が定数 ⇒ 4 反連続の非改善 ⇒ no_progress で停止。
        # (毎回成功し続けるタスクは反復上限ではなく進展検知が先に反応することを示す)
        "no_progress": lambda i: (["bash", "-c", "echo 1.05"] if i % 2 == 0 else ["bash", "-c", "echo 1.0"]),
    }

    results = [stop_demo(name, mk, n) for name, mk in scenarios.items()]
    json.dump(results, sys.stdout, ensure_ascii=False, indent=2)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
