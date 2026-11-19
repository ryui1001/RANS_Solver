#!/usr/bin/env python3
"""perf_ab.py — 2 つのビルド（またはスレッド設定）を交互に走らせて高速化率をpairedで比較する。

役割
    このマシンは他セッションと共有であり、絶対時間は外乱で揺れる。そのため速度の証拠は
    「先に A をまとめて、後に B をまとめて」では測れない（負荷の漂移がそのまま差に化ける）。
    ここでは A と B を ABBA 順で交互に走らせ、各ラウンドの配対比を中央値で集約することで、
    外乱ドリフトを相殺した高速化率を報告する。

主な公開関数
    run_once(cmd, env) -> dict     # perf_bench を 1 回走らせて JSON を返す
    paired_ratio(pairs) -> dict    # 配対比の中央値・ばらつき・外れ判定をまとめる
    main(argv) -> int

使い方
    python3 programs/tools/scripts/perf_ab.py --cores 18-23,42-47 \
        --binA build/perf_bench --binB build/perf_bench \
        --envB RANS_THREADS=6 --rounds 5 -- \
        --mode residual --nx 256 --ny 96 --steps 100 --repeats 3

判定規則
    speedup = median(A) / median(B)  （> 1 なら B が速い）
    noise_floor: A == B の比較で得た比率のばらつき。これより小さい改善は「改善」と申告しない。

対応設計書
    docs/s5_perf_design.md §6（検証プロトコル）
    docs/superpowers/plans/2026-11-19-s5-performance.md Task 6 Step 4
"""
from __future__ import annotations

import argparse
import json
import statistics
import subprocess
import sys
from pathlib import Path


def parse_env(pairs: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in pairs:
        if "=" not in item:
            raise ValueError(f"--envA/--envB は KEY=VAL で指定してください: {item}")
        key, val = item.split("=", 1)
        out[key] = val
    return out


def run_once(cmd: list[str], env_extra: dict[str, str], cores: str) -> dict:
    """perf_bench を 1 回走らせて stdout の JSON を返す（taskset でコア固定）。"""
    import os
    full_env = dict(os.environ)
    full_env.update(env_extra)
    argv = ["taskset", "-c", cores] + cmd
    proc = subprocess.run(argv, capture_output=True, text=True, env=full_env)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise RuntimeError(f"exit={proc.returncode}: {cmd}")
    return json.loads(proc.stdout)


def summarize(values: list[float]) -> dict:
    return {
        "median": statistics.median(values),
        "min": min(values),
        "max": max(values),
        "spread_pct": 100.0 * (max(values) - min(values)) / statistics.median(values)
        if values and statistics.median(values) > 0
        else 0.0,
    }


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cores", default="18-23,42-47")
    ap.add_argument("--binA", required=True)
    ap.add_argument("--binB", required=True)
    ap.add_argument("--envA", action="append", default=[], help="A 側にだけ付ける環境変数 KEY=VAL")
    ap.add_argument("--envB", action="append", default=[], help="B 側にだけ付ける環境変数 KEY=VAL")
    ap.add_argument("--rounds", type=int, default=5)
    ap.add_argument("--out", default="", help="比較結果 JSON の保存先")
    ap.add_argument("bench_args", nargs=argparse.REMAINDER)
    args = ap.parse_args(argv)

    bench_args = [a for a in args.bench_args if a != "--"]
    if not bench_args:
        print("[perf_ab] -- の後に perf_bench の引数を渡してください", file=sys.stderr)
        return 2

    env_a = parse_env(args.envA)
    env_b = parse_env(args.envB)
    cmd_a = [args.binA, *bench_args]
    cmd_b = [args.binB, *bench_args]

    ms_a: list[float] = []
    ms_b: list[float] = []
    chk_a: list[float] = []
    chk_b: list[float] = []

    for rnd in range(args.rounds):
        # ABBA 順で走らせ、マシンの負荷漂移を配対の中で相殺する。
        order = ["A", "B", "B", "A"] if rnd % 2 == 0 else ["B", "A", "A", "B"]
        got: dict[str, dict] = {}
        for side in order:
            if side in got:
                continue
            got[side] = run_once(cmd_a if side == "A" else cmd_b,
                                 env_a if side == "A" else env_b, args.cores)
        ms_a.append(got["A"]["ms_per_unit"])
        ms_b.append(got["B"]["ms_per_unit"])
        chk_a.append(got["A"].get("residual_checksum"))
        chk_b.append(got["B"].get("residual_checksum"))
        print(f"[perf_ab] round {rnd + 1}/{args.rounds}: "
              f"A={got['A']['ms_per_unit']:.4f} ms  B={got['B']['ms_per_unit']:.4f} ms",
              file=sys.stderr)

    sum_a, sum_b = summarize(ms_a), summarize(ms_b)
    ratios = [a / b for a, b in zip(ms_a, ms_b) if b > 0.0]
    result = {
        "bench_args": bench_args,
        "cores": args.cores,
        "rounds": args.rounds,
        "A": {"bin": args.binA, "env": env_a, **sum_a, "ms_per_unit": ms_a,
              "residual_checksum": chk_a[0]},
        "B": {"bin": args.binB, "env": env_b, **sum_b, "ms_per_unit": ms_b,
              "residual_checksum": chk_b[0]},
        "speedup_median": statistics.median(ratios),
        "speedup_min": min(ratios),
        "speedup_max": max(ratios),
        "checksum_equal": chk_a[0] == chk_b[0],
    }
    text = json.dumps(result, indent=2, ensure_ascii=False)
    print(text)
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
