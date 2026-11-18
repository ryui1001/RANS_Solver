#!/usr/bin/env python3
"""perf_run.py — perf_bench を専用 CPU コアに固定して走らせ、計測環境を JSON に付与する実行ラッパ。

役割
    高速化の検証は「同じマシンで他の計算と同時に走ると数字が壊れる」という問題を持つ。
    ここでは (1) taskset で専用コア集合に固定し、(2) 実行の前後 1 秒ずつ、そのコア集合の
    使用率を外部負荷として採取し、(3) 閾値を超えたら contaminated: true を付けて
    「速度の証拠として数えない」ことを機械的に強制する。

主な公開関数
    parse_cpu_list(spec) -> list[int]      # "18-23,42-47" -> [18,...,23,42,...,47]
    core_busy_pct(cores) -> float          # /proc/stat から外部使用率 (%) を 1 秒間測る
    acquire_lock(path) / release_lock()    # 排他計測用の simple lock file

使い方
    python3 programs/tools/scripts/perf_run.py --cores 18-23,42-47 \
        --out results/S5/perf/baseline_residual_256x96.json \
        -- --mode residual --nx 256 --ny 96 --steps 100 --repeats 5

対応設計書
    docs/s5_perf_design.md §6（検証プロトコル）、§7（環境制約と合意事項）
    docs/superpowers/plans/2026-11-19-s5-performance.md Task 1
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

DEFAULT_CORES = "18-23,42-47"  # NUMA node3（EPYC 7402P・物理 6 コア + SMT）


def parse_cpu_list(spec: str) -> list[int]:
    """'18-23,42-47' のような指定を CPU 番号のリストへ展開する。"""
    cores: list[int] = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            lo, hi = part.split("-")
            cores.extend(range(int(lo), int(hi) + 1))
        else:
            cores.append(int(part))
    if not cores:
        raise ValueError(f"empty cpu list: {spec!r}")
    return sorted(set(cores))


def _read_core_ticks(cores: list[int]) -> dict[int, tuple[int, int]]:
    """/proc/stat から指定コアの (total, idle) tick を読む。"""
    wanted = {f"cpu{c}" for c in cores}
    out: dict[int, tuple[int, int]] = {}
    with open("/proc/stat", "r", encoding="utf-8") as fh:
        for line in fh:
            fields = line.split()
            if not fields or fields[0] not in wanted:
                continue
            nums = [int(x) for x in fields[1:]]
            idle = nums[3] + (nums[4] if len(nums) > 4 else 0)  # idle + iowait
            out[int(fields[0][3:])] = (sum(nums), idle)
    return out


def core_busy_pct(cores: list[int], sample_seconds: float = 1.0) -> float:
    """指定コア集合の平均使用率 (%)。呼び出し中に自プロセスを走らせないこと。"""
    before = _read_core_ticks(cores)
    time.sleep(sample_seconds)
    after = _read_core_ticks(cores)
    busy = 0.0
    total = 0.0
    for cpu, (t1, i1) in before.items():
        t2, i2 = after.get(cpu, (t1, i1))
        dt = t2 - t1
        if dt <= 0:
            continue
        busy += dt - (i2 - i1)
        total += dt
    return 100.0 * busy / total if total > 0.0 else 0.0


def loadavg() -> list[float]:
    return [round(x, 2) for x in os.getloadavg()]


def acquire_lock(path: Path) -> bool:
    """排他計測ロックを取得する。取得済みなら False を返す。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        fd = os.open(str(path), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        holder = path.read_text(encoding="utf-8").strip() if path.exists() else "unknown"
        print(f"[perf_run] lock held by: {holder}", file=sys.stderr)
        return False
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(f"pid={os.getpid()} started={time.strftime('%Y-%m-%dT%H:%M:%S')}\n")
    return True


def release_lock(path: Path) -> None:
    if path.exists():
        path.unlink()


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cores", default=DEFAULT_CORES, help="taskset で固定する CPU 集合")
    ap.add_argument("--out", required=True, help="結果 JSON の出力先（results/ 配下・Git 登録しない）")
    ap.add_argument("--bin", default="build/perf_bench", help="計測対象バイナリ")
    ap.add_argument("--bench-lock", action="store_true", help="他と排他したい時にロックを取る")
    ap.add_argument("--lock-path", default="results/S5/perf/.bench_lock")
    ap.add_argument("--contaminate-threshold", type=float, default=5.0,
                    help="外部使用率の閾値（パーセント）。超えたら contaminated: true")
    ap.add_argument("bench_args", nargs=argparse.REMAINDER,
                    help="-- の以下を perf_bench にそのまま渡す")
    args = ap.parse_args(argv)

    bench_args = [a for a in args.bench_args if a != "--"]
    if not bench_args:
        print("[perf_run] -- の後に perf_bench の引数を渡してください", file=sys.stderr)
        return 2

    cores = parse_cpu_list(args.cores)
    lock_path = Path(args.lock_path)
    held = False
    if args.bench_lock:
        if not acquire_lock(lock_path):
            return 4
        held = True

    try:
        load_before = core_busy_pct(cores)
        avg_before = loadavg()

        cmd: list[str] = []
        if shutil.which("taskset") is not None:
            cmd += ["taskset", "-c", args.cores]
        else:
            print("[perf_run] taskset が見つからないため非固定で実行します（比較に注意）", file=sys.stderr)
        cmd += [args.bin, *bench_args]

        t0 = time.perf_counter()
        proc = subprocess.run(cmd, capture_output=True, text=True)
        elapsed = time.perf_counter() - t0

        load_after = core_busy_pct(cores)
        avg_after = loadavg()

        if proc.returncode != 0:
            sys.stderr.write(proc.stderr)
            print(f"[perf_run] bench exit={proc.returncode}", file=sys.stderr)
            return proc.returncode

        try:
            result = json.loads(proc.stdout)
        except json.JSONDecodeError:
            sys.stderr.write(proc.stdout)
            print("[perf_run] bench の出力が JSON として読めません", file=sys.stderr)
            return 1

        contaminated = (load_before > args.contaminate_threshold or
                        load_after > args.contaminate_threshold)
        result["perf_run"] = {
            "cpu_affinity": args.cores,
            "n_affinity_cpus": len(cores),
            "load_core_pct_before": round(load_before, 2),
            "load_core_pct_after": round(load_after, 2),
            "loadavg_before": avg_before,
            "loadavg_after": avg_after,
            "wall_seconds": round(elapsed, 3),
            "contaminate_threshold_pct": args.contaminate_threshold,
            "contaminated": contaminated,
            "bin": args.bin,
            "bench_args": bench_args,
        }

        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n",
                            encoding="utf-8")
        print(json.dumps(result, indent=2, ensure_ascii=False))
        flag = "CONTAMINATED" if contaminated else "clean"
        print(f"[perf_run] {out_path} :: {flag} "
              f"(before={load_before:.1f}% after={load_after:.1f}%)", file=sys.stderr)
        return 3 if contaminated else 0
    finally:
        if held:
            release_lock(lock_path)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
