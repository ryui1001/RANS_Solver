#!/usr/bin/env python3
"""検証パイプラインオーケストレータ(標準ライブラリのみ)。

scripts/build.sh 等のランナーを実行し、結果を results/validation/<run_id>/ に
JSON(run.json)/ CSV(checks.csv, steps.csv)/ Markdown(summary.md) で書き出す。
スキーマ定義: validation/schema.md ステータス意味:
  pass  正常終了(exit 0)
  fail  非ゼロ終了
  skip  前提未整備(exit 2 または対象無し)。skip は pass と区別し、readiness では
        「検証済み」とは数えない。
終了コード: 全 step が pass/skip なら 0、fail が 1 つでもあれば 1。
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# (step 名, 実行コマンド) — exit 2 は skip とみなす
STEPS: list[tuple[str, list[str]]] = [
    ("build", ["scripts/build.sh"]),
    ("test_cpp", ["uvx", "--from", "cmake", "ctest", "--test-dir", "build",
                  "--output-on-failure"]),
    ("format", ["scripts/format.sh", "check"]),
    ("static_analysis", ["scripts/static_analysis.sh"]),
    ("test_python", ["scripts/test_python.sh", "-q"]),
]


def now_utc() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def run_step(name: str, cmd: list[str], log_dir: Path) -> dict:
    t0 = dt.datetime.now(dt.timezone.utc)
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    dur = (dt.datetime.now(dt.timezone.utc) - t0).total_seconds()
    status = {0: "pass", 2: "skip"}.get(proc.returncode, "fail")
    log = log_dir / f"{name}.log"
    log.write_text(f"$ {' '.join(cmd)}\nexit={proc.returncode}\n--- stdout ---\n"
                   f"{proc.stdout}\n--- stderr ---\n{proc.stderr}\n")
    return {"name": name, "status": status, "exit_code": proc.returncode,
            "duration_s": round(dur, 2), "log": str(log.relative_to(ROOT))}


def git_info() -> dict:
    def git(*args: str) -> str:
        p = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True)
        return p.stdout.strip() if p.returncode == 0 else "unknown"

    return {"commit": git("rev-parse", "HEAD"),
            "dirty": bool(git("status", "--porcelain"))}


def criteria_lint() -> list[dict]:
    """validation/criteria/*.toml を構文・必須キー検査し承認状態を報告する。

    数値比較(実データ照合)は参照データとソルバー出力が揃うフェーズで拡張する。
    基準の緩和は人間の承認が必須(criteria/README.md)。
    """
    checks: list[dict] = []
    for path in sorted((ROOT / "validation" / "criteria").glob("*.toml")):
        rel = str(path.relative_to(ROOT))
        item = {"id": f"criteria:{path.stem}", "file": rel, "status": "pass",
                "detail": ""}
        try:
            data = tomllib.loads(path.read_text())
        except tomllib.TOMLDecodeError as e:
            item.update(status="fail", detail=f"TOML 構文エラー: {e}")
            checks.append(item)
            continue
        missing = [k for k in ("schema_version", "status", "dataset") if k not in data]
        if missing:
            item.update(status="fail", detail=f"必須キー欠落: {missing}")
        elif data["status"] == "draft":
            item.update(status="skip",
                        detail="status=draft(人間承認前)。合格判定には使わない")
        elif data["status"] != "approved":
            item.update(status="fail", detail=f"未知の status: {data['status']}")
        checks.append(item)
    if not checks:
        checks.append({"id": "criteria:any", "file": "validation/criteria/",
                       "status": "skip", "detail": "基準ファイル 0 件"})
    return checks


def main() -> int:
    started = dt.datetime.now(dt.timezone.utc)
    run_id = started.strftime("%Y%m%dT%H%M%SZ")
    out = ROOT / "results" / "validation" / run_id
    (out / "logs").mkdir(parents=True)

    steps = [run_step(n, c, out / "logs") for n, c in STEPS]
    checks = criteria_lint()
    finished = dt.datetime.now(dt.timezone.utc)
    record = {
        "schema_version": 1,
        "run_id": run_id,
        "started_utc": started.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "finished_utc": finished.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git": git_info(),
        "steps": steps,
        "checks": checks,
        "overall": "fail" if any(s["status"] == "fail" for s in steps)
        else ("pass_with_skips" if any(s["status"] == "skip" for s in steps) else "pass"),
    }
    (out / "run.json").write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n")
    with (out / "steps.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["step", "status", "exit_code", "duration_s", "log"])
        w.writeheader()
        for s in steps:
            w.writerow({"step": s["name"], "status": s["status"],
                        "exit_code": s["exit_code"], "duration_s": s["duration_s"],
                        "log": s["log"]})
    with (out / "checks.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "file", "status", "detail"])
        w.writeheader()
        w.writerows(checks)
    lines = [f"# 検証サマリ {run_id}", "",
             f"- overall: **{record['overall']}**",
             f"- commit: {record['git']['commit'][:10]}"
             f"{' (dirty)' if record['git']['dirty'] else ''}",
             "", "| step | status | exit | 秒 |", "|---|---|---|---|"]
    lines += [f"| {s['name']} | {s['status']} | {s['exit_code']} | {s['duration_s']} |"
              for s in steps]
    lines += ["", "| criteria | status | 詳細 |", "|---|---|---|"]
    lines += [f"| {c['id']} | {c['status']} | {c['detail']} |" for c in checks]
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print(out)
    return 1 if record["overall"] == "fail" else 0


if __name__ == "__main__":
    sys.exit(main())
