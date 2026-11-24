#!/usr/bin/env python3
"""検証パイプラインオーケストレータ(標準ライブラリのみ)。

programs/tools/scripts/build.sh 等のランナーを実行し、結果を results/validation/<run_id>/ に
JSON(run.json)/ CSV(checks.csv, steps.csv)/ Markdown(summary.md) で書き出す。
スキーマ定義: docs/validation-schema.md

ステータス意味(手順書 A2 で厳密化):
  pass  正常終了(exit 0)
  fail  非ゼロ終了 / 実行不能 / タイムアウト / マーカー無し exit 2 / 基準検査の不合格
  skip  「対象なし」を明示した場合のみ(exit 2 かつ出力に `SKIP:` マーカー、
        または requires 依存が pass ででないため未実行)。skip は pass と区別し、
        STATUS.md では「検証済み」とは数えない。

全体判定(overall)は steps と checks の両方の status から計算する。
fail が 1 つでもあれば overall=fail で終了コード 1。それ以外は 0。

--cases <manifest.toml>(cases TOML モード): 宣言済みの外部入力(inputs・references)が
無ければ steps/<case> と figures_<case> は skip(図も作らない)。stem 生成物
(flow: <stem>.rsfld、mesh: stem の CSV)は cmd が作るものなので実行前に検査しない。
cmd(失敗・タイムアウトを含む)の実行後に plot_cmd を走らせ、図検査の直前で
生成物を検査する。生成物が無ければ figures_<case> を fail(cmd が無いケースは
skip)。期待図集合(plot_case.planned)の不足も figures_<case> を
fail(欠けた図 1 枚でも skip・pass にしない)。
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import re
import subprocess
import sys
import tomllib
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]  # リポジトリルート(programs/ の一つ上)

# デフォルトの step タイムアウト(秒)。CFD 本番ビルドではない準備用ハーネス向け。
DEFAULT_TIMEOUT_S = 900

# exit 2 を「対象なし=skip」と認めるための明示マーカー(build.sh 等が出力する)
SKIP_MARKER = "SKIP:"

# 承認レコードの自己参照を避ける: content_sha256 行を除いた本文をハッシュ対象とする
HASH_LINE = re.compile(r"^content_sha256 = .*$(\n)?", re.MULTILINE)


@dataclass(frozen=True)
class Step:
    """1 パイプライン工程。requires の step が pass でない限り cmd は実行しない。"""

    name: str
    cmd: list[str]
    requires: tuple[str, ...] = ()
    timeout_s: int = DEFAULT_TIMEOUT_S


# (step 名, 実行コマンド) — exit 2 は SKIP マーカー付きの時だけ skip(上記 docstring)
STEPS: list[Step] = [
    Step("build", ["programs/tools/scripts/build.sh"]),
    Step("test_cpp", ["uvx", "--from", "cmake", "ctest", "--test-dir", "build",
                      "--output-on-failure"], requires=("build",)),
    Step("format", ["programs/tools/scripts/format.sh", "check"]),
    Step("static_analysis", ["programs/tools/scripts/static_analysis.sh"]),
    Step("test_python", ["programs/tools/scripts/test_python.sh", "-q"]),
]


def now_utc() -> str:
    return dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def _write_log(log_dir: Path, name: str, cmd: list[str], exit_code: object,
               stdout: str, stderr: str) -> str:
    log = log_dir / f"{name}.log"
    log.write_text(f"$ {' '.join(cmd)}\nexit={exit_code}\n--- stdout ---\n"
                   f"{stdout}\n--- stderr ---\n{stderr}\n", encoding="utf-8")
    return str(log.relative_to(ROOT)) if log.is_relative_to(ROOT) else str(log)


def run_step(step: Step, done: dict[str, dict], log_dir: Path) -> dict:
    """1 step を実行して記録を返す。依存が pass でなければコマンドを実行しない。"""
    blocked = [r for r in step.requires if done.get(r, {}).get("status") != "pass"]
    if blocked:
        # 例: build 失敗時に古い build/ の CTest を成功証拠にしない
        return {"name": step.name, "status": "skip", "exit_code": None, "duration_s": 0.0,
                "log": "", "detail": f"依存ステップが pass でないため未実行: {', '.join(blocked)}"}

    t0 = dt.datetime.now(dt.UTC)
    try:
        proc = subprocess.run(step.cmd, cwd=ROOT, capture_output=True, text=True,
                              timeout=step.timeout_s, check=False)
        stdout, stderr, rc = proc.stdout, proc.stderr, proc.returncode
    except subprocess.TimeoutExpired as e:
        dur = (dt.datetime.now(dt.UTC) - t0).total_seconds()
        detail = f"タイムアウト({step.timeout_s}秒)で強制終了"
        log = _write_log(log_dir, step.name, step.cmd, "timeout",
                         str(e.stdout or ""), str(e.stderr or ""))
        return {"name": step.name, "status": "fail", "exit_code": None,
                "duration_s": round(dur, 2), "log": log, "detail": detail}
    except OSError as e:
        dur = (dt.datetime.now(dt.UTC) - t0).total_seconds()
        detail = f"実行不能: {e}"
        log = _write_log(log_dir, step.name, step.cmd, None, "", detail)
        return {"name": step.name, "status": "fail", "exit_code": None,
                "duration_s": round(dur, 2), "log": log, "detail": detail}

    dur = (dt.datetime.now(dt.UTC) - t0).total_seconds()
    output = stdout + stderr
    detail = ""
    if rc == 0:
        status = "pass"
    elif rc == 2 and SKIP_MARKER in output:
        status = "skip"
        detail = next(line for line in output.splitlines() if SKIP_MARKER in line)
    else:
        # 終了コード2の一律 skip 化禁止: マーカー無し exit 2 は実行エラーとして fail
        status = "fail"
        detail = f"終了コード {rc}(skip 明示マーカー無し)"
    log = _write_log(log_dir, step.name, step.cmd, rc, stdout, stderr)
    return {"name": step.name, "status": status, "exit_code": rc,
            "duration_s": round(dur, 2), "log": log, "detail": detail}


def git_info() -> dict:
    def git(*args: str) -> str:
        p = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True,
                           check=False)
        return p.stdout.strip() if p.returncode == 0 else "unknown"

    return {"commit": git("rev-parse", "HEAD"),
            "dirty": bool(git("status", "--porcelain"))}


def criteria_content_hash(path: Path) -> str:
    """content_sha256 行を除いたファイル本文の sha256(承認レコード照合用)。"""
    text = path.read_text(encoding="utf-8")
    return hashlib.sha256(HASH_LINE.sub("", text).encode("utf-8")).hexdigest()


def criteria_lint(criteria_dir: Path) -> list[dict]:
    """programs/tests/criteria/*.toml を構文・必須キー・承認情報つきで検査する。

    契約:
    - status=draft → skip(理由つき)。合格判定には使わない。
    - status=approved → [approval] の approved_by / approved_utc / basis / content_sha256
      が必須。content_sha256 は「content_sha256 行を除いた本文」の sha256 と一致必須。
      承認文字列だけでは承認済みとしない(手順書 A2 / criteria/README.md)。
    - 構文エラー・必須キー欠落・未知の status・ハッシュ不一致は fail。

    数値比較(実データ照合)は参照データとソルバー出力が揃うフェーズで拡張する。
    基準の緩和は人間の承認が必須(criteria/README.md)。
    """
    checks: list[dict] = []
    for path in sorted(criteria_dir.glob("*.toml")):
        rel = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        item = {"id": f"criteria:{path.stem}", "file": rel, "status": "pass",
                "detail": ""}
        try:
            data = tomllib.loads(path.read_text(encoding="utf-8"))
        except (tomllib.TOMLDecodeError, OSError) as e:
            item.update(status="fail", detail=f"TOML 構文エラー: {e}")
            checks.append(item)
            continue
        missing = [k for k in ("schema_version", "status", "dataset") if k not in data]
        if missing:
            item.update(status="fail", detail=f"必須キー欠落: {missing}")
        elif data["status"] == "draft":
            item.update(status="skip",
                        detail="status=draft(人間承認前)。合格判定には使わない")
        elif data["status"] == "approved":
            ap = data.get("approval")
            if not isinstance(ap, dict):
                item.update(status="fail",
                            detail="approved だが [approval] 承認記録が無い(承認者・日付・"
                                   "根拠・content_sha256 が必要)")
            else:
                ap_missing = [k for k in ("approved_by", "approved_utc", "basis",
                                          "content_sha256") if not ap.get(k)]
                if ap_missing:
                    item.update(status="fail", detail=f"承認情報欠落: {ap_missing}")
                elif str(ap["content_sha256"]) != criteria_content_hash(path):
                    item.update(status="fail",
                                detail="content_sha256 不一致(承認後に対象が変わっている)")
                else:
                    item.update(status="pass",
                                detail=f"承認済み by {ap['approved_by']} @ {ap['approved_utc']}"
                                       f"(根拠: {ap['basis']})")
        else:
            item.update(status="fail", detail=f"未知の status: {data['status']!r}")
        checks.append(item)
    if not checks:
        checks.append({"id": "criteria:any", "file": "programs/tests/criteria/",
                       "status": "skip", "detail": "基準ファイル 0 件(検証未整備)"})
    return checks


def compute_overall(statuses: list[str]) -> str:
    """steps と checks 両方の status から全体判定を計算する(A2 の中心)。"""
    if any(s == "fail" for s in statuses):
        return "fail"
    if any(s == "skip" for s in statuses):
        return "pass_with_skips"
    return "pass"


def pipeline_steps(criteria_range: str) -> list[Step]:
    """実行する step の並び。パイプライン工程 + 基準変更検査(未コミット変更 +
    指定範囲のコミット差分)を通常の検証手順へ接続する。"""
    return list(STEPS) + [Step("criteria_change",
                               ["programs/tools/scripts/check_criteria_change.sh", criteria_range])]


def _import_plot_case():
    """programs/tools から plot_case をインポートする(mindist_compare 前例)。"""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import plot_case
    return plot_case


def _rel(path: Path) -> str:
    """ROOT 基準の相対パス文字列(criteria_lint 出力と一致させる)。"""
    return str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)


def run_cases(manifest: Path, out: Path, log_dir: Path) -> tuple[list[dict], list[dict]]:
    """cases TOML モード: 宣言済みの外部入力が無ければ steps/<case> と
    figures_<case> は skip。stem 生成物(flow: <stem>.rsfld、mesh: stem の CSV)は
    cmd が作るため実行前に検査しない。cmd(失敗・タイムアウトを含む)の実行後に
    plot_cmd を走らせ、図検査の直前で生成物を検査して無ければ figures_<case> を
    fail(cmd が無いケースは skip)。期待図集合(plot_case.planned)の不足も
    figures_<case> を fail(欠けた図 1 枚でも skip・pass にしない)。
    戻り値: (steps, 図検査レコード)。"""
    log_dir.mkdir(parents=True, exist_ok=True)
    plot_case = _import_plot_case()
    data = tomllib.loads(manifest.read_text(encoding="utf-8"))
    steps: list[dict] = []
    checks: list[dict] = []
    for case in data["case"]:
        name = case["name"]
        stem = Path(case["stem"])
        product = Path(f"{stem}.rsfld") if case["kind"] == "flow" else stem
        inputs = [Path(p) for p in case.get("inputs", [])]
        references = {k: Path(v) for k, v in case.get("references", {}).items()}
        missing = [str(p) for p in inputs if not p.is_file()]
        missing += [str(references[k]) for k in sorted(references)
                    if not references[k].is_file()]
        if missing:
            detail = f"入力不在のため skip: {', '.join(missing)}"
            steps.append({"name": f"steps/{name}", "status": "skip", "exit_code": None,
                          "duration_s": 0.0, "log": "", "detail": detail})
            checks.append({"id": f"figures_{name}", "file": _rel(out / name),
                           "status": "skip", "detail": detail})
            continue

        cmd = case.get("cmd")
        if cmd is None:
            # 生成手段が無い(plot_case.planned も cmd を要する)=正直な skip
            detail = "cmd がマニフェストに無いため計算は実行しない"
            if not product.is_file():
                detail += f"、計算コマンド実行後も解場生成物 {product} が無い"
            detail += "ので skip"
            steps.append({"name": f"steps/{name}", "status": "skip", "exit_code": None,
                          "duration_s": 0.0, "log": "", "detail": detail})
            checks.append({"id": f"figures_{name}", "file": _rel(out / name),
                           "status": "skip", "detail": detail})
            continue

        # cmd 実行(生成物の有無はここでは判定しない)
        t0 = dt.datetime.now(dt.UTC)
        try:
            proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True,
                                  timeout=case["timeout_s"], check=False)
            rc, stdout, stderr, detail = proc.returncode, proc.stdout, proc.stderr, ""
        except subprocess.TimeoutExpired:
            rc, stdout, stderr = None, "", ""
            detail = f"タイムアウト({case['timeout_s']}秒)で強制終了"
        except OSError as e:
            rc, stdout, stderr, detail = None, "", "", f"実行不能: {e}"
        else:
            if rc != 0:
                detail = f"終了コード {rc}"
        dur = (dt.datetime.now(dt.UTC) - t0).total_seconds()
        (log_dir / f"steps/{name}").parent.mkdir(parents=True, exist_ok=True)
        log = _write_log(log_dir, f"steps/{name}", cmd, rc, stdout, stderr)
        steps.append({"name": f"steps/{name}", "status": "pass" if rc == 0 else "fail",
                      "exit_code": rc, "duration_s": round(dur, 2), "log": log,
                      "detail": detail})

        # 図検査: 計算が失敗しても必ず実施(壊れた実行ほど図が要る)
        case_out = out / name
        plot_cmd = case.get("plot_cmd") or [
            sys.executable, "programs/tools/plot_case.py", "--case", name,
            "--manifest", str(manifest), "--out", str(case_out)]
        try:
            pproc = subprocess.run(plot_cmd, cwd=ROOT, capture_output=True, text=True,
                                   timeout=case["timeout_s"], check=False)
            p_rc = pproc.returncode
        except (subprocess.TimeoutExpired, OSError):
            p_rc = None
        planned_set = plot_case.planned(name, manifest)
        missing_fig = sorted(p for p in planned_set if not (case_out / p).is_file())
        # 図検査の直前で cmd が作る生成物を確認する(実行前の存在検査はしない)
        product_ready = product.is_file()
        parts: list[str] = []
        if not product_ready:
            parts.append(f"計算コマンド実行後も解場生成物 {product} が無い")
        if p_rc != 0:
            parts.append(f"図生成終了コード {p_rc}"
                         if p_rc is not None else "図生成のタイムアウト/実行不能")
        if missing_fig:
            parts.append("期待図が不足: " + ", ".join(missing_fig))
        if parts:
            f_status, f_detail = "fail", "; ".join(parts)
        else:
            f_status = "pass"
            f_detail = f"期待図集合を揃えた(図 {len(planned_set)} 件)"
        checks.append({"id": f"figures_{name}", "file": _rel(case_out / "violations.csv"),
                       "status": f_status, "detail": f_detail})
    return steps, checks


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="検証パイプライン実行")
    parser.add_argument("--range", default="HEAD",
                        help="基準変更検査の対象コミット範囲(既定 HEAD=未コミット変更)")
    parser.add_argument("--results-dir", default=str(ROOT / "results" / "validation"),
                        help="結果出力先(既定: results/validation)")
    parser.add_argument("--cases", type=Path, default=None,
                        help="cases TOML マニフェストモード(計算 + 図欠けを fail 化)")
    args = parser.parse_args(argv)

    started = dt.datetime.now(dt.UTC)
    run_id = started.strftime("%Y%m%dT%H%M%SZ")
    out = Path(args.results_dir) / run_id
    (out / "logs").mkdir(parents=True)

    if args.cases is not None:
        steps, case_checks = run_cases(args.cases, out, out / "logs")
    else:
        done: dict[str, dict] = {}
        for step in pipeline_steps(args.range):
            rec = run_step(step, done, out / "logs")
            done[rec["name"]] = rec
        steps = list(done.values())
        case_checks = []
    checks = case_checks + criteria_lint(ROOT / "programs" / "tests" / "criteria")
    finished = dt.datetime.now(dt.UTC)
    overall = compute_overall([s["status"] for s in steps] + [c["status"] for c in checks])
    record = {
        "schema_version": 2,
        "run_id": run_id,
        "started_utc": started.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "finished_utc": finished.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git": git_info(),
        "criteria_change_range": args.range,
        "steps": steps,
        "checks": checks,
        "overall": overall,
    }
    (out / "run.json").write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n",
                                   encoding="utf-8")
    with (out / "steps.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["step", "status", "exit_code", "duration_s",
                                          "log", "detail"])
        w.writeheader()
        for s in steps:
            w.writerow({"step": s["name"], "status": s["status"],
                        "exit_code": s["exit_code"], "duration_s": s["duration_s"],
                        "log": s["log"], "detail": s["detail"]})
    with (out / "checks.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "file", "status", "detail"])
        w.writeheader()
        w.writerows(checks)
    lines = [f"# 検証サマリ {run_id}", "",
             f"- overall: **{record['overall']}**",
             f"- commit: {record['git']['commit'][:10]}"
             + f"{' (dirty)' if record['git']['dirty'] else ''}",
             "", "| step | status | exit | 秒 | 理由 |", "|---|---|---|---|---|"]
    lines += [f"| {s['name']} | {s['status']} | {s['exit_code']} | {s['duration_s']} "
              f"| {s['detail']} |" for s in steps]
    lines += ["", "| criteria | status | 詳細 |", "|---|---|---|"]
    lines += [f"| {c['id']} | {c['status']} | {c['detail']} |" for c in checks]
    if args.cases is not None:
        plot_case = _import_plot_case()
        lines += ["", "| case | 相対図パス |", "|---|---|"]
        for case in tomllib.loads(args.cases.read_text(encoding="utf-8"))["case"]:
            rels = ", ".join(f"{case['name']}/{p}"
                             for p in plot_case.planned(case["name"], args.cases)
                             if p.endswith(".png"))
            lines.append(f"| {case['name']} | {rels} |")
    (out / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(out)
    return 1 if overall == "fail" else 0


if __name__ == "__main__":
    sys.exit(main())
