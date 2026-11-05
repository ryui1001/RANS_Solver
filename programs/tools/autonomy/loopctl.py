"""自律ループオーケストレーター(状態機械コア)。

段階・タスク・依存を機械状態として扱い、次タスク選択→worker 実行→ゲート検証→
判定(pass/fail/skip=依存未達/blocked/awaiting_human)→状態保存を行う。
設計詳細: openspec/changes/autonomous-loop-core/design.md

- タスクの正本は openspec/changes/<change>/tasks.md(チェックはゲート合格後のみ)
- 権限の構造的分離: worker は bwrap で**常に**包む(run_worker)。ゲート検証は
  信頼側のホスト実行(run_gate)。設定でサンドボックスを無効化できない
- 本番 worker の実行入口(run)は**コマンド名に関係なく** allow_real_run=true かつ
  start_granted(人間 grant-start)まで拒否。bash/env/絶対パス/ラッパーも通らない
  (未許可ではコマンドが 1 本も起動しないため)。試験(mock)入口は mock_only=true の
  レジストリだけで動き、本番レジストリでは mock も拒否=回避経路にしない
- 人間鍵ファイルの親ディレクトリは沙箱内で tmpfs マスク(worker から見えない)。
  worker の環境変数は許可リストのみ(RANS_HUMAN_KEY 等の秘密を継承しない)
- worker の書き込み先は settings.worker_rw_dirs の列挙先だけ。信頼テスト既存ファイルは
  ファイル単位 RO ピン(マウント点なので削除も置換も不可)。新規テスト作成は可能だが
  既存の信頼検証を壊して pass を作れない
- 依存段階が pass で無い段階の実行を拒否する(planned/blocked を飛ばせない)
- 実行前に作業ツリーがクリーンであること(git status --porcelain 空)を要求。
  ゲート合格時は tasks.md のチェックと**実装変更を同一コミット**化し、復旧点が
  実装を必ず含むことを保証する(verified_diff / verified_tree に記録)
- awaiting_human の解除も secret 照合必須。平文 secret は状態・ログへ書かない
  (記録は by と鍵ファイル内容の sha256 指紋のみ。AI は埋められない)
"""
from __future__ import annotations

import datetime as dt
import hashlib
import importlib.util
import json
import os
import subprocess
from pathlib import Path

from . import decision, execute, state as state_mod, sync
from .registry import load_registry

# criteria の承認判定規則は単一の情報源(validation_runner)をそのまま使う
_VR_PATH = Path(__file__).resolve().parents[1] / "scripts" / "validation_runner.py"


def _load_validation_runner():
    spec = importlib.util.spec_from_file_location("validation_runner", _VR_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    # dataclass の遅延解決が sys.modules["validation_runner"] を参照するため先に登録する
    import sys
    sys.modules.setdefault("validation_runner", mod)
    spec.loader.exec_module(mod)
    return mod


class Refused(Exception):
    """ループ状態(停止・pass 済み・blocked・依存未達・許可前)による実行拒否。"""


def _utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


class Loop:
    def __init__(self, registry, repo: Path, state_path: Path, human_key: Path,
                 gate_env: dict[str, str] | None = None) -> None:
        self.registry = registry
        self.repo = Path(repo)
        self.state_path = Path(state_path)
        self.human_key = Path(human_key)
        self.gate_env = dict(gate_env or {})
        self._vr = _load_validation_runner()
        self._state: dict | None = None
        if self.state_path.exists():
            self._state = state_mod.load(self.state_path)

    # ---------- 状態 ----------

    def init(self) -> None:
        if self._state is not None:
            raise Refused("state は既に存在する(二重 init 禁止)")
        stages: dict[str, dict] = {}
        for sid, sd in self.registry.stages.items():
            blocked_reason = self._gate_reason(sd)
            tasks = sync.parse_tasks_md(
                self.repo / "openspec" / "changes" / sd.change / "tasks.md") \
                if sd.change else []
            stages[sid] = {
                "title": sd.title,
                "depends_on": list(sd.depends_on),
                "criteria_files": list(sd.criteria_files),
                "data_ready": sd.data_ready,
                "change": sd.change,
                "gate_cmd": list(sd.gate_cmd),
                "status": "blocked" if blocked_reason else
                          ("in_progress" if not sd.depends_on else "planned"),
                "reason": blocked_reason,
                "last_verified_commit": "",
                "verified_tree": "",
                "verified_diff": "",
                "gate_expected": "",
                "tasks": [{**t, "status": "pass" if t["checked"] else "unchecked",
                           "attempts": 0, "last_exit": None, "last_signature": "",
                           "identical_streak": 0, "timeout_streak": 0,
                           "fail_streak": 0, "best_metric": None,
                           "no_progress_streak": 0} for t in tasks],
            }
        self._state = {
            "schema_version": state_mod.SCHEMA_VERSION,
            "start_granted": False,
            "stages": stages,
            "stopped": {"reason": "", "note": ""},
            "decisions": [],
            "counters": {"iterations": 0},
        }
        self._save()

    def status(self) -> dict:
        if self._state is None:
            raise Refused("state が未 init(loopctl init を先に実行)")
        return self._state

    def next_task(self) -> dict | None:
        st = self.status()
        if st["stopped"]["reason"]:
            return None
        for sid, stage in st["stages"].items():
            if stage["status"] != "in_progress":
                continue
            for t in stage["tasks"]:
                if t["status"] != "pass":
                    return {"stage": sid, "id": t["id"], "title": t["title"]}
        return None

    # ---------- 人間-only 操作(secret 照合) ----------

    def _verify_human(self, secret: str) -> dict:
        """human_key ファイルの secret= 行と照合し、記録用フィールドを返す。

        鍵ファイルはリポジトリ外(既定 ~/.config/rans/human.key)。書式は行単位で
        `secret=<値>` と `by=<承認者名>`。平文 secret は状態へ一切書かない
        (指紋は鍵ファイル内容全体の sha256)。鍵の親ディレクトリは worker の沙箱内では
        tmpfs マスク済みであり、沙箱化された worker から鍵は読めない(試験実測)。
        """
        if not self.human_key.is_file():
            raise Refused(f"human key が無い: {self.human_key}"
                          "(人間の合鍵が必要。AI では作成できない)")
        raw = self.human_key.read_bytes()
        fields: dict[str, str] = {}
        for line in raw.decode("utf-8").splitlines():
            if "=" in line:
                k, v = line.split("=", 1)
                fields[k.strip()] = v.strip()
        want = fields.get("secret", "")
        if not secret or not want or secret != want:
            raise Refused("human key の secret 不一致(人間操作として拒否)")
        return {"by": fields.get("by", "human"),
                "key_sha256": hashlib.sha256(raw).hexdigest()}

    def grant_start(self, secret: str) -> dict:
        """人間のみ:secret 照合後にループ開始許可を 1 度だけ立てる(取り消し不可)。"""
        st = self.status()
        if st.get("start_granted"):
            raise Refused("開始許可は既に与えられている(再実行不要)")
        rec = self._verify_human(secret)
        st["start_granted"] = True
        st["decisions"].append({"text": "ループ開始を許可(grant-start)",
                                "by": rec["by"], "key_sha256": rec["key_sha256"],
                                "utc": _utcnow()})
        self._save()
        return {"ok": True, "by": rec["by"], "start_granted": True}

    def human_decision(self, text: str, *, secret: str) -> None:
        """人間判断の記録(secret 照合必須)。awaiting_human を解除し、
        承認済み criteria への変化を反映する。"""
        st = self.status()
        rec = self._verify_human(secret)
        st["stopped"] = {"reason": "", "note": text}
        st["decisions"].append({"text": text, "by": rec["by"],
                                "key_sha256": rec["key_sha256"], "utc": _utcnow()})
        self._recheck_gates()
        self._save()

    # ---------- 実行(本番入口と模擬入口を分離) ----------

    def run_task(self, stage_id: str, task_id: str, cmd: list[str]) -> dict:
        """本番 worker 実行の唯一の入口。許可前は**コマンド内容に関係なく**拒否する
        (bash や env・絶対パス経由も起動しない。名称判定はしていない)。"""
        st = self.status()
        s = self.registry.settings
        if s.mock_only:
            raise Refused(f"レジストリが mock_only=true:本番 worker({stage_id}/{task_id})"
                          "の実行は不可(このリポジトリでは本番経路を使えない)")
        if not s.allow_real_run:
            raise Refused("本番 worker を拒否:設定 allow_real_run=false"
                          "(人間が有効化するまでコマンドを起動しない)")
        if not st.get("start_granted"):
            raise Refused("本番 worker を拒否:人間の開始許可(grant-start)前。"
                          "AI 単独ではコマンドを起動できない")
        return self._execute(stage_id, task_id, cmd, mode="production")

    def run_mock(self, stage_id: str, task_id: str, cmd: list[str]) -> dict:
        """模擬テスト実行の状態機械テスト専用入口。本番レジストリ(mock_only=false)
        では常に拒否され、本番許可の回避経路にならない(試験実測)。"""
        s = self.registry.settings
        if not s.mock_only:
            raise Refused("mock 実行を拒否:本番レジストリ(mock_only=false)では mock を"
                          "実行しない(mock を許可回避に使わない)")
        return self._execute(stage_id, task_id, cmd, mode="mock")

    def restore(self, stage_id: str) -> dict:
        """last_verified_commit へ戻し、内容ハッシュとゲート結果の一致を確認する。

        復旧点はゲート合格時のコミット(`git add -A`)で作られるため、その段階の
        実装変更を必ず含む(verified_diff に変更ファイル一覧を記録済み)。
        """
        st = self.status()
        stage = st["stages"].get(stage_id)
        if stage is None or not stage["last_verified_commit"]:
            raise Refused(f"段階 {stage_id} に復旧点(last_verified_commit)が無い")
        want = stage["last_verified_commit"]
        self._git("reset", "--hard", want)
        dirty = self._git("status", "--porcelain")
        tree_now = self._git("rev-parse", "HEAD^{tree}")
        ok = (dirty == "") and (tree_now == stage.get("verified_tree", tree_now))
        overall = self._run_gate(stage)
        expected = stage.get("gate_expected", overall)
        ok = ok and overall == expected
        return {"stage": stage_id, "restored_commit": want, "clean": dirty == "",
                "tree": tree_now, "gate_overall": overall, "ok": ok}

    def export_prd(self, stage_id: str) -> Path:
        st = self.status()
        stage = st["stages"].get(stage_id)
        if stage is None:
            raise Refused(f"段階 {stage_id} が無い")
        out = self.repo / "results" / "loop" / f"prd-{stage_id.lower()}.json"
        return sync.export_prd({"title": stage["title"], "tasks": stage["tasks"]}, out)

    # ---------- 内部 ----------

    def _execute(self, stage_id: str, task_id: str, cmd: list[str], *,
                 mode: str) -> dict:
        st = self.status()
        settings = self.registry.settings
        if st["stopped"]["reason"]:
            raise Refused(f"ループは停止中({st['stopped']['reason']}):実行不可・自動再開しない")
        stage = st["stages"].get(stage_id)
        if stage is None:
            raise Refused(f"段階 {stage_id} はレジストリに無い")
        if stage["status"] == "blocked":
            raise Refused(f"段階 {stage_id} は blocked:{stage['reason']}")
        if stage["status"] == "pass":
            raise Refused(f"段階 {stage_id} は pass 済み(重複実行防止)")
        unmet = [d for d in stage["depends_on"]
                 if st["stages"].get(d, {}).get("status") != "pass"]
        if unmet:
            raise Refused(f"段階 {stage_id} の依存が未 pass:{', '.join(unmet)}"
                          "(依存段階を飛ばして実行できない)")
        dirty = self._git("status", "--porcelain")
        if dirty:
            raise Refused("作業ツリーがクリーンでない(先にコミット/掃除して再実行):"
                          f"{dirty.splitlines()[:5]}")
        task = next((t for t in stage["tasks"] if t["id"] == task_id), None)
        if task is None:
            raise Refused(f"タスク {task_id} は {stage_id} に無い")
        if task["status"] == "pass":
            raise Refused(f"{task_id} は pass 済み(重複実行防止)")

        # RW は列挙先のみ(絶対パスはそのまま、相対は repo 配下)。それ以外は読み取り専用。
        rw_dirs = [p if p.startswith("/") else str(self.repo / p)
                   for p in settings.worker_rw_dirs]
        # 信頼領域: criteria(承認原本)はディレクトリごと RO 上書き。テスト・ハーネスの
        # 既存ファイルは個別に RO ピン(マウント点なので削除も置換も不可)。新規ファイルは
        # RW 領域に作れる=「新規テストは許可・既存の信頼検証を壊して pass を作れない」
        ro_files: list[str] = []
        tests_root = self.repo / "programs" / "tests"
        crit = tests_root / "criteria"
        if crit.is_dir():
            ro_files.append(str(crit))
        ro_files += sorted(str(p) for p in tests_root.rglob("*")
                           if p.is_file() and "__pycache__" not in p.parts
                           and "criteria" not in p.parts)
        pre_commit = self._git("rev-parse", "HEAD")
        # worker は bwrap 隔離(強制)。鍵ディレクトリは tmpfs マスク。環境変数は許可リストのみ
        res = execute.run_worker(cmd, cwd=str(self.repo), settings=settings,
                                 rw_dirs=rw_dirs, ro_files=ro_files,
                                 mask_dirs=[str(self.human_key.parent)])
        st["counters"]["iterations"] += 1
        metric = decision.parse_metric(res.stdout)
        gate_overall = ""
        if (res.exit_code == decision.AWAITING_HUMAN_EXIT):
            reason = self._on_fail(st, stage, task, res, improved_flag=False)
            final = "awaiting_human"
        elif res.timed_out or (res.exit_code != 0):
            reason = self._on_fail(st, stage, task, res,
                                   improved_flag=decision.improved(
                                       task["best_metric"], metric, settings.eps))
            final = "fail"
        else:
            gate_overall = self._run_gate(stage)
            if gate_overall in ("pass", "pass_with_skips"):
                final = self._on_pass(stage_id, task, metric, settings, gate_overall)
                reason = ""
            else:
                reason = self._on_fail(st, stage, task, res,
                                       improved_flag=decision.improved(
                                           task["best_metric"], metric, settings.eps))
                final = "fail"
        if not reason and self._all_pass(st):
            st["stopped"] = {"reason": "completed",
                             "note": "全段階 pass(ループ完走)"}
            reason = "completed"
        elif not reason and st["counters"]["iterations"] >= settings.max_iterations:
            st["stopped"] = {"reason": "budget_exhausted",
                             "note": f"全体反復上限 {settings.max_iterations} 到達"}
            reason = "budget_exhausted"
        self._save()
        record = {"stage": stage_id, "task": task_id, "mode": mode, "status": final,
                  "exit_code": res.exit_code, "timed_out": res.timed_out,
                  "metric": metric, "gate_overall": gate_overall,
                  "stop_reason": reason, "stdout": res.stdout,
                  "stderr": res.stderr, "commit": pre_commit}
        record["log_dir"] = str(self._persist_run(stage_id, task_id, cmd, res, record))
        return record

    def _save(self) -> None:
        state_mod.save(self.state_path, self._state)

    def _git(self, *args: str) -> str:
        p = subprocess.run(["git", *args], cwd=self.repo, capture_output=True,
                           text=True)
        if p.returncode != 0:
            raise RuntimeError(f"git {' '.join(args)} 失敗: {p.stderr.strip()}")
        return p.stdout.strip()

    def _gate_reason(self, sd) -> str:
        """criteria 未承認・データ不足を blocked 理由として返す(空=問題なし)。"""
        for f in sd.criteria_files:
            p = self.repo / f
            data = self._vr.tomllib.loads(p.read_text(encoding="utf-8"))
            if data.get("status") != "approved":
                return f"criteria 未承認({Path(f).name})"
            ap = data.get("approval")
            if not isinstance(ap, dict) or any(
                    not ap.get(k) for k in ("approved_by", "approved_utc", "basis",
                                            "content_sha256")):
                return f"criteria 承認メタ不完全({Path(f).name})"
            if str(ap["content_sha256"]) != self._vr.criteria_content_hash(p):
                return f"criteria ハッシュ不一致({Path(f).name})"
        if not sd.data_ready:
            return "必要データ不足"
        return ""

    def _recheck_gates(self) -> None:
        st = self._state
        for sid in st["stages"]:
            sd = self.registry.stages[sid]
            reason = self._gate_reason(sd)
            stage = st["stages"][sid]
            if stage["status"] == "blocked" and not reason:
                deps_ok = all(st["stages"][d]["status"] == "pass"
                              for d in stage["depends_on"])
                stage["status"] = "in_progress" if deps_ok else "planned"
                stage["reason"] = ""

    def _run_gate(self, stage: dict) -> str:
        # ゲートコマンドはリポジトリ相対(cwd=repo で実行)。慣例による追加解決はしない
        gate_cmd = list(stage["gate_cmd"])
        # ゲート(検証経路)は信頼側のホスト実行。worker と違い bwrap で包まない
        res = execute.run_gate(gate_cmd, cwd=str(self.repo),
                               settings=self.registry.settings,
                               extra_env=dict(self.gate_env))
        if res.exit_code != 0 or res.timed_out:
            return "fail"
        run_dir = (res.stdout or "").strip().splitlines()[-1] if res.stdout.strip() else ""
        run_json = Path(run_dir) / "run.json"
        try:
            return str(json.loads(run_json.read_text(encoding="utf-8"))["overall"])
        except Exception:
            return "fail"

    def _on_fail(self, st: dict, stage: dict, task: dict, res, *,
                 improved_flag: bool) -> str:
        s = self.registry.settings
        task["attempts"] += 1
        task["last_exit"] = res.exit_code
        sig = decision.signature("TIMEOUT" if res.timed_out else res.exit_code,
                                 res.stdout, res.stderr)
        task["fail_streak"] += 1
        if sig == task["last_signature"]:
            task["identical_streak"] += 1
        else:
            task["identical_streak"] = 1
        task["last_signature"] = sig
        task["timeout_streak"] = task["timeout_streak"] + 1 if res.timed_out else 0
        task["no_progress_streak"] = 0 if improved_flag else \
            task["no_progress_streak"] + 1
        task["status"] = "awaiting_human" if res.exit_code == \
            decision.AWAITING_HUMAN_EXIT else "fail"
        if task["status"] == "awaiting_human":
            st["stopped"] = {"reason": "awaiting_human",
                             "note": "worker が人間判断を要求(exit 125)。自動再開しない"}
            return "awaiting_human"
        if task["identical_streak"] >= s.identical_sig_limit:
            st["stopped"] = {"reason": "identical_failure",
                             "note": f"同一失敗シグネチャ {sig} が連続 "
                                    f"{task['identical_streak']} 回"}
            return "identical_failure"
        if task["timeout_streak"] >= s.max_consecutive_failures:
            st["stopped"] = {"reason": "timeout",
                             "note": f"経過時間上限が連続 {task['timeout_streak']} 回"}
            return "timeout"
        if task["fail_streak"] >= s.max_consecutive_failures:
            st["stopped"] = {"reason": "consecutive_failures",
                             "note": f"連続失敗 {task['fail_streak']} 回"}
            return "consecutive_failures"
        if task["no_progress_streak"] >= s.no_progress_window:
            st["stopped"] = {"reason": "no_progress",
                             "note": f"改善なしが連続 {task['no_progress_streak']} 回"}
            return "no_progress"
        return ""

    def _on_pass(self, stage_id: str, task: dict, metric, settings,
                 gate_overall: str) -> str:
        st = self._state
        stage = st["stages"][stage_id]
        task["status"] = "pass"
        task["attempts"] += 1
        if decision.improved(task["best_metric"], metric, settings.eps):
            task["best_metric"] = metric if metric is not None \
                else task["best_metric"]
            task["no_progress_streak"] = 0
        tasks_md = self.repo / "openspec" / "changes" / stage["change"] / "tasks.md"
        sync.check_task(tasks_md, task["id"])
        # 復旧点が実装を必ず含むよう、チェック反転と実装変更を同一コミットにする
        # (編集は host 側の loopctl が行う。worker は RW 領域のファイルしか変更できない)
        self._git("add", "-A")
        self._git("commit", "-qm", f"loopctl: {stage['change']}/{task['id']} verified")
        commit = self._git("rev-parse", "HEAD")
        stage["last_verified_commit"] = commit
        stage["verified_tree"] = self._git("rev-parse", "HEAD^{tree}")
        stage["verified_diff"] = self._git("show", "--stat", "HEAD")
        stage["gate_expected"] = gate_overall
        if all(t["status"] == "pass" for t in stage["tasks"]):
            if self._gate_reason(self.registry.stages[stage_id]):
                return "blocked"
            stage["status"] = "pass"
            for sid, other in st["stages"].items():
                if other["status"] == "planned" and all(
                        st["stages"][d]["status"] == "pass"
                        for d in other["depends_on"]):
                    other["status"] = "in_progress"
        return "pass"

    def _all_pass(self, st: dict) -> bool:
        return all(s["status"] == "pass" for s in st["stages"].values())

    def _persist_run(self, stage_id: str, task_id: str, cmd: list[str], res,
                     record: dict) -> Path:
        """実行1件ぶんを results/loop/<UTC>/ に保存し summary.md へ行を追加する。

        保存内容: 実行コマンド・終了コード・stdout/stderr・判定 JSON・状態スナップショット。
        (human secret は状態に持たせないため、この保存物にも平文鍵は現れない)
        """
        stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ%f")
        d = self.repo / "results" / "loop" / stamp
        d.mkdir(parents=True, exist_ok=True)
        (d / "command.txt").write_text(" ".join(cmd) + "\n", encoding="utf-8")
        (d / "exit_code.txt").write_text(f"{res.exit_code}\n", encoding="utf-8")
        (d / "stdout.log").write_text(res.stdout or "", encoding="utf-8")
        (d / "stderr.log").write_text(res.stderr or "", encoding="utf-8")
        (d / "decision.json").write_text(
            json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        (d / "state.json").write_text(
            json.dumps(self._state, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
        summary = self.repo / "results" / "loop" / "summary.md"
        if not summary.exists():
            summary.parent.mkdir(parents=True, exist_ok=True)
            summary.write_text("# loop 実行ログ\n\n"
                               "| utc | mode | stage/task | status | stop_reason |\n"
                               "|---|---|---|---|---|\n", encoding="utf-8")
        with summary.open("a", encoding="utf-8") as f:
            f.write(f"| {stamp} | {record['mode']} | {stage_id}/{task_id} "
                    f"| {record['status']} | {record['stop_reason']} |\n")
        return d


def main(argv: list[str] | None = None) -> int:
    """CLI 入口。状態は --state の JSON、段階定義は --stages の TOML(正本は repo の tasks.md)。

    実行入口は 2 系統を明確に区別する: `run`(本番 worker。許可ゲート付き)/
    `mock`(状態機械の試験用のみ。本番レジストリでは拒否)。
    人間操作(human / grant-start)の secret はコマンド引数に残さない
    (--secret-env で名前の指定された環境変数から読む。既定 RANS_HUMAN_KEY)。
    """
    import argparse
    ap = argparse.ArgumentParser(prog="loopctl",
                                 description="自律ループオーケストレーター(設計: "
                                             "openspec/changes/autonomous-loop-core/design.md)")
    ap.add_argument("--repo", required=True, help="対象リポジトリ(作業ツリー)")
    ap.add_argument("--stages", required=True, help="段階レジストリ stages.toml")
    ap.add_argument("--state", required=True, help="ループ状態 JSON")
    ap.add_argument("--human-key",
                    default=str(Path.home() / ".config" / "rans" / "human.key"),
                    help="人間用鍵ファイル(secret= / by= 行。リポジトリ外)")
    ap.add_argument("--secret-env", default="RANS_HUMAN_KEY",
                    help="人間 secret を読む環境変数名(既定 RANS_HUMAN_KEY)")
    sub = ap.add_subparsers(dest="command", required=True)
    sub.add_parser("init", help="状態をレジストリから初期化")
    sub.add_parser("status", help="現在の状態を JSON で表示")
    sub.add_parser("next", help="次に実行すべきタスク(無ければ null)")
    p_run = sub.add_parser("run", help="本番 worker を実行(許可ゲート付き)")
    p_run.add_argument("stage")
    p_run.add_argument("task")
    p_run.add_argument("cmd", nargs=argparse.REMAINDER,
                       help="-- のあとに worker コマンド")
    p_m = sub.add_parser("mock", help="模擬実行(状態機械の試験専用。本番では拒否)")
    p_m.add_argument("stage")
    p_m.add_argument("task")
    p_m.add_argument("cmd", nargs=argparse.REMAINDER,
                     help="-- のあとに試験コマンド(bash など)")
    p_res = sub.add_parser("restore", help="last_verified_commit へ復旧")
    p_res.add_argument("stage")
    p_h = sub.add_parser("human", help="人間判断を記録して awaiting_human を解除"
                                       "(secret 照合。AI は代行不可)")
    p_h.add_argument("--decision", required=True)
    p_g = sub.add_parser("grant-start", help="人間の開始許可(start_granted・1 回のみ)")
    p_g.add_argument("--confirm", action="store_true", required=True,
                     help="人間が自分の鍵で開始を許可したことの明示確認")
    p_x = sub.add_parser("export-prd", help="段階を ralph 用 prd.json へエクスポート")
    p_x.add_argument("stage")
    a = ap.parse_args(argv)
    reg = load_registry(Path(a.stages))
    loop = Loop(reg, Path(a.repo), Path(a.state), Path(a.human_key).expanduser())
    try:
        secret = os.environ.get(a.secret_env, "")
        if a.command == "init":
            loop.init()
            out: object = {"ok": True, "state": str(a.state)}
        elif a.command == "status":
            out = loop.status()
        elif a.command == "next":
            out = loop.next_task()
        elif a.command in ("run", "mock"):
            cmd = list(a.cmd)
            if cmd and cmd[0] == "--":
                cmd = cmd[1:]
            if not cmd:
                raise Refused("worker コマンドが空(-- のあとに命令)")
            out = (loop.run_task(a.stage, a.task, cmd) if a.command == "run"
                   else loop.run_mock(a.stage, a.task, cmd))
        elif a.command == "restore":
            out = loop.restore(a.stage)
        elif a.command == "human":
            loop.human_decision(a.decision, secret=secret)
            out = {"ok": True, "decisions": loop.status()["decisions"]}
        elif a.command == "grant-start":
            out = loop.grant_start(secret)
        elif a.command == "export-prd":
            out = {"ok": True, "prd": str(loop.export_prd(a.stage))}
        else:  # pragma: no cover - argparse が弾く
            raise Refused(f"不明なサブコマンド: {a.command}")
    except Refused as e:
        print(json.dumps({"ok": False, "refused": str(e)}, ensure_ascii=False))
        return 1
    print(json.dumps(out, ensure_ascii=False, indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
