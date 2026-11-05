"""停止条件(連続失敗・同一失敗・進展なし・時間超過・反復上限)と再開の検査。

状態機械の模擬試験(実モデル・ralph 経路ではない)。全て tmp の一時リポジトリ。
worker は bwrap 隔離(bwrap 内で bash を実行)。判定ロジックだけを観測する。
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from autonomy import loopctl
from autonomy.registry import load_registry

TOML = """\
[settings]
max_consecutive_failures = {mc}
identical_sig_limit = {il}
no_progress_window = {wp}
eps = 0.1
max_iterations = {mi}
per_task_timeout_s = {to}
rlimit_cpu_s = 30
rlimit_as_mb = 2048
rlimit_fsize_mb = 64
worker_rw_dirs = []
mock_only = true

[[stage]]
id = "S1"
title = "段階1"
depends_on = []
criteria_files = []
data_ready = true
change = "chg-s1"
gate_cmd = ["bash", "gate.sh"]
"""

GATE_SH = """\
#!/usr/bin/env bash
set -euo pipefail
d="$(mktemp -d)"
mode="$(cat "$GATE_MODE_FILE")"
printf '{"overall": "%s"}\\n' "$mode" > "$d/run.json"
echo "$d"
"""


def make_decision_loop(tmp_path: Path, **over) -> loopctl.Loop:
    repo = tmp_path / "repo"
    d = repo / "openspec" / "changes" / "chg-s1"
    d.mkdir(parents=True)
    (d / "tasks.md").write_text("# tasks\n- [ ] S1-T1: work\n", encoding="utf-8")
    # 実行ログ(results/loop)は Git 不入り(クリーン判定の前提)
    (repo / ".gitignore").write_text("results/\n", encoding="utf-8")
    gate = repo / "gate.sh"
    gate.write_text(GATE_SH, encoding="utf-8")
    gate.chmod(0o755)
    (tmp_path / "gate_mode").write_text("pass", encoding="utf-8")
    (tmp_path / "keys").mkdir()
    (tmp_path / "keys" / "human.key").write_text(
        "secret=unused-in-this-file\nby=tester\n", encoding="utf-8")
    settings = dict(mc=3, il=3, wp=3, mi=8, to=10.0)
    settings.update(over)
    (repo / "stages.toml").write_text(TOML.format(**settings), encoding="utf-8")
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.email", "t@example.invalid"],
                   check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.name", "test"], check=True)
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-qm", "init"], check=True)
    reg = load_registry(repo / "stages.toml")
    return loopctl.Loop(reg, repo, tmp_path / "state.json", tmp_path / "keys" / "human.key",
                        gate_env={"GATE_MODE_FILE": str(tmp_path / "gate_mode")})


def test_consecutive_failures_stop(tmp_path: Path) -> None:
    loop = make_decision_loop(tmp_path, mc=2, il=4)
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo err-A; exit 1"])
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo err-B; exit 1"])
    assert rec["stop_reason"] == "consecutive_failures"
    # 停止後は次タスク選択も実行も不可(自動再開なし)
    assert loop.next_task() is None
    with pytest.raises(loopctl.Refused):
        loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])


def test_identical_failure_signature_stop(tmp_path: Path) -> None:
    loop = make_decision_loop(tmp_path, mc=3, il=2)
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo same-error; exit 1"])
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo same-error; exit 1"])
    assert rec["stop_reason"] == "identical_failure"


def test_timeout_stop(tmp_path: Path) -> None:
    loop = make_decision_loop(tmp_path, mc=2, il=5, to=1.0)
    loop.init()
    rec1 = loop.run_mock("S1", "S1-T1", ["bash", "-c", "sleep 30"])
    assert rec1["timed_out"] is True and rec1["status"] == "fail"
    rec2 = loop.run_mock("S1", "S1-T1", ["bash", "-c", "sleep 30"])
    assert rec2["stop_reason"] == "timeout"


def test_no_progress_stop_on_repeated_attempts(tmp_path: Path) -> None:
    loop = make_decision_loop(tmp_path, mc=5, il=5, wp=2)
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo e1; exit 1"])
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo e2; exit 1"])
    assert rec["stop_reason"] == "no_progress"


def test_budget_exhausted_stop(tmp_path: Path) -> None:
    loop = make_decision_loop(tmp_path, mc=5, il=5, wp=5, mi=2)
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo e1; exit 1"])
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo e2; exit 1"])
    assert rec["stop_reason"] == "budget_exhausted"


def test_fail_then_fix_then_pass_records_attempts(tmp_path: Path) -> None:
    """原因調査→修正→再検証の模擬: gate=fail → 修正(gate=pass)で pass、試行 2 回。"""
    loop = make_decision_loop(tmp_path, mc=3, il=3)
    loop.init()
    (tmp_path / "gate_mode").write_text("fail", encoding="utf-8")
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 3.0"])
    assert rec["status"] == "fail" and rec["gate_overall"] == "fail"
    (tmp_path / "gate_mode").write_text("pass", encoding="utf-8")
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 2.0"])
    assert rec["status"] == "pass"
    t = loop.status()["stages"]["S1"]["tasks"][0]
    assert t["attempts"] == 2 and t["best_metric"] == 2.0
    # 停止なし。状態は次段階なしで completed になる(唯一段階の全タスク pass)
    assert loop.status()["stopped"]["reason"] == "completed"


def test_resume_from_state_file_refuses_passed_task(tmp_path: Path) -> None:
    """中断→再開: state.json を再読込みした新しい Loop でも重複実行しない。"""
    loop = make_decision_loop(tmp_path, mc=3, il=3)
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    reg2 = load_registry(tmp_path / "repo" / "stages.toml")
    loop2 = loopctl.Loop(reg2, tmp_path / "repo", tmp_path / "state.json",
                         tmp_path / "keys" / "human.key",
                         gate_env={"GATE_MODE_FILE": str(tmp_path / "gate_mode")})
    with pytest.raises(loopctl.Refused):
        loop2.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    assert loop2.next_task() is None  # 全段階 pass で completed(再開しても進行しない)
