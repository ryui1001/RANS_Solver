"""loopctl 状態機械のコア(レジストリ→状態→次タスク選択→人間判断)の検査。

決定的: 全て tmp_path の一時リポジトリ+bash ワーカー(bwrap 隔離は常に有効)。
Strata/ralph は使わない。試験用レジストリは mock_only=true(本番 run は別試験で検証)。
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from autonomy import loopctl
from autonomy.registry import load_registry

STAGES_TOML = """\
[settings]
max_consecutive_failures = 2
identical_sig_limit = 2
no_progress_window = 2
eps = 0.1
max_iterations = 6
per_task_timeout_s = 5.0
rlimit_cpu_s = 30
rlimit_as_mb = 2048
rlimit_fsize_mb = 64
worker_rw_dirs = []
mock_only = true

[[stage]]
id = "S1"
title = "第一段階(試験)"
depends_on = []
criteria_files = []
data_ready = true
change = "chg-s1"
gate_cmd = ["bash", "gate.sh"]

[[stage]]
id = "S2"
title = "第二段階(試験・S1 依存)"
depends_on = ["S1"]
criteria_files = []
data_ready = true
change = "chg-s2"
gate_cmd = ["bash", "gate.sh"]

[[stage]]
id = "S9"
title = "第三段階(試験)"
depends_on = []
criteria_files = []
data_ready = true
change = "chg-s9"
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

SECRET = "s3cr3t"  # 試験専用ダミー鍵(本番鍵は ~/.config/rans/human.key)


def fixture_repo(tmp_path: Path, *, gated: bool = False) -> Path:
    """一時リポジトリ: openspec 風 tasks + gate 固定スクリプト + git + 人間鍵。"""
    repo = tmp_path / "repo"
    (repo / "openspec" / "changes").mkdir(parents=True)
    # 実行ログ(results/loop)は実リポジトリと同じく Git 不入り(クリーン判定の前提)
    (repo / ".gitignore").write_text("results/\n", encoding="utf-8")
    (repo / "stages.toml").write_text(STAGES_TOML, encoding="utf-8")
    for cid, tasks in (
        ("chg-s1", ["S1-T1: alpha", "S1-T2: beta"]),
        ("chg-s2", ["S2-T1: gamma"]),
        ("chg-s9", ["S9-T1: delta"]),
    ):
        d = repo / "openspec" / "changes" / cid
        d.mkdir()
        body = "# tasks\n" + "\n".join(f"- [ ] {t}" for t in tasks) + "\n"
        (d / "tasks.md").write_text(body, encoding="utf-8")
    gate = repo / "gate.sh"
    gate.write_text(GATE_SH, encoding="utf-8")
    gate.chmod(0o755)
    (tmp_path / "gate_mode").write_text("pass", encoding="utf-8")
    if gated:
        c = repo / "criteria"
        c.mkdir()
        (c / "x.toml").write_text(
            'schema_version = 1\nstatus = "draft"\ndataset = "x"\n', encoding="utf-8")
    keys = tmp_path / "keys"
    keys.mkdir()
    (keys / "human.key").write_text(f"secret={SECRET}\nby=tester\n", encoding="utf-8")
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.email", "t@example.invalid"],
                   check=True)
    subprocess.run(["git", "-C", str(repo), "config", "user.name", "test"], check=True)
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-qm", "init"], check=True)
    return repo


def make_loop(tmp_path: Path, *, gated: bool = False) -> loopctl.Loop:
    repo = fixture_repo(tmp_path, gated=gated)
    reg = load_registry(repo / "stages.toml")
    if gated:
        reg.stages["S2"].criteria_files = ("criteria/x.toml",)
    return loopctl.Loop(reg, repo, tmp_path / "state.json",
                        tmp_path / "keys" / "human.key",
                        gate_env={"GATE_MODE_FILE": str(tmp_path / "gate_mode")})


def fresh_loop(tmp_path: Path) -> loopctl.Loop:
    """state.json を再読込みした新しい Loop(中断後の再開の再現)。"""
    reg = load_registry(tmp_path / "repo" / "stages.toml")
    return loopctl.Loop(reg, tmp_path / "repo", tmp_path / "state.json",
                        tmp_path / "keys" / "human.key",
                        gate_env={"GATE_MODE_FILE": str(tmp_path / "gate_mode")})


def test_init_creates_state_from_registry(tmp_path: Path) -> None:
    loop = make_loop(tmp_path)
    loop.init()
    state = json.loads((tmp_path / "state.json").read_text(encoding="utf-8"))
    assert state["schema_version"] == 1
    assert state["start_granted"] is False  # 開始許可は人間操作まで必ず false
    assert set(state["stages"]) == {"S1", "S2", "S9"}
    assert state["stages"]["S1"]["tasks"][0]["id"] == "S1-T1"
    assert state["stages"]["S1"]["status"] == "in_progress"  # 依存なしで着手可能
    assert state["stages"]["S2"]["status"] == "planned"      # S1 未完で未着手


def test_mock_registry_refuses_production_run(tmp_path: Path) -> None:
    """regression: mock_only=true の試験レジストリでは本番 run は使えない
    (mock 入口を本番許可の回避経路にしない=双方向の分離)。"""
    loop = make_loop(tmp_path)
    loop.init()
    with pytest.raises(loopctl.Refused) as e:
        loop.run_task("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    assert "mock_only" in str(e.value)
    assert loop.status()["stages"]["S1"]["tasks"][0]["attempts"] == 0


def test_next_selects_in_order_and_pass_moves_to_next_stage(tmp_path: Path) -> None:
    loop = make_loop(tmp_path)
    loop.init()
    t = loop.next_task()
    assert t is not None and t["stage"] == "S1" and t["id"] == "S1-T1"
    (tmp_path / "gate_mode").write_text("pass", encoding="utf-8")
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    assert rec["status"] == "pass" and rec["mode"] == "mock"
    loop.run_mock("S1", "S1-T2", ["bash", "-c", "echo 1.0"])
    st = loop.status()
    assert st["stages"]["S1"]["status"] == "pass"
    t = loop.next_task()
    assert t is not None and t["stage"] == "S2"  # 段階移行(依存 S1 pass で S2 着手可)


def test_run_refuses_when_dependency_stage_not_passed(tmp_path: Path) -> None:
    """regression: 依存(S1)が未 pass の段階(planned)は実行を拒否(レビュー指摘)。"""
    loop = make_loop(tmp_path)
    loop.init()
    with pytest.raises(loopctl.Refused) as e:
        loop.run_mock("S2", "S2-T1", ["bash", "-c", "echo 1.0"])
    assert "依存" in str(e.value) and "S1" in str(e.value)
    # 拒否された実行は試行としてカウントもログもされていない
    assert loop.status()["stages"]["S2"]["tasks"][0]["attempts"] == 0
    # 依存が pass すれば同じタスクが実行できる
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    loop.run_mock("S1", "S1-T2", ["bash", "-c", "echo 1.0"])
    rec = loop.run_mock("S2", "S2-T1", ["bash", "-c", "echo 2.0"])
    assert rec["status"] == "pass"


def test_run_refuses_when_worktree_not_clean(tmp_path: Path) -> None:
    """ regression: 作業ツリーが dirty な間は実行を拒否(復旧点の保証前提)。"""
    loop = make_loop(tmp_path)
    loop.init()
    (tmp_path / "repo" / "leftover.txt").write_text("dirty\n", encoding="utf-8")
    with pytest.raises(loopctl.Refused) as e:
        loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    assert "クリーン" in str(e.value)


def test_criteria_draft_blocks_stage_and_its_tasks(tmp_path: Path) -> None:
    loop = make_loop(tmp_path, gated=True)
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    loop.run_mock("S1", "S1-T2", ["bash", "-c", "echo 1.0"])
    st = loop.status()
    assert st["stages"]["S1"]["status"] == "pass"
    assert st["stages"]["S2"]["status"] == "blocked"
    assert "criteria" in st["stages"]["S2"]["reason"]
    # draft 段階のタスクは実行不可(合否判定に使えない段階を進められない)
    with pytest.raises(loopctl.Refused):
        loop.run_mock("S2", "S2-T1", ["bash", "-c", "echo 1.0"])
    # 非依存の他段階(S9)は選べる=独立作業を止めない
    t = loop.next_task()
    assert t is not None and t["stage"] == "S9"


def test_awaiting_human_stop_blocks_until_human_decision(tmp_path: Path) -> None:
    loop = make_loop(tmp_path)
    loop.init()
    rec = loop.run_mock("S9", "S9-T1", ["bash", "-c", "exit 125"])
    assert rec["status"] == "awaiting_human"
    assert loop.status()["stopped"]["reason"] == "awaiting_human"
    # 人間判断待ちからは自動再開しない(別段階でも実行拒否)
    with pytest.raises(loopctl.Refused):
        loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    assert loop.next_task() is None
    # wrong secret では解除できない(AI が推測で解除できない)
    with pytest.raises(loopctl.Refused):
        loop.human_decision("偽の解除試行", secret="wrong")
    assert loop.status()["stopped"]["reason"] == "awaiting_human"
    loop.human_decision("S9 は試験解除。続行可", secret=SECRET)
    st = loop.status()
    assert st["stopped"]["reason"] == ""
    assert st["decisions"][0]["by"] == "tester"
    assert len(st["decisions"][0]["key_sha256"]) == 64  # 鍵の指紋は残る
    assert SECRET not in (tmp_path / "state.json").read_text(encoding="utf-8")
    rec = loop.run_mock("S9", "S9-T1", ["bash", "-c", "echo 2.0"])
    assert rec["status"] == "pass"


def test_completed_and_refuse_rerun_of_passed_task(tmp_path: Path) -> None:
    loop = make_loop(tmp_path)
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    loop.run_mock("S1", "S1-T2", ["bash", "-c", "echo 1.0"])
    with pytest.raises(loopctl.Refused):  # 重複実行防止(pass 済み)
        loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 9.9"])
    loop.run_mock("S2", "S2-T1", ["bash", "-c", "echo 1.0"])
    loop.run_mock("S9", "S9-T1", ["bash", "-c", "echo 1.0"])
    st = loop.status()
    assert st["stopped"]["reason"] == "completed"
    assert loop.next_task() is None
