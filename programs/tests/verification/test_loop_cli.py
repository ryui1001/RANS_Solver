"""loopctl の CLI 経路・実 worker 起動ガード・prd 変換・Git 復旧の検査。

状態機械の試験(test_loop_state/test_loop_decision)と同じ一時リポジトリ方式。
ralph-tui は `--version` 表示のみで実行開始(ralph-tui run)はしない(人間の許可待ち)。
"""
from __future__ import annotations

import json
import subprocess
from dataclasses import replace
from pathlib import Path

import pytest

from autonomy import loopctl
from autonomy.registry import Registry, load_registry

STAGES = """\
[settings]
max_consecutive_failures = 3
identical_sig_limit = 3
no_progress_window = 3
eps = 0.1
max_iterations = 8
per_task_timeout_s = 10.0
gate_timeout_s = 10.0
rlimit_cpu_s = 30
rlimit_as_mb = 2048
rlimit_fsize_mb = 64
use_bwrap = false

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
mode="$(cat "$(dirname "$0")/gate_mode")"
printf '{"overall": "%s"}\\n' "$mode" > "$d/run.json"
echo "$d"
"""


def fixture(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    d = repo / "openspec" / "changes" / "chg-s1"
    d.mkdir(parents=True)
    (d / "tasks.md").write_text("# tasks\n- [ ] S1-T1: alpha\n", encoding="utf-8")
    (repo / "gate.sh").write_text(GATE_SH, encoding="utf-8")
    (repo / "gate.sh").chmod(0o755)
    (repo / "gate_mode").write_text("pass", encoding="utf-8")
    (repo / "stages.toml").write_text(STAGES, encoding="utf-8")
    # 実リポジトリと同じく results/ を Git不入りにしないと status が dirty になる
    (repo / ".gitignore").write_text("results/\n", encoding="utf-8")
    for args in (["init", "-q", str(repo)],
                 ["-C", str(repo), "config", "user.email", "t@example.invalid"],
                 ["-C", str(repo), "config", "user.name", "test"],
                 ["-C", str(repo), "add", "-A"],
                 ["-C", str(repo), "commit", "-qm", "init"]):
        subprocess.run(["git", *args], check=True)
    return repo


def test_real_worker_refused_until_allow_real_run(tmp_path: Path) -> None:
    repo = fixture(tmp_path)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json")
    loop.init()
    with pytest.raises(loopctl.Refused):
        loop.run_task("S1", "S1-T1", ["ralph-tui", "--version"])
    assert loop.status()["stages"]["S1"]["tasks"][0]["attempts"] == 0  # 実行されていない
    reg2 = Registry(settings=replace(reg.settings, allow_real_run=True),
                    stages=reg.stages)
    loop2 = loopctl.Loop(reg2, repo, tmp_path / "state.json")
    rec = loop2.run_task("S1", "S1-T1", ["ralph-tui", "--version"])
    assert rec["status"] == "pass"
    assert "ralph-tui" in rec["stdout"]


def test_export_prd_ralph_schema(tmp_path: Path) -> None:
    repo = fixture(tmp_path)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json")
    loop.init()
    loop.run_task("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    out = loop.export_prd("S1")
    assert out == repo / "results" / "loop" / "prd-s1.json"
    prd = json.loads(out.read_text(encoding="utf-8"))
    assert set(prd) == {"name", "userStories"}
    story = prd["userStories"][0]
    assert story["id"] == "S1-T1" and story["title"] == "alpha"
    assert story["passes"] is True
    assert isinstance(story["acceptanceCriteria"], list)
    assert isinstance(story["priority"], int) and isinstance(story["dependsOn"], list)


def test_run_log_saved_and_restore_restores_content_and_gate(tmp_path: Path) -> None:
    repo = fixture(tmp_path)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json")
    loop.init()
    rec = loop.run_task("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    log = Path(rec["log_dir"])
    assert (log / "command.txt").read_text(encoding="utf-8").strip() == "bash -c echo 1.0"
    assert (log / "stdout.log").read_text(encoding="utf-8") == "1.0\n"
    assert (log / "decision.json").exists() and (log / "state.json").exists()
    assert "S1/S1-T1" in (repo / "results" / "loop" / "summary.md").read_text(
        encoding="utf-8")
    verified = loop.status()["stages"]["S1"]["last_verified_commit"]
    # 失敗変更をコミットして壊した状態から復旧する
    victim = repo / "openspec" / "changes" / "chg-s1" / "tasks.md"
    victim.write_text("# tasks\n- [ ] S1-T1: alpha\n# 壊れた追記\n", encoding="utf-8")
    subprocess.run(["git", "-C", str(repo), "commit", "-aqm", "壊した変更"], check=True)
    r = loop.restore("S1")
    assert r["ok"] is True and r["clean"]
    assert r["restored_commit"] == verified
    assert r["tree"] == loop.status()["stages"]["S1"]["verified_tree"]
    assert r["gate_overall"] == "pass"
    assert "壊れた追記" not in victim.read_text(encoding="utf-8")
    with pytest.raises(loopctl.Refused):
        loop.restore("S9")  # 存在しない段階は復旧不可


def test_cli_end_to_end_through_wrapper(tmp_path: Path) -> None:
    repo = fixture(tmp_path)
    ctl = Path(__file__).resolve().parents[2] / "tools" / "scripts" / "loop_ctl.sh"
    base = ["bash", str(ctl), "--repo", str(repo),
            "--stages", str(repo / "stages.toml"), "--state", str(tmp_path / "s.json")]

    def cli(*args: str) -> tuple[int, object]:
        p = subprocess.run([*base, *args], capture_output=True, text=True)
        try:
            return p.returncode, json.loads(p.stdout)
        except json.JSONDecodeError:
            raise AssertionError(f"JSON でない出力: {p.stdout!r} {p.stderr!r}")

    rc, out = cli("init")
    assert rc == 0 and out["ok"] is True
    rc, out = cli("next")
    assert rc == 0 and out["stage"] == "S1" and out["id"] == "S1-T1"
    rc, out = cli("run", "S1", "S1-T1", "--", "bash", "-c", "echo 1.0")
    assert rc == 0 and out["status"] == "pass" and out["gate_overall"] == "pass"
    # pass 済みは重複実行を拒否(exit 1)+理由が残る(完走停止のため自動再開もしない)
    rc, out = cli("run", "S1", "S1-T1", "--", "bash", "-c", "echo 9.9")
    assert rc == 1 and out["ok"] is False and "停止中" in out["refused"]
    rc, out = cli("status")
    assert out["stopped"]["reason"] == "completed"
