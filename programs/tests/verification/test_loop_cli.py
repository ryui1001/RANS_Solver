"""loopctl の CLI 経路・本番/模擬入口分離・開始許可ゲート・prd 変換・Git 復旧の検査。

状態機械の試験(test_loop_state/test_loop_decision)と同じ一時リポジトリ方式。
ralph-tui は `--version` 表示のみで実行開始(ralph-tui run)はしない(人間の許可待ち)。
本番 run も bwrap 隔離(bwrap 内で ralph-tui --version が成立する実測を含む)。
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
worker_rw_dirs = ["impl", "/tmp/opencode"]
allow_real_run = false
mock_only = {mock_only}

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

SECRET = "s3cr3t"  # 試験専用ダミー鍵


def fixture(tmp_path: Path, *, mock_only: bool = True) -> Path:
    repo = tmp_path / "repo"
    d = repo / "openspec" / "changes" / "chg-s1"
    d.mkdir(parents=True)
    (d / "tasks.md").write_text("# tasks\n- [ ] S1-T1: alpha\n", encoding="utf-8")
    (repo / "gate.sh").write_text(GATE_SH, encoding="utf-8")
    (repo / "gate.sh").chmod(0o755)
    (repo / "gate_mode").write_text("pass", encoding="utf-8")
    (repo / "stages.toml").write_text(
        STAGES.format(mock_only=str(mock_only).lower()), encoding="utf-8")
    (repo / "impl").mkdir()  # worker が書き込みできる実装領域(RW はここだけ)
    # 実リポジトリと同じく results/ を Git不入りにしないと status が dirty になる
    (repo / ".gitignore").write_text("results/\n", encoding="utf-8")
    (tmp_path / "keys").mkdir()
    (tmp_path / "keys" / "human.key").write_text(
        f"secret={SECRET}\nby=tester\n", encoding="utf-8")
    for args in (["init", "-q", str(repo)],
                 ["-C", str(repo), "config", "user.email", "t@example.invalid"],
                 ["-C", str(repo), "config", "user.name", "test"],
                 ["-C", str(repo), "add", "-A"],
                 ["-C", str(repo), "commit", "-qm", "init"]):
        subprocess.run(["git", *args], check=True)
    return repo


def test_production_entry_refused_until_grant(tmp_path: Path) -> None:
    """regression: 本番 run は**コマンド名に関係なく** allow_real_run+start_granted
    まで起動しない(bash/env/絶対パスも不可)。mock 入口も本番レジストリでは拒否。"""
    repo = fixture(tmp_path, mock_only=False)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json",
                        tmp_path / "keys" / "human.key")
    loop.init()
    # 本番レジストリでは mock 入口も拒否(mock を許可回避に使えない)
    with pytest.raises(loopctl.Refused) as e:
        loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    assert "mock" in str(e.value)
    # 名称非依存: bash / env / 絶対パス / ralph-tui すべて未許可では起動しない
    for cmd in (["bash", "-c", f"echo ran > {repo / 'impl' / 'marker'}"],
                ["/usr/bin/env", "bash", "-c", "echo 1.0"],
                ["env", "ralph-tui", "--version"],
                ["ralph-tui", "--version"]):
        with pytest.raises(loopctl.Refused):
            loop.run_task("S1", "S1-T1", cmd)
    assert not (repo / "impl" / "marker").exists()  # コマンドは一切実行されていない
    assert loop.status()["stages"]["S1"]["tasks"][0]["attempts"] == 0
    # allow_real_run=true でも開始許可(grant-start)前は拒否
    reg2 = Registry(settings=replace(reg.settings, allow_real_run=True),
                    stages=reg.stages)
    loop2 = loopctl.Loop(reg2, repo, tmp_path / "state.json",
                         tmp_path / "keys" / "human.key")
    with pytest.raises(loopctl.Refused) as e:
        loop2.run_task("S1", "S1-T1", ["ralph-tui", "--version"])
    assert "開始許可" in str(e.value)
    # 鍵がない/AI が知らないうちは許可できない。誤 secret も拒否
    with pytest.raises(loopctl.Refused):
        loop2.grant_start("wrong-secret")
    assert loop2.status()["start_granted"] is False
    # 人間が自分の鍵で許可して初めて起動できる(ralph は --version のみ)
    out = loop2.grant_start(SECRET)
    assert out["by"] == "tester" and out["start_granted"] is True
    rec = loop2.run_task("S1", "S1-T1", ["ralph-tui", "--version"])
    assert rec["status"] == "pass" and rec["mode"] == "production"
    assert "ralph-tui" in rec["stdout"]
    # 許可後も mock は拒否されたまま(分離は一方向ではなく不変)
    with pytest.raises(loopctl.Refused):
        loop2.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    # 平文 secret は状態 JSON に残らない(指紋だけ)。grant は 1 回のみ
    text = (tmp_path / "state.json").read_text(encoding="utf-8")
    assert SECRET not in text
    assert "key_sha256" in text
    with pytest.raises(loopctl.Refused):
        loop2.grant_start(SECRET)  # 二重許可は不要=拒否


def test_export_prd_ralph_schema(tmp_path: Path) -> None:
    repo = fixture(tmp_path)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json",
                        tmp_path / "keys" / "human.key")
    loop.init()
    loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    out = loop.export_prd("S1")
    assert out == repo / "results" / "loop" / "prd-s1.json"
    prd = json.loads(out.read_text(encoding="utf-8"))
    assert set(prd) == {"name", "userStories"}
    story = prd["userStories"][0]
    assert story["id"] == "S1-T1" and story["title"] == "alpha"
    assert story["passes"] is True
    assert isinstance(story["acceptanceCriteria"], list)
    assert isinstance(story["priority"], int) and isinstance(story["dependsOn"], list)


def test_pass_commit_includes_implementation_and_restore_restores_it(tmp_path: Path):
    """regression: 復旧点は実装込み(git add -A)。byte 一致で戻る(レビュー指摘)。"""
    repo = fixture(tmp_path)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json",
                        tmp_path / "keys" / "human.key")
    loop.init()
    rec = loop.run_mock("S1", "S1-T1",
                        ["bash", "-c", "echo impl-content > impl/impl_note.txt; echo 1.0"])
    log = Path(rec["log_dir"])
    assert (log / "command.txt").read_text(encoding="utf-8").strip() == (
        "bash -c echo impl-content > impl/impl_note.txt; echo 1.0")
    assert (log / "stdout.log").read_text(encoding="utf-8") == "1.0\n"
    assert (log / "decision.json").exists() and (log / "state.json").exists()
    summary_text = (repo / "results" / "loop" / "summary.md").read_text(encoding="utf-8")
    assert "S1/S1-T1" in summary_text and "| mock |" in summary_text
    stage = loop.status()["stages"]["S1"]
    assert "impl_note.txt" in stage["verified_diff"]  # 復旧点が実装を含む
    verified = stage["last_verified_commit"]
    assert (repo / "impl" / "impl_note.txt").read_text(encoding="utf-8") == "impl-content\n"
    # 失敗変更(実装削除+tasks.md 破壊)をコミットした状態から復旧する
    victim = repo / "openspec" / "changes" / "chg-s1" / "tasks.md"
    victim.write_text("# tasks\n- [ ] S1-T1: alpha\n# 壊れた追記\n", encoding="utf-8")
    (repo / "impl" / "impl_note.txt").unlink()
    subprocess.run(["git", "-C", str(repo), "commit", "-aqm", "壊した変更"], check=True)
    r = loop.restore("S1")
    assert r["ok"] is True and r["clean"]
    assert r["restored_commit"] == verified
    assert r["tree"] == stage["verified_tree"]
    assert r["gate_overall"] == "pass"
    assert "壊れた追記" not in victim.read_text(encoding="utf-8")
    # 実装ファイルが byte 一致で戻る(=復旧点は実装を保証する)
    assert (repo / "impl" / "impl_note.txt").read_text(encoding="utf-8") == "impl-content\n"
    with pytest.raises(loopctl.Refused):
        loop.restore("S9")  # 存在しない段階は復旧不可


def test_worker_cannot_modify_control_or_trusted_files(tmp_path: Path) -> None:
    """regression: worker は gate.sh(検証ゲート)・stages.toml(許可設定)・state.json
    (制御状態)を書き換えられない(RW 列挙外=読み取り専用)。"""
    repo = fixture(tmp_path)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json",
                        tmp_path / "keys" / "human.key")
    loop.init()
    gate_before = (repo / "gate.sh").read_text(encoding="utf-8")
    stages_before = (repo / "stages.toml").read_text(encoding="utf-8")
    state_before = (tmp_path / "state.json").read_text(encoding="utf-8")
    rec = loop.run_mock("S1", "S1-T1", ["bash", "-c",
                        f"echo x >> {repo / 'gate.sh'} && echo y >> {repo / 'stages.toml'}"])
    assert rec["exit_code"] != 0
    assert (repo / "gate.sh").read_text(encoding="utf-8") == gate_before
    assert (repo / "stages.toml").read_text(encoding="utf-8") == stages_before
    # 制御状態(state.json)もリポジトリ外=沙箱から読み取り専用(書込み試行は失敗する)
    rec2 = loop.run_mock("S1", "S1-T1",
                         ["bash", "-c", f"echo z >> {tmp_path / 'state.json'}"])
    assert rec2["exit_code"] != 0


def test_run_refuses_when_tree_not_clean(tmp_path: Path) -> None:
    """regression: 実行前にクリーンでなければ拒否(untracked でも)。"""
    repo = fixture(tmp_path)
    reg = load_registry(repo / "stages.toml")
    loop = loopctl.Loop(reg, repo, tmp_path / "state.json",
                        tmp_path / "keys" / "human.key")
    loop.init()
    (repo / "leftover.txt").write_text("dirty\n", encoding="utf-8")
    with pytest.raises(loopctl.Refused) as e:
        loop.run_mock("S1", "S1-T1", ["bash", "-c", "echo 1.0"])
    assert "クリーン" in str(e.value)


def test_cli_end_to_end_through_wrapper(tmp_path: Path) -> None:
    repo = fixture(tmp_path)
    ctl = Path(__file__).resolve().parents[2] / "tools" / "scripts" / "loop_ctl.sh"
    base = ["bash", str(ctl), "--repo", str(repo), "--stages", str(repo / "stages.toml"),
            "--state", str(tmp_path / "s.json"), "--human-key",
            str(tmp_path / "keys" / "human.key")]

    def cli(*args: str, env: dict[str, str] | None = None
            ) -> tuple[int, object]:
        import os
        e = dict(os.environ)
        e.update(env or {})
        p = subprocess.run([*base, *args], capture_output=True, text=True, env=e)
        try:
            return p.returncode, json.loads(p.stdout)
        except json.JSONDecodeError:
            raise AssertionError(f"JSON でない出力: {p.stdout!r} {p.stderr!r}")

    rc, out = cli("init")
    assert rc == 0 and out["ok"] is True
    rc, out = cli("next")
    assert rc == 0 and out["stage"] == "S1" and out["id"] == "S1-T1"
    # 本番 run は mock_only レジストリで拒否(名称ではなく入口で判定)
    rc, out = cli("run", "S1", "S1-T1", "--", "bash", "-c", "echo 1.0")
    assert rc == 1 and out["ok"] is False and "mock_only" in out["refused"]
    rc, out = cli("mock", "S1", "S1-T1", "--", "bash", "-c", "echo 1.0")
    assert rc == 0 and out["status"] == "pass" and out["mode"] == "mock"
    assert out["gate_overall"] == "pass"
    # pass 済みは重複実行を拒否(exit 1)+理由が残る(完走停止のため自動再開もしない)
    rc, out = cli("mock", "S1", "S1-T1", "--", "bash", "-c", "echo 9.9")
    assert rc == 1 and out["ok"] is False and "停止中" in out["refused"]
    rc, out = cli("status")
    assert out["stopped"]["reason"] == "completed"
    assert SECRET not in json.dumps(out)
