"""実行層の実測: worker(常に bwrap 隔離)とゲート(ホスト実行)の権限分離。

- run_worker は設定で無効化できない sandbox 強制(use_bwrap のようなフラグは廃止済み)。
- run_gate は信頼側のホスト実行(包まない)。だから worker に検証系の権限を与えない
  という分離の可視化として、ホスト実行では setsid 孫が killpg を逃れることを実測で示す。
- 全て試験用の小値。Strata/ralph は起動しない(この経路はローカルのみ)。
"""
from __future__ import annotations

import time
import uuid
from pathlib import Path

from autonomy.execute import run_gate, run_worker
from autonomy.registry import Settings


def settings(**over) -> Settings:
    base = dict(max_consecutive_failures=2, identical_sig_limit=2,
                no_progress_window=2, eps=0.1, max_iterations=6,
                per_task_timeout_s=5.0, gate_timeout_s=5.0,
                rlimit_cpu_s=30, rlimit_as_mb=2048, rlimit_fsize_mb=64,
                worker_rw_dirs=("/tmp/opencode",), allow_real_run=False)
    base.update(over)
    return Settings(**base)


def test_settings_has_no_way_to_disable_sandbox() -> None:
    """regression: bwrap を無効化する設定フラグが存在しない(構造的分離)。"""
    s = Settings()
    assert not hasattr(s, "use_bwrap")
    assert "worker_rw_dirs" in Settings.__dataclass_fields__


def test_worker_pidns_isolated(tmp_path: Path) -> None:
    """worker は必ず新しい pid namespace(--unshare-pid)で走る:
    sandbox 内の shell の PID は 1/2(bwrap 自身が pidns の PID 1)。ホストなら数千になる。"""
    res = run_worker(["bash", "-c", "echo $BASHPID"], repo=str(tmp_path),
                     settings=settings(), ro_dirs=[], rw_dirs=[])
    assert res.exit_code == 0
    assert int(res.stdout.strip()) <= 2


def test_worker_outside_write_denied(tmp_path: Path) -> None:
    # RW バインドは repo(=tmp_path/repo)だけ。その外(tmp_path)への書き込みは拒否される
    repo = tmp_path / "repo"
    repo.mkdir()
    outside = tmp_path / "outside.txt"
    outside.write_text("original\n", encoding="utf-8")
    res = run_worker(["bash", "-c", f"echo hack > {outside}"], repo=str(repo),
                     settings=settings(), ro_dirs=[], rw_dirs=[])
    assert res.exit_code != 0
    # ロケール依存のためメッセージ本文は両方許す(書き込み拒否であることだけが必要)
    assert ("Read-only" in (res.stderr + res.stdout)
            or "読み込み専用" in (res.stderr + res.stdout))
    assert outside.read_text(encoding="utf-8") == "original\n"


def test_worker_repo_rw_and_criteria_ro(tmp_path: Path) -> None:
    repo = tmp_path / "repo"
    (repo / "criteria").mkdir(parents=True)
    (repo / "criteria" / "x.toml").write_text('status = "draft"\n', encoding="utf-8")
    ok = run_worker(["bash", "-c", f"echo ok > {repo / 'written.txt'}"],
                    repo=str(repo), settings=settings(), ro_dirs=[], rw_dirs=[])
    assert ok.exit_code == 0
    assert (repo / "written.txt").read_text(encoding="utf-8") == "ok\n"
    tamper = run_worker(["bash", "-c", f"echo tamper > {repo / 'criteria' / 'x.toml'}"],
                        repo=str(repo), settings=settings(),
                        ro_dirs=[str(repo / "criteria")], rw_dirs=[])
    assert tamper.exit_code != 0
    assert "draft" in (repo / "criteria" / "x.toml").read_text(encoding="utf-8")


def test_worker_listed_rw_dir_is_writable(tmp_path: Path) -> None:
    marker = Path("/tmp/opencode") / f"rwprobe_{uuid.uuid4().hex}"
    res = run_worker(["bash", "-c", f"echo inside > {marker}"], repo=str(tmp_path),
                     settings=settings(), ro_dirs=[], rw_dirs=["/tmp/opencode"])
    assert res.exit_code == 0
    assert marker.read_text(encoding="utf-8") == "inside\n"
    marker.unlink(missing_ok=True)


def test_gate_host_plain_children_die_but_setsid_grandchild_survives(
        tmp_path: Path) -> None:
    """信頼側のゲート実行(ホスト)で実測: 自セッションの子は killpg で消えるが、
    setsid で別セッションへ逃げた孫は残留する。この限界があるため worker は
    常に bwrap(pidns)で走らせる(下の test と対)。
    """
    m_plain = tmp_path / "g1_alive"
    m_orphan = tmp_path / "g2_alive"
    cmd = ["bash", "-c",
           f"( sleep 2.5; echo survived > '{m_plain}' ) & "
           f"setsid bash -c 'sleep 2.5; echo survived > \"{m_orphan}\"' "
           ">/dev/null 2>&1 & wait"]
    res = run_gate(cmd, cwd=str(tmp_path), settings=settings(gate_timeout_s=1.0))
    assert res.timed_out
    time.sleep(3.0)  # もし生きていれば 2.5 秒後にマーカーが出る
    assert not m_plain.exists(), "自セッションの子は killpg で終端する"
    assert m_orphan.exists(), "setsid 孫が残留するはず(=隔離なしの限界)"
    m_orphan.unlink(missing_ok=True)


def test_worker_setsid_grandchild_dies_with_pidns(tmp_path: Path) -> None:
    """bwrap(--unshare-pid)経由なら setsid で逃げた孫も pidns と共に終端する。"""
    marker = Path("/tmp/opencode") / f"orphan_{uuid.uuid4().hex}"
    cmd = ["bash", "-c",
           f"setsid bash -c 'sleep 2.5; echo survived > {marker}' "
           ">/dev/null 2>&1 & sleep 30"]
    res = run_worker(cmd, repo=str(tmp_path),
                     settings=settings(per_task_timeout_s=1.0),
                     ro_dirs=[], rw_dirs=["/tmp/opencode"])
    assert res.timed_out
    time.sleep(2.0)  # 生きていれば 2.5 秒後に書くはずだった時刻を過ぎる
    assert not marker.exists()


def test_worker_rlimit_cpu_kills_busy_loop(tmp_path: Path) -> None:
    t0 = time.monotonic()
    res = run_worker(["bash", "-c", "while :; do :; done"], repo=str(tmp_path),
                     settings=settings(rlimit_cpu_s=1, per_task_timeout_s=9.0),
                     ro_dirs=[], rw_dirs=[])
    assert res.exit_code != 0
    assert time.monotonic() - t0 < 5.0


def test_gate_rlimit_as_blocks_big_alloc(tmp_path: Path) -> None:
    res = run_gate(["python3", "-c", "bytearray(3 * 1024**3); print('alloc-ok')"],
                   cwd=str(tmp_path), settings=settings(rlimit_as_mb=64))
    assert res.exit_code != 0
    assert "MemoryError" in res.stderr


def test_gate_rlimit_fsize_blocks_big_file(tmp_path: Path) -> None:
    big = tmp_path / "big.bin"
    res = run_gate(["bash", "-c", f"head -c 67108864 /dev/zero > {big}"],
                   cwd=str(tmp_path), settings=settings(rlimit_fsize_mb=1))
    assert res.exit_code != 0
    assert big.stat().st_size < 67108864
