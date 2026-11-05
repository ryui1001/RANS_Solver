"""execute.run の実測: bwrap 書き込み隔離と資源制限、プロセスグループ/孫の終端。

状態機械の模擬(test_loop_state/test_loop_decision)とは別に、実行層だけを直接検証する。
全て試験用の小値。Strata/ralph は起動しない(この経路はローカルのみ)。
"""
from __future__ import annotations

import time
import uuid
from pathlib import Path

from autonomy.execute import run
from autonomy.registry import Settings


def settings(**over) -> Settings:
    base = dict(max_consecutive_failures=2, identical_sig_limit=2,
                no_progress_window=2, eps=0.1, max_iterations=6,
                per_task_timeout_s=5.0, gate_timeout_s=5.0,
                rlimit_cpu_s=30, rlimit_as_mb=2048, rlimit_fsize_mb=64,
                use_bwrap=True, allow_real_run=False)
    base.update(over)
    return Settings(**base)


def test_bwrap_outside_write_denied(tmp_path: Path) -> None:
    # RW バインドは repo(=tmp_path/repo)だけ。その外(tmp_path)への書き込みは拒否される
    repo = tmp_path / "repo"
    repo.mkdir()
    outside = tmp_path / "outside.txt"
    outside.write_text("original\n", encoding="utf-8")
    res = run(["bash", "-c", f"echo hack > {outside}"], cwd=str(repo),
              settings=settings(), ro_dirs=[])
    assert res.exit_code != 0
    # ロケール依存のためメッセージ本文は両方許す(書き込み拒否であることだけが必要)
    assert ("Read-only" in (res.stderr + res.stdout)
            or "読み込み専用" in (res.stderr + res.stdout))
    assert outside.read_text(encoding="utf-8") == "original\n"


def test_bwrap_repo_rw_and_criteria_ro(tmp_path: Path) -> None:
    repo = tmp_path / "repo"
    (repo / "criteria").mkdir(parents=True)
    (repo / "criteria" / "x.toml").write_text('status = "draft"\n', encoding="utf-8")
    ok = run(["bash", "-c", f"echo ok > {repo / 'written.txt'}"], cwd=str(repo),
             settings=settings(), ro_dirs=[])
    assert ok.exit_code == 0
    assert (repo / "written.txt").read_text(encoding="utf-8") == "ok\n"
    tamper = run(["bash", "-c", f"echo tamper > {repo / 'criteria' / 'x.toml'}"],
                 cwd=str(repo), settings=settings(),
                 ro_dirs=[str(repo / "criteria")])
    assert tamper.exit_code != 0
    assert "draft" in (repo / "criteria" / "x.toml").read_text(encoding="utf-8")


def test_bwrap_tmp_opencode_rw(tmp_path: Path) -> None:
    marker = Path("/tmp/opencode") / f"rwprobe_{uuid.uuid4().hex}"
    res = run(["bash", "-c", f"echo inside > {marker}"], cwd=str(tmp_path),
              settings=settings(), ro_dirs=[])
    assert res.exit_code == 0
    assert marker.read_text(encoding="utf-8") == "inside\n"
    marker.unlink(missing_ok=True)


def test_plain_killpg_kills_children_and_grandchildren(tmp_path: Path) -> None:
    """bwrap 無しでも、セッションを逃れなかった子・孫は killpg で同時に終端する。"""
    m1 = tmp_path / "g1_alive"
    m2 = tmp_path / "g2_alive"
    cmd = ["bash", "-c",
           f"( sleep 2.5; echo survived > '{m1}' ) & "
           f"( sleep 2.5; echo survived > '{m2}' ) & wait"]
    res = run(cmd, cwd=str(tmp_path), settings=settings(use_bwrap=False,
                                                       per_task_timeout_s=1.0),
              ro_dirs=[])
    assert res.timed_out
    time.sleep(3.0)  # もし生きていれば 2.5 秒後にマーカーが出る
    assert not m1.exists() and not m2.exists()


def test_plain_setsid_grandchild_escapes_killpg(tmp_path: Path) -> None:
    """既知の限界(実測): bwrap 無しで setsid した孫は自グループ外なので残留する。

    だから loopctl の worker は bwrap(pidns)経由で走らせる。隔離の実効性の証拠。
    """
    marker = tmp_path / "orphan_alive"
    cmd = ["bash", "-c",
           f"setsid bash -c 'sleep 1.5; echo survived > \"{marker}\"' "
           ">/dev/null 2>&1 & sleep 30"]
    res = run(cmd, cwd=str(tmp_path),
              settings=settings(use_bwrap=False, per_task_timeout_s=1.0),
              ro_dirs=[])
    assert res.timed_out
    time.sleep(2.5)
    assert marker.exists(), "setsid 孫が残留するはず(=隔離なしの限界)"
    marker.unlink(missing_ok=True)


def test_bwrap_setsid_grandchild_dies_with_sandbox(tmp_path: Path) -> None:
    """bwrap(--unshare-pid)経由なら setsid で逃げた孫も pidns と共に終端する。"""
    marker = Path("/tmp/opencode") / f"orphan_{uuid.uuid4().hex}"
    cmd = ["bash", "-c",
           f"setsid bash -c 'sleep 2.5; echo survived > {marker}' "
           ">/dev/null 2>&1 & sleep 30"]
    res = run(cmd, cwd=str(tmp_path), settings=settings(per_task_timeout_s=1.0),
              ro_dirs=[])
    assert res.timed_out
    time.sleep(2.0)  # 生きていれば 2.5 秒後に書くはずだった時刻を過ぎる
    assert not marker.exists()


def test_rlimit_cpu_kills_busy_loop(tmp_path: Path) -> None:
    t0 = time.monotonic()
    res = run(["bash", "-c", "while :; do :; done"], cwd=str(tmp_path),
              settings=settings(use_bwrap=False, rlimit_cpu_s=1,
                                per_task_timeout_s=9.0), ro_dirs=[])
    assert res.exit_code != 0
    assert time.monotonic() - t0 < 5.0


def test_rlimit_as_blocks_big_alloc(tmp_path: Path) -> None:
    res = run(["python3", "-c", "bytearray(3 * 1024**3); print('alloc-ok')"],
              cwd=str(tmp_path),
              settings=settings(use_bwrap=False, rlimit_as_mb=64), ro_dirs=[])
    assert res.exit_code != 0
    assert "MemoryError" in res.stderr


def test_rlimit_fsize_blocks_big_file(tmp_path: Path) -> None:
    big = tmp_path / "big.bin"
    res = run(["bash", "-c", f"head -c 67108864 /dev/zero > {big}"],
              cwd=str(tmp_path),
              settings=settings(use_bwrap=False, rlimit_fsize_mb=1,
                                per_task_timeout_s=9.0), ro_dirs=[])
    assert res.exit_code != 0
    assert big.stat().st_size < 67108864
