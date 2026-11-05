"""実行層の実測: worker(常に bwrap 隔離)とゲート(ホスト実行)の権限分離。

- run_worker は設定で無効化できない sandbox 強制(use_bwrap のようなフラグは廃止済み)。
  RW は列挙ディレクトリのみ/信頼ファイルは個別 RO ピン(削除も不可)/鍵ディレクトリは
  tmpfs マスク/環境変数は許可リストのみ(秘密を変数にしない)。
- run_gate は信頼側のホスト実行(包まない)。ホスト実行では setsid 孫が killpg を逃れる
  ことを実測で示し、worker 隔離の実効性の根拠にする。
- 全て試験用の小値。Strata/ralph は起動しない(この経路はローカルのみ)。
"""
from __future__ import annotations

import time
import uuid
from pathlib import Path

from autonomy.execute import WORKER_ENV_KEYS, run_gate, run_worker
from autonomy.registry import Settings


def settings(**over) -> Settings:
    base = dict(max_consecutive_failures=2, identical_sig_limit=2,
                no_progress_window=2, eps=0.1, max_iterations=6,
                per_task_timeout_s=5.0, gate_timeout_s=5.0,
                rlimit_cpu_s=30, rlimit_as_mb=2048, rlimit_fsize_mb=64,
                worker_rw_dirs=("/tmp/opencode",), allow_real_run=False,
                mock_only=True)
    base.update(over)
    return Settings(**base)


def test_settings_has_no_way_to_disable_sandbox() -> None:
    """regression: bwrap を無効化する設定フラグが存在しない(構造的分離)。"""
    s = Settings()
    assert not hasattr(s, "use_bwrap")
    assert "worker_rw_dirs" in Settings.__dataclass_fields__
    assert "mock_only" in Settings.__dataclass_fields__


def test_worker_pidns_isolated(tmp_path: Path) -> None:
    """worker は必ず新しい pid namespace(--unshare-pid)で走る:
    sandbox 内の shell の PID は 1/2(bwrap 自身が pidns の PID 1)。ホストなら数千になる。"""
    res = run_worker(["bash", "-c", "echo $BASHPID"], cwd=str(tmp_path),
                     settings=settings(), rw_dirs=[], ro_files=[], mask_dirs=[])
    assert res.exit_code == 0
    assert int(res.stdout.strip()) <= 2


def test_worker_unlisted_dirs_are_read_only(tmp_path: Path) -> None:
    # RW に列挙していないディレクトリ(ここでの tmp_path 直下)への書き込みは拒否される
    marker = tmp_path / "outside.txt"
    res = run_worker(["bash", "-c", f"echo hack > {marker}"], cwd=str(tmp_path),
                     settings=settings(), rw_dirs=[], ro_files=[], mask_dirs=[])
    assert res.exit_code != 0
    assert not marker.exists(), "列挙外のディレクトリにファイルが作れてはいけない"


def test_worker_listed_rw_dir_is_writable(tmp_path: Path) -> None:
    w = tmp_path / "w"
    w.mkdir()
    res = run_worker(["bash", "-c", f"echo ok > {w / 'file.txt'}"], cwd=str(tmp_path),
                     settings=settings(), rw_dirs=[str(w)], ro_files=[], mask_dirs=[])
    assert res.exit_code == 0
    assert (w / "file.txt").read_text(encoding="utf-8") == "ok\n"


def test_worker_listed_tmp_rw(tmp_path: Path) -> None:
    marker = Path("/tmp/opencode") / f"rwprobe_{uuid.uuid4().hex}"
    res = run_worker(["bash", "-c", f"echo inside > {marker}"], cwd=str(tmp_path),
                     settings=settings(),
                     rw_dirs=["/tmp/opencode"], ro_files=[], mask_dirs=[])
    assert res.exit_code == 0
    assert marker.read_text(encoding="utf-8") == "inside\n"
    marker.unlink(missing_ok=True)


def test_pinned_trusted_file_immutable_and_undeletable(tmp_path: Path) -> None:
    """regression: RW 領域内でもピン留めした信頼テストは書換えも削除もできない。
    (新規テスト作成は可能=置き換えで合否を壊せない)"""
    w = tmp_path / "w"
    w.mkdir()
    trusted = w / "trusted_test.py"
    trusted.write_text("# trusted\n", encoding="utf-8")
    tamper = run_worker(["bash", "-c", f"echo tamper > {trusted}"], cwd=str(tmp_path),
                        settings=settings(), rw_dirs=[str(w)],
                        ro_files=[str(trusted)], mask_dirs=[])
    assert tamper.exit_code != 0
    assert trusted.read_text(encoding="utf-8") == "# trusted\n"
    rm = run_worker(["bash", "-c", f"rm -f {trusted}"], cwd=str(tmp_path),
                    settings=settings(), rw_dirs=[str(w)],
                    ro_files=[str(trusted)], mask_dirs=[])
    assert rm.exit_code != 0
    assert trusted.exists(), "マウント点(信頼ファイル)は削除してはならない"
    create = run_worker(["bash", "-c", f"echo new > {w / 'new_test.py'}"],
                        cwd=str(tmp_path), settings=settings(), rw_dirs=[str(w)],
                        ro_files=[str(trusted)], mask_dirs=[])
    assert create.exit_code == 0
    assert (w / "new_test.py").read_text(encoding="utf-8") == "new\n"


def test_human_key_invisible_to_worker(tmp_path: Path) -> None:
    """regression: 人間鍵ファイルは worker の沙箱から見えない(tmpfs マスク)。"""
    secret = "dummy-secret-do-not-leak"
    keys = tmp_path / "keys"
    keys.mkdir()
    (keys / "human.key").write_text(f"secret={secret}\nby=tester\n", encoding="utf-8")
    res = run_worker(["bash", "-c", f"cat {keys / 'human.key'}"], cwd=str(tmp_path),
                     settings=settings(), rw_dirs=[], ro_files=[],
                     mask_dirs=[str(keys)])
    assert res.exit_code != 0
    combined = res.stdout + res.stderr
    assert secret not in combined  # 中身は絶対に見えない(メッセージにも出さない)
    assert "dummy-secret" not in combined
    listing = run_worker(["bash", "-c", f"ls -A {keys}"], cwd=str(tmp_path),
                         settings=settings(), rw_dirs=[], ro_files=[],
                         mask_dirs=[str(keys)])
    assert listing.exit_code == 0
    assert listing.stdout.strip() == ""  # tmpfs で空に見える


def test_worker_env_allowlist_hides_secrets(tmp_path: Path, monkeypatch) -> None:
    """regression: 秘密環境変数(RANS_HUMAN_KEY)は worker に継承しない。
    許可リスト(PATH 等)は届く=whitelist が単なる削除ではない。"""
    secret = "dummy-secret-do-not-leak"
    monkeypatch.setenv("RANS_HUMAN_KEY", secret)
    assert __import__("os").environ.get("RANS_HUMAN_KEY") == secret  # ホスト側では見えている(前提)
    res = run_worker(["bash", "-c", 'echo "[$RANS_HUMAN_KEY]"'], cwd=str(tmp_path),
                     settings=settings(), rw_dirs=[], ro_files=[], mask_dirs=[])
    assert res.exit_code == 0
    assert res.stdout.strip() == "[]"  # worker 側では変数自体が存在しない
    assert "RANS_HUMAN_KEY" not in WORKER_ENV_KEYS
    env_dump = run_worker(["bash", "-c", "env"], cwd=str(tmp_path),
                          settings=settings(), rw_dirs=[], ro_files=[], mask_dirs=[])
    assert secret not in env_dump.stdout
    assert "PATH=" in env_dump.stdout and "HOME=" in env_dump.stdout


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
    res = run_worker(cmd, cwd=str(tmp_path),
                     settings=settings(per_task_timeout_s=1.0),
                     rw_dirs=["/tmp/opencode"], ro_files=[], mask_dirs=[])
    assert res.timed_out
    time.sleep(2.0)  # 生きていれば 2.5 秒後に書くはずだった時刻を過ぎる
    assert not marker.exists()


def test_worker_rlimit_cpu_kills_busy_loop(tmp_path: Path) -> None:
    t0 = time.monotonic()
    res = run_worker(["bash", "-c", "while :; do :; done"], cwd=str(tmp_path),
                     settings=settings(rlimit_cpu_s=1, per_task_timeout_s=9.0),
                     rw_dirs=[], ro_files=[], mask_dirs=[])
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
