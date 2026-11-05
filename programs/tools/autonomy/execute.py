"""worker(隔離側)とゲート(制御・検証側)の実行。**権限は構造的に分離する**

- run_worker: bwrap で**常に**包む。バインドは ホワイトリスト式—ルート RO・列挙した RW
  ディレクトリのみ書き込み可・ピン留めした信頼ファイルはファイル単位 RO(マウント点
  なので削除も不可)・人間鍵の親ディレクトリは tmpfs で**中身を見せない**。
  設定で無効化できるフラグは存在しない。`--unshare-pid`(試験で PID<=2 実測)と
  `--die-with-parent` 併用。環境変数は許可リストのみ継承(RANS_HUMAN_KEY 等の秘密を
  渡さない)。
- run_gate: ゲート(検証経路)は信頼側のホスト実行。環境変数はそのまま(信頼側)。
- 両者共通: RLIMIT_CPU/AS/FSIZE と経過時間超過時の killpg(自セッション)。
- ネットワークは共有(Strata 127.0.0.1:8080 維持のため。外部遮断は強制できない:
  docs/sandbox_limits.md §2 の実測記録どおり。localhost 疎通を外部制限の証拠としない)。
"""
from __future__ import annotations

import os
import resource
import signal
import subprocess
from dataclasses import dataclass

from .registry import Settings

# worker に渡す環境変数の許可リスト(既定は不備なく動く最小。秘密値は絶対に渡さない)
WORKER_ENV_KEYS = (
    "PATH", "HOME", "USER", "LOGNAME", "SHELL", "TERM", "TZ", "LANG", "LC_ALL",
    "XDG_CONFIG_HOME", "XDG_DATA_HOME", "XDG_STATE_HOME", "XDG_CACHE_HOME",
    "XDG_RUNTIME_DIR",
)


@dataclass(frozen=True)
class ExecResult:
    exit_code: int | None
    stdout: str
    stderr: str
    timed_out: bool


def _limits(s: Settings):
    def preexec() -> None:
        resource.setrlimit(resource.RLIMIT_CPU, (s.rlimit_cpu_s, s.rlimit_cpu_s))
        as_bytes = s.rlimit_as_mb * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (as_bytes, as_bytes))
        fsize = s.rlimit_fsize_mb * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_FSIZE, (fsize, fsize))
    return preexec


def bwrap_argv(*, rw_dirs: list[str], ro_files: list[str], mask_dirs: list[str],
               cmd: list[str]) -> list[str]:
    """サンドボックス argv: ルート RO。RW は列挙ディレクトリのみ・ピン RO ファイルは
    内容読取専用(マウント点なので unlink も不可)・mask_dirs(tmpfs)以下は中身が見えない。"""
    argv = ["bwrap", "--die-with-parent", "--unshare-pid",
            "--ro-bind", "/", "/",
            "--dev", "/dev", "--proc", "/proc"]
    for d in rw_dirs:
        argv += ["--bind", d, d]
    for f in ro_files:
        argv += ["--ro-bind", f, f]
    for d in mask_dirs:
        argv += ["--tmpfs", d]
    return argv + ["--"] + cmd


def _spawn_wait(argv: list[str], *, cwd: str, settings: Settings, env: dict[str, str],
                timeout_s: float) -> ExecResult:
    proc = subprocess.Popen(argv, cwd=cwd, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, env=env,
                            start_new_session=True, preexec_fn=_limits(settings))
    try:
        stdout, stderr = proc.communicate(timeout=timeout_s)
        return ExecResult(exit_code=proc.returncode, stdout=stdout,
                          stderr=stderr, timed_out=False)
    except subprocess.TimeoutExpired:
        # 自プロセスグループごと SIGKILL。bwrap 経由なら pidns ごと消滅(孫含む)
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
        except ProcessLookupError:
            pass
        stdout, stderr = proc.communicate()
        return ExecResult(exit_code=proc.returncode, stdout=stdout,
                          stderr=stderr, timed_out=True)


def run_worker(cmd: list[str], *, cwd: str, settings: Settings,
               rw_dirs: list[str], ro_files: list[str], mask_dirs: list[str],
               extra_env: dict[str, str] | None = None,
               timeout_s: float | None = None) -> ExecResult:
    """worker コマンド 1 本。bwrap 隔離は**強制**(無効化手段はない)。

    環境変数は WORKER_ENV_KEYS の許可リストだけを受け取る—ホスト側の秘密
    (RANS_HUMAN_KEY 等)は継承しない。許可リスト外の追加変数が必要なら extra_env で
    明示的に渡す(plaintext の鍵は渡さない)。"""
    env = {k: v for k, v in os.environ.items() if k in WORKER_ENV_KEYS}
    env.update(extra_env or {})
    argv = bwrap_argv(rw_dirs=list(rw_dirs), ro_files=list(ro_files),
                      mask_dirs=list(mask_dirs), cmd=list(cmd))
    return _spawn_wait(argv, cwd=cwd, settings=settings, env=env,
                       timeout_s=timeout_s if timeout_s is not None
                       else settings.per_task_timeout_s)


def run_gate(cmd: list[str], *, cwd: str, settings: Settings,
             extra_env: dict[str, str] | None = None,
             timeout_s: float | None = None) -> ExecResult:
    """ゲート(検証)コマンド 1 本。信頼側=ホスト実行。サンドボックスで包まない。"""
    env = dict(os.environ)
    env.update(extra_env or {})
    return _spawn_wait(list(cmd), cwd=cwd, settings=settings, env=env,
                       timeout_s=timeout_s if timeout_s is not None
                       else settings.gate_timeout_s)
