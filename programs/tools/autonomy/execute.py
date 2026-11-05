"""worker/ゲートコマンドの実行。bwrap 隔離 + rlimit + プロセスグループ停止。

- use_bwrap=True: ルート RO、リポジトリ RW、/tmp/opencode RW、criteria RO 上書き。
  `--unshare-pid` を明示(デフォルトに依存しない)。user namespace は bwrap が自動。
  ネットワークは**共有**(Strata 127.0.0.1:8080 維持のため。外部遮断は強制できない:
  docs/sandbox_limits.md §2 と同じ方針)。
- タイムアウト時は自前プロセスグループを killpg。bwrap 経由は --unshare-pid により
  サンドボックス内側(setsid で逃げた孫含む)も pidns ごと消滅することを試験で実測。
- 資源は RLIMIT_CPU/RLIMIT_AS/RLIMIT_FSIZE(試験用小値。設定で差し替え可)。
"""
from __future__ import annotations

import os
import resource
import signal
import subprocess
from dataclasses import dataclass

from .registry import Settings


@dataclass(frozen=True)
class ExecResult:
    exit_code: int | None
    stdout: str
    stderr: str
    timed_out: bool


def _limits(pre_settings: Settings):
    def preexec() -> None:
        resource.setrlimit(resource.RLIMIT_CPU, (pre_settings.rlimit_cpu_s,
                                                 pre_settings.rlimit_cpu_s))
        as_bytes = pre_settings.rlimit_as_mb * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (as_bytes, as_bytes))
        fsize = pre_settings.rlimit_fsize_mb * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_FSIZE, (fsize, fsize))
    return preexec


def bwrap_argv(repo: str, cmd: list[str], *, ro_dirs: list[str]) -> list[str]:
    """実行ツリー全体 RO + リポジトリ RW + /tmp/opencode RW + criteria RO 上書き。

    --unshare-pid 明示: サンドボックス内は専用 PID 名前空間になり、bwrap(内側の init)が
    死ねば setsid でセッションを逃げた孫もろとも消える(試験 test_loop_execute.py で実測)。
    """
    argv = ["bwrap", "--die-with-parent", "--unshare-pid",
            "--ro-bind", "/", "/",
            "--bind", repo, repo,
            "--bind", "/tmp/opencode", "/tmp/opencode",
            "--dev", "/dev", "--proc", "/proc"]
    for d in ro_dirs:
        argv += ["--ro-bind", d, d]
    return argv + ["--"] + cmd


def run(cmd: list[str], *, cwd: str, settings: Settings, ro_dirs: list[str],
        extra_env: dict[str, str] | None = None,
        timeout_s: float | None = None) -> ExecResult:
    """コマンド 1 本を制限つきの独立プロセスグループで実行し結果を返す。"""
    argv = cmd
    if settings.use_bwrap:
        argv = bwrap_argv(str(cwd), cmd, ro_dirs=ro_dirs)
    env = dict(os.environ)
    env.update(extra_env or {})
    limit_s = timeout_s if timeout_s is not None else settings.per_task_timeout_s
    proc = subprocess.Popen(argv, cwd=cwd, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, env=env,
                            start_new_session=True, preexec_fn=_limits(settings))
    try:
        stdout, stderr = proc.communicate(timeout=limit_s)
        return ExecResult(exit_code=proc.returncode, stdout=stdout, stderr=stderr,
                          timed_out=False)
    except subprocess.TimeoutExpired:
        # プロセスグループごと終端(孫を残さない)。bwrap 経由は die-with-parent で内側も終端
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
        except ProcessLookupError:
            pass
        stdout, stderr = proc.communicate()
        return ExecResult(exit_code=proc.returncode, stdout=stdout, stderr=stderr,
                          timed_out=True)
