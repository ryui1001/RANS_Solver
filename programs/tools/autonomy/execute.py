"""worker(隔離側)とゲート(制御・検証側)の実行。**権限は構造的に分離する**

- run_worker: bwrap で**常に**包む(ルート RO・リポジトリ RW・許可した RW ディレクトリ
  のみ・criteria RO 上書き)。設定で無効化できないフラグは存在しない。
  `--unshare-pid` 明示により、サンドボックス内は setsid で逃げた孫も pidns と共に消える
  (試験 test_loop_execute.py で実測)。`--die-with-parent` 併用。
- run_gate: ゲート(検証経路)は信頼側のホスト実行。サンドボックスで包まない
  (worker に検証系の読み取り権限以上のものを与えないための分離)。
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


def bwrap_argv(repo: str, cmd: list[str], *, rw_dirs: list[str],
               ro_dirs: list[str]) -> list[str]:
    """サンドボックス argv: 全体 RO + 列挙した RW/RO バインドのみ上書き許可。"""
    argv = ["bwrap", "--die-with-parent", "--unshare-pid",
            "--ro-bind", "/", "/",
            "--bind", repo, repo,
            "--dev", "/dev", "--proc", "/proc"]
    for d in rw_dirs:
        argv += ["--bind", d, d]
    for d in ro_dirs:
        argv += ["--ro-bind", d, d]
    return argv + ["--"] + cmd


def _spawn_wait(argv: list[str], *, cwd: str, settings: Settings,
                extra_env: dict[str, str] | None,
                timeout_s: float) -> ExecResult:
    env = dict(os.environ)
    env.update(extra_env or {})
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


def run_worker(cmd: list[str], *, repo: str, settings: Settings,
               ro_dirs: list[str], rw_dirs: list[str],
               extra_env: dict[str, str] | None = None,
               timeout_s: float | None = None) -> ExecResult:
    """worker コマンド 1 本。bwrap 隔離は**強制**(無効化手段はない)。"""
    argv = bwrap_argv(repo, list(cmd), rw_dirs=list(rw_dirs),
                      ro_dirs=list(ro_dirs))
    return _spawn_wait(argv, cwd=repo, settings=settings, extra_env=extra_env,
                       timeout_s=timeout_s if timeout_s is not None
                       else settings.per_task_timeout_s)


def run_gate(cmd: list[str], *, cwd: str, settings: Settings,
             extra_env: dict[str, str] | None = None,
             timeout_s: float | None = None) -> ExecResult:
    """ゲート(検証)コマンド 1 本。信頼側=ホスト実行。worker と違い包まない。"""
    return _spawn_wait(list(cmd), cwd=cwd, settings=settings,
                       extra_env=extra_env,
                       timeout_s=timeout_s if timeout_s is not None
                       else settings.gate_timeout_s)
