"""段階レジストリ(stages.toml)の読み込み。

書式(tomllib):
  [settings]  ループ上限(試験値。CFD 本番値は人間承認後に別ファイルへ)
  [[stage]]   id / title / depends_on / criteria_files / data_ready / change / gate_cmd
"""
from __future__ import annotations

import tomllib
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class StageDef:
    id: str
    title: str
    depends_on: tuple[str, ...] = ()
    criteria_files: tuple[str, ...] = ()
    data_ready: bool = True
    change: str = ""
    gate_cmd: tuple[str, ...] = ()


@dataclass(frozen=True)
class Settings:
    """ループ上限。既定は安全な小規模試験用(CFD 本番値ではない。区別: sandbox_limits.md §4)。"""

    max_consecutive_failures: int = 2
    identical_sig_limit: int = 2
    no_progress_window: int = 2
    eps: float = 0.1
    max_iterations: int = 6
    per_task_timeout_s: float = 5.0
    gate_timeout_s: float = 5.0
    rlimit_cpu_s: int = 30
    rlimit_as_mb: int = 2048
    rlimit_fsize_mb: int = 64
    # worker(bwrap 強制)内で書き込みを許可するディレクトリ。既定は試験用。
    # 実 worker(opencode)を動かす場合は ~/.local/{share,cache,state}/opencode を追加する
    # (bwrap 内での log 書き込みが必要: /tmp/opencode/probe_rw で実測)。
    worker_rw_dirs: tuple[str, ...] = ("/tmp/opencode",)
    # ralph/opencode など実 worker を外へ出す許可。人間の開始許可(grant-start)まで false。
    allow_real_run: bool = False


@dataclass
class Registry:
    settings: Settings
    stages: dict[str, StageDef] = field(default_factory=dict)


def load_registry(path: Path) -> Registry:
    data = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    raw = dict(data.get("settings", {}))
    known = {f: raw[f] for f in raw if f in Settings.__dataclass_fields__}
    settings = Settings(**known)
    reg = Registry(settings=settings)
    for st in data.get("stage", []):
        if st["id"] in reg.stages:
            raise ValueError(f"stage id 重複: {st['id']}")
        reg.stages[st["id"]] = StageDef(
            id=st["id"], title=st["title"],
            depends_on=tuple(st.get("depends_on", ())),
            criteria_files=tuple(st.get("criteria_files", ())),
            data_ready=bool(st.get("data_ready", True)),
            change=st.get("change", ""),
            gate_cmd=tuple(st.get("gate_cmd", ())),
        )
    return reg
