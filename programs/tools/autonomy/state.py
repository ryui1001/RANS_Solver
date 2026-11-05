"""ループ状態(results/loop/state.json 相当)の原子な読み書き。

状態の意味・判定規則は autonomy/loopctl.py と docs/autonomy_workflow.md を参照。
"""
from __future__ import annotations

import json
import os
from pathlib import Path

SCHEMA_VERSION = 1


def load(path: Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(f"state schema_version 不一致: {data.get('schema_version')!r}")
    return data


def save(path: Path, state: dict) -> None:
    """原子置換(途中切れで壊れた JSON を残さない)。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(state, ensure_ascii=False, indent=2) + "\n",
                   encoding="utf-8")
    os.replace(tmp, path)
