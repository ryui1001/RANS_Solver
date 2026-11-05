"""OpenSpec tasks.md(正本)⇄ 状態の同期と、ralph prd.json エクスポート。

正本は openspec/changes/<change>/tasks.md のチェックボックス。ralph 側の passes は候補状態。
"""
from __future__ import annotations

import json
import re
from pathlib import Path

_LINE = re.compile(r"^\s*-\s*\[([ xX])\]\s*([A-Za-z0-9-]+):\s*(.+?)\s*$")


def parse_tasks_md(path: Path) -> list[dict]:
    """tasks.md のチェック行を [{id,title,checked}] にする。"""
    out: list[dict] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        m = _LINE.match(line)
        if m:
            out.append({"id": m.group(2), "title": m.group(3),
                        "checked": m.group(1).lower() == "x"})
    return out


def check_task(path: Path, task_id: str) -> None:
    """該当タスク行を [x] へ変更(ゲート検証合格後のみ呼ぶ)。1 件命中必須。"""
    path = Path(path)
    lines = path.read_text(encoding="utf-8").splitlines()
    hits = [i for i, l in enumerate(lines)
            if (m := _LINE.match(l)) and m.group(2) == task_id]
    if len(hits) != 1:
        raise ValueError(f"tasks.md で {task_id} が一意に特定できない(該当 {len(hits)} 件)")
    i = hits[0]
    lines[i] = re.sub(r"\[[ xX]\]", "[x]", lines[i], count=1)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def export_prd(stage: dict, out_path: Path) -> Path:
    """段階状態を ralph json tracker 形式へ変換して保存(正本は tasks.md のまま)。"""
    prd = {
        "name": stage["title"],
        "userStories": [
            {
                "id": t["id"],
                "title": t["title"],
                "description": f"openspec tasks.md の {t['id']}(正本)。状態は state.json 参照",
                "acceptanceCriteria": ["run_validation の該当 step が pass",
                                       "criteria は approved のものだけ合否に使う"],
                "priority": 1,
                "passes": t["status"] == "pass",
                "dependsOn": [],
            }
            for t in stage["tasks"]
        ],
    }
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(prd, ensure_ascii=False, indent=2) + "\n",
                        encoding="utf-8")
    return out_path
