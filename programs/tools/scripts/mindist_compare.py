"""mindist.dat(TMR 節点値)と rmesh_field_dump CSV(当方 セル重心値)の診断突き合わせ。

使い方(リポジトリ直下):
  PYTHONPATH=programs/tools python3 programs/tools/scripts/mindist_compare.py \
    --mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat \
    --csv results/S6/mesh/jet2d_3levdn.cells.csv \
    --out results/S6/mesh/jet2d_3levdn.mindist_compare.json

位置づけ(判定ではない): `max_rel_err_mindist_dat` の承認案を出すための**定義差実測**。
  1) TMR は節点値・当方はセル重心値 -> 4 節点平均で近似してから比較する
  2) TMR の MinDistancetoNearestWall は壁面の**分節(segment)限定距離**、
     当方の d は最近傍壁**面**の平面距離 -> 壁真上以外で系统性にズレる
  両者を「壁直上の局所セル」と「それ以外」に分けて分布実測し、JSON に残す。
  閾値そのものは人間承認なしには書かない(AGENTS: AI は数値を埋めない)。
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # programs/tools

from processing.mesh_reader import TecplotZone, read_tecplot_fe_quad

NEAR_WALL_LIMIT = 0.05  # TMR 側 4 節点平均がこの値未満なら「壁直上の局所セル」(診断分類)


def tmr_cells(zone: TecplotZone) -> list[dict[str, float]]:
    """mindist zone を 1 要素=セルへ展開し、重心(算術平均)と節点 d の統計を出す。"""
    xs, ys, dv = zone.coords["X"], zone.coords["Y"], zone.coords["MinDistancetoNearestWall"]
    out = []
    for a, b, c, d in zone.conn:  # conn は 1 始まり
        i = [a - 1, b - 1, c - 1, d - 1]
        cx = sum(xs[k] for k in i) / 4.0
        cy = sum(ys[k] for k in i) / 4.0
        vals = [dv[k] for k in i]
        out.append(
            {
                "x": cx,
                "y": cy,
                "d_mean": sum(vals) / 4.0,
                "d_min": min(vals),
                "d_max": max(vals),
            }
        )
    return out


def ours_cells(csv_path: Path) -> list[dict[str, float]]:
    out = []
    with csv_path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["d_defined"] != "1":
                continue
            out.append(
                {
                    "x": float(row["x"]),
                    "y": float(row["y"]),
                    "d": float(row["d"]),
                }
            )
    return out


def stats(vals: list[float]) -> dict[str, float]:
    if not vals:
        return {"n": 0}
    s = sorted(vals)
    return {
        "n": len(s),
        "min": s[0],
        "median": s[len(s) // 2],
        "p95": s[min(len(s) - 1, int(0.95 * len(s)))],
        "max": s[-1],
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mindist", required=True, type=Path)
    ap.add_argument("--csv", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)

    tmr = [cell for zone in read_tecplot_fe_quad(args.mindist) for cell in tmr_cells(zone)]
    ours = ours_cells(args.csv)
    if len(tmr) != len(ours):
        raise SystemExit(f"セル数が一致しない: mindist {len(tmr)} vs dump {len(ours)}")

    # 重心の最近傍 1 対 1 対応(ブロック順序が違う可能性に備え総当たり。5120^2 は実用範囲)
    used: set[int] = set()
    pairs: list[tuple[dict[str, float], dict[str, float], float]] = []
    gap_max = 0.0
    for tc in tmr:
        best, best_d, best_j = -1, math.inf, -1
        for j, oc in enumerate(ours):
            if j in used:
                continue
            dd = math.dist((tc["x"], tc["y"]), (oc["x"], oc["y"]))
            if dd < best_d:
                best, best_d, best_j = j, dd, j
        if best < 0:
            raise SystemExit("対応セルが見つからない")
        used.add(best_j)
        gap_max = max(gap_max, best_d)
        pairs.append((tc, ours[best], best_d))

    near: list[dict[str, Any]] = []
    far: list[dict[str, Any]] = []
    for tc, oc, _gap in pairs:
        item = {
            "x": round(tc["x"], 6),
            "y": round(tc["y"], 6),
            "d_tmr_mean": tc["d_mean"],
            "d_ours": oc["d"],
            "ratio": oc["d"] / tc["d_mean"] if tc["d_mean"] > 0.0 else None,
            "rel_gap": abs(oc["d"] - tc["d_mean"]) / max(tc["d_mean"], 1e-30),
        }
        (near if tc["d_mean"] < NEAR_WALL_LIMIT else far).append(item)

    near_ratio = [r["ratio"] for r in near if r["ratio"] is not None]
    far_ratio = [r["ratio"] for r in far if r["ratio"] is not None]
    far_worst = sorted(far, key=lambda r: -r["rel_gap"])[:8]

    report: dict[str, Any] = {
        "inputs": {"mindist": str(args.mindist), "csv": str(args.csv)},
        "definition_note": (
            "TMR=節点値・壁分節(segment)限定距離 / 当方=セル重心・最近傍壁面の平面距離。"
            "この 2 差が表れるのは設計どおりで、判定基準は承認待ち。"
        ),
        "n_cells": len(pairs),
        "centroid_match_gap_max": gap_max,
        "near_wall": {
            "limit_d_tmr_mean": NEAR_WALL_LIMIT,
            "ratio_ours_over_tmr": stats(near_ratio),
        },
        "far_field": {
            "ratio_ours_over_tmr": stats(far_ratio),
            "worst_relative_gaps": far_worst,
        },
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"centroid match gap max = {gap_max:.3e}")
    print(f"near-wall ratio(ours/tmr): {stats(near_ratio)}")
    print(f"far-field  ratio(ours/tmr): {stats(far_ratio)}")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
