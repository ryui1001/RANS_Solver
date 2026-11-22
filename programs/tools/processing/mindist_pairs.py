"""mindist のセル対応付け・分類と判定量の共有供給元。"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from processing.field_io import FieldDump
from processing.mesh_reader import TecplotZone


@dataclass(frozen=True)
class ClassifiedPairs:
    """近傍・遠方と格子由来の壁接分類。"""

    near: list[dict[str, Any]]
    far: list[dict[str, Any]]
    wall_adjacent: list[dict[str, Any]]
    near_interior: list[dict[str, Any]]
    split_note: str
    _near_centroids: list[tuple[float, float]] = field(default_factory=list, repr=False)


def tmr_cells(zone: TecplotZone) -> list[dict[str, float]]:
    """mindist zone を 1 要素=セルへ展開し、重心(算術平均)と節点 d の統計を出す。

    floor はその zone の節点 d の最小値(= 第一セル高さ)。壁に接するセルの比較に使う。
    """
    xs, ys, dv = zone.coords["X"], zone.coords["Y"], zone.coords["MinDistancetoNearestWall"]
    floor = min(dv)
    out: list[dict[str, float]] = []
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
                "floor": floor,
            }
        )
    return out


def ours_cells(csv_path: Path) -> list[dict[str, float]]:
    """ダンプ CSV を読む。n_wall_faces 列が無い旧 CSV は -1(分類不能)とする。"""
    out: list[dict[str, float]] = []
    with csv_path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["d_defined"] != "1":
                continue
            raw_wall = row.get("n_wall_faces")
            out.append(
                {
                    "x": float(row["x"]),
                    "y": float(row["y"]),
                    "d": float(row["d"]),
                    "n_wall": float(raw_wall) if raw_wall not in (None, "") else -1.0,
                }
            )
    return out


def pair_cells(
    tmr: list[dict[str, float]], ours: list[dict[str, float]],
) -> tuple[list[tuple[dict[str, float], dict[str, float], float]], float]:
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
    return pairs, gap_max


def classify_pairs(
    pairs: list[tuple[dict[str, float], dict[str, float], float]], near_limit: float,
) -> ClassifiedPairs:
    near: list[dict[str, Any]] = []
    far: list[dict[str, Any]] = []
    near_centroids: list[tuple[float, float]] = []
    for tc, oc, _gap in pairs:
        ratio = oc["d"] / tc["d_mean"] if tc["d_mean"] > 0.0 else None
        # 壁接セルの判定量: 参照の床値 Δ(zone 別最小)が第一セル高さ。重心はその半分にある。
        dev_floor = oc["d"] / (tc["floor"] / 2.0) - 1.0 if tc["floor"] > 0.0 else None
        item: dict[str, Any] = {
            "x": round(tc["x"], 6),
            "y": round(tc["y"], 6),
            "d_tmr_mean": tc["d_mean"],
            "d_tmr_floor": tc["floor"],
            "d_ours": oc["d"],
            "n_wall_faces": oc["n_wall"],
            "ratio": ratio,
            "ratio_vs_floor_half": None if dev_floor is None else dev_floor + 1.0,
            "rel_gap": abs(oc["d"] - tc["d_mean"]) / max(tc["d_mean"], 1e-30),
        }
        (near if tc["d_mean"] < near_limit else far).append(item)
        if tc["d_mean"] < near_limit:
            near_centroids.append((oc["x"], oc["y"]))

    if all(oc["n_wall"] >= 0.0 for _, oc, _ in pairs):
        wall_adjacent: list[dict[str, Any]] = [r for r in near if r["n_wall_faces"] >= 1.0]
        near_interior: list[dict[str, Any]] = [r for r in near if r["n_wall_faces"] < 1.0]
        split_note = "CSV の n_wall_faces(格子から機械的に分類)"
    else:
        wall_adjacent, near_interior = [], near
        split_note = "分類不能(CSV に n_wall_faces 列が無い。ダンプを再生成すること)"
    return ClassifiedPairs(near, far, wall_adjacent, near_interior, split_note, near_centroids)


def scope_frame(pairs: ClassifiedPairs) -> pd.DataFrame:
    """分類結果の近傍行だけを当方重心で返す。行順は ``near`` と同じ。

    入力は ``classify_pairs`` の戻り値。既存の報告用行辞書とその丸め座標は変更しない。
    遠方や分類不能のセルを壁接と見なさず、判定量の式もここには置かない。
    """
    columns = ["x", "y", "d_ours", "d_tmr_mean", "d_tmr_floor", "n_wall_faces",
               "ratio", "ratio_vs_floor_half", "rel_gap", "wall_adjacent"]
    wall_ids = {id(row) for row in pairs.wall_adjacent}
    records = [dict(row, x=x, y=y, wall_adjacent=id(row) in wall_ids)
               for row, (x, y) in zip(pairs.near, pairs._near_centroids, strict=True)]
    frame = pd.DataFrame(records, columns=columns)
    frame["wall_adjacent"] = frame["wall_adjacent"].astype(bool)
    return frame


def field_cells(fd: FieldDump) -> list[dict[str, float]]:
    """flow ダンプの定義済みセルを CSV と同じ対応付け入力へ変換する。"""
    cells = fd.cells
    return [{"x": float(cells["x"][i]), "y": float(cells["y"][i]),
             "d": float(cells["d"][i]), "n_wall": float(cells["n_wall_faces"][i])}
            for i in range(fd.n_cells) if cells["d_defined"][i] == 1.0]


def ratios(rows: list[dict[str, Any]]) -> list[float]:
    return [float(r["ratio"]) for r in rows if r["ratio"] is not None]


def half_gaps(rows: list[dict[str, Any]]) -> list[float]:
    return [abs(float(r["ratio"]) - 0.5) for r in rows if r["ratio"] is not None]


def floor_devs(rows: list[dict[str, Any]]) -> list[float]:
    return [abs(float(r["ratio_vs_floor_half"]) - 1.0) for r in rows
            if r["ratio_vs_floor_half"] is not None]


def one_gaps(rows: list[dict[str, Any]]) -> list[float]:
    return [abs(value - 1.0) for value in ratios(rows)]
