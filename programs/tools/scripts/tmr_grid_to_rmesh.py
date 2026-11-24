"""TMR 2D 格子(PLOT3D + .nmf)を内部形式 .rmesh へ変換する CLI。

使い方(リポジトリ直下):
  PYTHONPATH=programs/tools python3 programs/tools/scripts/tmr_grid_to_rmesh.py \
    --grid datasets/benchmarks/nasa_tmr/bump2d/Grids/bump_1levelsdown_705x321.p2dfmt.gz \
    --nmf  datasets/benchmarks/nasa_tmr/bump2d/Grids/bump_1levelsdown_705x321.nmf \
    --out  results/S6/mesh/bump2d_1levdn.rmesh \
    --report results/S6/mesh/bump2d_1levdn.report.json \
    [--mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat]

役割:
  読み込み(processing.mesh_reader)→ ゾーン融合 → 厚み 1 層押し出し → 品質検査 →
  書き出しを 1 回で実行し、機械読取の JSON レポートを残す。壁距離ファイル
  (--mindist)を渡すと、**パッチ名と実測壁位置の突き合わせ**を報告する
  (.nmf のラベルが物理と合うかの独立確認。不一致は warning として出し、変換は止める)。

主な公開関数:
  convert(args) : 上記一式を行ってレポート dict を返す。
  main()        : argparse エントリ。
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # programs/tools

from processing.grid2d import merge_plot3d_2d
from processing.mesh_reader import read_nmf, read_plot3d_p2d, read_tecplot_fe_quad
from processing.rmesh import extrude_2d, quality_report, write_rmesh

_NEAR_FLOOR_FACTOR = 50.0  # 床値のこの倍率までを「壁に接する節点」とみなす(診断専用)


def _mindist_index(path: Path) -> tuple[dict[tuple[int, int], float], float, float]:
    """mindist ファイルの節点値を (丸めキー -> d) にまとめ、(index, 床値, tol) を返す。"""
    xs: list[float] = []
    ys: list[float] = []
    ds: list[float] = []
    for zone in read_tecplot_fe_quad(path):
        names = [k for k in zone.coords
                 if "mindist" in k.lower() or "distance" in k.lower()]
        if len(names) != 1:
            raise ValueError(f"{path}: expected one mindist/distance variable, found {names}")
        xs += zone.coords["X"]
        ys += zone.coords["Y"]
        ds += zone.coords[names[0]]
    span = max(max(xs) - min(xs), max(ys) - min(ys))
    tol = 1e-6 * span / 1e3
    index: dict[tuple[int, int], float] = {}
    for x, y, d in zip(xs, ys, ds, strict=True):
        key = (math.floor(x / tol), math.floor(y / tol))
        if key not in index or d < index[key]:  # 壁の両側など同座標なら小さい方を使う
            index[key] = d
    return index, min(ds), tol


def _patch_wall_check(grid, index: dict[tuple[int, int], float], floor_value: float,
                      tol: float) -> dict[str, Any]:
    """パッチごとに壁距離の実測分布を出し、壁として接する節点数を数える(診断のみ)。"""
    out: dict[str, Any] = {}
    for name, edges in grid.edges_by_patch.items():
        vals: list[float] = []
        seen: set[tuple[int, int]] = set()
        for u, v in edges:
            for node in (grid.nodes[u], grid.nodes[v]):
                key = (math.floor(node[0] / tol), math.floor(node[1] / tol))
                if key in seen:
                    continue
                seen.add(key)
                if key in index:
                    vals.append(index[key])
        vals.sort()
        out[name] = {
            "n_nodes_found": len(vals),
            "mindist_min": vals[0] if vals else None,
            "mindist_median": vals[len(vals) // 2] if vals else None,
            "n_nodes_near_floor": sum(1 for d in vals if d <= _NEAR_FLOOR_FACTOR * floor_value),
        }
    return out


def convert(grid_path: Path, nmf_path: Path, out_path: Path, thickness: float,
            mindist_path: Path | None) -> dict[str, Any]:
    blocks = read_plot3d_p2d(grid_path)
    nmf = read_nmf(nmf_path)
    grid = merge_plot3d_2d(blocks, nmf)
    mesh = extrude_2d(grid, thickness=thickness)
    qual = quality_report(mesh)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_rmesh(out_path, mesh)

    report: dict[str, Any] = {
        "input": {"grid": str(grid_path), "nmf": str(nmf_path), "mindist": str(mindist_path)
                  if mindist_path else None},
        "thickness": thickness,
        "merge": grid.report,
        "quality": qual,
        "patch_names": mesh.patches,
        "axis_note": (
            "TMR の 2D 格子は平面上の鉛直軸を z、面法線を y と呼ぶ(.nmf のラベルはこれ)。"
            "当変換は平面を (x, y) に置き厚み方向を z に押し出すため、.nmf ラベルの z/y は"
            "当ソルバの座標軸とは対応しない。ラベルは元名をそのまま保持し、押し出し前後の"
            "面だけ zmin/zmax に改名した。"
        ),
        "warnings": [],
    }
    if grid.report.get("nmf_block_index_renumbered"):
        report["warnings"].append(
            ".nmf の Block# 列が 1..n の順列でなかったため出現順へ振り直した: "
            f"as written = {grid.report['nmf_block_index_as_written']}")
    if mindist_path is not None:
        index, floor_value, tol = _mindist_index(mindist_path)
        wall = _patch_wall_check(grid, index, floor_value, tol)
        report["mindist"] = {"file": str(mindist_path), "floor_value": floor_value,
                             "near_floor_factor": _NEAR_FLOOR_FACTOR}
        report["patch_wall_check"] = wall
        limit = _NEAR_FLOOR_FACTOR * floor_value
        for name, info in wall.items():
            median = info["mindist_median"]
            if median is None:
                report["warnings"].append(f"patch {name}: no mindist node matched the geometry")
                continue
            wallish = "solid" in name or "wall" in name
            if wallish and median > limit:
                report["warnings"].append(
                    f"patch {name} is named as a wall but its median mindist "
                    f"{median:.6g} >> floor {floor_value:.6g}")
            if not wallish and median <= limit:
                report["warnings"].append(
                    f"patch {name} is not named as a wall but its median mindist "
                    f"{median:.6g} sits at the wall (floor {floor_value:.6g})")
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--grid", required=True, type=Path, help=".p2dfmt / .p2dfmt.gz")
    ap.add_argument("--nmf", required=True, type=Path, help="対応する .nmf")
    ap.add_argument("--out", required=True, type=Path, help="出力 .rmesh")
    ap.add_argument("--report", type=Path, default=None, help="JSON レポートの出力先")
    ap.add_argument("--thickness", type=float, default=1.0, help="押し出し厚み(既定 1)")
    ap.add_argument("--mindist", type=Path, default=None,
                    help="壁距離ファイル(節点値)。指定するとパッチ名と突き合わせる")
    args = ap.parse_args(argv)

    report = convert(args.grid, args.nmf, args.out, args.thickness, args.mindist)
    if args.report is not None:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=1, ensure_ascii=False), encoding="utf-8")
    q = report["quality"]
    m = report["merge"]
    print(f"  nodes {m['n_nodes_before_merge']} -> {m['n_nodes']} "
          f"(merged {m['n_merged_nodes']}), cells {q['n_cells']}, "
          f"interior faces {q['n_interior_faces']}, boundary faces {q['n_boundary_faces']}")
    summary = ", ".join("{}={}".format(k, v["n_faces"]) for k, v in q["patches"].items())
    print(f"  patches: {summary}")
    print(f"  volume_total={q['volume_total']:.10g} min={q['volume_min']:.6g} "
          f"max={q['volume_max']:.6g}")
    for w in report["warnings"]:
        print(f"  WARNING: {w}")
    print(f"  wrote {args.out}")
    return 1 if report["warnings"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
