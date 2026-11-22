"""mindist.dat(TMR 節点値)と rmesh_field_dump CSV(当方 セル重心値)の突き合わせ。

使い方(リポジトリ直下):
  python3 programs/tools/scripts/mindist_compare.py \
    --mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat \
    --csv results/S6/mesh/jet2d_3levdn.cells.csv \
    --out results/S6/mesh/jet2d_3levdn.mindist_compare.json \
    --criteria programs/tests/criteria/turbulence_2d.toml

位置づけ: `--criteria` を渡すと、criteria に人間承認済みの数値だけで合否を出す。
判定キーが空欄(未承認)のときは判定せず verdict=skip で返す(pass にしない)。
  1) TMR は節点値・当方はセル重心値 -> 4 節点平均で近似してから比較する
  2) TMR の MinDistancetoNearestWall は壁面の**分節(segment)限定距離**、
     当方の d は最近傍壁**面**の平面距離 -> 壁真上以外では系統的にズレる
  3) 2026-11-22 実測で判明: mindist.dat は**壁面上の節点に 0 でなく床値(第一セル高さ Δ)を
     入れる**(zone 別の節点 d の最小値が Δ で、その節点の y は壁面上と第一内側の 2 列にまたがる)。
     よって壁に接する第一層セルを 4 節点平均で比べるのは参照側の節点刻みを測るだけになる。
     壁接セルは 4 節点平均を使わず、**ファイル内に定義された床値 Δ へ向けて**
     max |d_ours/(Δ/2) - 1| を判定する(2026-11-22 第 4 回承認)。
壁接/非接の分類は CSV の n_wall_faces(格子から機械的に求めた値)でやる。位置の仮定はしない。
判定するのは壁直上の局所セル(TMR 側 4 節点平均 d < 定義値)だけ。遠方は 2) の定義差が
支配的なため分布記録のみとし、合否へ使わない(承認済みの扱い)。
閾値そのものは人間承認なしには書かない(AGENTS: AI は数値を埋めない)。
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import tomllib
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # programs/tools

from processing.mesh_reader import TecplotZone, read_tecplot_fe_quad

NEAR_WALL_LIMIT = 0.05  # --criteria 無し(診断のみ)のときの「壁直上の局所セル」分類
# 判定に使うキー(2026-11-22 第 4 回承認。壁接は床値 Δ 基準、非接は節点平均比で見る)
CRITERIA_KEYS = (
    "mindist_wall_adjacent_floor_ratio_max_dev",
    "mindist_near_interior_p95_rel_err",
    "mindist_near_interior_max_rel_err",
    "mindist_nearwall_d_tmr_max",
)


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


def percentile(sorted_vals: list[float], q: float) -> float:
    """統計表と同じ定義(インデックス切り捨て)で分位点を取る。空 lists は不可。"""
    if not sorted_vals:
        raise SystemExit("分位点の計算対象が空(判定不能を pass にしない)")
    return sorted_vals[min(len(sorted_vals) - 1, int(q * len(sorted_vals)))]


def read_mindist_criteria(path: Path) -> tuple[dict[str, float], list[str]]:
    """criteria toml の [thresholds.wall_distance] から判定キーを読む。

    戻り値は (数値として入ったキー, 空欄・欠落のキー)。空欄があっても raise せず、
    呼び手が skip として扱えるようにする(未承認を pass にしないための手順)。
    表その物が無い場合は設定誤りなので raise する。ここで値を作る・緩めることはしない。
    """
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    table = data.get("thresholds", {}).get("wall_distance")
    if not isinstance(table, dict):
        raise SystemExit(f"{path} に [thresholds.wall_distance] が無い")
    values: dict[str, float] = {}
    missing: list[str] = []
    for key in CRITERIA_KEYS:
        value = table.get(key)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            values[key] = float(value)
        else:
            missing.append(key)
    return values, missing


def mindist_verdict(
    wall_adjacent_dev: list[float],
    interior_gap: list[float],
    thresholds: dict[str, float],
) -> dict[str, Any]:
    """壁直上セルを壁接/非接に分けて承認済み条件を適用する(2026-11-22 第 4 回承認)。

    壁接セル(第一層): 4 節点平均は参照側の節点刻みに汚されるので、ファイル内の床値 Δ へ
      向けて比較する。判定量は max |d_ours/(Δ/2) - 1| <= mindist_wall_adjacent_floor_ratio_max_dev
    壁に接しない近傍セル: 4 節点平均が重心値の近似として成立する範囲。判定量は |ours/tmr-1| の
      p95 <= mindist_near_interior_p95_rel_err と、max <= mindist_near_interior_max_rel_err
      (p95 だけだと少数の大外れを通すため max 条項を別に置く。旧来の『帯を越える割合』は
      第 4 回承認で廃止)
    どちらかの母集団が空なら判定不能として raise する(pass でも fail でもない)。
    """
    if not wall_adjacent_dev:
        raise SystemExit("壁に接する近傍セルが 0 件(分類不能を pass にしない)")
    if not interior_gap:
        raise SystemExit("壁に接しない近傍セルが 0 件(判定不能を pass にしない)")
    dev = sorted(abs(value) for value in wall_adjacent_dev)
    gaps = sorted(abs(value) for value in interior_gap)
    p95 = percentile(gaps, 0.95)
    checks: list[dict[str, Any]] = [
        {
            "id": "mindist_wall_adjacent_floor_ratio_max_dev",
            "measured": dev[-1],
            "limit": thresholds["mindist_wall_adjacent_floor_ratio_max_dev"],
            "n_cells": len(dev),
        },
        {
            "id": "mindist_near_interior_p95_rel_err",
            "measured": p95,
            "limit": thresholds["mindist_near_interior_p95_rel_err"],
            "n_cells": len(gaps),
        },
        {
            "id": "mindist_near_interior_max_rel_err",
            "measured": gaps[-1],
            "limit": thresholds["mindist_near_interior_max_rel_err"],
            "n_cells": len(gaps),
        },
    ]
    for check in checks:
        check["status"] = "pass" if check["measured"] <= check["limit"] else "fail"
    verdict = "fail" if any(check["status"] == "fail" for check in checks) else "pass"
    return {
        "verdict": verdict,
        "judged_scope": "壁直上の局所セルのみ(壁接は床値 Δ 基準、非接は節点平均比)。"
                         "遠方は定義差のため分布記録専用",
        "checks": checks,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mindist", required=True, type=Path)
    ap.add_argument("--csv", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--criteria", type=Path, default=None,
                    help="承認済み閾値を入れた turbulence_2d.toml(省略時は診断のみ)")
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

    thresholds: dict[str, float] = {}
    missing_keys: list[str] = list(CRITERIA_KEYS)
    if args.criteria is not None:
        thresholds, missing_keys = read_mindist_criteria(args.criteria)
    near_limit = thresholds.get("mindist_nearwall_d_tmr_max", NEAR_WALL_LIMIT)

    near: list[dict[str, Any]] = []
    far: list[dict[str, Any]] = []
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

    if all(oc["n_wall"] >= 0.0 for _, oc, _ in pairs):
        wall_adjacent: list[dict[str, Any]] = [r for r in near if r["n_wall_faces"] >= 1.0]
        near_interior: list[dict[str, Any]] = [r for r in near if r["n_wall_faces"] < 1.0]
        split_note = "CSV の n_wall_faces(格子から機械的に分類)"
    else:
        wall_adjacent, near_interior = [], near
        split_note = "分類不能(CSV に n_wall_faces 列が無い。ダンプを再生成すること)"

    def ratios(rows: list[dict[str, Any]]) -> list[float]:
        return [float(r["ratio"]) for r in rows if r["ratio"] is not None]

    def half_gaps(rows: list[dict[str, Any]]) -> list[float]:
        return [abs(float(r["ratio"]) - 0.5) for r in rows if r["ratio"] is not None]

    def floor_devs(rows: list[dict[str, Any]]) -> list[float]:
        return [abs(float(r["ratio_vs_floor_half"]) - 1.0) for r in rows
                if r["ratio_vs_floor_half"] is not None]

    def one_gaps(rows: list[dict[str, Any]]) -> list[float]:
        return [abs(value - 1.0) for value in ratios(rows)]

    wall_ratio = ratios(wall_adjacent)
    interior_ratio = ratios(near_interior)
    far_ratio = ratios(far)
    far_worst = sorted(far, key=lambda r: -r["rel_gap"])[:8]

    report: dict[str, Any] = {
        "inputs": {"mindist": str(args.mindist), "csv": str(args.csv),
                   "criteria": str(args.criteria) if args.criteria else None},
        "definition_note": (
            "TMR=節点値・壁分節(segment)限定距離 / 当方=セル重心・最近傍壁面の平面距離。"
            "壁面上の節点には 0 でなく床値(第一セル高さ Δ)が入るため、壁に接する第一層セルを "
            "4 節点平均で比べると ratio=0.5 になる(2026-11-22 実測)。壁接セルは床値 Δ 基準で、"
            "接しない近傍セルは 4 節点平均比で見る。"
        ),
        "n_cells": len(pairs),
        "centroid_match_gap_max": gap_max,
        "near_wall": {
            "limit_d_tmr_mean": near_limit,
            "limit_source": "criteria" if thresholds else "既定値(診断分類のみ)",
            "wall_adjacent": {
                "n": len(wall_adjacent),
                "n_ratio_undefined": len(wall_adjacent) - len(wall_ratio),
                "split_basis": split_note,
                "judged_quantity": "abs(d_ours/(floor/2) - 1)",
                "dev_vs_floor_half": stats(floor_devs(wall_adjacent)),
                "report_only_ratio_ours_over_tmr": stats(wall_ratio),
                "report_only_abs_gap_vs_half": stats(half_gaps(wall_adjacent)),
            },
            "not_wall_adjacent": {
                "n": len(near_interior),
                "n_ratio_undefined": len(near_interior) - len(interior_ratio),
                "judged_quantity": "abs(d_ours/d_tmr_mean - 1)",
                "ratio_ours_over_tmr": stats(interior_ratio),
                "abs_gap_vs_one": stats(one_gaps(near_interior)),
            },
        },
        "far_field": {
            "ratio_ours_over_tmr": stats(far_ratio),
            "worst_relative_gaps": far_worst,
            "judged": False,
            "note": "定義差が支配的なため分布記録専用(2026-11-22 第 3 回承認で判定対象外)",
        },
    }
    verdict = "skip"
    if args.criteria is not None:
        if missing_keys:
            report["criteria_judgment"] = {
                "file": str(args.criteria),
                "verdict": "skip",
                "reason": "判定キーが未記入(人間承認待ち)",
                "missing_keys": missing_keys,
            }
            print(f"criteria judgment: skip(未承認キー {len(missing_keys)} 件: "
                  f"{', '.join(missing_keys)})")
        else:
            report["criteria_judgment"] = {
                "file": str(args.criteria),
                "thresholds": thresholds,
                **mindist_verdict(floor_devs(wall_adjacent), one_gaps(near_interior), thresholds),
            }
            judgment = report["criteria_judgment"]
            verdict = str(judgment["verdict"])
            for check in judgment["checks"]:
                print(f"  {check['id']}: measured={check['measured']:.3e} "
                      f"limit={check['limit']:.3e} {check['status']}")
            print(f"criteria judgment: {verdict}(壁直上のみ。壁接 {len(wall_adjacent)} + "
                  f"非接 {len(near_interior)} セル)")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"centroid match gap max = {gap_max:.3e}")
    print(f"near-wall wall-adjacent abs(d/(floor/2)-1): {stats(floor_devs(wall_adjacent))}")
    print(f"near-wall wall-adjacent ratio(ours/tmr、報告のみ): {stats(wall_ratio)}")
    print(f"near-wall not-adjacent abs(ratio-1): {stats(one_gaps(near_interior))}")
    print(f"far-field ratio(ours/tmr): {stats(far_ratio)}")
    print(f"wrote {args.out} (verdict={verdict})")
    return 1 if verdict == "fail" else 0


if __name__ == "__main__":
    raise SystemExit(main())
