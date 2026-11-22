"""1 ケースの場・判定量・未実施理由を、計画と同じ図集合へ描く。"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import textwrap
import tomllib
from dataclasses import replace
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
from processing.case_violations import (
    FIGURE_FIELDS,
    REGISTRY,
    CaseSpec,
    case_mindist_pairs,
    load_thresholds,
    local_field,
    mindist_measurements,
    not_run_note,
    planned_figures,
    status_of,
)
from processing.field_derived import derived_cells
from processing.field_io import read_field_dump
from processing.mindist_pairs import scope_frame

try:
    fm.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
    plt.rcParams["font.family"] = "Noto Sans CJK JP"
    FONT_READY = True
except (OSError, RuntimeError):
    FONT_READY = False

SHAPE_NOTE = "矩形は cell_h と面積からの復元（ダンプはセル頂点列を持たない）"


class FigureSetError(RuntimeError):
    """保存後の PNG 集合が計画と一致しない。既存ファイルは削除しない。"""


def load_case(name: str, manifest: Path) -> CaseSpec:
    """パスは CLI と同じ作業ディレクトリ基準。参照はここで Path に変換する。"""
    data = tomllib.loads(manifest.read_text(encoding="utf-8"))
    if data["schema_version"] != 1:
        raise ValueError("未対応のマニフェスト版です")
    case = next(c for c in data["case"] if c["name"] == name)
    # 実行指定は case 直下。描画 CLI 自身は計算コマンドを実行しない。
    if not isinstance(case["cmd"], list) or case["timeout_s"] <= 0:
        raise ValueError("ケースの実行指定が不正です")
    return CaseSpec(name, case["kind"], Path(case["stem"]), Path(case["criteria"]),
                    {k: Path(v) for k, v in case.get("references", {}).items()})


def planned(case: str, manifest: Path) -> list[str]:
    """期待図集合の正本へ委譲する。ダンプは読まない。"""
    spec = load_case(case, manifest)
    return planned_figures(spec, load_thresholds(spec.criteria))


def _height(table: dict[str, np.ndarray]) -> tuple[np.ndarray, float]:
    h = table.get("h", np.zeros(len(table["x"])))
    adjacent = table.get("n_wall_faces", np.zeros(len(h))) >= 1
    good = np.isfinite(h) & (h > 0)
    selected = h[good & adjacent] if np.any(good & adjacent) else h[good]
    h_ref = float(np.median(selected)) if selected.size else 1.
    return h, h_ref


def rectangles(table: dict[str, np.ndarray]) -> tuple[np.ndarray, str]:
    """頂点を捏造した厳密形状ではなく、ダンプ寸法による軸並み矩形を返す。"""
    h, h_ref = _height(table)
    note = ""
    if "volume" in table:
        volume = table["volume"]
        with np.errstate(invalid="ignore", divide="ignore"):
            dy = np.where(h > 0, h, np.sqrt(volume))
            dx = np.where(h > 0, volume / h, dy)
    else:
        dx, dy = h.copy(), h.copy()
        note = "体積列の無い CSV のため h の正方形"
    bad = ~np.isfinite(dx) | ~np.isfinite(dy) | (dx <= 0) | (dy <= 0)
    if np.any(bad):
        dx = np.where(~np.isfinite(dx) | (dx <= 0), h_ref / 10, dx)
        dy = np.where(~np.isfinite(dy) | (dy <= 0), h_ref / 10, dy)
        note += f" 退化矩形 {np.count_nonzero(bad)} 件の表示寸法に下限 h_ref/10 を使用"
    offsets = np.array([[-.5, -.5], [.5, -.5], [.5, .5], [-.5, .5]])
    centers = np.column_stack((table["x"], table["y"]))
    return centers[:, None, :] + offsets * np.stack((dx, dy), axis=1)[:, None, :], note


def zoom_window(table: dict[str, np.ndarray], x: np.ndarray, y: np.ndarray,
                values: np.ndarray) -> tuple[tuple[float, float, float, float], float]:
    """壁接重心 bbox から開始し、判定行の表示率で最大 4 回拡幅する。"""
    _h, h_ref = _height(table)
    adjacent = table.get("n_wall_faces", np.zeros(len(table["x"]))) >= 1
    base_x = table["x"][adjacent] if np.any(adjacent) else table["x"]
    base_y = table["y"][adjacent] if np.any(adjacent) else table["y"]
    if not len(base_x):
        return (0., 1., -.5, .5), 0.
    xmax, xmin = float(base_x.max()), float(base_x.min())
    ymid = float((base_y.min() + base_y.max()) / 2)
    length = max(20 * h_ref, .10 * (xmax - xmin))
    judged = ~np.isnan(values)
    fraction = 0.
    for _ in range(5):
        bounds = (xmax - 3 * length, xmax + .5 * length,
                  ymid - .5 * length, ymid + .5 * length)
        inside = (x >= bounds[0]) & (x <= bounds[1]) & (y >= bounds[2]) & (y <= bounds[3])
        fraction = float(np.count_nonzero(inside & judged) / judged.sum()) if judged.any() else 0.
        if not judged.any() or fraction >= .9:
            break
        length *= 2
    return bounds, fraction


def _draw(ax: Any, table: dict[str, np.ndarray], wall: dict[str, np.ndarray],
          values: np.ndarray, scope: str, style: str, limit: float | None) -> Any:
    """NaN は背景のまま。mask の赤は生の比が 1 を超えた行に限る。"""
    source = wall if scope == "wall" else table
    polygons, _note = rectangles(table)
    ax.add_collection(PolyCollection(polygons, facecolors="#eeeeee", edgecolors="#dddddd"))
    x, y = source["x"], source["y"]
    if scope == "wall":
        ax.scatter(x, y, color="#dddddd", s=14)

    def paint(mask: np.ndarray, **kwargs: Any) -> Any:
        if scope == "wall":
            if "array" in kwargs:
                kwargs["c"] = kwargs.pop("array")
            return ax.scatter(x[mask], y[mask], s=24, **kwargs)
        collection = PolyCollection(polygons[mask], **kwargs)
        ax.add_collection(collection)
        return collection

    used = ~np.isnan(values)
    if style == "mask":
        assert limit is not None
        ratio = values / limit
        paint(used & (ratio <= 1), facecolors="none", edgecolors="green")
        artist = paint(used & (ratio > 1), facecolors="red", edgecolors="red")
    else:
        colors = values
        kwargs: dict[str, Any] = {"cmap": "viridis"}
        if style == "margin":
            assert limit is not None
            with np.errstate(divide="ignore", invalid="ignore"):
                colors = np.log10(values / limit)
            finite = colors[np.isfinite(colors)]
            low = min(-1., float(finite.min())) if finite.size else -1.
            high = max(1., float(finite.max())) if finite.size else 1.
            kwargs = {"cmap": "coolwarm", "norm": TwoSlopeNorm(0., low, high)}
        valid = np.isfinite(colors)
        artist = paint(valid, array=colors[valid], **kwargs)
        # log10(0) は負の無限大。有限値へ置換せず別色と注記で示す。
        paint(used & np.isneginf(colors), facecolors="blue", edgecolors="blue")
        paint(used & np.isposinf(colors), facecolors="red", edgecolors="red")
    ax.autoscale_view()
    ax.set(xlabel="x", ylabel="y")
    return artist


def map_figure(table: dict[str, np.ndarray], wall: dict[str, np.ndarray],
               values: np.ndarray, limit: float | None, style: str,
               scope: str) -> tuple[Any, str]:
    """全体と壁直上ズームを必ず同じ値・色範囲で描く。"""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    artist = None
    for ax, title in zip(axes, ("全体", "壁直上ズーム")):
        artist = _draw(ax, table, wall, values, scope, style, limit)
        ax.set_title(title)
    axes[0].set_aspect("equal", adjustable="datalim")
    source = wall if scope == "wall" else table
    bounds, fraction = zoom_window(table, source["x"], source["y"], values)
    axes[1].set_xlim(bounds[:2])
    axes[1].set_ylim(bounds[2:])
    if style != "mask" and np.any(~np.isnan(values)):
        fig.subplots_adjust(right=.84, wspace=.35)
        color_axis = fig.add_axes((.88, .27, .015, .58))
        fig.colorbar(artist, cax=color_axis, label="log10(local/limit)（0 が閾値）" if
                     style == "margin" else "値")
    _polys, shape_note = rectangles(table)
    coverage = (f"判定セルの {fraction:.1%} を表示。" if np.any(~np.isnan(values))
                else "判定セルなし（表示割合は未定義）。")
    note = (f"合否未使用は淡色背景。{coverage}"
            f"x と y の縮尺は等しくない。窓 x=[{bounds[0]:.6g}, {bounds[1]:.6g}], "
            f"y=[{bounds[2]:.6g}, {bounds[3]:.6g}]。{shape_note}")
    if style == "margin":
        note += " log10(0)=-∞ は青、+∞ は赤。負値の対数は未定義。"
    return fig, note


def _save(fig: Any, path: Path, title: str, note: str) -> None:
    fig.suptitle(title, fontsize=10)
    footer = SHAPE_NOTE + "\n" + note
    if not FONT_READY:
        footer += "\nフォント未解決 / Font unresolved"
    fig.text(.02, .01, "\n".join(textwrap.wrap(footer, 100, replace_whitespace=False)),
             fontsize=7, va="bottom")
    fig.subplots_adjust(bottom=.27, top=.85)
    try:
        fig.savefig(path, dpi=150)
    finally:
        plt.close(fig)


def _overview(rows: list[dict[str, Any]]) -> Any:
    fig, ax = plt.subplots(figsize=(14, 10))
    ax.set_xscale("log")
    ax.axvline(1., color="black", linestyle="--")
    for i, row in enumerate(rows):
        status, ratio = row["status"], row["ratio"]
        if status in ("skip", "not_run"):
            text = "skip（閾値空欄）" if status == "skip" else "not_run（未実施）"
            ax.text(.02, i, text, color="gray", transform=ax.get_yaxis_transform())
        elif ratio > 0 and np.isfinite(ratio):
            ax.scatter(ratio, i, color="green" if status == "pass" else "red")
        else:
            ax.text(.55, i, f"{status}: 比={ratio}（対数軸外）",
                    transform=ax.get_yaxis_transform(), color="green" if status == "pass" else "red")
    ax.set_yticks(range(len(rows)), [r["key"] for r in rows], fontsize=7)
    ax.set_ylim(len(rows) - .5, -.5)
    ax.set_xlabel("measured/limit（1 が閾値）")
    fig.subplots_adjust(left=.40)
    return fig


def _diagnostic_note(key: str | None) -> str:
    if key is None or REGISTRY[key].quantity == "cf":
        return "基準なし。実測の壁面 Cf 分布（供給された行のみ、判定未使用）"
    return "基準なし。この量は今回のダンプから供給できない（供給元は 3 章以降）"


def plot_case(case: str, manifest: Path, *, stem: Path | None = None,
              out: Path | None = None) -> dict[str, Any]:
    """図一覧は JSON 配列、戻り値は case と figures を持つ辞書。"""
    spec = load_case(case, manifest)
    if stem is not None:
        spec = replace(spec, stem=stem)
    thresholds = load_thresholds(spec.criteria)
    paths = planned_figures(spec, thresholds)
    out = out if out is not None else Path("results/S6") / case
    (out / "fig").mkdir(parents=True, exist_ok=True)
    fd = (read_field_dump(spec.stem) if spec.kind == "flow" and
          Path(f"{spec.stem}.rsfld").is_file() else None)
    table = fd.cells if fd is not None else {k: np.array([]) for k in ("x", "y", "h")}
    if spec.kind == "mesh" and spec.stem.is_file():
        table = {k: v.to_numpy(dtype=float) for k, v in pd.read_csv(spec.stem).items()}
    wall = fd.wall if fd is not None else {k: np.array([]) for k in ("x", "y", "cf")}
    fields = derived_cells(fd) if fd is not None else {}
    pairs = case_mindist_pairs(spec)
    frame = scope_frame(pairs) if pairs is not None else None
    measurements = {key: value for key, value in
                    mindist_measurements(spec, classified=pairs).items()
                    if load_thresholds(spec.criteria)[key] is not None}
    locals_: dict[str, np.ndarray | None] = {}
    rows = []
    for key, rule in REGISTRY.items():
        values = local_field(fd, key, mindist_pairs=frame)
        if values is not None and "mindist_" in key:
            assert frame is not None
            aligned = np.full(len(table["x"]), np.nan)
            indices = {(x, y): i for i, (x, y) in enumerate(zip(table["x"], table["y"]))}
            for x, y, value in zip(frame["x"], frame["y"], values, strict=True):
                aligned[indices[(x, y)]] = value
            values = aligned
        locals_[key] = values
        measured = measurements.get(key)
        # mindist の測定可否と集約は共有判定だけに任せる。局所値で代用しない。
        if (measured is None and values is not None and key in
                ("wall_distance.mindist_near_interior_max_rel_err",
                 "wall_distance.mindist_near_interior_p95_rel_err")
                and rule.scope == "wall" and rule.reduce == "max" and
                np.any(~np.isnan(values))):
            used = values[~np.isnan(values)]
            measured = float(used.max()) if used.size else None
        if measured is None and values is not None and key.startswith("flatplate2d.yplus"):
            used = values[~np.isnan(values)]
            measured = float(used.max()) if used.size else None
        limit = thresholds[key]
        ratio = measured / limit if measured is not None and limit not in (None, 0) else measured
        status = status_of(key, thresholds, measured)
        note = not_run_note(spec, key, fd=fd) if status == "not_run" else ""
        if status == "not_run" and key.startswith("flatplate2d.yplus") and fd is not None:
            values = fd.wall.get("y_plus")
            if values is not None and np.any(~np.isnan(values)):
                note = "層流実行のため乱流 y+ 判定は未実施"
                measured = float(values[~np.isnan(values)].max())
                if limit is not None and limit != 0:
                    status = "pass" if measured <= limit else "fail"
                    ratio = measured / limit
                else:
                    ratio = measured
        if rule.figure == "diagnostic" and status == "not_run":
            note = _diagnostic_note(key)
        rows.append({"key": key, "scope": rule.scope, "measured": measured, "limit": limit,
                     "ratio": ratio, "status": status,
                     "n_cells": int(np.count_nonzero(~np.isnan(values)))
                     if values is not None else 0, "note": note})
    with (out / "violations.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    entries: list[dict[str, str]] = []
    geometry_note = rectangles(table)[1] if len(table["x"]) else ""
    if spec.kind == "mesh":
        entries.extend({"path": f"fig/{i:02d}_{field}.png", "kind": "field", "status": "no_field",
                        "note": "mesh ケースには流れ場なし"}
                       for i, field in enumerate(FIGURE_FIELDS, 1))
    for path in paths:
        if not path.endswith(".png"):
            continue
        name = Path(path).stem
        status, note = "written", ""
        if name == "00_criteria_overview":
            kind, fig = "overview", _overview(rows)
        elif name.startswith("violation_"):
            key, style = name[len("violation_"):].rsplit("_", 1)
            kind = "violation_" + style
            values = locals_[key]
            if values is None or not np.any(~np.isnan(values)):
                reason = "データなし。" + not_run_note(spec, key, fd=fd)
                if key.startswith("flatplate2d.yplus") and fd is not None:
                    values = fd.wall.get("y_plus")
                if values is not None and np.any(~np.isnan(values)):
                    fig, note = map_figure(table, wall, values, thresholds[key], style,
                                           REGISTRY[key].scope)
                    for ax in fig.axes[:2]:
                        ax.text(.5, .5, reason, ha="center", transform=ax.transAxes)
                    status = "no_field"
                else:
                    source = wall if REGISTRY[key].scope == "wall" else table
                    fig, note = map_figure(table, wall, np.full(len(source["x"]), np.nan),
                                           thresholds[key], style, REGISTRY[key].scope)
                    for ax in fig.axes:
                        ax.text(.5, .5, reason, ha="center", transform=ax.transAxes)
                    note = reason + " " + note
                    status = "no_reference" if "参照" in reason else "no_field"
            else:
                fig, note = map_figure(table, wall, values, thresholds[key], style,
                                       REGISTRY[key].scope)
        elif name.startswith("diagnostic_") or name == "80_wall_cf":
            kind = "diagnostic" if name.startswith("diagnostic_") else "field"
            fig, ax = plt.subplots(figsize=(13, 5))
            status = "no_reference"
            if name == "80_wall_cf":
                key = "80_wall_cf"
            else:
                key = name.removeprefix("diagnostic_")
            note = _diagnostic_note(None if key == "80_wall_cf" else key)
            if key == "80_wall_cf" or REGISTRY[key].quantity == "cf":
                if len(wall["x"]):
                    order = np.argsort(wall["x"])
                    ax.plot(wall["x"][order], wall["cf"][order], label="実測の壁面 Cf（判定未使用）")
                    ax.legend()
                ax.set(xlabel="x", ylabel="Cf")
            else:
                ax.set_axis_off()
            ax.text(.5, .9, note, ha="center", transform=ax.transAxes, fontsize=9)
        else:
            kind = "field"
            field = name.split("_", 1)[1]
            if field == "yplus" and (name == "fig/06_yplus.png" or fd is not None):
                values = wall.get("y_plus")
            else:
                values = fields.get(field)
            if values is None or not len(values) or not np.any(~np.isnan(values)):
                fig, ax = plt.subplots(figsize=(13, 5))
                status, note = "no_field", "データなし。場が未供給"
                ax.text(.5, .5, note, ha="center", transform=ax.transAxes)
            else:
                fig, note = map_figure(table, wall, values, None, "field",
                                       "wall" if field == "yplus" else "cell")
        if geometry_note and geometry_note not in note:
            note += " " + geometry_note
        _save(fig, out / path, name, note)
        entries.append({"path": path, "kind": kind, "status": status, "note": note})
    (out / "fig/manifest.json").write_text(json.dumps(entries, ensure_ascii=False, indent=2)
                                          + "\n", encoding="utf-8")
    expected = {p for p in paths if p.startswith("fig/") and p.endswith(".png")}
    written = {p.relative_to(out).as_posix() for p in (out / "fig").glob("*.png")}
    if expected != written:
        raise FigureSetError(f"図集合が計画と一致しません。"
                             f"不足={sorted(expected - written)}、余剰={sorted(written - expected)}")
    return {"case": case, "figures": entries}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--stem", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--plan", action="store_true")
    args = parser.parse_args(argv)
    if args.plan:
        print("\n".join(planned(args.case, args.manifest)))
    else:
        try:
            plot_case(args.case, args.manifest, stem=args.stem, out=args.out)
        except FigureSetError as exc:
            print(str(exc), file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
