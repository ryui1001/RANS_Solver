"""criteria の判定量と描画対象を結ぶ共有 registry。"""

from __future__ import annotations

import math
import sys
import tomllib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from processing.field_io import FieldDump, read_field_dump
from processing.mesh_reader import read_tecplot_fe_quad
from processing.mindist_pairs import (
    ClassifiedPairs,
    classify_pairs,
    field_cells,
    floor_devs,
    one_gaps,
    ours_cells,
    pair_cells,
    tmr_cells,
)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from mindist_compare import CRITERIA_KEYS, mindist_verdict


@dataclass(frozen=True)
class ViolationSpec:
    """閾値の数値を持たない、局所量・集約・図の対応。"""

    key: str
    scope: str
    quantity: str
    reduce: str
    figure: str


@dataclass(frozen=True)
class CaseSpec:
    """場の有無と参照元を明示するケース入力。"""

    name: str
    kind: str
    stem: Path
    criteria: Path
    references: dict[str, Path]


REGISTRY: dict[str, ViolationSpec] = {
    key: ViolationSpec(key, scope, quantity, reduce, figure)
    for key, scope, quantity, reduce, figure in (
        ("wall_distance.max_rel_err_analytic_structured", "cell",
         "wall_distance_analytic_rel_err", "max", "map_both"),
        ("wall_distance.max_err_vs_mesh_wall_over_cell_width", "cell",
         "wall_distance_mesh_error_over_width", "max", "map_both"),
        ("wall_distance.mindist_nearwall_p95_rel_err", "cell",
         "unused_mindist_nearwall_rel_err", "p95", "none"),
        ("wall_distance.mindist_nearwall_outlier_frac_max", "global",
         "unused_mindist_outlier_fraction", "mean", "none"),
        ("wall_distance.mindist_nearwall_d_tmr_max", "cell",
         "mindist_scope_definition", "max", "none"),
        ("wall_distance.mindist_outlier_band", "global",
         "unused_mindist_outlier_band", "max", "none"),
        ("wall_distance.mindist_wall_adjacent_floor_ratio_max_dev", "cell",
         "mindist_floor_ratio_dev", "max", "map_both"),
        ("wall_distance.mindist_near_interior_p95_rel_err", "cell",
         "mindist_interior_ratio_dev", "p95", "map_both"),
        ("wall_distance.mindist_near_interior_max_rel_err", "cell",
         "mindist_interior_ratio_dev", "max", "map_both"),
        ("flatplate2d.cf_x097_rel_tol", "wall", "cf", "location", "diagnostic"),
        ("flatplate2d.cd_rel_tol", "global", "cd", "mean", "diagnostic"),
        ("flatplate2d.yplus_max_sst", "wall", "yplus_sst", "max", "map_both"),
        ("flatplate2d.yplus_max_sa", "wall", "yplus_sa", "max", "map_both"),
        ("bump2d_sa.cl_rel_tol", "global", "cl", "mean", "diagnostic"),
        ("bump2d_sa.cd_rel_tol", "global", "cd", "mean", "diagnostic"),
        ("bump2d_sa.cd_p_rel_tol", "global", "cd_p", "mean", "diagnostic"),
        ("bump2d_sa.cd_v_rel_tol", "global", "cd_v", "mean", "diagnostic"),
        ("bump2d_sst.cl_rel_tol", "global", "cl", "mean", "diagnostic"),
        ("bump2d_sst.cd_rel_tol", "global", "cd", "mean", "diagnostic"),
        ("bump2d_sst.cd_p_rel_tol", "global", "cd_p", "mean", "diagnostic"),
        ("bump2d_sst.cd_v_rel_tol", "global", "cd_v", "mean", "diagnostic"),
        ("backstep2d.reattach_vs_exp_abs_tol", "line", "cf_zero", "location", "diagnostic"),
        ("backstep2d.reattach_vs_same_model_ref_abs_tol", "line",
         "cf_zero", "location", "diagnostic"),
        ("mms.tol_p", "global", "mms_order_error", "max", "none"),
    )
}

FIGURE_FIELDS = ("mach", "cp", "speed", "grad_p_norm", "vorticity_z", "yplus", "nu_ratio")
LAMINAR_YPLUS_NOTE = "層流実行のため乱流 y+ 判定は未実施"


class JudgmentError(RuntimeError):
    """実施した判定が成立しない。未実施や未承認とは区別する。"""


def criteria_sections(criteria: Path) -> dict[str, dict[str, object]]:
    """``thresholds`` 直下の判定テーブルだけを読む。設定不備は空表にしない。"""
    data = tomllib.loads(criteria.read_text(encoding="utf-8"))
    thresholds = data.get("thresholds")
    if not isinstance(thresholds, dict) or not thresholds:
        raise ValueError(f"{criteria} に [thresholds.*] がありません")
    sections: dict[str, dict[str, object]] = {}
    for section, table in thresholds.items():
        if not isinstance(table, dict):
            # Python 引数の型ではなく、読み込んだ TOML のスキーマ不備。
            raise ValueError(f"判定セクションがテーブルではありません: {section}")  # noqa: TRY004
        sections[section] = table
    return sections


def load_thresholds(criteria: Path) -> dict[str, float | None]:
    """閾値の唯一の読込口。空文字だけを未承認として扱う。"""
    result: dict[str, float | None] = {}
    for section, table in criteria_sections(criteria).items():
        for name, value in table.items():
            key = f"{section}.{name}"
            if value == "":
                result[key] = None
            elif (isinstance(value, (int, float)) and not isinstance(value, bool)
                  and math.isfinite(value)):
                result[key] = float(value)
            else:
                raise ValueError(f"閾値は有限の数値または空文字でなければなりません: {key}")
    return result


def status_of(key: str, thresholds: dict[str, float | None], measured: float | None) -> str:
    """未承認、未実施、有限の測定値による合否を混ぜない。未知キーは設定不備。"""
    limit = thresholds[key]
    if limit is None:
        return "skip"
    if measured is None:
        return "not_run"
    return "pass" if math.isfinite(measured) and measured <= limit else "fail"


def local_field(
    fd: FieldDump | None, key: str, *, mindist_pairs: pd.DataFrame | None = None,
) -> np.ndarray | None:
    """閾値で割る前の局所量を返す。供給できない参照や場は捏造しない。

    mindist 配列は ``scope_frame`` と同じ行数・順序。別の母集団や未定義量は NaN とし、
    判定対象外を安全側のゼロで塗らない。積分量の寄与分解は返さない。
    y+ は明示された ``meta.turbulence_model`` がキーのモデルと一致するときだけ供給する。
    現在の層流ダンプにはこの宣言がないので None を返し、判定値に流用させない。
    """
    quantity = REGISTRY[key].quantity
    if quantity in ("mindist_floor_ratio_dev", "mindist_interior_ratio_dev"):
        if mindist_pairs is None:
            return None
        frame = mindist_pairs
        wall = frame["wall_adjacent"].to_numpy(dtype=bool)
        is_floor = quantity == "mindist_floor_ratio_dev"
        column = "ratio_vs_floor_half" if is_floor else "ratio"
        mask = (wall if is_floor else ~wall) & frame[column].notna().to_numpy(dtype=bool)
        rows = frame.loc[mask].to_dict(orient="records")
        values = floor_devs(rows) if is_floor else one_gaps(rows)
        result = np.full(len(frame), np.nan, dtype=np.float64)
        result[mask] = values
        return result
    if fd is not None and quantity in ("yplus_sa", "yplus_sst"):
        model = str(fd.meta.get("turbulence_model", "")).lower()
        if (model == "laminar" and quantity in ("yplus_sa", "yplus_sst") and
                np.any(~np.isnan(fd.wall["y_plus"]))):
            return fd.wall["y_plus"].copy()
        if quantity == f"yplus_{model}":
            return fd.wall["y_plus"].copy()
        if (model == "laminar" and quantity in ("yplus_sa", "yplus_sst")):
            used = fd.wall["y_plus"][~np.isnan(fd.wall["y_plus"])]
            return float(used.max()) if used.size else None
    # 解析形状・格子境界への厳密参照は現行ダンプに無い。d 自身を誤差の代わりにしない。
    return None


def _reference_ready(case: CaseSpec, name: str) -> bool:
    """参照が宣言され、そのパスが実在するファイルであるときだけ使用可能とする。"""
    reference = case.references.get(name)
    return reference is not None and reference.is_file()


def planned_figures(case: CaseSpec, thresholds: dict[str, float | None]) -> list[str]:
    """出力先からの相対パスを返す。参照の実在だけ確認し、ファイルの内容は読まない。"""
    if case.kind not in ("mesh", "flow"):
        raise ValueError(f"未知のケース種別です: {case.kind}")
    figures = ["fig/00_criteria_overview.png", "violations.csv"]
    if case.kind == "flow":
        figures.extend(f"fig/{i:02d}_{name}.png" for i, name in enumerate(FIGURE_FIELDS, start=1))
        figures.append("fig/80_wall_cf.png")
    for key, spec in REGISTRY.items():
        if thresholds[key] is None or spec.figure == "none":
            continue
        if case.kind == "mesh" and not key.startswith("wall_distance."):
            continue
        if "mindist_" in key and not _reference_ready(case, "mindist"):
            continue
        if spec.figure in ("map_both", "map_margin"):
            figures.append(f"fig/violation_{key}_margin.png")
            if spec.figure == "map_both":
                figures.append(f"fig/violation_{key}_mask.png")
        elif spec.figure == "diagnostic" and case.kind == "flow":
            figures.append(f"fig/diagnostic_{key}.png")
    return figures


def not_run_note(case: CaseSpec, key: str, *, fd: FieldDump | None = None) -> str:
    """一覧用の未実施理由。参照欠落とモデル不一致を status とは別に伝える。"""
    quantity = REGISTRY[key].quantity
    if "mindist_" in key and not _reference_ready(case, "mindist"):
        return "mindist 参照データなし"
    if fd is not None and quantity.startswith("yplus_"):
        model = str(fd.meta.get("turbulence_model", "")).lower()
        if model in ("", "none", "laminar"):
            return LAMINAR_YPLUS_NOTE
        if quantity != f"yplus_{model}":
            return "判定キーと実行の乱流モデルが異なるため未実施"
    return "判定量が未供給のため未実施"


def case_mindist_pairs(case: CaseSpec) -> ClassifiedPairs | None:
    """ケースの対応付け・分類を供給する。参照や入力がなければ判定を試みない。

    描画側はこの戻り値に ``scope_frame`` を適用するだけでよい。CSV と二進ダンプは
    同じ行形式へ変換し、その後は同じ対応付け・分類・判定経路を通す。
    """
    if case.kind not in ("mesh", "flow"):
        raise ValueError(f"未知のケース種別です: {case.kind}")
    source = case.stem if case.kind == "mesh" else Path(f"{case.stem}.rsfld")
    if not _reference_ready(case, "mindist") or not source.is_file():
        return None
    reference = case.references["mindist"]
    thresholds = load_thresholds(case.criteria)
    near_limit = thresholds["wall_distance.mindist_nearwall_d_tmr_max"]
    if near_limit is None:
        return None
    try:
        tmr = [cell for zone in read_tecplot_fe_quad(reference) for cell in tmr_cells(zone)]
        ours = ours_cells(source) if case.kind == "mesh" else field_cells(read_field_dump(case.stem))
        if len(tmr) != len(ours):
            raise JudgmentError(f"セル数が一致しない: mindist {len(tmr)} vs dump {len(ours)}")
        pairs, _gap_max = pair_cells(tmr, ours)
        return classify_pairs(pairs, near_limit)
    except SystemExit as exc:
        raise JudgmentError(str(exc)) from exc


class _Unprovided:
    """引数省略と、対応付けを実施して得た None を区別する。"""


_UNPROVIDED = _Unprovided()


def mindist_measurements(
    case: CaseSpec, *, classified: ClassifiedPairs | None | _Unprovided = _UNPROVIDED,
) -> dict[str, float]:
    """3 判定値を既存の判定関数で測る。渡された分類結果は再計算しない。

    引数省略時は従来どおり対応付けを行う。明示された None は未実施を表す。
    未実施は空辞書、判定不能は例外にする。
    """
    if isinstance(classified, _Unprovided):
        classified = case_mindist_pairs(case)
    if classified is None:
        return {}
    loaded = load_thresholds(case.criteria)
    thresholds: dict[str, float] = {}
    for name in CRITERIA_KEYS:
        limit = loaded[f"wall_distance.{name}"]
        if limit is None:
            return {}
        thresholds[name] = limit
    try:
        verdict = mindist_verdict(floor_devs(classified.wall_adjacent),
                                  one_gaps(classified.near_interior), thresholds)
    except SystemExit as exc:
        raise JudgmentError(str(exc)) from exc
    return {f"wall_distance.{check['id']}": float(check["measured"])
            for check in verdict["checks"]}
