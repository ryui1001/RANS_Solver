"""S6 2D 乱流 criteria の閾値導出(NASA TMR 収束データからのばらつき実測)。

役割:
  `programs/tests/criteria/turbulence_2d.toml` の数値根拠を機械的に出す。
  参照データ(TMR 公式)から (1) 同一格子レベルのコード間ばらつき(CFL3D ↔ FUN3D)、
  (2) 同一コードの格子 1 レベル差分、(3) 壁第一点 y+ 感度、(4) SA↔SST の model-form 差、
  (5) 後方段差の再付着点(実測と CFL3D 参照解)を求め、RSS 合成値まで出す。

主な公開関数:
  parse_tecplot_zones: Tecplot DAT(zone 付き)を zone 名ごとに数値行へ展開。
  relative_percent   : 基準値に対する相対差[%](絶対値)。
  rss                : 2 つの百分率の RSS 合成。
  zero_crossing      : Cf の負→正 ゼロ交差を線形内挿(再付着点)。
  derive_all         : 上 4 ケース分の測定値 dict。
  実行: python3 -m processing.s6_criteria_derivation --datasets <datasets/benchmarks/nasa_tmr> \
            --out ../../../results/S6/criteria_derivation_2d.json
  数値の定義と合否への対応は criteria 本文(`basis` と `[draft_notes]`)が正本。
  このスクリプトは基準値そのものを判定しない(導出専用)。

対応する設計書セクション:
  openspec/changes/s6-turbulence-2d/design.md D5(検証 3 例)・D9(自由流条件)、
  programs/tests/criteria/README.md「閾値の定め方」、criteria/turbulence_2d.toml [approval].basis
"""

from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
from typing import Any

# TMR の抗力係数 DAT の従属列順(先頭 3 列は N, h^2, h)
_FORCE_LABELS = ["C_L", "C_D", "C_Dp", "C_Dv"]


def parse_tecplot_zones(path: Path) -> dict[str, list[list[float]]]:
    """Tecplot DAT を zone 名ごとに数値行列表へ展開する。

    Args:
        path: `variables=` / `zone t="..."` ヘッダを持つ DAT ファイルのパス。

    Returns:
        zone 名 -> 数値行のリスト。zone が無いファイルは "default" に集約する。
        各行は空白区切り float。ヘッダ・コメント・数値化できない行は捨てる。
        行順はファイルの出現順のまま(整列は呼び出し側の責務)。
    """
    zones: dict[str, list[list[float]]] = {}
    current = "default"
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        lowered = stripped.lower().replace(" ", "")
        if lowered.startswith("zone"):
            match = re.search(r't\s*=\s*"?([^"\n]+)"?', stripped)
            current = match.group(1).strip() if match else f"zone{len(zones) + 1}"
            continue
        if lowered.startswith(("variables", "title", "filetype")):
            continue
        try:
            row = [float(field) for field in stripped.split()]
        except ValueError:
            continue
        zones.setdefault(current, []).append(row)
    return zones


def _by_first_column_desc(zones: dict[str, list[list[float]]]) -> dict[str, list[list[float]]]:
    """収束 DAT(先頭列 = 格子点数 N)を zone ごとに N 降順へ並べ替える。"""
    return {name: sorted(rows, key=lambda r: -r[0]) for name, rows in zones.items()}


def relative_percent(base: float, other: float) -> float:
    """base を基準にした other の相対差[%](絶対値)。base が 0 のときは 0 を返す。"""
    if base == 0.0:
        return 0.0
    return abs(base - other) / abs(base) * 100.0


def rss(*values: float) -> float:
    """百分率のばらつきを RSS(二乗和平方根)で合成する。"""
    return math.sqrt(sum(v * v for v in values))


def zero_crossing(x: list[float], y: list[float], x_min: float) -> float | None:
    """x > x_min で y が負から正へ変わる最初の位置を線形内挿で返す。

    Args:
        x: 単調増加とは限らない座標列(後方段差の x/H など)。
        y: x と同長の従属変数列(壁面剪断応力係数 Cf など)。
        x_min: 探索を始める下界(段差より下流に限るため 0.5 など)。

    Returns:
        ゼロ交差点。符号反転が無ければ None。厳密な 0 は符号変化として数えない。
    """
    previous: tuple[float, float] | None = None
    for xi, yi in zip(x, y):
        if xi < x_min:
            continue
        if yi > 0.0 and previous is not None and previous[1] < 0.0:
            x0, y0 = previous
            return x0 + (xi - x0) * (0.0 - y0) / (yi - y0)
        if yi != 0.0:
            previous = (xi, yi)
    return None


def _forces(path: Path, labels: list[str]) -> dict[str, dict[str, float]]:
    """抗力係数 DAT(C_L, C_D, C_Dp, C_Dv)からコード間・レベル差分・RSS を作る。"""
    zones = _by_first_column_desc(parse_tecplot_zones(path))
    codes = list(zones)
    if len(codes) < 2:
        raise ValueError(f"{path}: CFL3D/FUN3D の 2 zone が必要(zone={codes})")
    out: dict[str, dict[str, float]] = {}
    for index, label in enumerate(labels):
        column = 3 + index
        code = max(relative_percent(zones[codes[0]][k][column], zones[codes[1]][k][column])
                   for k in range(2))
        level = max(relative_percent(zones[name][0][column], zones[name][1][column])
                    for name in codes)
        out[label] = {"code_scatter_percent": round(code, 3),
                      "grid_level_percent": round(level, 3),
                      "rss_percent": round(rss(code, level), 3),
                      "finest_value": zones[codes[0]][0][column]}
    return out


def _two_zone_scalar(path: Path) -> dict[str, float]:
    """Cf / C_D の収束 DAT(2 zone・1 従属列)からコード間・レベル差分・RSS を作る。"""
    zones = _by_first_column_desc(parse_tecplot_zones(path))
    codes = list(zones)
    if len(codes) < 2:
        raise ValueError(f"{path}: 2 zone が必要(zone={codes})")
    code = relative_percent(zones[codes[0]][0][3], zones[codes[1]][0][3])
    level = max(relative_percent(zones[name][0][3], zones[name][1][3]) for name in codes)
    return {"code_scatter_percent": round(code, 3), "grid_level_percent": round(level, 3),
            "rss_percent": round(rss(code, level), 3)}


def _yplus_sensitivity(path: Path) -> dict[str, dict[str, dict[str, float]]]:
    """effect_yplus.dat(dmin, y+, C_d, C_f)で y+ 感度を最良点 y+=0.09 基準の[%]で出す。"""
    out: dict[str, dict[str, dict[str, float]]] = {}
    for model, rows in parse_tecplot_zones(path).items():
        rows.sort(key=lambda r: r[1])
        base = rows[0]
        per_model: dict[str, dict[str, float]] = {}
        for target in (0.19, 0.37, 0.74):
            row = min(rows, key=lambda r: abs(r[1] - target))
            if abs(row[1] - target) > 0.05:
                continue
            per_model[f"yplus_{row[1]}"] = {
                "cd_change_percent": round(relative_percent(base[2], row[2]), 3),
                "cf_change_percent": round(relative_percent(base[3], row[3]), 3)}
        out[model] = per_model
    return out


def _reattachment(root: Path) -> dict[str, float | None]:
    """後方段差の再付着点を、実測と CFL3D 参照解(モデル別)で求める。

    再付着点は「Cf が負から正へ変わる最初の位置」なので、探索は x 昇順で行う。
    """
    validation = root / "backstep2d" / "Backstep_validation"
    out: dict[str, float | None] = {}

    def load_xy(path: Path) -> tuple[list[float], list[float]]:
        rows = sorted(parse_tecplot_zones(path).get("default", []), key=lambda r: r[0])
        return [r[0] for r in rows], [r[1] for r in rows]

    xs, ys = load_xy(validation / "cf.exp.dat")
    measured = zero_crossing(xs, ys, 0.5)
    out["experiment_extracted"] = None if measured is None else round(measured, 4)
    out["experiment_nominal"] = 6.26
    out["experiment_nominal_uncertainty"] = 0.10
    for model in ("sa", "sst", "sstv", "w06", "kkl"):
        path = validation / f"backstep_cfl3d_cf_{model}.dat"
        if not path.exists():
            continue
        x_model, y_model = load_xy(path)
        value = zero_crossing(x_model, y_model, 0.5)
        out[f"cfl3d_{model}"] = None if value is None else round(value, 4)
    values = [v for k, v in out.items() if k.startswith("cfl3d_") and v is not None]
    if len(values) >= 2:
        out["model_form_spread"] = round(max(values) - min(values), 4)
    return out


def _model_form_bump2d(sa_path: Path, sst_path: Path, labels: list[str]) -> dict[str, float]:
    """bump2d 最細格子の CFL3D 値で SA → SST の差(model-form)を[%]で出す。

    実装誤差ではなくモデル形式の差として報告専用にする(criteria [model_form_report])。
    """
    sa = _by_first_column_desc(parse_tecplot_zones(sa_path))["CFL3D"]
    sst = _by_first_column_desc(parse_tecplot_zones(sst_path))["CFL3D"]
    out: dict[str, float] = {"grid_points": sa[0][0]}
    for index, label in enumerate(labels):
        column = 3 + index
        out[label] = round((sst[0][column] - sa[0][column]) / abs(sa[0][column]) * 100.0, 3)
    return out


def _model_form_at_lowest_yplus(path: Path) -> dict[str, float]:
    """effect_yplus.dat の最良 y+ 行で SA と SST の差(モデル形式の差)を[%]で出す。"""
    zones = parse_tecplot_zones(path)
    sa = min(zones["SA, CFL3D"], key=lambda r: r[1])
    sst = min(zones["SST/SST-V, CFL3D"], key=lambda r: r[1])
    return {"yplus_reference": sa[1],
            "cd_difference_percent": round(relative_percent(sa[2], sst[2]), 3),
            "cf_difference_percent": round(relative_percent(sa[3], sst[3]), 3)}


def derive_all(root: Path) -> dict[str, Any]:
    """criteria `turbulence_2d.toml` の根拠となる測定値を全ケース分まとめる。

    Args:
        root: `datasets/benchmarks/nasa_tmr` のパス(bump2d / flatplate2d / backstep2d を含む)。

    Returns:
        JSON 化できる dict。キーは criteria の `[thresholds.*]` に対応させる。

    Raises:
        FileNotFoundError: 必要な参照 DAT が root 配下に無い場合。
    """
    plate_validation = root / "flatplate2d" / "FlatPlate_validation"
    yplus_dat = plate_validation / "Effect_of_yplus" / "effect_yplus.dat"
    result: dict[str, Any] = {
        "reference_root": str(root),
        "method": ("同一格子レベルのコード間ばらつき(CFL3D↔FUN3D)と格子 1 レベル差分、"
                   "壁第一点 y+ 感度を RSS 合成。再付着点は Cf 負→正のゼロ交差線形内挿"),
        "bump2d_SA": _forces(root / "bump2d" / "SA" / "force_convergence.dat", _FORCE_LABELS),
        "bump2d_SST": _forces(root / "bump2d" / "SST" / "force_convergence_sst.dat",
                              _FORCE_LABELS),
        "bump2d_model_form": _model_form_bump2d(
            root / "bump2d" / "SA" / "force_convergence.dat",
            root / "bump2d" / "SST" / "force_convergence_sst.dat", _FORCE_LABELS),
        "flatplate2d_cf_x097": _two_zone_scalar(
            root / "flatplate2d" / "FlatPlate" / "SA" / "cf_convergence.dat"),
        "flatplate2d_cd": _two_zone_scalar(
            root / "flatplate2d" / "FlatPlate" / "SA" / "drag_convergence.dat"),
        "flatplate2d_yplus_sensitivity": _yplus_sensitivity(yplus_dat),
        "flatplate2d_model_form": _model_form_at_lowest_yplus(yplus_dat),
        "backstep2d_reattachment": _reattachment(root),
    }
    return result


def _print_summary(result: dict[str, Any]) -> None:
    """導出 JSON の主要内容を標準出力へ出す(criteria 本文の値と目視照合するため)。"""
    for section in ("bump2d_SA", "bump2d_SST"):
        for quantity, values in result[section].items():
            print(f"{section} {quantity:5s} code={values['code_scatter_percent']:.3f}% "
                  f"level={values['grid_level_percent']:.3f}% rss={values['rss_percent']:.3f}%")
    for key in ("flatplate2d_cf_x097", "flatplate2d_cd"):
        print(f"{key}: rss={result[key]['rss_percent']:.3f}%")
    for key in ("bump2d_model_form", "flatplate2d_model_form"):
        print(f"{key}: {result[key]}")
    yplus = result["flatplate2d_yplus_sensitivity"]
    for model in ("SA, CFL3D", "SST/SST-V, CFL3D"):
        print(f"y+ 感度 {model}: {yplus[model]}")
    print("reattachment:", result["backstep2d_reattachment"])


def main(argv: list[str] | None = None) -> int:
    """引数を受け取って導出 JSON を書き、要約を標準出力へ出す。"""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--datasets", type=Path, required=True,
                        help="datasets/benchmarks/nasa_tmr へのパス")
    parser.add_argument("--out", type=Path, required=True,
                        help="導出 JSON の出力先(例: results/S6/criteria_derivation_2d.json)")
    args = parser.parse_args(argv)

    result = derive_all(args.datasets)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"書き出し: {args.out}")
    _print_summary(result)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
