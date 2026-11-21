"""`mindist_compare` の合否判定(承認済み基準のみを使う)の回帰テスト。

criteria `turbulence_2d.toml` [thresholds.wall_distance] の mindist 判定キーを読む側・
判定する側の契約を見ている(2026-11-22 の実測で、壁に接するセルと接しないセルを分けた):
  1) 閾値は toml から読む。コード側に数値を置かない(正本は criteria)
  2) キーが空欄(未承認)なら判定せず skip として返す。表その物が無い設定誤りは raise
  3) 壁接セルは |ratio-0.5|(参照側の節点値は壁面上節点に床値が入る)、接しない近傍セルは
     |ratio-1| の p95 と判定帯を越える割合の 2 条件で見る
  4) 母集団が空の分類は「判定不能」として raise(pass でも fail でもない)
実データ(datasets/ の mindist.dat)は使わず、合成 ratio だけで判定ロジックを検証する。
実格子との突き合わせ自体は `programs/tools/scripts/mindist_compare.py` の実行記録が正本。
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import mindist_compare as mc
import pytest

REPO = Path(__file__).resolve().parents[3]
CRITERIA = REPO / "programs" / "tests" / "criteria" / "turbulence_2d.toml"

# 判定条件の数値は criteria が正本。ここでは「キーが揃っていれば判定できる」ことだけ見る。
TH: dict[str, float] = {
    "mindist_wall_adjacent_gap_vs_half_max": 0.02,
    "mindist_near_interior_p95_rel_err": 1.0e-6,
    "mindist_near_interior_outlier_frac_max": 0.01,
    "mindist_nearwall_d_tmr_max": 0.05,
    "mindist_outlier_band": 1.0e-3,
}


def _toml(body: str) -> str:
    return f"schema_version = 1\nstatus = 'approved'\n\n[thresholds.wall_distance]\n{body}\n"


def _body(blank: str | None = None) -> str:
    """判定キーを全部並べ、`blank` に挙げたキーだけ空欄(未承認)にして返す。"""
    lines = []
    for key in mc.CRITERIA_KEYS:
        lines.append(f'{key} = ""' if key == blank else f"{key} = {TH[key]!r}")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- criteria を読む側
def test_reads_all_keys_when_filled(tmp_path: Path) -> None:
    path = tmp_path / "crit.toml"
    path.write_text(_toml(_body()), encoding="utf-8")
    values, missing = mc.read_mindist_criteria(path)
    assert missing == []
    assert values == TH


def test_blank_key_is_reported_as_unjudged(tmp_path: Path) -> None:
    """承認前の空欄(= "")は判定しない。skip 対象として返す(pass にしない)。"""
    key = "mindist_near_interior_p95_rel_err"
    path = tmp_path / "crit.toml"
    path.write_text(_toml(_body(blank=key)), encoding="utf-8")
    values, missing = mc.read_mindist_criteria(path)
    assert missing == [key]
    assert key not in values


def test_missing_table_raises(tmp_path: Path) -> None:
    path = tmp_path / "crit.toml"
    path.write_text("schema_version = 1\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="thresholds.wall_distance"):
        mc.read_mindist_criteria(path)


def test_repo_criteria_declares_all_keys() -> None:
    """本物の criteria に判定キーが揃って存在すること(欠落で黙って skip しないための検査)。"""
    if not CRITERIA.is_file():
        pytest.skip(f"criteria が無い: {CRITERIA}")
    values, missing = mc.read_mindist_criteria(CRITERIA)
    assert set(values) | set(missing) == set(mc.CRITERIA_KEYS)
    assert all(value > 0.0 for value in values.values())


# ---------------------------------------------------------------- 判定する側
def test_pass_within_all_limits() -> None:
    """壁接は 0.5 に一致し、非接は機械精度で、外れがちょうど上限(1%)なら pass(上限込み)。"""
    wall = [0.5] * 31 + [0.5 - 1.0e-4]
    interior = [1.0 + 1.0e-10] * 99 + [1.0 + 1.0e-2]
    verdict = mc.mindist_verdict(wall, interior, TH)
    assert verdict["verdict"] == "pass"
    by_id = {str(c["id"]): c for c in verdict["checks"]}
    assert by_id["mindist_near_interior_outlier_frac_max"]["measured"] == pytest.approx(0.01)


def test_wall_adjacent_gap_exceeding_fails() -> None:
    """壁接セルが 0.5 から離れている(壁面の位置取り違いなど)と fail。"""
    verdict = mc.mindist_verdict([0.5] * 15 + [0.5 - 0.05], [1.0] * 50, TH)
    by_id: dict[str, dict[str, Any]] = {str(c["id"]): c for c in verdict["checks"]}
    assert by_id["mindist_wall_adjacent_gap_vs_half_max"]["status"] == "fail"
    assert by_id["mindist_near_interior_p95_rel_err"]["status"] == "pass"
    assert verdict["verdict"] == "fail"


def test_p95_exceeding_fails() -> None:
    """p95 だけが閾値を越えるケース(判定帯は越えないので外れ条件は pass のまま)。"""
    interior = [1.0] * 94 + [1.0 + 1.0e-3] * 6
    verdict = mc.mindist_verdict([0.5] * 8, interior, TH)
    by_id = {str(c["id"]): c for c in verdict["checks"]}
    assert by_id["mindist_near_interior_p95_rel_err"]["status"] == "fail"
    assert by_id["mindist_near_interior_outlier_frac_max"]["status"] == "pass"
    assert verdict["verdict"] == "fail"


def test_outlier_fraction_exceeding_fails() -> None:
    """判定帯を越えるセルが上限割合を超えた瞬間に fail。"""
    loose = dict(TH, mindist_near_interior_p95_rel_err=1.0)  # 条件を 1 つ無効化して分離
    interior = [1.0] * 95 + [1.0 + 1.0e-2] * 5
    verdict = mc.mindist_verdict([0.5] * 8, interior, loose)
    by_id = {str(c["id"]): c for c in verdict["checks"]}
    assert by_id["mindist_near_interior_outlier_frac_max"]["n_outliers"] == 5
    assert by_id["mindist_near_interior_outlier_frac_max"]["measured"] == pytest.approx(0.05)
    assert verdict["verdict"] == "fail"


@pytest.mark.parametrize("wall, interior", [([], [1.0]), ([0.5], []), ([], [])])
def test_empty_population_raises(wall: list[float], interior: list[float]) -> None:
    """どちらかの母集団が 0 件は判定不能。skip でも pass でもなく raise で止める。"""
    with pytest.raises(SystemExit, match="0 件"):
        mc.mindist_verdict(wall, interior, TH)


def test_percentile_matches_stats_table() -> None:
    """p95 の定義を統計表(stats)と同じインデックス切り捨てに保つ。"""
    vals = [float(i) for i in range(100)]
    assert mc.percentile(vals, 0.95) == mc.stats(vals)["p95"]
    assert mc.percentile([3.0], 0.95) == 3.0
    with pytest.raises(SystemExit, match="分位点"):
        mc.percentile([], 0.95)
