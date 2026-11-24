"""判定量の共有供給元、4 状態、ケース別の期待図集合を検査する。"""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import mindist_compare as mc
import numpy as np
import pytest
from processing import case_violations as cv
from processing.field_io import FieldDump, pack_field_dump, read_field_dump
from processing.mesh_reader import read_tecplot_fe_quad
from processing.mindist_pairs import classify_pairs, ours_cells, pair_cells, tmr_cells

CRITERIA = Path(__file__).resolve().parents[3] / "programs/tests/criteria/turbulence_2d.toml"
WALL_KEY = "wall_distance.mindist_wall_adjacent_floor_ratio_max_dev"
P95_KEY = "wall_distance.mindist_near_interior_p95_rel_err"
MAX_KEY = "wall_distance.mindist_near_interior_max_rel_err"
MESH_CASE = cv.CaseSpec("jet2d_mesh", "mesh", Path("cells.csv"), CRITERIA,
                        {"mindist": Path("mindist.dat")})


def _case(tmp_path: Path) -> cv.CaseSpec:
    """壁接・非接近傍・遠方を各 1 セル持つ。CSV は参照とは逆順にする。"""
    ref = tmp_path / "mindist.dat"
    text = 'VARIABLES = "X"\n"Y"\n"MinDistancetoNearestWall"\n'
    for i, d in enumerate((0.01, 0.02, 1.0)):
        text += (f'ZONE T="z{i}"\n Nodes=4, Elements=1, ZONETYPE=FEQuadrilateral\n'
                 ' DATAPACKING=BLOCK\n DT=(DOUBLE DOUBLE DOUBLE )\n'
                 f'{i} {i + 1} {i + 1} {i}\n0 0 1 1\n'
                 f'{d} {d} {d} {d}\n1 2 3 4\n')
    ref.write_text(text, encoding="utf-8")
    cells = tmp_path / "cells.csv"
    cells.write_text(
        "x,y,d,d_defined,n_wall_faces\n"
        "2.50000001,0.50000001,0.4,1,0\n"
        "1.50000001,0.50000001,0.025,1,0\n"
        "0.50000001,0.50000001,0.00525,1,1\n",
        encoding="utf-8",
    )
    return replace(MESH_CASE, stem=cells, references={"mindist": ref})


def test_registry_covers_every_criteria_key() -> None:
    sections = cv.criteria_sections(CRITERIA)
    keys = {f"{s}.{k}" for s, table in sections.items() for k in table}
    assert len(keys) == 24
    assert set(cv.REGISTRY) == keys
    assert all(key == spec.key for key, spec in cv.REGISTRY.items())
    assert "approval" not in sections and "comparison_protocol" not in sections
    # 未承認（空欄）キーは 2026-11-24 第 5 回承認で mms.tol_p = 0.05 が入り 5 → 4 になった。
    # 残る 4 キーは後方段差の同一モデル参照差 1 と、不使用のまま残した mindist 旧キー 3。
    # キー名で固定しているので、承認で空欄が増減したらこの集合を意図的に更新する必要がある。
    unapproved = {k for k, v in cv.load_thresholds(CRITERIA).items() if v is None}
    assert unapproved == {
        "backstep2d.reattach_vs_same_model_ref_abs_tol",
        "wall_distance.mindist_nearwall_p95_rel_err",
        "wall_distance.mindist_nearwall_outlier_frac_max",
        "wall_distance.mindist_outlier_band",
    }


def test_registry_keeps_scalars_diagnostic_and_unused_keys_off_maps() -> None:
    assert len(cv.REGISTRY) == 24
    for key, spec in cv.REGISTRY.items():
        if key.endswith(("cd_rel_tol", "cl_rel_tol", "cd_p_rel_tol", "cd_v_rel_tol",
                         "cf_x097_rel_tol", "reattach_vs_exp_abs_tol",
                         "reattach_vs_same_model_ref_abs_tol")):
            assert spec.figure == "diagnostic"
        elif key in {"mms.tol_p", "wall_distance.mindist_nearwall_d_tmr_max",
                     "wall_distance.mindist_nearwall_p95_rel_err",
                     "wall_distance.mindist_nearwall_outlier_frac_max",
                     "wall_distance.mindist_outlier_band"}:
            assert spec.figure == "none"
        else:
            assert spec.figure == "map_both"


def test_blank_threshold_is_skip_not_pass() -> None:
    th = cv.load_thresholds(CRITERIA)
    key = "backstep2d.reattach_vs_same_model_ref_abs_tol"
    assert th[key] is None
    assert cv.status_of(key, th, 0.4) == "skip"
    assert cv.status_of(key, th, None) == "skip"


def test_measured_none_with_threshold_is_not_run() -> None:
    assert cv.status_of("flatplate2d.cd_rel_tol", cv.load_thresholds(CRITERIA), None) == "not_run"


def test_pass_and_fail_status() -> None:
    th = cv.load_thresholds(CRITERIA)
    limit = th[P95_KEY]
    assert limit is not None
    assert cv.status_of(P95_KEY, th, limit / 10) == "pass"
    assert cv.status_of(P95_KEY, th, limit) == "pass"
    assert cv.status_of(P95_KEY, th, limit * 10) == "fail"
    assert cv.status_of(P95_KEY, th, float("nan")) == "fail"
    with pytest.raises(KeyError):
        cv.status_of("unknown.key", th, 0.0)


def test_thresholds_are_loaded_from_input_not_python_constants(tmp_path: Path) -> None:
    path = tmp_path / "criteria.toml"
    path.write_text('[thresholds.wall_distance]\nmindist_near_interior_p95_rel_err = 7.0\n',
                    encoding="utf-8")
    assert cv.load_thresholds(path) == {P95_KEY: 7.0}
    assert cv.status_of(P95_KEY, cv.load_thresholds(path), 6.0) == "pass"


@pytest.mark.parametrize("body", ["status = 'approved'", "[thresholds]\na = 1",
                                  "[thresholds.a]\nb = true", "[thresholds.a]\nb = '未承認'"])
def test_invalid_criteria_does_not_silently_skip(tmp_path: Path, body: str) -> None:
    path = tmp_path / "invalid.toml"
    path.write_text(body, encoding="utf-8")
    with pytest.raises(ValueError):
        cv.load_thresholds(path)


def test_mesh_case_does_not_plan_field_figures(tmp_path: Path) -> None:
    reference = tmp_path / "mindist.dat"
    reference.touch()  # 計画は参照の実在だけを見る。実測は別テストで固定する。
    case = replace(MESH_CASE, references={"mindist": reference})
    planned = cv.planned_figures(case, cv.load_thresholds(CRITERIA))
    assert "fig/00_criteria_overview.png" in planned
    assert "violations.csv" in planned
    assert not [p for p in planned if any(s in p for s in ("mach", "cp", "yplus", "wall_cf",
                                                          "diagnostic_"))]
    assert f"fig/violation_{WALL_KEY}_margin.png" in planned
    assert f"fig/violation_{WALL_KEY}_mask.png" in planned
    assert len(planned) == len(set(planned))


def test_flow_plans_fields_diagnostics_and_only_available_mindist_maps(tmp_path: Path) -> None:
    flow = replace(MESH_CASE, kind="flow", references={})
    planned = cv.planned_figures(flow, cv.load_thresholds(CRITERIA))
    for i, field in enumerate(("mach", "cp", "speed", "grad_p_norm", "vorticity_z",
                               "yplus", "nu_ratio"), start=1):
        assert f"fig/{i:02d}_{field}.png" in planned
    assert "fig/80_wall_cf.png" in planned
    assert "fig/diagnostic_flatplate2d.cd_rel_tol.png" in planned
    assert "fig/violation_flatplate2d.yplus_max_sa_margin.png" in planned
    assert not [p for p in planned if "mindist" in p]
    assert not [p for p in planned if "reattach_vs_same_model_ref_abs_tol" in p]
    reference = tmp_path / "mindist.dat"
    reference.touch()  # 計画は参照の実在だけを見る。実測は別テストで固定する。
    with_ref = cv.planned_figures(replace(flow, references={"mindist": reference}),
                                 cv.load_thresholds(CRITERIA))
    assert f"fig/violation_{WALL_KEY}_mask.png" in with_ref
    with pytest.raises(ValueError):
        cv.planned_figures(replace(flow, kind="unknown"), cv.load_thresholds(CRITERIA))


def test_local_field_matches_mindist_compare(tmp_path: Path) -> None:
    case = _case(tmp_path)
    classified = cv.case_mindist_pairs(case)
    assert classified is not None
    from processing.mindist_pairs import scope_frame

    frame = scope_frame(classified)
    wall = cv.local_field(None, WALL_KEY, mindist_pairs=frame)
    interior = cv.local_field(None, P95_KEY, mindist_pairs=frame)
    assert wall is not None and interior is not None
    np.testing.assert_allclose(wall, [0.05, np.nan], rtol=1e-14, equal_nan=True)
    np.testing.assert_array_equal(interior, [np.nan, 0.25])
    np.testing.assert_array_equal(cv.local_field(None, MAX_KEY, mindist_pairs=frame), interior)
    measured = cv.mindist_measurements(case)
    assert measured == {WALL_KEY: max(wall[np.isfinite(wall)]), P95_KEY: 0.25, MAX_KEY: 0.25}
    out = tmp_path / "report.json"
    assert mc.main(["--mindist", str(case.references["mindist"]), "--csv", str(case.stem),
                    "--out", str(out), "--criteria", str(CRITERIA)]) == 1
    checks = json.loads(out.read_text(encoding="utf-8"))["criteria_judgment"]["checks"]
    assert measured == {f"wall_distance.{c['id']}": c["measured"] for c in checks}


def test_scope_frame_keeps_ours_centroids_and_excludes_far_field(tmp_path: Path) -> None:
    from processing.mindist_pairs import scope_frame

    case = _case(tmp_path)
    tmr = [cell for zone in read_tecplot_fe_quad(case.references["mindist"])
           for cell in tmr_cells(zone)]
    pairs, gap = pair_cells(tmr, ours_cells(case.stem))
    assert gap > 0.0
    limit = cv.load_thresholds(CRITERIA)["wall_distance.mindist_nearwall_d_tmr_max"]
    assert limit is not None
    classified = classify_pairs(pairs, limit)
    frame = scope_frame(classified)
    assert list(frame) == ["x", "y", "d_ours", "d_tmr_mean", "d_tmr_floor", "n_wall_faces",
                           "ratio", "ratio_vs_floor_half", "rel_gap", "wall_adjacent"]
    assert frame["x"].tolist() == [0.50000001, 1.50000001]
    assert frame["y"].tolist() == [0.50000001, 0.50000001]
    assert frame["wall_adjacent"].tolist() == [True, False]
    assert frame["wall_adjacent"].dtype == bool
    assert classified.near[0]["x"] == 0.5
    assert len(classified.far) == 1
    empty = scope_frame(classify_pairs([], limit))
    assert list(empty) == list(frame) and empty.empty
    assert empty["wall_adjacent"].dtype == bool


@pytest.mark.parametrize("mode", ["empty_wall", "empty_interior", "missing_classification",
                                  "cell_count_mismatch"])
def test_mindist_judgment_errors_are_not_not_run(tmp_path: Path, mode: str) -> None:
    case = _case(tmp_path)
    text = case.stem.read_text(encoding="utf-8")
    if mode == "empty_wall":
        text = text.replace("0.00525,1,1", "0.00525,1,0")
    elif mode == "empty_interior":
        text = text.replace("0.025,1,0", "0.025,1,1")
    elif mode == "missing_classification":
        text = text.replace("0.025,1,0", "0.025,1,")
    else:
        text = "\n".join(text.splitlines()[:-1]) + "\n"
    case.stem.write_text(text, encoding="utf-8")
    with pytest.raises(cv.JudgmentError):
        cv.mindist_measurements(case)


def test_mindist_missing_inputs_are_not_run(tmp_path: Path) -> None:
    case = _case(tmp_path)
    assert cv.mindist_measurements(replace(case, references={})) == {}
    assert cv.mindist_measurements(replace(case, stem=tmp_path / "missing.csv")) == {}
    assert cv.mindist_measurements(replace(case, references={"mindist": tmp_path / "absent"})) == {}
    assert cv.local_field(None, WALL_KEY) is None
    assert cv.status_of(WALL_KEY, cv.load_thresholds(CRITERIA), None) == "not_run"


def test_laminar_yplus_is_not_compared_to_turbulence_limits() -> None:
    fd = FieldDump(meta={}, cells={}, wall={"y_plus": np.array([0.01, 0.02])}, faces={})
    flow = replace(MESH_CASE, kind="flow", references={})
    for key in ("flatplate2d.yplus_max_sa", "flatplate2d.yplus_max_sst"):
        measured = cv.local_field(fd, key)
        assert measured is None
        assert cv.status_of(key, cv.load_thresholds(CRITERIA), measured) == "not_run"
        assert cv.not_run_note(flow, key, fd=fd) == "層流実行のため乱流 y+ 判定は未実施"
    assert cv.not_run_note(flow, WALL_KEY, fd=fd) == "mindist 参照データなし"
    sa = replace(fd, meta={"turbulence_model": "sa"})
    np.testing.assert_array_equal(cv.local_field(sa, "flatplate2d.yplus_max_sa"), [0.01, 0.02])
    assert cv.local_field(sa, "flatplate2d.yplus_max_sst") is None
    assert cv.local_field(fd, "flatplate2d.cd_rel_tol") is None
    assert cv.local_field(fd, "wall_distance.max_rel_err_analytic_structured") is None


def test_flow_mindist_uses_dump_cell_centroids(tmp_path: Path) -> None:
    from processing.field_io import CELL_COLUMNS, FACE_COLUMNS, WALL_COLUMNS
    from processing.mindist_pairs import scope_frame

    case = _case(tmp_path)
    cells = {name: np.zeros(3) for name in CELL_COLUMNS}
    cells.update(cell_id=np.arange(3, dtype=float), x=np.array([0.50000001, 1.50000001, 2.50000001]),
                 y=np.full(3, 0.50000001), d=np.array([0.00525, 0.025, 0.4]),
                 d_defined=np.ones(3), n_wall_faces=np.array([1.0, 0.0, 0.0]))
    stem = tmp_path / "flow"
    pack_field_dump(stem, {}, cells, {k: np.array([]) for k in WALL_COLUMNS},
                    {k: np.array([]) for k in FACE_COLUMNS})
    assert read_field_dump(stem).n_cells == 3
    flow = replace(case, kind="flow", stem=stem)
    assert cv.mindist_measurements(flow) == cv.mindist_measurements(case)
    classified = cv.case_mindist_pairs(flow)
    assert classified is not None
    assert scope_frame(classified)["x"].tolist() == [0.50000001, 1.50000001]


@pytest.mark.parametrize("kind", ["mesh", "flow"])
@pytest.mark.parametrize("reference_state", ["absent", "directory"])
def test_declared_missing_mindist_reference_plans_no_maps(
    tmp_path: Path, kind: str, reference_state: str,
) -> None:
    """参照の宣言だけでは図を要求しない。ディレクトリも参照ファイルではない。"""
    case = _case(tmp_path)
    reference = tmp_path / "missing.dat"
    if reference_state == "directory":
        reference.mkdir()
    case = replace(case, kind=kind, references={"mindist": reference})
    planned = cv.planned_figures(case, cv.load_thresholds(CRITERIA))
    assert not [p for p in planned if "violation_" in p and "mindist" in p]
    assert "fig/00_criteria_overview.png" in planned
    assert "violations.csv" in planned


def test_declared_missing_mindist_reference_is_not_run(tmp_path: Path) -> None:
    """入力 CSV があっても参照不在なら、未承認や合格とは区別して未実施にする。"""
    case = replace(_case(tmp_path), references={"mindist": tmp_path / "missing.dat"})
    assert case.stem.is_file()
    assert cv.case_mindist_pairs(case) is None
    measured = cv.mindist_measurements(case)
    assert measured == {}
    for key in (WALL_KEY, P95_KEY, MAX_KEY):
        assert cv.status_of(key, cv.load_thresholds(CRITERIA), measured.get(key)) == "not_run"
        assert cv.not_run_note(case, key) == "mindist 参照データなし"
        assert cv.local_field(None, key) is None


def test_mindist_reference_readiness_switches_plan_and_measurement_together(tmp_path: Path) -> None:
    """実在→不在→実在で、図・測定・局所量の供給が同時に切り替わる。"""
    from processing.mindist_pairs import scope_frame

    case = _case(tmp_path)
    thresholds = cv.load_thresholds(CRITERIA)
    planned = cv.planned_figures(case, thresholds)
    maps = [p for p in planned if "violation_" in p and "mindist" in p]
    assert len(maps) == 6
    measured = cv.mindist_measurements(case)
    assert set(measured) == {WALL_KEY, P95_KEY, MAX_KEY}
    classified = cv.case_mindist_pairs(case)
    assert classified is not None
    assert cv.local_field(None, WALL_KEY, mindist_pairs=scope_frame(classified)) is not None

    reference = case.references["mindist"]
    saved_reference = reference.rename(tmp_path / "saved_reference.dat")
    absent_plan = cv.planned_figures(case, thresholds)
    assert not [p for p in absent_plan if "violation_" in p and "mindist" in p]
    assert cv.mindist_measurements(case) == {}
    assert cv.case_mindist_pairs(case) is None
    assert cv.local_field(None, WALL_KEY) is None
    assert cv.not_run_note(case, WALL_KEY) == "mindist 参照データなし"

    saved_reference.rename(reference)
    assert cv.planned_figures(case, thresholds) == planned
    assert cv.mindist_measurements(case) == measured
    restored = cv.case_mindist_pairs(case)
    assert restored is not None
    assert cv.local_field(None, WALL_KEY, mindist_pairs=scope_frame(restored)) is not None
