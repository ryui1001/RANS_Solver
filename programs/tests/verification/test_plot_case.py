"""ケース描画の欠落、判定状態の混同、色境界とズームの退行を検出する。"""

from __future__ import annotations

import csv
import importlib
import json
import tomllib
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from processing.field_io import CELL_COLUMNS, FACE_COLUMNS, WALL_COLUMNS, pack_field_dump

ROOT = Path(__file__).resolve().parents[3]
CRITERIA = ROOT / "programs/tests/criteria/turbulence_2d.toml"


def _inputs(root: Path, model: str = "laminar", kind: str = "flow") -> tuple[Path, Path]:
    root.mkdir(parents=True, exist_ok=True)
    stem = root / "field"
    cells = {k: np.ones(4) for k in CELL_COLUMNS}
    cells.update(cell_id=np.arange(4.), x=np.arange(4.) + .5, y=np.full(4, .05),
                 h=np.full(4, .1), volume=np.full(4, .1), n_wall_faces=np.ones(4),
                 p=np.full(4, 2.), a=np.full(4, 2.), mu_mol=np.ones(4))
    wall = {k: np.ones(4) for k in WALL_COLUMNS}
    wall.update(x=np.array([.5, 1., 1.5, 2.]), y=np.zeros(4),
                y_plus=np.array([.5, 2., 2., np.nan]),
                cf=np.array([.01, .02, .03, .04]))
    if model == "laminar":
        wall["y_plus"] = np.array([.5, 2., 2., 2.])
    pack_field_dump(stem, {"freestream": {"p_inf": 1., "q_inf": 1.},
                           "turbulence_model": model}, cells, wall,
                    {k: np.array([]) for k in FACE_COLUMNS})
    if kind == "mesh":
        stem = root / "cells.csv"
        stem.write_text("x,y,h,d,d_defined,n_wall_faces\n.5,.05,.1,.05,1,1\n",
                        encoding="utf-8")
    manifest = root / "cases.toml"
    manifest.write_text(f'schema_version = 1\n[[case]]\nname = "tiny_{kind}"\n'
                        f'kind = "{kind}"\nstem = "{stem}"\ncriteria = "{CRITERIA}"\n'
                        'cmd = ["unused"]\ntimeout_s = 1\n', encoding="utf-8")
    return manifest, root / "out"


@pytest.fixture(scope="module")
def rendered(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    pc = importlib.import_module("plot_case")
    root = tmp_path_factory.mktemp("plot_case")
    result = {}
    for name, model, kind in (("laminar", "laminar", "flow"), ("sa", "sa", "flow"),
                              ("mesh", "laminar", "mesh")):
        manifest, out = _inputs(root / name, model, kind)
        ret = pc.plot_case(f"tiny_{kind}", manifest, out=out)
        result[name] = (manifest, out, ret)
    return result


def _entries(out: Path) -> list[dict[str, Any]]:
    return json.loads((out / "fig/manifest.json").read_text(encoding="utf-8"))


def test_plan_matches_written_figures(rendered: dict[str, Any], capsys: Any) -> None:
    pc = importlib.import_module("plot_case")
    for name in ("laminar", "sa", "mesh"):
        manifest, out, _ret = rendered[name]
        case = "tiny_mesh" if name == "mesh" else "tiny_flow"
        expected = {p for p in pc.planned(case, manifest) if p.endswith(".png")}
        written = {p.relative_to(out).as_posix() for p in (out / "fig").glob("*.png")}
        assert expected == written
        assert (out / "violations.csv").is_file()
        assert all(p.stat().st_size > 1000 for p in (out / "fig").glob("*.png"))
        assert pc.main(["--case", case, "--manifest", str(manifest), "--plan"]) == 0
        assert set(capsys.readouterr().out.splitlines()) == set(pc.planned(case, manifest))


def test_mesh_case_marks_no_field(rendered: dict[str, Any]) -> None:
    _manifest, out, _ret = rendered["mesh"]
    entries = _entries(out)
    assert {m["status"] for m in entries if m["kind"] == "field"} == {"no_field"}
    assert any(m["kind"] == "violation_margin" for m in entries)
    assert any(m["kind"] == "violation_mask" for m in entries)
    assert not list((out / "fig").glob("0[1-7]_*.png"))


def test_missing_reference_is_not_replaced(rendered: dict[str, Any]) -> None:
    _manifest, out, _ret = rendered["laminar"]
    diagnostics = [m for m in _entries(out) if m["kind"] == "diagnostic"]
    assert diagnostics
    assert all(m["status"] == "no_reference" and "基準なし" in m["note"]
               for m in diagnostics)
    unavailable = [m for m in _entries(out)
                   if "violation_flatplate2d.yplus" in m["path"] and m["status"] == "not_run"]
    assert len(unavailable) == 4
    assert all(m["note"] == "層流実行のため乱流 y+ 判定は未実施" for m in unavailable)


def test_overview_keeps_skip_and_not_run_distinct(rendered: dict[str, Any]) -> None:
    _manifest, out, _ret = rendered["laminar"]
    with (out / "violations.csv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 24
    assert {"skip", "not_run"} <= {r["status"] for r in rows}
    assert all(r["status"] in ("pass", "fail", "skip", "not_run") for r in rows)
    assert all(r["measured"] == "" for r in rows if r["status"] == "not_run")
    assert all(r["note"] for r in rows if r["status"] == "not_run")


def test_violation_mask_red_only_where_ratio_above_one(tmp_path: Path) -> None:
    pc = importlib.import_module("plot_case")
    from matplotlib.collections import PathCollection
    from matplotlib.colors import to_rgba
    from processing.field_io import read_field_dump

    manifest, _out = _inputs(tmp_path, "sa")
    fd = read_field_dump(tmp_path / "field")
    fig, _note = pc.map_figure(fd.cells, fd.wall, fd.wall["y_plus"], 1., "mask", "wall")
    try:
        for ax in fig.axes[:2]:
            red = [c for c in ax.collections if isinstance(c, PathCollection)
                   and len(c.get_facecolors()) and
                   np.allclose(c.get_facecolors()[0], to_rgba("red"))]
            assert len(red) == 1
            assert len(red[0].get_offsets()) == 2
            np.testing.assert_array_equal(np.sort(np.asarray(red[0].get_offsets()), axis=0),
                                          [[1., 0.], [1.5, 0.]])
    finally:
        pc.plt.close(fig)
    assert manifest.is_file()


def test_plot_case_cell_mask_preserves_unused_cells() -> None:
    pc = importlib.import_module("plot_case")
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import to_rgba

    table = {"x": np.arange(4.), "y": np.zeros(4), "h": np.ones(4),
             "volume": np.ones(4), "n_wall_faces": np.ones(4)}
    fig, note = pc.map_figure(table, {}, np.array([0., 1., 2., np.nan]), 1., "mask", "cell")
    try:
        for ax in fig.axes[:2]:
            red = [c for c in ax.collections if isinstance(c, PolyCollection)
                   and len(c.get_facecolors()) and
                   np.allclose(c.get_facecolors()[0], to_rgba("red"))]
            assert len(red) == 1 and len(red[0].get_paths()) == 1
            np.testing.assert_allclose(red[0].get_paths()[0].vertices[:4].mean(axis=0), [2., 0.])
        assert "合否未使用" in note
    finally:
        pc.plt.close(fig)


def test_plot_case_zoom_expands_to_include_judged_cells() -> None:
    pc = importlib.import_module("plot_case")
    table = {"x": np.arange(101.), "y": np.zeros(101), "h": np.full(101, .001),
             "n_wall_faces": np.ones(101)}
    bounds, fraction = pc.zoom_window(table, np.arange(10.), np.zeros(10), np.ones(10))
    assert fraction >= .9
    assert bounds[0] <= 0. and bounds[1] >= 9.


def test_plot_case_rectangles_follow_dump_dimensions() -> None:
    pc = importlib.import_module("plot_case")
    table = {"x": np.array([0., 2., 4.]), "y": np.zeros(3),
             "h": np.array([.1, 0., .2]), "volume": np.array([.1, .25, 0.]),
             "n_wall_faces": np.ones(3)}
    polygons, note = pc.rectangles(table)
    np.testing.assert_allclose(np.ptp(polygons[0], axis=0), [1., .1])
    np.testing.assert_allclose(np.ptp(polygons[1], axis=0), [.5, .5])
    assert np.all(np.ptp(polygons[2], axis=0) > 0.)
    assert "1" in note and "退化" in note


def test_plot_case_manifest_commands_belong_to_case() -> None:
    manifest = ROOT / "programs/tools/cases/s6_visualization.toml"
    data = tomllib.loads(manifest.read_text(encoding="utf-8"))
    assert data["schema_version"] == 1
    assert [c["name"] for c in data["case"]] == ["flatplate_laminar", "jet2d_mesh"]
    for case in data["case"]:
        assert case["cmd"][0].startswith("./build/") and case["timeout_s"] > 0
        assert "cmd" not in case.get("references", {})


def test_plot_case_cli_overlays_input_and_output(tmp_path: Path) -> None:
    pc = importlib.import_module("plot_case")
    manifest, out = _inputs(tmp_path / "first", "laminar")
    _inputs(tmp_path / "second", "laminar")
    assert pc.main(["--case", "tiny_flow", "--manifest", str(manifest),
                    "--stem", str(tmp_path / "second/field"), "--out", str(out)]) == 0
    entry = next(m for m in _entries(out) if m["path"].endswith("yplus_max_sa_mask.png"))
    assert entry["status"] == "written"
    with (out / "violations.csv").open(encoding="utf-8") as stream:
        rows = {r["key"]: r for r in csv.DictReader(stream)}
    assert float(rows["flatplate2d.yplus_max_sa"]["measured"]) == 2.0
    assert rows["flatplate2d.yplus_max_sa"]["status"] == "fail"


def test_plot_case_margin_uses_log_ratio_and_shared_zero_center() -> None:
    pc = importlib.import_module("plot_case")
    from matplotlib.collections import PathCollection
    from matplotlib.colors import TwoSlopeNorm

    table = {"x": np.arange(5.), "y": np.zeros(5), "h": np.ones(5),
             "volume": np.ones(5), "n_wall_faces": np.ones(5)}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fig, note = pc.map_figure(table, table, np.array([0., .2, 2., 20., np.nan]),
                                  2., "margin", "wall")
    try:
        for ax in fig.axes[:2]:
            colored = [c for c in ax.collections if isinstance(c, PathCollection)
                       and c.get_array() is not None]
            assert len(colored) == 1
            np.testing.assert_allclose(colored[0].get_array(), [-1., 0., 1.])
            assert isinstance(colored[0].norm, TwoSlopeNorm)
            assert colored[0].norm(0.) == .5
        assert "log10(0)" in note and "縮尺は等しくない" in note
    finally:
        pc.plt.close(fig)


def test_plot_case_overview_draws_separate_unavailable_labels() -> None:
    pc = importlib.import_module("plot_case")
    rows = [{"key": "a", "status": "skip", "ratio": None},
            {"key": "b", "status": "not_run", "ratio": None},
            {"key": "c", "status": "pass", "ratio": .5},
            {"key": "d", "status": "fail", "ratio": 2.}]
    fig = pc._overview(rows)
    try:
        ax = fig.axes[0]
        assert ax.get_xscale() == "log"
        assert {t.get_text() for t in ax.texts} == {"skip（閾値空欄）", "not_run（未実施）"}
        assert all(t.get_color() == "gray" for t in ax.texts)
        np.testing.assert_array_equal(ax.collections[0].get_offsets(), [[.5, 2.]])
        np.testing.assert_array_equal(ax.collections[1].get_offsets(), [[2., 3.]])
    finally:
        pc.plt.close(fig)


@pytest.mark.parametrize("pending", [False, True])
def test_plot_case_mesh_mindist_uses_ours_rows(tmp_path: Path, pending: bool) -> None:
    pc = importlib.import_module("plot_case")
    manifest, out = _inputs(tmp_path, kind="mesh")
    reference = tmp_path / "mindist.dat"
    text = 'VARIABLES = "X"\n"Y"\n"MinDistancetoNearestWall"\n'
    for i, d in enumerate((.01, .02, 1.)):
        text += (f'ZONE T="z{i}"\n Nodes=4, Elements=1, ZONETYPE=FEQuadrilateral\n'
                 ' DATAPACKING=BLOCK\n DT=(DOUBLE DOUBLE DOUBLE )\n'
                 f'{i} {i + 1} {i + 1} {i}\n0 0 1 1\n{d} {d} {d} {d}\n1 2 3 4\n')
    reference.write_text(text, encoding="utf-8")
    with manifest.open("a", encoding="utf-8") as stream:
        stream.write(f'[case.references]\nmindist = "{reference}"\n')
    (tmp_path / "cells.csv").write_text(
        "x,y,h,volume,d,d_defined,n_wall_faces\n"
        "2.5,.5,.1,.1,.4,1,0\n1.5,.5,.1,.1,.025,1,0\n.5,.5,.1,.1,.00525,1,1\n",
        encoding="utf-8")
    if pending:
        criteria = tmp_path / "criteria.toml"
        criteria.write_text(CRITERIA.read_text(encoding="utf-8").replace(
            '\nmindist_near_interior_p95_rel_err = 1.0e-9',
            '\nmindist_near_interior_p95_rel_err = ""'), encoding="utf-8")
        manifest.write_text(manifest.read_text(encoding="utf-8").replace(
            str(CRITERIA), str(criteria)), encoding="utf-8")
    pc.plot_case("tiny_mesh", manifest, out=out)
    with (out / "violations.csv").open(encoding="utf-8") as stream:
        rows = {r["key"]: r for r in csv.DictReader(stream)}
    p95 = rows["wall_distance.mindist_near_interior_p95_rel_err"]
    if pending:
        assert p95["status"] == "skip"
        maximum = rows["wall_distance.mindist_near_interior_max_rel_err"]
        assert maximum["status"] == "not_run" and maximum["measured"] == ""
    else:
        assert float(p95["measured"]) == .25 and p95["status"] == "fail"
    assert p95["n_cells"] == "1"
    assert any(m["status"] == "written" and "mindist_near_interior" in m["path"]
               for m in _entries(out))


def test_plot_case_font_fallback_is_visible(tmp_path: Path, monkeypatch: Any) -> None:
    pc = importlib.import_module("plot_case")
    monkeypatch.setattr(pc, "FONT_READY", False)
    fig, _ax = pc.plt.subplots()
    pc._save(fig, tmp_path / "font.png", "検査", "")
    assert (tmp_path / "font.png").is_file()
    assert any("フォント未解決" in t.get_text() and "Font unresolved" in t.get_text()
               for t in fig.texts)


def test_plot_case_unavailable_maps_keep_two_panels(tmp_path: Path, monkeypatch: Any) -> None:
    pc = importlib.import_module("plot_case")
    manifest, out = _inputs(tmp_path)
    save = pc._save
    inspected = []

    def inspect(fig: Any, path: Path, title: str, note: str) -> None:
        if "violation_flatplate2d.yplus" in path.name:
            for ax in fig.axes[:2]:
                assert any("データなし" in t.get_text() and "層流" in t.get_text()
                           for t in ax.texts)
            inspected.append(path.name)
        save(fig, path, title, note)

    monkeypatch.setattr(pc, "_save", inspect)
    pc.plot_case("tiny_flow", manifest, out=out)
    assert len(inspected) == 4


def test_plot_case_colorbar_does_not_cover_zoom_after_save(tmp_path: Path) -> None:
    pc = importlib.import_module("plot_case")
    table = {"x": np.arange(3.), "y": np.zeros(3), "h": np.ones(3),
             "volume": np.ones(3), "n_wall_faces": np.ones(3)}
    fig, note = pc.map_figure(table, {}, np.array([.1, 1., 10.]), 1., "margin", "cell")
    pc._save(fig, tmp_path / "layout.png", "配置検査", note)
    assert fig.axes[1].get_position().x1 < fig.axes[2].get_position().x0


def test_plot_case_zoom_without_judgment_keeps_initial_window() -> None:
    pc = importlib.import_module("plot_case")
    table = {"x": np.arange(4.) + .5, "y": np.full(4, .05), "h": np.full(4, .1),
             "n_wall_faces": np.ones(4)}
    bounds, fraction = pc.zoom_window(table, table["x"], table["y"], np.full(4, np.nan))
    np.testing.assert_allclose(bounds, [-2.5, 4.5, -.95, 1.05])
    assert fraction == 0.


def test_plot_case_reused_output_rejects_obsolete_png_without_deleting(
    tmp_path: Path, capsys: Any,
) -> None:
    pc = importlib.import_module("plot_case")
    manifest, out = _inputs(tmp_path, kind="mesh")
    (out / "fig").mkdir(parents=True)
    obsolete = out / "fig/diagnostic_obsolete.png"
    obsolete.write_bytes("前回の図".encode())
    result = pc.main(["--case", "tiny_mesh", "--manifest", str(manifest), "--out", str(out)])
    assert result != 0
    assert obsolete.read_bytes() == "前回の図".encode()
    error = capsys.readouterr().err
    assert "余剰" in error and "fig/diagnostic_obsolete.png" in error
    assert "不足" in error


def test_plot_case_reused_output_overwrites_all_planned_pngs(tmp_path: Path, capsys: Any) -> None:
    pc = importlib.import_module("plot_case")
    manifest, out = _inputs(tmp_path, kind="mesh")
    argv = ["--case", "tiny_mesh", "--manifest", str(manifest), "--out", str(out)]
    assert pc.main(argv) == 0
    paths = [out / p for p in pc.planned("tiny_mesh", manifest) if p.endswith(".png")]
    for path in paths:
        path.write_bytes("前回の図".encode())
    assert pc.main(argv) == 0
    assert all(p.read_bytes().startswith(b"\x89PNG\r\n\x1a\n") for p in paths)
    assert capsys.readouterr().err == ""


def test_plot_case_reports_missing_png_after_save(
    tmp_path: Path, monkeypatch: Any, capsys: Any,
) -> None:
    pc = importlib.import_module("plot_case")
    manifest, out = _inputs(tmp_path, kind="mesh")
    save = pc._save

    def omit_one(fig: Any, path: Path, title: str, note: str) -> None:
        if path.name == "00_criteria_overview.png":
            pc.plt.close(fig)
        else:
            save(fig, path, title, note)

    monkeypatch.setattr(pc, "_save", omit_one)
    result = pc.main(["--case", "tiny_mesh", "--manifest", str(manifest), "--out", str(out)])
    assert result != 0
    error = capsys.readouterr().err
    assert "不足" in error and "fig/00_criteria_overview.png" in error
    assert "余剰" in error


def test_plot_case_diagnostics_do_not_reuse_unrelated_cf(tmp_path: Path, monkeypatch: Any) -> None:
    pc = importlib.import_module("plot_case")
    manifest, out = _inputs(tmp_path)
    save = pc._save
    inspected = []

    def inspect(fig: Any, path: Path, title: str, note: str) -> None:
        if path.name == "fig/80_wall_cf.png" or path.stem.startswith("diagnostic_"):
            key = path.stem.removeprefix("diagnostic_") or "80_wall_cf"
            ax = fig.axes[0]
            if key == "flatplate2d.cf_x097_rel_tol":
                assert len(ax.lines) == 1
                np.testing.assert_array_equal(ax.lines[0].get_ydata(), [.01, .02, .03, .04])
                inspected.append(key)
            elif key == "80_wall_cf":
                assert len(ax.lines) == 1
                inspected.append("80_wall_cf")
            else:
                inspected.append(key)
                if key in ("bump2d_sa.cl_rel_tol", "bump2d_sa.cd_rel_tol"):
                    assert not ax.lines
                    assert "基準なし" in note and "供給元は 3 章以降" in note
                    assert any("供給できない" in t.get_text() for t in ax.texts)
        save(fig, path, title, note)

    monkeypatch.setattr(pc, "_save", inspect)
    pc.plot_case("tiny_flow", manifest, out=out)
    assert "flatplate2d.cf_x097_rel_tol" in inspected
    assert "bump2d_sa.cl_rel_tol" in inspected
    assert "80_wall_cf" in inspected
    entries = {e["path"]: e for e in _entries(out)}
    with (out / "violations.csv").open(encoding="utf-8") as stream:
        rows = {r["key"]: r for r in csv.DictReader(stream)}
    maximum = rows["wall_distance.mindist_nearwall_p95_rel_err"]
    assert "比=1.5（0 除外、0 単体外れ）" in maximum["note"]
    assert float(maximum["ratio"]) == 1.5 and maximum["status"] == "fail"
    assert maximum["limit"] == "0.1"
    cf = entries["fig/diagnostic_flatplate2d.cf_x097_rel_tol.png"]
    cl = entries["fig/diagnostic_bump2d_sa.cl_rel_tol.png"]
    assert "実測の壁面 Cf" in cf["note"]
    assert cf["note"] != cl["note"]
    assert cf["status"] == cl["status"] == "no_reference"
    assert rows["bump2d_sa.cl_rel_tol"]["status"] == "not_run"
    assert "供給元は 3 章以降" in rows["bump2d_sa.cl_rel_tol"]["note"]
    assert len(cf["note"]) > len(cl["note"])

@pytest.mark.parametrize("reference_ready", [False, True])
def test_plot_case_mindist_pairing_runs_once(
    tmp_path: Path, monkeypatch: Any, reference_ready: bool,
) -> None:
    pc = importlib.import_module("plot_case")
    from processing import case_violations as cv

    manifest, out = _inputs(tmp_path, kind="mesh")
    if reference_ready:
        reference = tmp_path / "mindist.dat"
        text = 'VARIABLES = "X"\n"Y"\n"MinDistancetoNearestWall"\n'
        for i, d in enumerate((.01, .02)):
            text += (f'ZONE T="z{i}"\n Nodes=4, Elements=1, ZONETYPE=FEQuadrilateral\n'
                     ' DATAPACKING=BLOCK\n DT=(DOUBLE DOUBLE DOUBLE )\n'
                     f'{i} {i + 1} {i + 1} {i}\n0 0 1 1\n{d} {d} {d} {d}\n1 2 3 4\n')
        reference.write_text(text, encoding="utf-8")
        with manifest.open("a", encoding="utf-8") as stream:
            stream.write(f'[case.references]\nmindist = "{reference}"\n')
        (tmp_path / "cells.csv").write_text(
            "x,y,h,volume,d,d_defined,n_wall_faces\n"
            "1.5,.5,.1,.1,.02,1,0\n.5,.5,.1,.1,.005,1,1\n", encoding="utf-8")
    original = cv.case_mindist_pairs
    calls = 0

    def count(case: Any) -> Any:
        nonlocal calls
        calls += 1
        return original(case)

    monkeypatch.setattr(pc, "case_mindist_pairs", count)
    monkeypatch.setattr(cv, "case_mindist_pairs", count)
    pc.plot_case("tiny_mesh", manifest, out=out)
    assert calls == 1
    with (out / "violations.csv").open(encoding="utf-8") as stream:
        rows = {r["key"]: r for r in csv.DictReader(stream)}
    key = "wall_distance.mindist_near_interior_p95_rel_err"
    if reference_ready:
        assert rows[key]["status"] == "pass" and float(rows[key]["measured"]) == 0.
    else:
        assert rows[key]["status"] == "not_run" and rows[key]["measured"] == ""
