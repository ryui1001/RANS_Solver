"""Tests for the binary field-dump reader and writer."""

from __future__ import annotations

import re
import struct
import subprocess
from pathlib import Path

import numpy as np
import pytest
from processing import field_io as fi

REPO = Path(__file__).resolve().parents[3]
BUILD = REPO / "build"


def _tables() -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, np.ndarray]]:
    cells = {
        name: np.arange(6, dtype=np.float64) * (index + 1) + index / 4
        for index, name in enumerate(fi.CELL_COLUMNS)
    }
    cells["k"] = np.full(6, np.nan, dtype=np.float64)
    cells["omega"] = np.full(6, np.nan, dtype=np.float64)
    cells["n_wall_faces"][2] = 1.0
    wall = {
        name: np.arange(2, dtype=np.float64) * (index + 1) + index / 4
        for index, name in enumerate(fi.WALL_COLUMNS)
    }
    faces = {
        name: np.arange(3, dtype=np.float64) * (index + 1) + index / 4
        for index, name in enumerate(fi.FACE_COLUMNS)
    }
    return cells, wall, faces


def _write_dump(tmp_path: Path) -> Path:
    stem = tmp_path / "field"
    cells, wall, faces = _tables()
    fi.pack_field_dump(stem, {"run": {"steps": 5}}, cells, wall, faces)
    return stem


def test_pack_read_roundtrip(tmp_path: Path) -> None:
    """pack -> read で列名・件数・値が往復する（C++ と同じ書式の契約）。"""
    stem = tmp_path / "field"
    cells, wall, faces = _tables()
    fi.pack_field_dump(stem, {"run": {"steps": 5}}, cells, wall, faces)
    fd = fi.read_field_dump(stem)
    assert fd.n_cells == 6
    assert fd.cells["x"].dtype == np.float64
    assert fd.cells["n_wall_faces"][2] == 1.0
    assert np.isnan(fd.cells["k"]).all()
    assert np.isnan(fd.cells["omega"]).all()
    assert fd.meta["run"]["steps"] == 5
    for actual, expected in ((fd.cells, cells), (fd.wall, wall), (fd.faces, faces)):
        assert tuple(actual) == tuple(expected)
        for name in expected:
            np.testing.assert_array_equal(actual[name], expected[name])


def test_magic_mismatch_raises(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    path = stem.with_suffix(".rsfld")
    data = bytearray(path.read_bytes())
    data[0] ^= 1
    path.write_bytes(data)
    with pytest.raises(fi.FieldDumpError, match="magic"):
        fi.read_field_dump(stem)


def test_checksum_mismatch_raises(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    path = stem.with_suffix(".rsfld")
    data = bytearray(path.read_bytes())
    data[-1] ^= 1
    path.write_bytes(data)
    with pytest.raises(fi.FieldDumpError, match="checksum"):
        fi.read_field_dump(stem)


def test_row_count_mismatch_raises(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    path = stem.with_suffix(".rsfld")
    data = bytearray(path.read_bytes())
    struct.pack_into("<q", data, 16, 7)
    path.write_bytes(data)
    with pytest.raises(fi.FieldDumpError, match="行数|length|長さ"):
        fi.read_field_dump(stem)


def test_column_name_order_matches_cpp_contract() -> None:
    assert fi.CELL_COLUMNS == (
        "cell_id", "x", "y", "z", "volume", "h", "d", "d_defined", "n_wall_faces",
        "rho", "u", "v", "p", "T", "a", "mu_mol", "mu_t", "residual_density", "k",
        "omega",
    )
    assert fi.WALL_COLUMNS == (
        "face_id", "cell_id", "x", "y", "z", "tau_w", "u_tau", "y_plus", "cf", "d"
    )
    assert fi.FACE_COLUMNS == ("owner", "neighbour", "area_x", "area_y", "area_z")


@pytest.mark.skipif(not (BUILD / "flat_plate_main").is_file(), reason="build/flat_plate_main が無い（build.sh を先に実行）")
def test_native_dump_matches_python_format(tmp_path: Path) -> None:
    """C++ が書いた .rsfld を Python が読み、列名・件数・checksum が契約通り通ること。"""
    subprocess.run(
        [str(BUILD / "flat_plate_main"), "--nx", "24", "--ny", "16", "--steps", "5",
         "--field-out", str(tmp_path / "field")],
        check=True,
        capture_output=True,
    )
    fd = fi.read_field_dump(tmp_path / "field")
    assert fd.n_cells == 24 * 16
    assert tuple(fd.cells) == fi.CELL_COLUMNS
    assert fd.meta["run"]["steps"] >= 1
    assert np.all(fd.cells["mu_t"] == 0.0)


@pytest.mark.skipif(not (BUILD / "flat_plate_main").is_file(), reason="build/flat_plate_main が無い（build.sh を先に実行）")
def test_unconverged_run_still_writes_complete_dump(tmp_path: Path) -> None:
    """収束していない実行でも、セル数分のダンプが読めることを検査する。"""
    proc = subprocess.run(
        [str(BUILD / "flat_plate_main"), "--nx", "24", "--ny", "16", "--steps", "200",
         "--field-out", str(tmp_path / "field")],
        capture_output=True,
        text=True,
        check=True,
    )
    res = {key: float(value) for key, value in re.findall(r"(init_res|final_res)=([0-9.eE+-]+)", proc.stdout)}
    assert res["final_res"] > res["init_res"]
    fd = fi.read_field_dump(tmp_path / "field")
    assert fd.n_cells == 24 * 16
    assert np.all(np.isfinite(fd.cells["mu_mol"]))
    assert fd.meta["n_wall_rows"] > 0


@pytest.mark.skipif(not (BUILD / "flat_plate_main").is_file(), reason="build/flat_plate_main が無い（build.sh を先に実行）")
def test_pre_evaluation_exception_exits_3_without_fabricating_dump(tmp_path: Path) -> None:
    """評価前の例外ではダンプを捏造せず終了することを固定する。"""
    proc = subprocess.run(
        [str(BUILD / "flat_plate_main"), "--nx", "8", "--ny", "8", "--steps", "-1",
         "--field-out", str(tmp_path / "field")],
        capture_output=True,
        check=False,
        text=True,
    )
    assert proc.returncode == 3
    assert "StepControl" in proc.stderr or "must be" in proc.stderr
    assert not (tmp_path / "field.rsfld").exists()


def test_missing_metadata_raises(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    stem.with_suffix(".rsfld.meta.json").unlink()
    with pytest.raises(fi.FieldDumpError, match="meta|メタ"):
        fi.read_field_dump(stem)


def test_invalid_metadata_raises(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    stem.with_suffix(".rsfld.meta.json").write_text("{", encoding="utf-8")
    with pytest.raises(fi.FieldDumpError, match="meta|メタ"):
        fi.read_field_dump(stem)


def test_invalid_utf8_metadata_raises(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    stem.with_suffix(".rsfld.meta.json").write_bytes(b"\xff")
    with pytest.raises(fi.FieldDumpError, match="meta|メタ"):
        fi.read_field_dump(stem)


@pytest.mark.parametrize("constant", ["NaN", "Infinity", "-Infinity"])
def test_non_finite_json_constant_raises(tmp_path: Path, constant: str) -> None:
    stem = _write_dump(tmp_path)
    stem.with_suffix(".rsfld.meta.json").write_text(
        f'{{"value": {constant}}}', encoding="utf-8"
    )
    with pytest.raises(fi.FieldDumpError, match="meta|メタ"):
        fi.read_field_dump(stem)


def test_json_null_metadata_is_accepted(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    stem.with_suffix(".rsfld.meta.json").write_text('{"value": null}', encoding="utf-8")
    assert fi.read_field_dump(stem).meta == {"value": None}


def test_malformed_metadata_json_raises(tmp_path: Path) -> None:
    stem = _write_dump(tmp_path)
    stem.with_suffix(".rsfld.meta.json").write_text('{"run":', encoding="utf-8")
    with pytest.raises(fi.FieldDumpError, match="meta|メタ"):
        fi.read_field_dump(stem)
