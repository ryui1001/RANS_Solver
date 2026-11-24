"""Tests for Python-side derived fields and Green-Gauss gradients."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from processing import field_derived as derived
from processing import field_io as fi
from processing.field_io import FieldDump


@pytest.fixture
def cart_dump(tmp_path: Path) -> FieldDump:
    """Return a packed 5-by-5 Cartesian grid with internal and boundary faces."""
    nx = ny = 5
    x = np.tile(np.arange(nx, dtype=np.float64) + 0.5, ny)
    y = np.repeat(np.arange(ny, dtype=np.float64) + 0.5, nx)
    n_cells = nx * ny
    cells = {
        name: np.zeros(n_cells, dtype=np.float64) for name in fi.CELL_COLUMNS
    }
    cells.update(
        {
            "cell_id": np.arange(n_cells, dtype=np.float64),
            "x": x,
            "y": y,
            "volume": np.ones(n_cells, dtype=np.float64),
            "rho": np.ones(n_cells, dtype=np.float64),
            "u": -y.copy(),
            "v": x.copy(),
            "p": np.full(n_cells, 101325.0),
            "T": np.full(n_cells, 300.0),
            "a": np.full(n_cells, 340.0),
            "mu_mol": np.full(n_cells, 1.8e-5),
            "mu_t": np.zeros(n_cells, dtype=np.float64),
        }
    )
    cells["k"] = np.full(n_cells, np.nan)
    cells["omega"] = np.full(n_cells, np.nan)

    owner: list[int] = []
    neighbour: list[int] = []
    area_x: list[float] = []
    area_y: list[float] = []

    def add_face(left: int, right: int, sx: float, sy: float) -> None:
        owner.append(left)
        neighbour.append(right)
        area_x.append(sx)
        area_y.append(sy)

    for j in range(ny):
        for i in range(nx):
            cell = j * nx + i
            if i + 1 < nx:
                add_face(cell, cell + 1, 1.0, 0.0)
            else:
                add_face(cell, -1, 1.0, 0.0)
            if i == 0:
                add_face(cell, -1, -1.0, 0.0)
            if j + 1 < ny:
                add_face(cell, cell + nx, 0.0, 1.0)
            else:
                add_face(cell, -1, 0.0, 1.0)
            if j == 0:
                add_face(cell, -1, 0.0, -1.0)

    faces = {
        "owner": np.asarray(owner, dtype=np.float64),
        "neighbour": np.asarray(neighbour, dtype=np.float64),
        "area_x": np.asarray(area_x, dtype=np.float64),
        "area_y": np.asarray(area_y, dtype=np.float64),
        "area_z": np.zeros(len(owner), dtype=np.float64),
    }
    wall = {name: np.empty(0, dtype=np.float64) for name in fi.WALL_COLUMNS}
    meta = {
        "freestream": {
            "p_inf": 101325.0,
            "T_inf": 300.0,
            "rho_inf": 1.2,
            "q_inf": 700.0,
            "gamma": 1.4,
            "R": 287.0,
            "mu_inf": 1.8e-5,
            "nu_inf": 1.5e-5,
            "U_inf": 30.0,
        }
    }
    stem = tmp_path / "cart"
    fi.pack_field_dump(stem, meta, cells, wall, faces)
    return fi.read_field_dump(stem)


def _strictly_interior_cells() -> np.ndarray:
    nx = 5
    return np.asarray([j * nx + i for j in range(1, 4) for i in range(1, 4)])


def test_green_gauss_exact_for_linear_field(cart_dump: FieldDump) -> None:
    """線形場の厳密一致は、全境界面に接しない内部セルのみで成立する。"""
    values = 2.0 * cart_dump.cells["x"] + 3.0 * cart_dump.cells["y"]
    gx, gy = derived.green_gauss_gradient(cart_dump, values)
    interior = _strictly_interior_cells()
    assert np.allclose(gx[interior], 2.0, rtol=1e-12, atol=1e-12)
    assert np.allclose(gy[interior], 3.0, rtol=1e-12, atol=1e-12)


def test_vorticity_of_rigid_rotation(cart_dump: FieldDump) -> None:
    """剛体回転 u=-y, v=x の内部セル渦度は 2 になる。"""
    cells = dict(cart_dump.cells)
    cells["u"] = -cart_dump.cells["y"]
    cells["v"] = cart_dump.cells["x"]
    rotation_dump = FieldDump(cart_dump.meta, cells, cart_dump.wall, cart_dump.faces)
    result = derived.derived_cells(rotation_dump)
    assert np.allclose(
        result["vorticity_z"][_strictly_interior_cells()],
        2.0,
        rtol=1e-12,
        atol=1e-12,
    )


def test_cp_uses_freestream_from_meta(cart_dump: FieldDump) -> None:
    """自由流圧力と等しい場の cp は全セルで厳密に 0 になる。"""
    result = derived.derived_cells(cart_dump)
    np.testing.assert_array_equal(result["cp"], np.zeros(cart_dump.n_cells))


def test_cp_uses_nonzero_pressure_difference_and_changed_meta(
    cart_dump: FieldDump,
) -> None:
    """異なる自由流メタデータで圧力係数を算出し、値の変化も検査する。"""
    cells = dict(cart_dump.cells)
    pressure_ref = 20_000.0
    dynamic_pressure_ref = 400.0
    cells["p"] = np.full(
        cart_dump.n_cells, pressure_ref + 0.5 * dynamic_pressure_ref
    )
    freestream_a = {
        **cart_dump.meta["freestream"],
        "p_inf": pressure_ref,
        "q_inf": dynamic_pressure_ref,
    }
    dump_a = FieldDump(
        {**cart_dump.meta, "freestream": freestream_a},
        cells,
        cart_dump.wall,
        cart_dump.faces,
    )
    cp_a = derived.derived_cells(dump_a)["cp"]
    assert np.allclose(cp_a, 0.5, rtol=1e-12, atol=1e-12)

    freestream_b = {**freestream_a, "p_inf": 19_000.0, "q_inf": 800.0}
    dump_b = FieldDump(
        {**cart_dump.meta, "freestream": freestream_b},
        cells,
        cart_dump.wall,
        cart_dump.faces,
    )
    cp_b = derived.derived_cells(dump_b)["cp"]
    assert np.allclose(
        cp_b,
        (cells["p"] - freestream_b["p_inf"]) / freestream_b["q_inf"],
        rtol=1e-12,
        atol=1e-12,
    )
    assert not np.array_equal(cp_a, cp_b)


def test_nu_ratio_is_zero_for_laminar(cart_dump: FieldDump) -> None:
    """乱流粘性が 0 の層流場では nu_ratio も厳密に 0 になる。"""
    result = derived.derived_cells(cart_dump)
    np.testing.assert_array_equal(result["nu_ratio"], np.zeros(cart_dump.n_cells))


def test_speed_mach_and_pressure_gradient_are_derived(cart_dump: FieldDump) -> None:
    """速度・マッハ数と境界非接触セルの一定圧力勾配を検査する。"""
    result = derived.derived_cells(cart_dump)
    expected_speed = np.hypot(cart_dump.cells["u"], cart_dump.cells["v"])
    np.testing.assert_allclose(result["speed"], expected_speed)
    np.testing.assert_allclose(result["mach"], expected_speed / cart_dump.cells["a"])
    np.testing.assert_array_equal(
        result["grad_p_norm"][_strictly_interior_cells()], np.zeros(9)
    )


def test_nu_ratio_is_nan_when_molecular_viscosity_is_zero(cart_dump: FieldDump) -> None:
    """分母が 0 のセルは無限大にせず NaN で示す。"""
    cells = dict(cart_dump.cells)
    cells["mu_mol"] = cells["mu_mol"].copy()
    cells["mu_mol"][0] = 0.0
    dump = FieldDump(cart_dump.meta, cells, cart_dump.wall, cart_dump.faces)
    ratio = derived.derived_cells(dump)["nu_ratio"]
    assert np.isnan(ratio[0])
    assert np.all(ratio[1:] == 0.0)
