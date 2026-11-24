"""`processing.mesh_reader` / `processing.grid2d` / `processing.rmesh` の統合テスト(TMR 2D 格子経路)。

決定的: 合成格子(tmp_path に書く ASCII PLOT3D/.nmf/Tecplot)だけで境界・融合・
品質検査・内部形式の全経路を検証する。実データ(NASA TMR)を使う検査は
`datasets/` が無い環境では skip とし、pass と偽らない。

見ている契約:
  1) 宣言のない一致節点は統合しない(壁の両側が内部面に化けない)
  2) one-to-one 宣言の接続は融合後すべて内部面になる
  3) .nmf の境界面取りこぼし・重複は raise(skip しない)
  4) 押し出し後の HEXA_8 は全セル正体積で、体積 = 2D 面積 x 厚み
     (C++ 側 kHexLoops の外向きループ規約との互換回帰)
  5) .rmesh は書き出し・読み戻しが一致し、破損は raise
"""

from __future__ import annotations

from pathlib import Path

import pytest
from processing.grid2d import merge_plot3d_2d
from processing.mesh_reader import read_nmf, read_plot3d_p2d, read_tecplot_fe_quad
from processing.rmesh import (
    RMesh,
    extrude_2d,
    quality_report,
    read_rmesh,
    write_rmesh,
)

REPO = Path(__file__).resolve().parents[3]
TMR = REPO / "datasets" / "benchmarks" / "nasa_tmr"


# --------------------------------------------------------------------------
# 合成格子の補助
# --------------------------------------------------------------------------
def _block_x(i0: float, i1: float, ni: int, nj: int) -> list[float]:
    xs = [i0 + (i1 - i0) * k / (ni - 1) for k in range(ni)]
    return xs * nj


def _block_y(j0: float, j1: float, ni: int, nj: int) -> list[float]:
    out: list[float] = []
    for j in range(nj):
        y = j0 + (j1 - j0) * j / (nj - 1)
        out += [y] * ni
    return out


def _write_p2d(path: Path, blocks: list[tuple[int, int, list[float], list[float]]]) -> None:
    lines = [f"{len(blocks)}"]
    dims: list[str] = []
    for ni, nj, _, _ in blocks:
        dims += [str(ni), str(nj)]
    lines.append("  ".join(dims))
    for _, _, xs, ys in blocks:
        lines.append(" ".join(f"{v!r}" for v in xs))
        lines.append(" ".join(f"{v!r}" for v in ys))
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _nmf_text(blocks: list[tuple[int, int]], faces: list[str]) -> str:
    """V2k 様式に行末バックスラッシュ・コメントを再現した .nmf テキスト。"""
    out = ["# Neutral Map File (synthetic) \\", "# Block#  IDIM JDIM KDIM \\", f"      {len(blocks)} \\", " \\"]
    for idx, (ni, nj) in enumerate(blocks, start=1):
        out.append(f"      {idx}      2    {ni}    {nj} \\")
    out.append("# Type  B1 F1 S1 E1 S2 E2 \\")
    out += [f"{line} \\" for line in faces]
    return "\n".join(out) + "\n"


def _wall_case(tmp_path: Path, declare_interface: bool) -> tuple[Path, Path]:
    """同じ x=0 列を共有する 2 ゾーン。宣言すれば内部接続、宣言しなければ壁として残る。

    .nmf の範囲順は実測どおり: 面 (1,2) は (退化軸 1..2, ni)、面 (5,6) は (nj, 1..2)、
    面 (3,4) は (ni, nj)。ni=5, nj=4 なので面 1/2 は 4 本、面 5/6 は 3 本のエッジを持つ。
    """
    ni, nj = 5, 4
    b1x = _block_x(-1.0, 0.0, ni, nj)
    b1y = _block_y(0.0, 1.0, ni, nj)
    b2x = _block_x(0.0, 1.0, ni, nj)
    b2y = _block_y(0.0, 1.0, ni, nj)
    grid = tmp_path / "two.p2dfmt"
    _write_p2d(grid, [(ni, nj, b1x, b1y), (ni, nj, b2x, b2y)])
    faces = [
        "'symmetry_far' 1 1 1 2 1 5",
        "'symmetry_far' 2 1 1 2 1 5",
        "'viscous_solid' 1 2 1 2 1 5",
        "'viscous_solid' 2 2 1 2 1 5",
        "'inlet' 1 5 1 4 1 2",
        "'outlet' 2 6 1 4 1 2",
        "'symmetry_far' 1 3 1 5 1 4",
        "'symmetry_far' 2 3 1 5 1 4",
        "'symmetry_far' 1 4 1 5 1 4",
        "'symmetry_far' 2 4 1 5 1 4",
    ]
    if declare_interface:
        faces.append("'one-to-one' 1 6 1 4 1 2 2 5 1 4 1 2 false")
    else:  # 座標は一致するが接続宣言が無い面 -> 両側とも壁として立てる
        faces += ["'viscous_solid' 1 6 1 4 1 2", "'viscous_solid' 2 5 1 4 1 2"]
    nmf = tmp_path / "two.nmf"
    nmf.write_text(_nmf_text([(ni, nj), (ni, nj)], faces), encoding="ascii")
    return grid, nmf


# --------------------------------------------------------------------------
# 形式 reader
# --------------------------------------------------------------------------
def test_plot3d_p2d_reads_dims_and_arrays(tmp_path: Path) -> None:
    p = tmp_path / "g.p2dfmt"
    _write_p2d(p, [(3, 2, [0.0, 1.0, 2.0, 0.0, 1.0, 2.0], [0.0] * 3 + [1.0] * 3)])
    blocks = read_plot3d_p2d(p)
    assert len(blocks) == 1
    assert (blocks[0].ni, blocks[0].nj, blocks[0].n_nodes) == (3, 2, 6)
    assert blocks[0].x[:3] == [0.0, 1.0, 2.0]
    assert blocks[0].y[3:] == [1.0, 1.0, 1.0]


def test_plot3d_p2d_rejects_truncated_data(tmp_path: Path) -> None:
    p = tmp_path / "bad.p2dfmt"
    p.write_text("1\n3 2\n0 1 2 0 1 2\n0 0 0\n", encoding="ascii")  # y 配列が 3 個足りない
    with pytest.raises(ValueError, match="expected 12 coordinate values"):
        read_plot3d_p2d(p)


def test_nmf_parses_bare_names_and_renumbers_block_index(tmp_path: Path) -> None:
    # backstep2d の配付で実測した「Block# 列が全行 1」を再現する
    p = tmp_path / "r.nmf"
    p.write_text(
        "# Block# IDIM JDIM KDIM \\\n"
        "      2 \\\n"
        " \\ \n"
        "      1      2     5     4 \\\n"
        "      1      2     5     4 \\\n"
        "bottom          1   1   1   2   1    5 \\\n"
        "'one-to-one'    1   6   1   2   1    4   2   5   1   2   1   4  false \\\n",
        encoding="ascii",
    )
    nmf = read_nmf(p)
    assert [b.index for b in nmf.blocks] == [1, 2]
    assert nmf.block_index_as_written == (1, 1)
    assert nmf.faces[0].type_name == "bottom"  # クォート無し名も読む(LS89 配付)
    assert len(nmf.interfaces) == 1


def test_tecplot_fe_quad_reads_nodes_and_connectivity(tmp_path: Path) -> None:
    p = tmp_path / "f.dat"
    p.write_text(
        'VARIABLES = "X"\n"Y"\n"MinDistancetoNearestWall"\n'
        'ZONE T="z1"\n Nodes=4, Elements=1, ZONETYPE=FEQuadrilateral\n'
        " DATAPACKING=BLOCK\n DT=(DOUBLE DOUBLE DOUBLE )\n"
        " 0.0 1.0 1.0 0.0\n 0.0 0.0 1.0 1.0\n 1.0 1.0 1.0 1.0\n 1 2 3 4\n",
        encoding="ascii",
    )
    zones = read_tecplot_fe_quad(p)
    assert len(zones) == 1
    assert zones[0].n_nodes == 4 and zones[0].n_elems == 1
    assert zones[0].coords["MinDistancetoNearestWall"] == [1.0, 1.0, 1.0, 1.0]
    assert zones[0].conn == [(1, 2, 3, 4)]  # ファイルどおり 1 始まり


def test_tecplot_fe_quad_rejects_point_packing(tmp_path: Path) -> None:
    p = tmp_path / "f2.dat"
    p.write_text(
        'VARIABLES = "X"\n"Y"\n"MinDistancetoNearestWall"\n'
        'ZONE T="z1"\n Nodes=4, Elements=1, ZONETYPE=FEQuadrilateral\n'
        " DATAPACKING=POINT\n",
        encoding="ascii",
    )
    with pytest.raises(ValueError, match="DATAPACKING=BLOCK"):
        read_tecplot_fe_quad(p)


# --------------------------------------------------------------------------
# 融合とパッチ対応づけ
# --------------------------------------------------------------------------
def test_interface_is_merged_and_becomes_interior(tmp_path: Path) -> None:
    grid_path, nmf_path = _wall_case(tmp_path, declare_interface=True)
    grid = merge_plot3d_2d(read_plot3d_p2d(grid_path), read_nmf(nmf_path))
    assert grid.report["n_nodes_before_merge"] - grid.report["n_nodes"] == 4  # 一致節点 4 個
    assert grid.report["n_cells"] == 2 * (5 - 1) * (4 - 1)
    for iface in grid.report["interfaces"]:
        assert iface["max_mismatch"] == 0.0
        assert iface["n_edges_interior"] == iface["n_edges"] > 0
    assert set(grid.edges_by_patch) == {"viscous_solid", "inlet", "outlet", "symmetry_far"}
    counts = {name: len(edges) for name, edges in grid.edges_by_patch.items()}
    assert counts == {"viscous_solid": 8, "inlet": 3, "outlet": 3, "symmetry_far": 8}
    # 接続面(3 本)は内部面になり、境界は 22 本、内部は 17+17+3 = 37 本
    assert grid.report["interfaces"][0]["n_edges"] == 3
    assert grid.report["n_boundary_edges"] == 22
    assert grid.report["n_interior_edges"] == 37


def test_coincident_wall_nodes_are_not_merged(tmp_path: Path) -> None:
    """宣言のない一致節点は統合しない。壁を挟んだ両側の面が境界として残ることを見る。"""
    grid_path, nmf_path = _wall_case(tmp_path, declare_interface=False)
    grid = merge_plot3d_2d(read_plot3d_p2d(grid_path), read_nmf(nmf_path))
    assert grid.report["n_nodes_before_merge"] == grid.report["n_nodes"]  # 統合ゼロ
    assert grid.report["interfaces"] == []
    counts = {name: len(edges) for name, edges in grid.edges_by_patch.items()}
    assert counts == {"viscous_solid": 14, "inlet": 3, "outlet": 3, "symmetry_far": 8}
    assert grid.report["n_boundary_edges"] == 28
    assert grid.report["n_interior_edges"] == 34


def test_unassigned_boundary_edge_raises(tmp_path: Path) -> None:
    grid_path, nmf_path = _wall_case(tmp_path, declare_interface=True)
    text = nmf_path.read_text(encoding="ascii")
    assert "'inlet' 1 5 1 4 1 2" in text
    nmf_path.write_text(text.replace("'inlet' 1 5 1 4 1 2", "# inlet face removed on purpose"),
                        encoding="ascii")
    with pytest.raises(ValueError, match="no \\.nmf face"):
        merge_plot3d_2d(read_plot3d_p2d(grid_path), read_nmf(nmf_path))


def test_face_with_wrong_number_raises(tmp_path: Path) -> None:
    grid_path, nmf_path = _wall_case(tmp_path, declare_interface=True)
    text = nmf_path.read_text(encoding="ascii").replace("'symmetry_far' 1 3 1 5 1 4",
                                                        "'symmetry_far' 1 7 1 5 1 4")
    nmf_path.write_text(text, encoding="ascii")
    with pytest.raises(ValueError, match="unknown .nmf face number"):
        merge_plot3d_2d(read_plot3d_p2d(grid_path), read_nmf(nmf_path))


# --------------------------------------------------------------------------
# 押し出しと内部形式
# --------------------------------------------------------------------------
def test_extrude_volume_matches_area_times_thickness(tmp_path: Path) -> None:
    grid_path, nmf_path = _wall_case(tmp_path, declare_interface=True)
    grid = merge_plot3d_2d(read_plot3d_p2d(grid_path), read_nmf(nmf_path))
    mesh = extrude_2d(grid, thickness=0.25)
    qual = quality_report(mesh)
    area2d = sum(abs(_shoelace(grid, quad)) for quad in grid.cells)
    assert qual["all_volumes_positive"] is True
    assert qual["volume_total"] == pytest.approx(area2d * 0.25, rel=1e-12)
    assert qual["interior_faces_one_to_one"] is True
    assert qual["boundary_faces_covered_once"] is True
    # zmin/zmax はセル数だけ、側面は 2D 境界エッジ数だけ
    assert qual["patches"]["zmin"]["n_faces"] == qual["n_cells"]
    assert qual["n_boundary_faces"] == 2 * qual["n_cells"] + sum(
        len(v) for v in grid.edges_by_patch.values())


def _shoelace(grid, quad: tuple[int, ...]) -> float:
    s = 0.0
    for k in range(4):
        x0, y0 = grid.nodes[quad[k]]
        x1, y1 = grid.nodes[quad[(k + 1) % 4]]
        s += x0 * y1 - x1 * y0
    return 0.5 * s


def test_rmesh_roundtrip_and_tamper_detection(tmp_path: Path) -> None:
    grid_path, nmf_path = _wall_case(tmp_path, declare_interface=True)
    mesh = extrude_2d(merge_plot3d_2d(read_plot3d_p2d(grid_path), read_nmf(nmf_path)))
    out = tmp_path / "g.rmesh"
    write_rmesh(out, mesh)
    back = read_rmesh(out)
    assert back.coords == mesh.coords
    assert back.cells == mesh.cells
    assert back.patches == mesh.patches
    assert back.bfaces == mesh.bfaces
    assert back.source == mesh.source

    raw = out.read_bytes()
    bad = tmp_path / "bad.rmesh"
    bad.write_bytes(b"XXXXX" + raw[5:])
    with pytest.raises(ValueError, match="bad magic"):
        read_rmesh(bad)
    cut = tmp_path / "cut.rmesh"
    cut.write_bytes(raw[:-8])
    with pytest.raises(ValueError, match="trailing bytes|truncated"):
        read_rmesh(cut)


def test_quality_report_rejects_duplicated_boundary_face(tmp_path: Path) -> None:
    grid_path, nmf_path = _wall_case(tmp_path, declare_interface=True)
    mesh = extrude_2d(merge_plot3d_2d(read_plot3d_p2d(grid_path), read_nmf(nmf_path)))
    dup = RMesh(coords=mesh.coords, cells=mesh.cells, patches=mesh.patches,
                bfaces=list(mesh.bfaces) + [mesh.bfaces[0]], source=mesh.source)
    with pytest.raises(ValueError, match="listed 2 times|!= declared"):
        quality_report(dup)


def test_quality_report_rejects_negative_cell() -> None:
    # 単位立方体。下面 0-3 を時計回り(0,3,2,1 順)に並べ替えると kHexLoops の法線が内側を向き、
    # 体積が負になる。C++ 側 kHexLoops と同じ規約で検査していることの回帰이기도 하다。
    coords = [0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1]
    cells = [0, 3, 2, 1, 4, 7, 6, 5]
    mesh = RMesh(coords=coords, cells=cells, patches=["p"], bfaces=[], source="synthetic")
    with pytest.raises(ValueError, match="non-positive volume"):
        quality_report(mesh)


# --------------------------------------------------------------------------
# 実データ(NASA TMR)。datasets/ が無い環境では skip(pass にしない)
# --------------------------------------------------------------------------
TMR_GRIDS = [
    pytest.param("coflowingjet2d/Grids/shear_3levelsdown.p2dfmt",
                 "coflowingjet2d/Grids/shear_3levelsdown.nmf", id="jet-3levdn"),
    pytest.param("bump2d/Grids/bump_1levelsdown_705x321.p2dfmt.gz",
                 "bump2d/Grids/bump_1levelsdown_705x321.nmf", id="bump-1levdn"),
    pytest.param("backstep2d/Backstep_grids/backstep5_3levdn.p2dfmt.gz",
                 "backstep2d/Backstep_grids/backstep5_3levdn.nmf", id="backstep-3levdn"),
]


def _tmr_pair(grid_rel: str, nmf_rel: str) -> tuple[Path, Path]:
    grid, nmf = TMR / grid_rel, TMR / nmf_rel
    if not (grid.is_file() and nmf.is_file()):
        pytest.skip(f"datasets/ に格子が無い: {grid_rel}")
    return grid, nmf


@pytest.mark.parametrize(("grid_rel", "nmf_rel"), TMR_GRIDS)
def test_tmr_grid_converts_and_closes(grid_rel: str, nmf_rel: str, tmp_path: Path) -> None:
    grid_path, nmf_path = _tmr_pair(grid_rel, nmf_rel)
    blocks = read_plot3d_p2d(grid_path)
    nmf = read_nmf(nmf_path)
    grid = merge_plot3d_2d(blocks, nmf)
    mesh = extrude_2d(grid)
    out = tmp_path / "g.rmesh"
    write_rmesh(out, mesh)
    qual = quality_report(read_rmesh(out))

    # ヘッダ寸法から独立に数えたセル数と一致すること
    want_cells = sum((b.ni - 1) * (b.nj - 1) for b in blocks)
    assert qual["n_cells"] == want_cells
    assert qual["all_volumes_positive"] is True
    assert qual["interior_faces_one_to_one"] is True
    assert qual["boundary_faces_covered_once"] is True
    # 宣言された接続はすべて内部面になっている
    for iface in grid.report["interfaces"]:
        assert iface["n_edges_interior"] == iface["n_edges"] > 0
    # 境界面 = 側面 + 上下 2 枚/セル
    assert qual["n_boundary_faces"] == 2 * qual["n_cells"] + grid.report["n_boundary_edges"]
    assert grid.report["patches"]["unassigned"] == 0


def test_tmr_wall_patch_matches_mindist_floor(tmp_path: Path) -> None:
    """coflowingjet2d: .nmf が壁(viscous_solid)とする面は、mindist.dat の床値だけを持つ。"""
    import sys

    scripts = REPO / "programs" / "tools" / "scripts"
    if str(scripts) not in sys.path:
        sys.path.insert(0, str(scripts))
    grid_path, nmf_path = _tmr_pair("coflowingjet2d/Grids/shear_3levelsdown.p2dfmt",
                                    "coflowingjet2d/Grids/shear_3levelsdown.nmf")
    mindist = TMR / "coflowingjet2d" / "mindist.dat"
    if not mindist.is_file():
        pytest.skip(f"datasets/ に {mindist} が無い")
    from tmr_grid_to_rmesh import convert

    report = convert(grid_path, nmf_path, tmp_path / "jet.rmesh", 1.0, mindist)
    assert report["warnings"] == []
    check = report["patch_wall_check"]
    floor = report["mindist"]["floor_value"]
    wall = check["viscous_solid"]
    assert wall["n_nodes_found"] > 0
    assert wall["mindist_min"] == pytest.approx(floor, rel=1e-12)
    assert wall["mindist_median"] == pytest.approx(floor, rel=1e-12)
    # 壁でない面(上下遠方)は床値から遠い
    assert check["symmetry_z_strong"]["mindist_min"] > 100.0 * floor
    assert check["back_pressure"]["mindist_min"] > 100.0 * floor
