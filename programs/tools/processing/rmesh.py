"""内部形式 .rmesh(HEXA_8 格子)の内容・書き出し・読み戻し・品質検査。

役割:
  `processing.grid2d` が作った融合 2D 格子を **厚み 1 層の HEXA_8** へ押し出し、
  C++ 側 `NativeMeshReader` が読む内部バイナリ `.rmesh` として書き出す。
  C++ は重心・体積・面法線を補償演算で独自に計算するため、ここに載せるのは
  **ノード座標・HEXA_8 接続・境界面とパッチの対応づけだけ**である。
  `quality_report` の数値は変換時点の自己申告(素朴計算)で、判定には使わない。

主な公開クラス・関数:
  RMesh                                : (coords, cells, patches, bfaces, source)
  extrude_2d(grid, thickness)          : 厚み 1 層 HEXA_8 化(zmin/zmax パッチを追加)
  write_rmesh(path, mesh) / read_rmesh(path) : little-endian 固定レイアウト
  quality_report(mesh)                 : 正体積・内部面 1 対 1・境界面 1 回・パッチ被覆
  RMESH_MAGIC / RMESH_VERSION / THICK_PATCH_NAMES

対応する設計書セクション:
  docs/mesh_io_gap_20261121.md ⑦(A 案の実装と実測表)
  docs/architecture_design.md §6.1(Mesh 変換は C++ 側で補償演算)
"""

from __future__ import annotations

import math
import struct
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from processing.grid2d import Grid2D

__all__ = [
    "RMESH_MAGIC",
    "RMESH_VERSION",
    "THICK_PATCH_NAMES",
    "RMesh",
    "extrude_2d",
    "quality_report",
    "read_rmesh",
    "write_rmesh",
]

RMESH_MAGIC = b"RMESH1"
RMESH_VERSION = 1
# .nmf の退化次元(押し出し方向)側の面が受けるパッチ名。既存 box_generator と同じ慣習で
# ソルバ側は非壁として扱う(元ラベル symmetry_y_strong は報告にのみ残す)。
THICK_PATCH_NAMES = ("zmin", "zmax")


@dataclass
class RMesh:
    """内部形式 .rmesh の中身(ノード座標 + HEXA_8 接続 + 境界面とパッチ)。"""

    coords: list[float]  # 3 * n_nodes
    cells: list[int]  # 8 * n_cells
    patches: list[str]
    bfaces: list[tuple[int, int, int, int, int]]  # (patch_index, n0, n1, n2, n3)
    source: str = ""

    @property
    def n_nodes(self) -> int:
        return len(self.coords) // 3

    @property
    def n_cells(self) -> int:
        return len(self.cells) // 8

    @property
    def n_bfaces(self) -> int:
        return len(self.bfaces)



# --------------------------------------------------------------------------
# 2D -> 厚み 1 層 HEXA_8
# --------------------------------------------------------------------------
def extrude_2d(grid: Grid2D, thickness: float = 1.0) -> RMesh:
    """厚み 1 層(nz = 1)の HEXA_8 格子を作る。既存 box_generator の nz=1 運用と同じ形。

    下側(k=0, z=0)に 2D 格子を置き、上側(k=1, z=thickness)で複製する。HEXA_8 の節点順は
    CGNS 準拠(下面 0-3 が +z から見て反時計回り、4-7 がその真上)で、C++ 側 kHexLoops の
    外向きループと一致する。側面は 2D 境界エッジ 1 本 = quad 面 1 枚、上下は zmin/zmax。
    """
    if not (thickness > 0.0):
        raise ValueError("thickness must be positive")
    n2 = len(grid.nodes)
    coords: list[float] = []
    for x, y in grid.nodes:
        coords += [x, y, 0.0]
    for x, y in grid.nodes:
        coords += [x, y, thickness]

    cells: list[int] = []
    for a, b, c, d in grid.cells:
        cells += [a, b, c, d, a + n2, b + n2, c + n2, d + n2]

    order = sorted(grid.edges_by_patch)
    patch_index = {name: k for k, name in enumerate(order)}
    for name in THICK_PATCH_NAMES:
        if name in patch_index:
            raise ValueError(f"patch name {name!r} is reserved for the extruded faces")
        patch_index[name] = len(patch_index)
    patches = [""] * len(patch_index)
    for name, k in patch_index.items():
        patches[k] = name

    bfaces: list[tuple[int, int, int, int, int]] = []
    for name in order:
        pid = patch_index[name]
        for u, v in grid.edges_by_patch[name]:
            # 境界エッジは node id 昇順の正準形なので winding は外向きとは限らない。
            # C++ 側は owner 節点順から法線を決めるため、ここでは接続の同一性だけ渡す。
            bfaces.append((pid, u, v, v + n2, u + n2))
    zmin = patch_index[THICK_PATCH_NAMES[0]]
    zmax = patch_index[THICK_PATCH_NAMES[1]]
    for a, b, c, d in grid.cells:
        bfaces.append((zmin, a, d, c, b))  # 下面の外向きは -z
        bfaces.append((zmax, a + n2, b + n2, c + n2, d + n2))
    return RMesh(coords=coords, cells=cells, patches=patches, bfaces=bfaces,
                 source=f"extrude_2d thickness={thickness!r} nodes2d={n2}")


# --------------------------------------------------------------------------
# 内部バイナリ .rmesh
# --------------------------------------------------------------------------
def write_rmesh(path: Path, mesh: RMesh) -> None:
    """little-endian 固定レイアウト(ヘッダ -> source -> 座標 -> 接続 -> パッチ名 -> 境界面)。"""
    with path.open("wb") as fh:
        fh.write(RMESH_MAGIC)
        fh.write(struct.pack("<iiiqqqi", RMESH_VERSION, 8, mesh.n_nodes, mesh.n_cells,
                             mesh.n_bfaces, len(mesh.patches), len(mesh.source.encode())))
        fh.write(mesh.source.encode("utf-8"))
        fh.write(struct.pack(f"<{len(mesh.coords)}d", *mesh.coords))
        fh.write(struct.pack(f"<{len(mesh.cells)}q", *mesh.cells))
        for name in mesh.patches:
            raw = name.encode("utf-8")
            fh.write(struct.pack("<i", len(raw)))
            fh.write(raw)
        for pid, n0, n1, n2_, n3 in mesh.bfaces:
            fh.write(struct.pack("<i4q", pid, n0, n1, n2_, n3))


def read_rmesh(path: Path) -> RMesh:
    """.rmesh を読む。ヘッダ整合・id 範囲・座標の有限性をここで検証する。"""
    raw = path.read_bytes()
    if raw[:6] != RMESH_MAGIC:
        raise ValueError(f"{path}: bad magic {raw[:6]!r}")
    off = 6
    version, nnpe, n_nodes, n_cells, n_bfaces, n_patches, src_len = struct.unpack_from(
        "<iiiqqqi", raw, off)
    off += struct.calcsize("<iiiqqqi")
    if version != RMESH_VERSION:
        raise ValueError(f"{path}: unsupported version {version}")
    if nnpe != 8:
        raise ValueError(f"{path}: only HEXA_8 (nnpe=8) is supported, got {nnpe}")
    source = raw[off : off + src_len].decode("utf-8")
    off += src_len
    try:
        return _read_rmesh_body(raw, off, n_nodes, n_cells, n_bfaces, n_patches, source, path)
    except struct.error as exc:
        raise ValueError(f"{path}: truncated .rmesh ({exc})") from exc


def _read_rmesh_body(raw: bytes, off: int, n_nodes: int, n_cells: int, n_bfaces: int,
                     n_patches: int, source: str, path: Path) -> RMesh:
    coords = list(struct.unpack_from(f"<{3 * n_nodes}d", raw, off))
    off += 8 * 3 * n_nodes
    cells = list(struct.unpack_from(f"<{8 * n_cells}q", raw, off))
    off += 8 * 8 * n_cells
    patches: list[str] = []
    for _ in range(n_patches):
        (ln,) = struct.unpack_from("<i", raw, off)
        off += 4
        patches.append(raw[off : off + ln].decode("utf-8"))
        off += ln
    bfaces: list[tuple[int, int, int, int, int]] = []
    for _ in range(n_bfaces):
        bfaces.append(struct.unpack_from("<i4q", raw, off))
        off += struct.calcsize("<i4q")
    if off != len(raw):
        raise ValueError(f"{path}: {len(raw) - off} trailing bytes")
    mesh = RMesh(coords=coords, cells=cells, patches=patches, bfaces=bfaces, source=source)
    _validate_shape(mesh, str(path))
    return mesh


def _validate_shape(mesh: RMesh, path: str = "<rmesh>") -> None:
    if mesh.n_nodes < 8 or mesh.n_cells < 1:
        raise ValueError(f"{path}: empty mesh")
    if any(not math.isfinite(v) for v in mesh.coords):
        raise ValueError(f"{path}: non-finite node coordinate")
    for c in mesh.cells:
        if c < 0 or c >= mesh.n_nodes:
            raise ValueError(f"{path}: cell node id {c} out of range 0..{mesh.n_nodes - 1}")
    for pid, *vids in mesh.bfaces:
        if pid < 0 or pid >= len(mesh.patches):
            raise ValueError(f"{path}: boundary face patch {pid} out of range")
        for v in vids:
            if v < 0 or v >= mesh.n_nodes:
                raise ValueError(f"{path}: boundary node id {v} out of range")


# --------------------------------------------------------------------------
# 品質検査(変換時点の自己申告。C++ 側の補償演算とは独立の素朴計算)
# --------------------------------------------------------------------------
def quality_report(mesh: RMesh) -> dict[str, object]:
    """全要素の正体積・内部面の 1 対 1・境界面の 1 回だけ・パッチ被覆と統計を返す。"""
    _validate_shape(mesh)
    coords, cells = mesh.coords, mesh.cells
    n_cells = mesh.n_cells
    face_count: dict[tuple[int, ...], int] = {}
    vol_min, vol_max = math.inf, -math.inf
    area_min, area_max = math.inf, -math.inf
    total_volume = 0.0
    hex_loops = ((0, 4, 7, 3), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (0, 3, 2, 1), (4, 5, 6, 7))
    for ci in range(n_cells):
        node_ids = cells[8 * ci : 8 * ci + 8]
        pts = [(coords[3 * v], coords[3 * v + 1], coords[3 * v + 2]) for v in node_ids]
        vol = 0.0
        for loop in hex_loops:
            fp = [pts[k] for k in loop]
            sx, sy, sz = _loop_area(fp)
            area = math.sqrt(sx * sx + sy * sy + sz * sz)
            area_min, area_max = min(area_min, area), max(area_max, area)
            key = tuple(sorted(node_ids[k] for k in loop))
            face_count[key] = face_count.get(key, 0) + 1
            vol += sx * (fp[0][0] - pts[0][0]) + sy * (fp[0][1] - pts[0][1]) + sz * (fp[0][2] - pts[0][2])
        vol /= 3.0
        if not (vol > 0.0) or not math.isfinite(vol):
            raise ValueError(f"cell {ci} has non-positive volume {vol}")
        vol_min, vol_max = min(vol_min, vol), max(vol_max, vol)
        total_volume += vol

    interior = sum(1 for n in face_count.values() if n == 2)
    boundary = sum(1 for n in face_count.values() if n == 1)
    bad = sum(1 for n in face_count.values() if n > 2)
    if bad:
        raise ValueError(f"{bad} faces are non-manifold (incident count > 2)")
    if boundary != mesh.n_bfaces:
        raise ValueError(f"boundary faces {boundary} != declared {mesh.n_bfaces}")

    per_patch: dict[str, dict[str, Any]] = {
        name: {"n_faces": 0, "area": 0.0, "bbox": []} for name in mesh.patches
    }
    covered: dict[tuple[int, ...], int] = {}
    for pid, n0, n1, n2_, n3 in mesh.bfaces:
        key = tuple(sorted((n0, n1, n2_, n3)))
        covered[key] = covered.get(key, 0) + 1
        vids = (n0, n1, n2_, n3)
        fp = [(coords[3 * v], coords[3 * v + 1], coords[3 * v + 2]) for v in vids]
        entry = per_patch[mesh.patches[pid]]
        entry["n_faces"] = int(entry["n_faces"]) + 1
        sx, sy, sz = _loop_area(fp)
        entry["area"] = float(entry["area"]) + math.sqrt(sx * sx + sy * sy + sz * sz)
        xs = [p[0] for p in fp]
        ys = [p[1] for p in fp]
        zs = [p[2] for p in fp]
        cur = entry["bbox"]
        new = [min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)]
        entry["bbox"] = new if not cur else [min(cur[0], new[0]), max(cur[1], new[1]),
                                            min(cur[2], new[2]), max(cur[3], new[3]),
                                            min(cur[4], new[4]), max(cur[5], new[5])]
    for key, n in covered.items():
        if n != 1:
            raise ValueError(f"boundary face {key} listed {n} times")
        if face_count.get(key, 0) != 1:
            raise ValueError(f"boundary face {key} is not an actual boundary face")
    missing = [k for k, n in face_count.items() if n == 1 and k not in covered]
    if missing:
        raise ValueError(f"{len(missing)} boundary faces are not covered by any patch")

    return {
        "n_nodes": mesh.n_nodes,
        "n_cells": n_cells,
        "n_interior_faces": interior,
        "n_boundary_faces": boundary,
        "n_patches": len(mesh.patches),
        "volume_total": total_volume,
        "volume_min": vol_min,
        "volume_max": vol_max,
        "face_area_min": area_min,
        "face_area_max": area_max,
        "patches": per_patch,
        "all_volumes_positive": True,
        "interior_faces_one_to_one": True,
        "boundary_faces_covered_once": True,
    }


def _loop_area(pts: list[tuple[float, float, float]]) -> tuple[float, float, float]:
    """閉多面輪郭の面積ベクトル 0.5 * Σ p_k x p_{k+1}(平行移動不変)。"""
    sx = sy = sz = 0.0
    n = len(pts)
    for k in range(n):
        x0, y0, z0 = pts[k]
        x1, y1, z1 = pts[(k + 1) % n]
        sx += y0 * z1 - z0 * y1
        sy += z0 * x1 - x0 * z1
        sz += x0 * y1 - y0 * x1
    return (0.5 * sx, 0.5 * sy, 0.5 * sz)
