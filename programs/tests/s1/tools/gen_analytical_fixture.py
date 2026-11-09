#!/usr/bin/env python3
"""S1 解析 fixture の期待値生成器(厳密有理演算)。

使い方:
    python3 programs/tests/s1/tools/gen_analytical_fixture.py \
        --output programs/tests/s1/fixtures/analytical.json

設計上の要点(docs/s1_design.md §11.1):

* 座標はすべて binary64 で **精确な二進小数** に限定する。これで
  (イ) リーダが返すビット列の期待値が一意に決まり、(ロ) 期待値を
  `fractions.Fraction` による **厳密有理演算** で生成できる。
* 面積ベクトルは vector area `S_f = 1/2 Σ_i p_i × p_{i+1}`(三角化非依存)、
  体積は `V_c = (1/3) Σ_f S_f · (p_{f,0} − a)`(a = cell 先頭頂点)。
  → docs/s1_design.md §5.2 の規約そのもの。実装が同じ規約なら
  期待値との差は丸め誤差だけになる。
* `inputs` は C++ 側(s1_mesh_cli analyze)が読む。`expected` を C++ は読まない。
  閾値比較は programs/tests/s1/acceptance.py が criteria から読んだ閾値で行う。
* 无理量(L_ref など)は 40 桁の Decimal で評価し、25 有効数字で保存する。
  比較は相対 `analytical_rel`(1e-12)なので binary64 の丸め(~1e-16)に十分余裕がある。
"""

from __future__ import annotations

import argparse
import json
import math
import os
import struct
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 60

# ---------------------------------------------------------------- 型・ユーティリティ

Vec3 = tuple  # (Fraction, Fraction, Fraction)


def F(v) -> Fraction:
    """decimal 文字列 / int / float を **精确な** 有理数にする。

    float を渡した場合は binary64 の実値(2 進有理数)になる。二進小数だけを
    使う規約により、decimal 文字列表記とも必ず一致する。
    """
    if isinstance(v, Fraction):
        return v
    if isinstance(v, float):
        return Fraction(v)  # 精确: float は 2 進有理数のリテラル
    if isinstance(v, int):
        return Fraction(v)
    return Fraction(str(v))  # decimal 表記をそのまま厳密解釈


def V(*c) -> Vec3:
    return (F(c[0]), F(c[1]), F(c[2]))


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def half(x: Fraction) -> Fraction:
    return x / 2


# ---------------------------------------------------------------- 厳密幾何

def vector_area(pts) -> tuple:
    """S_f = 1/2 Σ_i p_i × p_{i+1}(cyclic)。三角化・基準点に依存しない。"""
    n = len(pts)
    acc = (Fraction(0), Fraction(0), Fraction(0))
    for i in range(n):
        acc = tuple(acc[k] + cross(pts[i], pts[(i + 1) % n])[k] for k in range(3))
    return tuple(half(v) for v in acc)


def fan_scalar_area(pts, fan: int) -> Decimal:
    """fan 頂点から三角化した場合の **スカラー** 面積(高精度 Decimal 評価)。

    三角形面積 = sqrt(|e1 × e2|²)/2。vector area と違いこれは三角化則に依存する。
    受け入れ判定には使わず、依存性の可視化(docs/s1_design.md 5.3)にのみ使う。
    """
    n = len(pts)
    a = pts[fan]
    total = Decimal(0)
    for k in range(1, n - 1):
        b = pts[(fan + k) % n]
        c = pts[(fan + k + 1) % n]
        cx = cross(sub(b, a), sub(c, a))
        total += isqrt_decimal(dot(cx, cx)) / 2
    return total


def diag_sq(pts, i: int, j: int) -> Fraction:
    d = sub(pts[i], pts[j])
    return dot(d, d)


def cell_volume(verts, faces, anchor_index: int = 0) -> Fraction:
    """V = (1/3) Σ_f S_f · (p_{f,0} − a)。"""
    a = verts[anchor_index]
    total = Fraction(0)
    for loop in faces:
        pts = [verts[i] for i in loop]
        S = vector_area(pts)
        total += dot(S, sub(pts[0], a))
    return total / 3


def max_pairwise_dist_sq(verts) -> Fraction:
    best = Fraction(0)
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            d = dot(sub(verts[i], verts[j]), sub(verts[i], verts[j]))
            if d > best:
                best = d
    return best


def isqrt_decimal(x: Fraction, digits: int = 40) -> Decimal:
    """sqrt(x)/x の 有理数 → 高精度 Decimal(整数平方根で桁を確保)。"""
    getcontext().prec = digits + 20
    num = Decimal(x.numerator)
    den = Decimal(x.denominator)
    if num == 0:
        return Decimal(0)
    scale = Decimal(10) ** (2 * (digits + 6))
    return (num / den * scale).sqrt() / Decimal(10) ** (digits + 6)


def sfrac(x: Fraction, digits: int = 25) -> str:
    """Fraction を 25 有効数字の 10 進文字列化(精确値は別の場で保持)。"""
    if x == 0:
        return "0"
    getcontext().prec = digits + 10
    v = Decimal(x.numerator) / Decimal(x.denominator)
    return str(+v.normalize()) if abs(v.adjusted()) < 20 else str(+Decimal(f"{float(v):.24e}"))


def dstr(d: Decimal, digits: int = 25) -> str:
    getcontext().prec = digits + 10
    return str(+Decimal(d).normalize())


# ---------------------------------------------------------------- 要素トポロジ表
# docs/s1_design.md §5.1 と同一(0-based)。実測で TMR の向きと一致することを確認済み。

HEXA_FACES = [(0, 4, 7, 3), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (0, 3, 2, 1), (4, 5, 6, 7)]
TETRA_FACES = [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]


def hexa(s=1, ox=0, oy=0, oz=0, shear=None):
    """HEXA_8 頂点(単位立方体を s 倍し (ox,oy,oz) へ平行移動)。

    shear を与えると 3x3 行列(行優先)で写像する。成分は二進小数のみ。
    """
    base = [
        (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
        (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
    ]
    out = []
    for (i, j, k) in base:
        p = (F(i) * F(s) + F(ox), F(j) * F(s) + F(oy), F(k) * F(s) + F(oz))
        if shear is not None:
            m = [[F(c) for c in row] for row in shear]
            p = tuple(sum(m[r][c] * p[c] for c in range(3)) for r in range(3))
        out.append(tuple(F(c) for c in p))
    return out


def tetra(verts):
    return [V(*v) for v in verts]


# ---------------------------------------------------------------- fixture 定義

def make_hex_fixture(fid, verts, note, extra_faces=None):
    faces = HEXA_FACES
    vol = cell_volume(verts, faces)
    S = [vector_area([verts[i] for i in loop]) for loop in faces]
    l2 = max_pairwise_dist_sq(verts)
    return {
        "id": fid,
        "kind": "single_cell_hex",
        "element": "HEXA_8",
        "note": note,
        "inputs": {
            "vertices": [[sfrac(c) for c in v] for v in verts],
            "faces": [list(l) for l in faces],
            "triangulation": "short_diagonal_fan",
        },
        "expected": {
            "volume": sfrac(vol),
            "volume_exact": f"{vol.numerator}/{vol.denominator}",
            "area_vectors": [{"loop": list(l), "area_vector": [sfrac(c) for c in s]} for l, s in zip(faces, S)],
            "area_vectors_exact": [[sfrac(c) for c in s] for s in S],
            "area_vector_sum": [sfrac(sum(s[k] for s in S)) for k in range(3)],
            "L_ref_sq": sfrac(l2),
            "L_ref": dstr(isqrt_decimal(l2)),
            "jacobian": {"type": "trilinear", "samples": 27, "expect_positive": True},
            "formula": "V=(1/3)*sum_f S_f.(p_f0-a); S_f=(1/2)*sum_i p_i x p_{i+1}; "
                       "a=vertex[0]; exact rational arithmetic",
            "reference": "docs/s1_design.md 5.2 (CGNS SIDS node ordering)",
        },
    }


def make_tet_fixture(fid, verts, note):
    verts = tetra(verts)
    faces = TETRA_FACES
    vol = cell_volume(verts, faces)
    S = [vector_area([verts[i] for i in loop]) for loop in faces]
    l2 = max_pairwise_dist_sq(verts)
    return {
        "id": fid,
        "kind": "single_cell_tet",
        "element": "TETRA_4",
        "note": note,
        "inputs": {
            "vertices": [[sfrac(c) for c in v] for v in verts],
            "faces": [list(l) for l in faces],
            "triangulation": "triangle",
        },
        "expected": {
            "volume": sfrac(vol),
            "volume_exact": f"{vol.numerator}/{vol.denominator}",
            "area_vectors": [{"loop": list(l), "area_vector": [sfrac(c) for c in s]} for l, s in zip(faces, S)],
            "area_vector_sum": [sfrac(sum(s[k] for s in S)) for k in range(3)],
            "L_ref_sq": sfrac(l2),
            "L_ref": dstr(isqrt_decimal(l2)),
            "jacobian": {"type": "linear", "samples": 1, "expect_positive": True,
                         "note": "detJ = 6V for linear tetra: exact per cell"},
            "formula": "V=(1/3)*sum_f S_f.(p_f0-a); S_f=(1/2)*sum_i p_i x p_{i+1}; "
                       "a=vertex[0]; exact rational arithmetic",
            "reference": "docs/s1_design.md 5.1/5.2",
        },
    }


def make_pair_fixture(fid, cells, element, note, shared_face_hint=""):
    """共有 face を持つ 2 cell を **独立に** 記述する fixture(R7)。"""
    cells = [[V(*v) for v in verts] for verts in cells]
    faces = HEXA_FACES if element == "HEXA_8" else TETRA_FACES
    per_cell, shared = [], []
    for ci, verts in enumerate(cells):
        vol = cell_volume(verts, faces)
        S = [vector_area([verts[i] for i in loop]) for loop in faces]
        per_cell.append({
            "volume": sfrac(vol),
            "volume_exact": f"{vol.numerator}/{vol.denominator}",
            "area_vectors": [[sfrac(c) for c in s] for s in S],
            "L_ref": dstr(isqrt_decimal(max_pairwise_dist_sq(verts))),
            "L_ref_sq": sfrac(max_pairwise_dist_sq(verts)),
        })
        key = {}
        for fi, loop in enumerate(faces):
            # 世界座標の頂点集合で照合する(頂点 *番号* は cell ごとに独立なので使わない)
            key[fi] = tuple(sorted((str(verts[i][0]), str(verts[i][1]), str(verts[i][2]))
                                   for i in loop))
        shared.append(key)
    # 共有 face(同一世界座標の頂点集合)を持つ face 組を厳密探索して期待値化する
    pairs = []
    for fi, coords_a in shared[0].items():
        for fj, coords_b in shared[1].items():
            if coords_a == coords_b:
                Sa = per_cell[0]["area_vectors"][fi]
                Sb = per_cell[1]["area_vectors"][fj]
                pairs.append({
                    "cell_a": 0, "face_a": fi, "cell_b": 1, "face_b": fj,
                    "S_a": Sa, "S_b": Sb,
                    "sum_S": [sfrac(F(Sa[k]) + F(Sb[k])) for k in range(3)],
                    "eta_f_exact": "0",
                    "note": "each owner's outward vector is derived from its own loop; "
                            "not by negating the stored one (R7)",
                })
    # 期待トポロジ(世界座標の頂点集合で重複排除した face 帰属)
    owners = {}
    for ci, key in enumerate(shared):
        for fi, pts in key.items():
            owners.setdefault(pts, []).append((ci, fi))
    owned_once = sum(1 for v in owners.values() if len(v) == 1)
    owned_twice = sum(1 for v in owners.values() if len(v) == 2)
    owned_more = sum(1 for v in owners.values() if len(v) > 2)
    total_instances = sum(len(k) for k in shared)

    all_verts = [v for verts in cells for v in verts]
    return {
        "id": fid,
        "kind": "shared_face_pair",
        "element": element,
        "note": note,
        "inputs": {
            "cells": [[[sfrac(c) for c in v] for v in verts] for verts in cells],
            "faces": [list(l) for l in faces],
            "shared_face_hint": shared_face_hint,
        },
        "expected": {
            "cells": per_cell,
            "shared_face_pairs": pairs,
            "topology": {
                "face_instances": total_instances,
                "unique_faces": len(owners),
                "owned_once": owned_once,
                "owned_twice": owned_twice,
                "owned_more": owned_more,
                "note": "exterior faces are counted exactly once; the face key is the sorted "
                        "world vertex set (docs/s1_design.md 7.1)",
            },
            "formula": "eta_f = |S_owner + S_neighbour| / max(|S_owner|,|S_neighbour|)",
            "reference": "docs/s1_design.md 5.5, 7.1",
        },
    }


def fixtures():
    out = []

    # ---- 単位立方体系(R10)----
    out.append(make_hex_fixture("unit_cube", hexa(), "unit cube at origin; V=1 exactly"))
    out.append(make_hex_fixture(
        "translated_cube", hexa(s=2, ox=2**20, oy=-(2**19), oz=2**17),
        "side 2 cube translated by (2^20, -2^19, 2^17): tests that no pre-shift of "
        "coordinates is performed (docs/s1_design.md 6.1)"))
    out.append(make_hex_fixture("scaled_cube_small", hexa(s=Fraction(1, 2**20)),
                                "side 2^-20: V = 2^-60 exactly"))
    out.append(make_hex_fixture("scaled_cube_large", hexa(s=2**20),
                                "side 2^20: V = 2^60 exactly"))
    out.append(make_hex_fixture(
        "shear_hex", hexa(shear=[[1, "0.5", "0.25"], [0, 1, "0.125"], [0, 0, 1]]),
        "unit cube under A=[[1,1/2,1/4],[0,1,1/8],[0,0,1]]; det A = 1 so V = 1; "
        "area vectors follow the cofactor map det(A)A^-T"))

    # ---- ねじれ quad を含む hex(R6 / 三角化則)----
    w = hexa()
    w[7] = (w[7][0], w[7][1], w[7][2] + F("0.125"))  # local v7 = (0,1,1) を z+1/8
    fx = make_hex_fixture("warped_hex", w,
                          "unit cube with vertex 7 lifted by 1/8: faces 0,3,5 become "
                          "non-planar quads. vector area is triangulation independent")
    top = [w[i] for i in HEXA_FACES[5]]
    d02, d13 = diag_sq(top, 0, 2), diag_sq(top, 1, 3)
    short_fan = 0 if d02 <= d13 else 1
    comp_fan = 1 - short_fan
    a_short = fan_scalar_area(top, short_fan)
    a_comp = fan_scalar_area(top, comp_fan)
    fx["expected"]["warped_face"] = {
        "face_index": 5,
        "diagonal_sq": {"p0_p2": sfrac(d02), "p1_p3": sfrac(d13)},
        "documented_rule": "fan from the vertex that owns the shorter polygon diagonal "
                           "(orientation independent); ties take the lower index",
        "documented_fan_vertex": short_fan,
        "scalar_area_documented_fan": dstr(a_short),
        "scalar_area_complementary_fan": dstr(a_comp),
        "scalar_area_abs_difference": dstr(a_short - a_comp),
        "vector_area_identical_for_both_fans": True,
        "note": "scalar triangle areas depend on the triangulation while the vector area "
                "used by R6/R7 does not (docs/s1_design.md 5.3, measured on all 8 TMR "
                "meshes: rule change gives a bitwise identical total volume)",
    }
    out.append(fx)

    # ---- 四面体(R10 / R6 / R7)----
    out.append(make_tet_fixture("right_tet", [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
                                "right tetrahedron; V = 1/6"))
    out.append(make_tet_fixture(
        "sliver_tet",
        [(0, 0, 0), (1, 0, 0), ("0.5", "0.5", 0), ("0.5", "0.25", str(Fraction(1, 2**30)))],
        "near-coplanar sliver (height 2^-30): mirrors TMR tet slivers that make naive "
        "float64 eta_f exceed 1e-12"))

    # ---- 共有 face を独立記述した pair(R7 / R3)----
    tet_a = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    tet_b = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    out.append(make_pair_fixture(
        "interior_pair_tets", [tet_a, tet_b], "TETRA_4",
        "two tets sharing the triangle (1,0,0)-(0,1,0)-(0,0,1); both cells are "
        "specified independently in the spec (not by reflecting one cell)",
        "shared triangle lies in x+y+z=1"))

    left = hexa()
    right = hexa(ox=1)
    out.append(make_pair_fixture(
        "interior_pair_hexes", [left, right], "HEXA_8",
        "two unit cubes sharing the planar quad x=1: 11 unique faces, 10 boundary, 1 interior",
        "shared quad x=1"))

    # ---- 多ゾーン + GridConnectivity_t(R3)----
    out.append({
        "id": "two_zone_gc", "kind": "structural", "element": "HEXA_8",
        "note": "2 zones + GridConnectivity_t (PointList) written through the CGNS writer; "
                "interface identity must be preserved without merging faces",
        "inputs": {
            "zones": [
                {"name": "Zone", "vertices": [[sfrac(c) for c in v] for v in hexa()]},
                {"name": "Zone2", "vertices": [[sfrac(c) for c in v] for v in hexa(ox=1)]},
            ],
            "interface": {"name": "GC_Z1_Z2", "donor": "Zone2", "location": "Vertex",
                          "type": "Abutting1to1", "ptset": "PointList", "elements": [1, 2, 3, 4]},
        },
        "expected": {
            "n_zones": 2, "cells_per_zone": 1, "n_interfaces": 1,
            "interface_name": "GC_Z1_Z2", "interface_donor": "Zone2",
            "interface_type": "Abutting1to1", "interface_ptset": "PointList",
            "interface_points": [1, 2, 3, 4],
            "faces_merged": False,
            "note": "GridConnectivity_t with ElementRange is rejected by CGNS 4.5.0 "
                    "cg_conn_write_short (measured), hence PointList",
            "reference": "docs/s1_design.md 11.4",
        },
    })

    # ---- 構造化ゾーン(R5 の structured 経路)----
    out.append({
        "id": "structured_box", "kind": "structural", "element": "structured",
        "note": "Structured zone: counts come from declared dimensions, not vertex arrays",
        "inputs": {"dimensions": {"vertices": [3, 2, 2], "cells": [2, 1, 1]},
                   "coordinates": "x=i, y=j, z=k on the i*j*k grid (exact integers)"},
        "expected": {
            "n_nodes": 12, "n_cells": 2, "declared_dimensions": [[3, 2, 2], [2, 1, 1]],
            "total_volume": "2", "cell_volume": "1",
            "formula": "nodes = Ni*Nj*Nk, cells = (Ni-1)*(Nj-1)*(Nk-1)",
            "reference": "CGNS SIDS Zone_t structured dimensions; docs/s1_design.md 11.1",
        },
    })

    # ---- BC + Family 保持(R4)----
    out.append({
        "id": "bc_family", "kind": "structural", "element": "HEXA_8",
        "note": "BC_t with a Family_t association written through the public writer",
        "inputs": {
            "vertices": [[sfrac(c) for c in v] for v in hexa()],
            "bc": {"name": "BcWall", "type": "BCWall", "pointset": "ElementRange", "range": [2, 2]},
            "family": {"name": "WallFamily", "node": "BcWall"},
        },
        "expected": {
            "bc_name": "BcWall", "bc_type": "BCWall", "bc_pointset": "ElementRange",
            "bc_range": [2, 2], "family_name": "WallFamily",
            "family_member_node": "BcWall",
            "reference": "docs/s1_design.md 8.1/11.4 (family write/read verified)",
        },
    })

    # ---- 極端な binary64(R1 の bit pattern 保存)----
    extreme = [5e-324, -0.0, 1.7976931348623157e308, 1.0 + 2**-52, -1.0 + 2**-52, 1.0]

    def hx(v):
        return "0x" + struct.pack(">d", v).hex()

    out.append({
        "id": "extreme_doubles", "kind": "roundtrip_only", "element": "HEXA_8",
        "note": "coordinate bit patterns must survive write->read unchanged "
                "(denormal, -0.0, largest finite, 1+eps). geometry is NOT expected to be "
                "meaningful here; only bitwise preservation is checked",
        "inputs": {"coordinates_xyz": [[extreme[i], extreme[(i + 1) % 6], extreme[(i + 2) % 6]]
                                       for i in range(6)] + [[0, 0, 0], [0, 0, 1]],
                   "connectivity_1based": [1, 2, 3, 4, 5, 6, 7, 8]},
        "expected": {
            "coordinate_hex": [hx(c) for row in [[extreme[i], extreme[(i + 1) % 6],
                                                  extreme[(i + 2) % 6]] for i in range(6)] +
                               [[0, 0, 0], [0, 0, 1]] for c in row],
            "distinguish_negative_zero": True,
            "preserve_denormal": True,
            "reference": "docs/s1_design.md 11.2",
        },
    })

    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    data = {
        "schema_version": 1,
        "generated_by": "programs/tests/s1/tools/gen_analytical_fixture.py",
        "conventions": {
            "volume": "V_c = (1/3) * sum_f S_f . (p_f0 - a), a = cell vertex[0]",
            "area_vector": "S_f = (1/2) * sum_i p_i x p_{i+1} (triangulation independent)",
            "hexa_faces_0based": [list(l) for l in HEXA_FACES],
            "tetra_faces_0based": [list(l) for l in TETRA_FACES],
            "normalisation_R10": "volume error / L_ref^3, area-vector error / L_ref^2; "
                                 "L_ref = max pairwise vertex distance of the cell",
            "exactness": "all fixture coordinates are binary64-exact dyadic rationals; "
                         "expected values were produced with fractions.Fraction",
        },
        "fixtures": fixtures(),
    }
    parent = os.path.dirname(os.path.abspath(args.output))
    os.makedirs(parent, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, ensure_ascii=False, sort_keys=False)
        fh.write("\n")
    ids = [f["id"] for f in data["fixtures"]]
    print("wrote %s (%d fixtures): %s" % (args.output, len(ids), ", ".join(ids)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
