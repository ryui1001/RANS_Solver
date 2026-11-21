"""PLOT3D 2D ブロック群 + V2k .nmf を、融合済み 2D quad 格子へ変換する部品。

役割:
  `processing.mesh_reader` が読んだ PLOT3D 2D(.p2dfmt)と .nmf を受け、
  **.nmf の one-to-one 宣言に沿ってゾーンを融合**し、境界エッジへパッチ名を付けた
  `Grid2D`(ノード + quad セル + パッチ別エッジ)を作る。幾何量は数えない(接続と
  対応づけだけを後段 `processing.rmesh` へ渡す)。
  座標一致だけの統合は禁止: 壁上で両側ゾーンの節点座標が一致しても、宣言がなければ
  別節点のまま残す(さもないと壁が内部面に化ける)。

主な公開クラス・関数:
  Grid2D                              : 融合済み 2D 格子(nodes / cells / edges_by_patch / report)
  merge_plot3d_2d(blocks, nmf)        : 融合 + パッチ対応づけ + 検証(失敗は raise)
  NMF_FACE_NORMAL_AXIS / FACE_LOWER   : .nmf 面番号と軸の対応(実測で確定した規約)

対応する設計書セクション:
  docs/mesh_io_gap_20261121.md ⑦(A 案の実装。.nmf 面番号対応と融合方針の実測根拠)
  docs/architecture_design.md §6.1(Mesh 幾何の変換は C++ 側)
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from processing.mesh_reader import NmfFace, NmfFile, Plot3dBlock

__all__ = ["Grid2D", "merge_plot3d_2d"]

# .nmf の面番号と法線軸の対応。寸法を (A, B, C) = (退化次元, ni, nj) と書いたとき、
# 面 (1,2) は C 軸、(3,4) は A 軸、(5,6) は B 軸に垂直で、面内の範囲順は (A,B),(B,C),(C,A)。
# 実測根拠: coflowingjet2d の .nmf 17 面を .p2dfmt の座標と mindist.dat の壁位置(y=0.5 の
# 節点だけ壁距離が床値)で対応づけて検証した(docs/mesh_io_gap_20261121.md)。
_FACE_NORMAL_AXIS = {1: 2, 2: 2, 3: 0, 4: 0, 5: 1, 6: 1}  # 0=A(退化) 1=B(ni) 2=C(nj)
_FACE_LOWER = {1, 3, 5}


@dataclass
class Grid2D:
    """融合済み 2D 格子。nodes は 0 始まり、cells は反時計回り(正面積)。"""

    nodes: list[tuple[float, float]]
    cells: list[tuple[int, int, int, int]]
    edges_by_patch: dict[str, list[tuple[int, int]]]
    report: dict[str, object] = field(default_factory=dict)



# --------------------------------------------------------------------------
# .nmf 面 -> ブロック内節点列
# --------------------------------------------------------------------------
def _face_geometry(face: NmfFace, blk: Plot3dBlock, dims: tuple[int, int, int]) -> tuple[int, int, int, int]:
    """面から (法線軸, 固定添字, 面内軸の実範囲 lo, hi) を求める(1 始まり)。

    面内の実軸は、法線軸が B(ni) なら C(nj)、法線軸が C(nj) なら B(ni)。
    退化次元 A は必ず全範囲(1..A)でなければならない(2D 格子の厚み方向は縮退)。
    面内の部分範囲(one-to-one の一部接続)は許容する。
    """
    axis = _FACE_NORMAL_AXIS.get(face.face)
    if axis is None:
        raise ValueError(f"block {face.block}: unknown .nmf face number {face.face}")
    r1, r2 = (face.s1, face.e1), (face.s2, face.e2)
    if axis == 2:  # nj 軸に垂直(面は j 固定)。面内の実軸は ni なので範囲順は (A, B)
        thick, along = r1, r2
        lo, hi = along
        if hi > blk.ni or lo < 1:
            raise ValueError(
                f"face {face.block}/{face.face}: along-axis range {along} exceeds ni={blk.ni}"
            )
    elif axis == 1:  # ni 軸に垂直(面は i 固定)。面内の実軸は nj なので範囲順は (C, A)
        along, thick = r1, r2
        lo, hi = along
        if hi > blk.nj or lo < 1:
            raise ValueError(
                f"face {face.block}/{face.face}: along-axis range {along} exceeds nj={blk.nj}"
            )
    else:  # 退化次元 A に垂直(前後面)。押し出し後は zmin/zmax になり節点列は使わない
        if r1 != (1, blk.ni) or r2 != (1, blk.nj):
            raise ValueError(
                f"face {face.block}/{face.face}: through-plane face must cover the whole "
                f"zone, got {r1} x {r2} for (ni, nj) = ({blk.ni}, {blk.nj})"
            )
        return 0, 0, 0, 0
    if thick[0] != 1 or thick[1] != dims[0]:
        raise ValueError(
            f"face {face.block}/{face.face}: thickness-axis range {thick} is not the full "
            f"degenerate axis 1..{dims[0]}"
        )
    fixed = 1 if face.face in _FACE_LOWER else (blk.nj if axis == 2 else blk.ni)
    return axis, fixed, lo, hi


def _face_node_slots(face: NmfFace, blk: Plot3dBlock, dims: tuple[int, int, int],
                     slots: Sequence[int]) -> list[int]:
    """面の節点を面内に並べた slot(ブロック内 0 始まり番号)の列を返す。"""
    axis, fixed, lo, hi = _face_geometry(face, blk, dims)
    if axis == 2:
        return [slots[(i - 1) + blk.ni * (fixed - 1)] for i in range(lo, hi + 1)]
    if axis == 1:
        return [slots[(fixed - 1) + blk.ni * (j - 1)] for j in range(lo, hi + 1)]
    raise ValueError(f"face {face.block}/{face.face}: degenerate-axis face has no node line")


# --------------------------------------------------------------------------
# PLOT3D ブロック群 -> 融合 2D 格子
# --------------------------------------------------------------------------
def merge_plot3d_2d(blocks: list[Plot3dBlock], nmf: NmfFile) -> Grid2D:
    """.nmf の one-to-one 宣言に沿ってゾーンを融合し、境界エッジにパッチ名を付ける。

    融合は**宣言された接続だけ**を行う。座標一致だけで統合してはいけない:
    coflowingjet2d ではノズル壁(y=0.5, x<0)を挟んだ上下ゾーン節点が完全に一致するため、
    無条件統合は壁を内部面に変えてしまう。代わりに
      1) each block に自前の節点を与え、
      2) one-to-one 対の面どうしを座標で 1 対 1 対応づけて union し、
      3) 対応が取れない節点・重複・範囲不一致は raise する。
    宣言のない節点の一致(壁の両側など)は統合せず別節点のまま残す。
    """
    if not blocks:
        raise ValueError("no PLOT3D blocks")
    if nmf is None or len(nmf.blocks) != len(blocks):
        raise ValueError(
            f".nmf block count {0 if nmf is None else len(nmf.blocks)} != PLOT3D {len(blocks)}"
        )
    offsets: list[int] = []
    coords: list[tuple[float, float]] = []
    for blk in blocks:
        offsets.append(len(coords))
        coords += list(zip(blk.x, blk.y, strict=True))
    if any(not (math.isfinite(x) and math.isfinite(y)) for x, y in coords):
        raise ValueError("non-finite node coordinate in PLOT3D blocks")
    tol = _interface_tol(coords, blocks)

    parent = list(range(len(coords)))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    # 融合検証は縮約前 slot 単位で行う(line_a / line_b は同じ slot 空間の添字)。
    iface_report: list[dict[str, object]] = []
    iface_lines: list[list[int]] = []
    # one-to-one は「peer を持つ行」そのものから両側の範囲を取る。peer_block だけ辿ると
    # 同じ (block, face) を受ける別行を拾って範囲を取り違える(coflowingjet2d で実測)。
    for face_a in [f for f in nmf.faces if f.peer_block]:
        face_b = _peer_of(face_a)
        swap = next((i.swap for i in nmf.interfaces
                     if (i.block_a, i.face_a) == (face_a.block, face_a.face)), "")
        blk_a, blk_b = _block_of(blocks, face_a.block), _block_of(blocks, face_a.peer_block)
        dims_a = nmf.block(face_a.block).dims
        dims_b = nmf.block(face_a.peer_block).dims
        line_a = _face_node_slots(face_a, blk_a, dims_a, range(blk_a.ni * blk_a.nj))
        line_b = _face_node_slots(face_b, blk_b, dims_b, range(blk_b.ni * blk_b.nj))
        line_a = [offsets[face_a.block - 1] + k for k in line_a]
        line_b = [offsets[face_a.peer_block - 1] + k for k in line_b]
        if len(line_a) != len(line_b):
            raise ValueError(
                f"interface {face_a.block}/{face_a.face} <-> {face_a.peer_block}/"
                f"{face_a.peer_face}: node counts differ ({len(line_a)} vs {len(line_b)})"
            )
        pairs = _match_by_coordinate(line_a, line_b, coords, tol)
        dist_max = max(math.hypot(coords[a][0] - coords[b][0], coords[a][1] - coords[b][1])
                       for a, b in pairs)
        iface_lines.append(line_a)  # 接続検証は縮約後にこの節点列から行う
        for a, b in pairs:
            union(a, b)
        forward = len(pairs) > 1 and pairs[1][1] == line_b[1]
        iface_report.append({
            "interface": f"{face_a.block}/{face_a.face}<->{face_a.peer_block}/{face_a.peer_face}",
            "type": face_a.type_name,
            "n_nodes": len(pairs),
            "max_mismatch": dist_max,
            "direction": "same" if forward else "reversed",
            "swap": swap,
        })

    # 節点を代表 id へ縮約(代表はグループ内の最小 slot)。slot_to_node は全後段で共有する。
    remap: dict[int, int] = {}
    nodes: list[tuple[float, float]] = []
    slot_to_node: list[int] = []
    for slot in range(len(coords)):
        root = find(slot)
        nid = remap.get(root)
        if nid is None:
            nid = len(nodes)
            remap[root] = nid
            nodes.append(coords[slot])
        slot_to_node.append(nid)

    cells: list[tuple[int, int, int, int]] = []
    for blk, off in zip(blocks, offsets, strict=True):
        ids = slot_to_node[off : off + blk.ni * blk.nj]
        for j in range(blk.nj - 1):
            for i in range(blk.ni - 1):
                a, b = ids[i + blk.ni * j], ids[i + 1 + blk.ni * j]
                c, d = ids[i + 1 + blk.ni * (j + 1)], ids[i + blk.ni * (j + 1)]
                if _signed_area(nodes, (a, b, c, d)) < 0.0:  # 左手系の格子にも対応
                    b, d = d, b
                cells.append((a, b, c, d))

    usage: dict[tuple[int, int], int] = {}
    for quad in cells:
        for k in range(4):
            e = _canon_edge(quad[k], quad[(k + 1) % 4])
            usage[e] = usage.get(e, 0) + 1
    for e, n in usage.items():
        if n > 2:
            raise ValueError(f"non-manifold 2D edge {e} used by {n} cells")
    boundary = {e for e, n in usage.items() if n == 1}

    # 宣言された接続が実際に内部面へ変わったか(融合が効いているか)を面単位で検証する。
    # 接続面の節点列に沿ったエッジは、融合後は両ゾーンのセルで共有され usage=2 になる。
    for row, line in zip(iface_report, iface_lines, strict=True):
        line_edges = [_canon_edge(slot_to_node[line[k]], slot_to_node[line[k + 1]])
                      for k in range(len(line) - 1)]
        interior = sum(1 for e in line_edges if usage.get(e, 0) == 2)
        row["n_edges"] = len(line_edges)
        row["n_edges_interior"] = interior
        if interior != len(line_edges):
            raise ValueError(
                f"interface {row['interface']}: only {interior}/{len(line_edges)} faces became "
                f"interior after merge (node pairing failed)"
            )
    edges_by_patch, patch_report = _assign_patches(nmf, blocks, nodes, boundary, slot_to_node,
                                                   offsets)

    report: dict[str, object] = {
        "n_blocks": len(blocks),
        "n_nodes": len(nodes),
        "n_nodes_before_merge": len(coords),
        "n_merged_nodes": len(coords) - len(nodes),
        "n_cells": len(cells),
        "n_interior_edges": sum(1 for n in usage.values() if n == 2),
        "n_boundary_edges": len(boundary),
        "interface_tol": tol,
        "interfaces": iface_report,
        "patches": patch_report,
    }
    if nmf.block_index_as_written is not None:
        # .nmf の Block# 列が 1 固定などで振り直した場合、その事実を必ず報告に残す。
        report["nmf_block_index_as_written"] = list(nmf.block_index_as_written)
        report["nmf_block_index_renumbered"] = True
    unassigned = patch_report["unassigned"]
    if unassigned:
        sample = _edge_sample(patch_report["unassigned_sample"], nodes)
        raise ValueError(f"{unassigned} boundary edges have no .nmf face. sample: {sample}")
    return Grid2D(nodes=nodes, cells=cells, edges_by_patch=edges_by_patch, report=report)


def _interface_tol(coords: list[tuple[float, float]], blocks: list[Plot3dBlock]) -> float:
    """節点対応づけの許容距離 = 最短エッジ長の 1e-6 倍(実測は 1e-15  オーダのはず)。"""
    lmin = math.inf
    for blk in blocks:
        for j in range(blk.nj):
            for i in range(blk.ni):
                k = i + blk.ni * j
                if i + 1 < blk.ni:
                    lmin = min(lmin, math.dist((blk.x[k], blk.y[k]),
                                               (blk.x[k + 1], blk.y[k + 1])))
                if j + 1 < blk.nj:
                    lmin = min(lmin, math.dist((blk.x[k], blk.y[k]),
                                               (blk.x[k + blk.ni], blk.y[k + blk.ni])))
    if not math.isfinite(lmin) or lmin <= 0.0:
        raise ValueError("degenerate grid: zero-length edge")
    return max(1e-14, 1e-6 * lmin)


def _match_by_coordinate(line_a: list[int], line_b: list[int],
                         coords: list[tuple[float, float]], tol: float) -> list[tuple[int, int]]:
    """2 つの節点列を座標で 1 対 1 対応づける。全節点が対応しなければ raise。"""
    buckets: dict[tuple[int, int], list[int]] = {}
    for slot in line_b:
        x, y = coords[slot]
        buckets.setdefault((math.floor(x / tol), math.floor(y / tol)), []).append(slot)
    used: dict[int, int] = {}
    pairs: list[tuple[int, int]] = []
    for a in line_a:
        x, y = coords[a]
        key = (math.floor(x / tol), math.floor(y / tol))
        best, best_d = -1, math.inf
        for dkx in (-1, 0, 1):
            for dky in (-1, 0, 1):
                for b in buckets.get((key[0] + dkx, key[1] + dky), ()):
                    d = math.hypot(x - coords[b][0], y - coords[b][1])
                    if d < best_d:
                        best, best_d = b, d
        if best < 0 or best_d > tol:
            raise ValueError(
                f"interface node {a} at ({x}, {y}) has no counterpart within {tol:.3e}"
            )
        if best in used:
            raise ValueError(f"interface node {b} is claimed twice (non-conformal interface)")
        used[best] = a
        pairs.append((a, best))
    if len(used) != len(line_b):
        raise ValueError(f"interface pairing incomplete: {len(used)} of {len(line_b)}")
    return pairs


def _peer_of(face: NmfFace) -> NmfFace:
    """one-to-one 行から peer 側の面(範囲は peer 列)を作る。"""
    return NmfFace(
        type_name=face.type_name, block=face.peer_block, face=face.peer_face,
        s1=face.peer_s1, e1=face.peer_e1, s2=face.peer_s2, e2=face.peer_e2,
        peer_block=face.block, peer_face=face.face,
        peer_s1=face.s1, peer_e1=face.e1, peer_s2=face.s2, peer_e2=face.e2, swap=face.swap,
    )


def _block_of(blocks: list[Plot3dBlock], index: int) -> Plot3dBlock:
    for blk in blocks:
        if blk.index == index:
            return blk
    raise KeyError(f"PLOT3D has no block {index}")


def _assign_patches(
    nmf: NmfFile,
    blocks: Sequence[Plot3dBlock],
    nodes: list[tuple[float, float]],
    boundary: set[tuple[int, int]],
    slot_to_node: list[int],
    block_offsets: list[int],
) -> tuple[dict[str, list[tuple[int, int]]], dict[str, Any]]:
    """.nmf の外部境界面 -> 融合後エッジの対応づけ(重複被覆と取りこぼしを検証)。"""
    edges_by_patch: dict[str, list[tuple[int, int]]] = {}
    used: set[tuple[int, int]] = set()
    rows: list[dict[str, object]] = []
    thickness_faces = 0

    for blk in blocks:
        nbf = nmf.block(blk.index)
        if (nbf.dims[1], nbf.dims[2]) != (blk.ni, blk.nj):
            raise ValueError(
                f".nmf block {blk.index} dims {nbf.dims} disagree with PLOT3D (ni, nj) = "
                f"({blk.ni}, {blk.nj})"
            )
        base = block_offsets[blk.index - 1]  # ブロック内 slot -> 全体 slot の基準
        for face in [f for f in nmf.faces if f.block == blk.index and f.peer_block == 0]:
            axis, _fixed, _lo, _hi = _face_geometry(face, blk, nbf.dims)
            if axis == 0:  # 退化次元側の面。押し出し後 zmin/zmax になりここでは扱わない
                thickness_faces += 1
                rows.append({"block": blk.index, "face": face.face, "type": face.type_name,
                             "n_edges": 0, "note": "degenerate axis -> zmin/zmax"})
                continue
            line = _face_node_slots(face, blk, nbf.dims, range(base, base + blk.ni * blk.nj))
            ordered = [_canon_edge(slot_to_node[line[k]], slot_to_node[line[k + 1]])
                       for k in range(len(line) - 1)]
            matched = [e for e in ordered if e in boundary]
            missing = [e for e in ordered if e not in boundary]
            name = face.type_name
            for e in matched:
                if e in used:
                    raise ValueError(f"boundary edge {e} is claimed by several .nmf faces")
                used.add(e)
            edges_by_patch.setdefault(name, []).extend(matched)
            rows.append({"block": blk.index, "face": face.face, "type": name,
                         "n_edges": len(matched), "bbox": _edge_bbox(matched, nodes),
                         "not_on_boundary": len(missing)})
            if missing:
                raise ValueError(
                    f".nmf face {blk.index}/{face.face} ({name}): {len(missing)}/"
                    f"{len(ordered)} edges are not on the merged boundary "
                    f"(first: {_edge_sample(missing[:1], nodes)})"
                )
    for name in list(edges_by_patch):
        if not edges_by_patch[name]:
            del edges_by_patch[name]
    unassigned_edges = sorted(boundary - used)
    report: dict[str, Any] = {
        "faces": rows,
        "unassigned": len(unassigned_edges),
        "unassigned_sample": unassigned_edges[:4],
        "thickness_faces": thickness_faces,
        "n_edges_assigned": len(used),
    }
    return edges_by_patch, report


def _edge_sample(edges: list[tuple[int, int]], nodes: list[tuple[float, float]]) -> str:
    out = []
    for a, b in edges:
        out.append(f"({nodes[a][0]:.6g},{nodes[a][1]:.6g})-({nodes[b][0]:.6g},{nodes[b][1]:.6g})")
    return " ".join(out)


def _edge_bbox(edges: list[tuple[int, int]], nodes: list[tuple[float, float]]) -> list[float]:
    if not edges:
        return []
    xs = [nodes[k][0] for e in edges for k in e]
    ys = [nodes[k][1] for e in edges for k in e]
    return [min(xs), max(xs), min(ys), max(ys)]


def _canon_edge(a: int, b: int) -> tuple[int, int]:
    return (a, b) if a < b else (b, a)


def _signed_area(nodes: list[tuple[float, float]], quad: tuple[int, ...]) -> float:
    s = 0.0
    n = len(quad)
    for k in range(n):
        x0, y0 = nodes[quad[k]]
        x1, y1 = nodes[quad[(k + 1) % n]]
        s += x0 * y1 - x1 * y0
    return 0.5 * s

