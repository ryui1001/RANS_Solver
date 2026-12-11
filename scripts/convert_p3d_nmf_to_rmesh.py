#!/usr/bin/env python3
"""Convert multi-block 3D single-layer (nk=2) Plot3D ASCII + NMF mesh to .rmesh.

Merges coincident 2D nodes across blocks, ensures positive cell areas (CCW),
maps NMF boundary conditions onto .rmesh patches, and splits 'cyclic' faces into
'periodic_lo' and 'periodic_hi' along a translational pitch vector.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "programs" / "tools"))

from processing.grid2d import Grid2D
from processing.rmesh import extrude_2d, quality_report, write_rmesh


def read_plot3d_3d_ascii(path: Path) -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    toks = path.read_text().split()
    it = iter(toks)
    nb = int(next(it))
    dims = [(int(next(it)), int(next(it)), int(next(it))) for _ in range(nb)]
    blocks = []
    for ni, nj, nk in dims:
        if nk != 2:
            raise ValueError(f"Expected single-layer nk=2, got nk={nk}")
        n = ni * nj * nk
        x = np.array([float(next(it)) for _ in range(n)], dtype=np.float64).reshape((ni, nj, nk), order="F")
        y = np.array([float(next(it)) for _ in range(n)], dtype=np.float64).reshape((ni, nj, nk), order="F")
        z = np.array([float(next(it)) for _ in range(n)], dtype=np.float64).reshape((ni, nj, nk), order="F")
        blocks.append((x, y, z))
    return blocks


def parse_nmf_bcs(path: Path) -> list[tuple[str, int, int, int, int, int, int]]:
    """Return list of (bc_type, block_1based, face_1based, s1, e1, s2, e2) for non-interface BCs."""
    bcs = []
    lines = path.read_text().splitlines()
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) < 7:
            continue
        bc_type = parts[0]
        if bc_type.upper() == "ONE_TO_ONE" or bc_type in ("bottom", "top"):
            continue
        try:
            b1, f1, s1, e1, s2, e2 = (int(parts[k]) for k in range(1, 7))
        except ValueError:
            continue
        bcs.append((bc_type, b1, f1, s1, e1, s2, e2))
    return bcs


def nmf_face_2d_edges(ni: int, nj: int, face_id: int, s1: int, e1: int, s2: int, e2: int) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """Return 2D (i,j) node-index pairs along a 1-based NMF face on k=0 plane.

    NMF face numbering (NASA Langley standard):
      F1: k=1 (min k), F2: k=nk (max k)
      F3: i=1 (min i), index1=j, index2=k
      F4: i=ni (max i), index1=j, index2=k
      F5: j=1 (min j), index1=k, index2=i
      F6: j=nj (max j), index1=k, index2=i
    """
    edges = []
    if face_id in (3, 4):
        i_fix = 0 if face_id == 3 else (ni - 1)
        j0, j1 = min(s1, e1) - 1, max(s1, e1) - 1
        for j in range(j0, j1):
            edges.append(((i_fix, j), (i_fix, j + 1)))
    elif face_id in (5, 6):
        j_fix = 0 if face_id == 5 else (nj - 1)
        i0, i1 = min(s2, e2) - 1, max(s2, e2) - 1
        for i in range(i0, i1):
            edges.append(((i, j_fix), (i + 1, j_fix)))
    return edges


def convert_p3d_nmf(
    p3d_path: Path,
    nmf_path: Path,
    out_path: Path,
    pitch_y: float | None = None,
    merge_tol: float = 1e-8,
) -> dict:
    blocks = read_plot3d_3d_ascii(p3d_path)
    bcs = parse_nmf_bcs(nmf_path)

    # Deduplicate 2D nodes on k=0 plane using quantized spatial hash
    nodes: list[tuple[float, float]] = []
    node_map: dict[tuple[int, int], int] = {}
    block_node_ids: list[np.ndarray] = []

    def get_node(x: float, y: float) -> int:
        kx = round(x / merge_tol)
        ky = round(y / merge_tol)
        for dx in (0, -1, 1):
            for dy in (0, -1, 1):
                nid = node_map.get((kx + dx, ky + dy))
                if nid is not None:
                    ox, oy = nodes[nid]
                    if math.hypot(x - ox, y - oy) <= merge_tol * 2.0:
                        return nid
        nid = len(nodes)
        nodes.append((x, y))
        node_map[(kx, ky)] = nid
        return nid

    cells: list[tuple[int, int, int, int]] = []
    n_flipped = 0
    for x, y, _z in blocks:
        ni, nj, _ = x.shape
        ids = np.empty((ni, nj), dtype=np.int64)
        for i in range(ni):
            for j in range(nj):
                ids[i, j] = get_node(float(x[i, j, 0]), float(y[i, j, 0]))
        block_node_ids.append(ids)
        for i in range(ni - 1):
            for j in range(nj - 1):
                a, b, c, d = int(ids[i, j]), int(ids[i + 1, j]), int(ids[i + 1, j + 1]), int(ids[i, j + 1])
                xa, ya = nodes[a]
                xb, yb = nodes[b]
                xc, yc = nodes[c]
                xd, yd = nodes[d]
                area2 = (xb - xa) * (yc - ya) - (yb - ya) * (xc - xa) + (xc - xa) * (yd - ya) - (yc - ya) * (xd - xa)
                if area2 < 0.0:
                    cells.append((a, d, c, b))
                    n_flipped += 1
                else:
                    cells.append((a, b, c, d))

    # Build boundary edge set from actual cell topology (edges appearing exactly once)
    edge_count: dict[tuple[int, int], int] = defaultdict(int)
    for a, b, c, d in cells:
        for u, v in ((a, b), (b, c), (c, d), (d, a)):
            key = (u, v) if u < v else (v, u)
            edge_count[key] += 1
    bnd_edges = {k for k, cnt in edge_count.items() if cnt == 1}

    # Map NMF BC edges onto canonical boundary edges
    raw_patch_edges: dict[str, list[tuple[int, int]]] = defaultdict(list)
    assigned: set[tuple[int, int]] = set()
    for bc_type, b1, f1, s1, e1, s2, e2 in bcs:
        ids = block_node_ids[b1 - 1]
        ni, nj = ids.shape
        for (i0, j0), (i1, j1) in nmf_face_2d_edges(ni, nj, f1, s1, e1, s2, e2):
            u, v = int(ids[i0, j0]), int(ids[i1, j1])
            key = (u, v) if u < v else (v, u)
            if key not in bnd_edges:
                continue
            if key in assigned:
                continue
            assigned.add(key)
            raw_patch_edges[bc_type].append(key)

    unassigned = bnd_edges - assigned
    if unassigned:
        raise RuntimeError(f"{len(unassigned)} boundary edges were not covered by NMF patches")

    # Split 'cyclic' patch into periodic_lo and periodic_hi via pitch_y
    edges_by_patch: dict[str, list[tuple[int, int]]] = {}
    detected_pitch = pitch_y
    for pname, elist in raw_patch_edges.items():
        if pname.lower() != "cyclic":
            edges_by_patch[pname] = elist
            continue
        # Compute midpoints of all cyclic edges
        mids = np.array([
            [0.5 * (nodes[u][0] + nodes[v][0]), 0.5 * (nodes[u][1] + nodes[v][1])]
            for u, v in elist
        ])
        if detected_pitch is None:
            # Infer pitch from matching x-coordinates with largest consistent dy
            order = np.argsort(mids[:, 0])
            dys = []
            for k in range(0, len(order) - 1, 2):
                i0, i1 = order[k], order[k + 1]
                if abs(mids[i0, 0] - mids[i1, 0]) < 1e-4:
                    dys.append(abs(mids[i1, 1] - mids[i0, 1]))
            detected_pitch = float(np.median(dys))
        lo_edges: list[tuple[int, int]] = []
        hi_edges: list[tuple[int, int]] = []
        used = [False] * len(elist)
        for idx in range(len(elist)):
            if used[idx]:
                continue
            mx, my = mids[idx]
            # Look for partner at (mx, my + pitch) or (mx, my - pitch)
            dx_all = mids[:, 0] - mx
            dy_up = mids[:, 1] - (my + detected_pitch)
            dist_up = np.hypot(dx_all, dy_up)
            dist_up[idx] = 1e9
            j_up = int(np.argmin(dist_up))

            dy_dn = mids[:, 1] - (my - detected_pitch)
            dist_dn = np.hypot(dx_all, dy_dn)
            dist_dn[idx] = 1e9
            j_dn = int(np.argmin(dist_dn))

            if dist_up[j_up] < dist_dn[j_dn] and dist_up[j_up] < 1e-4 and not used[j_up]:
                lo_edges.append(elist[idx])
                hi_edges.append(elist[j_up])
                used[idx] = used[j_up] = True
            elif dist_dn[j_dn] < 1e-4 and not used[j_dn]:
                lo_edges.append(elist[j_dn])
                hi_edges.append(elist[idx])
                used[idx] = used[j_dn] = True
            else:
                raise RuntimeError(f"Unmatched cyclic edge {idx} at ({mx:.6f}, {my:.6f})")
        edges_by_patch["periodic_lo"] = lo_edges
        edges_by_patch["periodic_hi"] = hi_edges

    dz = abs(float(blocks[0][2][0, 0, 1] - blocks[0][2][0, 0, 0]))
    if dz <= 0.0:
        dz = 1e-3

    grid = Grid2D(nodes=nodes, cells=cells, edges_by_patch=edges_by_patch)
    rmesh = extrude_2d(grid, thickness=dz)
    qual = quality_report(rmesh)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_rmesh(out_path, rmesh)

    return {
        "p3d": str(p3d_path),
        "nmf": str(nmf_path),
        "out": str(out_path),
        "n_nodes_2d": len(nodes),
        "n_cells": len(cells),
        "n_flipped": n_flipped,
        "thickness_z": dz,
        "pitch_y": detected_pitch,
        "patches": {k: len(v) for k, v in edges_by_patch.items()},
        "quality": qual,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--p3d", required=True, type=Path)
    ap.add_argument("--nmf", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--pitch-y", type=float, default=None)
    args = ap.parse_args()
    rep = convert_p3d_nmf(args.p3d, args.nmf, args.out, pitch_y=args.pitch_y)
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
