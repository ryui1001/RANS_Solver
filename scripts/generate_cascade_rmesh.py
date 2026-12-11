#!/usr/bin/env python3
"""Generate a wall-resolved, periodic 2D-extruded turbine cascade .rmesh from airfoil coordinates.

Constructs a single-passage H-type periodic cascade grid:
  - Lower boundary (j=0):  [inlet->LE periodic_lo] -> [SS wall] -> [TE->outlet periodic_lo]
  - Upper boundary (j=nj): [inlet->LE periodic_hi] -> [PS+pitch wall] -> [TE->outlet periodic_hi]
where the passage sits BETWEEN the suction side (SS) of blade 0 and the pressure side (PS + pitch)
of blade +1. This guarantees exact 1-to-1 translational periodicity (dy = +pitch) upstream and
downstream, exact body-fitted blade surfaces, and hyperbolic-tangent wall clustering (y+ <= 1).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "programs" / "tools"))

from processing.grid2d import Grid2D
from processing.rmesh import extrude_2d, quality_report, write_rmesh


def read_spleen_airfoil_xlsx(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return (ps_xy, ss_xy) arrays of shape (N, 2) in meters from SPLEENC1_Geometry_Airfoil_2D_v1.xlsx."""
    with zipfile.ZipFile(path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
            for si in root.findall("s:si", ns):
                ss.append("".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")))
        ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        root = ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
        ps, ss_pts = [], []
        for r in root.findall(".//s:sheetData/s:row", ns):
            vals = []
            for c in r.findall("s:c", ns):
                t = c.attrib.get("t", "")
                v = c.find("s:v", ns)
                if v is None:
                    vals.append("")
                elif t == "s":
                    vals.append(ss[int(v.text)])
                else:
                    vals.append(v.text)
            if len(vals) >= 4:
                try:
                    ps.append((float(vals[0]), float(vals[1])))
                    ss_pts.append((float(vals[2]), float(vals[3])))
                except ValueError:
                    pass
    return np.array(ps, dtype=np.float64), np.array(ss_pts, dtype=np.float64)


def resample_polyline_arclength(pts: np.ndarray, t_dist: np.ndarray) -> np.ndarray:
    """Resample polyline (N, 2) at normalized arc-length coordinates t_dist in [0, 1]."""
    ds = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
    s = np.concatenate(([0.0], np.cumsum(ds)))
    s /= s[-1]
    x = np.interp(t_dist, s, pts[:, 0])
    y = np.interp(t_dist, s, pts[:, 1])
    return np.column_stack([x, y])


def tanh_double_cluster(n: int, beta: float) -> np.ndarray:
    """n+1 points in [0, 1] clustered symmetrically at both ends (0 and 1)."""
    xi = np.linspace(-1.0, 1.0, n + 1)
    return 0.5 * (1.0 + np.tanh(beta * xi) / np.tanh(beta))


def tanh_one_sided(n: int, beta: float, cluster_end: bool = False) -> np.ndarray:
    """n+1 points in [0, 1] clustered at 0 (or at 1 if cluster_end=True)."""
    xi = np.linspace(0.0, 1.0, n + 1)
    if cluster_end:
        return 1.0 - np.tanh(beta * (1.0 - xi)) / np.tanh(beta)
    return 1.0 - np.tanh(beta * (1.0 - xi)) / np.tanh(beta) if False else (
        np.tanh(beta * xi) / np.tanh(beta)
    )


def generate_spleen_cascade(
    xlsx_path: Path,
    out_path: Path,
    pitch: float = 0.03295073899,
    alpha_in_deg: float = 37.3,
    alpha_out_deg: float = -53.8,
    x_in_rel: float = -0.8,
    x_out_rel: float = 2.0,
    n_in: int = 36,
    n_blade: int = 128,
    n_out: int = 72,
    ny: int = 104,
    beta_y: float = 2.8,
    smooth_iters: int = 0,
    dz: float = 0.001,
) -> dict:
    ps_raw, ss_raw = read_spleen_airfoil_xlsx(xlsx_path)
    # Build closed airfoil loop (SS LE->TE then PS TE->LE) and split at exact argmin(x) and argmax(x)
    # so both upper (SS) and lower (PS) curves advance monotonically in +x without LE/TE overhang folding.
    loop = np.vstack([ss_raw[:-1], ps_raw[::-1][:-1]])
    idx_le = int(np.argmin(loop[:, 0]))
    loop = np.roll(loop, -idx_le, axis=0)
    idx_te = int(np.argmax(loop[:, 0]))
    arc1 = loop[:idx_te + 1]
    arc2 = np.vstack([loop[0:1], loop[idx_te:][::-1]])
    # Suction side has larger average y than pressure side
    if arc1[:, 1].mean() >= arc2[:, 1].mean():
        ss_mono, ps_mono = arc1, arc2
    else:
        ss_mono, ps_mono = arc2, arc1
    le = ss_mono[0].copy()
    te = ss_mono[-1].copy()
    c_ax = float(te[0] - le[0])

    # Resample blade SS (lower wall of passage) and PS (upper wall = PS + pitch)
    t_blade = tanh_double_cluster(n_blade, beta=1.8)
    ss_pts = resample_polyline_arclength(ss_mono, t_blade)
    ps_pts = resample_polyline_arclength(ps_mono, t_blade)
    ss_pts[0], ss_pts[-1] = le, te
    ps_pts[0], ps_pts[-1] = le, te

    # Upstream periodic curve from x_in to LE (angled at alpha_in_deg, clustered toward LE)
    x_in = x_in_rel * c_ax
    tan_in = math.tan(math.radians(alpha_in_deg))
    # t_in in [0, 1]: 0 at inlet, 1 at LE, clustered at 1 (LE)
    xi_in = np.linspace(0.0, 1.0, n_in + 1)
    s_in = 1.0 - np.sinh(2.2 * (1.0 - xi_in)) / np.sinh(2.2)
    x_up = x_in + s_in * (le[0] - x_in)
    y_up = le[1] + (x_up - le[0]) * tan_in

    # Downstream periodic curve from TE to x_out (angled at alpha_out_deg, clustered toward TE)
    x_out = x_out_rel * c_ax
    tan_out = math.tan(math.radians(alpha_out_deg))
    xi_out = np.linspace(0.0, 1.0, n_out + 1)
    s_out = np.sinh(2.2 * xi_out) / np.sinh(2.2)
    x_dn = te[0] + s_out * (x_out - te[0])
    y_dn = te[1] + (x_dn - te[0]) * tan_out

    # Assemble lower boundary (j=0) and upper boundary (j=ny) of the passage
    x_lo = np.concatenate([x_up[:-1], ss_pts[:, 0], x_dn[1:]])
    y_lo = np.concatenate([y_up[:-1], ss_pts[:, 1], y_dn[1:]])
    x_hi = np.concatenate([x_up[:-1], ps_pts[:, 0], x_dn[1:]])
    y_hi = np.concatenate([y_up[:-1] + pitch, ps_pts[:, 1] + pitch, y_dn[1:] + pitch])

    ni = len(x_lo) - 1
    i_le = n_in
    i_te = n_in + n_blade

    # Pitchwise distribution eta in [0, 1], clustered at both j=0 (SS) and j=ny (PS)
    eta = tanh_double_cluster(ny, beta=beta_y)

    # Initial TFI grid (ni+1, ny+1)
    X = np.outer(x_lo, 1.0 - eta) + np.outer(x_hi, eta)
    Y = np.outer(y_lo, 1.0 - eta) + np.outer(y_hi, eta)

    # Smooth interior grid with weighted Laplace smoothing while keeping:
    # - inlet (i=0), outlet (i=ni), blade SS (j=0, i_le..i_te), blade PS (j=ny, i_le..i_te) FIXED
    # - upstream & downstream periodic boundaries matched: X[i, ny] = X[i, 0], Y[i, ny] = Y[i, 0] + pitch
    # - near-wall boundary layer (j <= 12 or j >= ny-12) preserved via blending weight to keep y+ tiny
    w_smooth = np.ones((ni + 1, ny + 1), dtype=np.float64)
    for j in range(ny + 1):
        d_wall = min(j, ny - j)
        if d_wall < 16:
            w_smooth[:, j] = 0.0 if d_wall < 4 else 0.5 * (1.0 - math.cos(math.pi * (d_wall - 4) / 12.0))

    omega_rel = 0.4
    for _ in range(smooth_iters):
        Xn = X.copy()
        Yn = Y.copy()
        # Interior points (1..ni-1, 1..ny-1)
        x_avg = 0.25 * (X[:-2, 1:-1] + X[2:, 1:-1] + X[1:-1, :-2] + X[1:-1, 2:])
        y_avg = 0.25 * (Y[:-2, 1:-1] + Y[2:, 1:-1] + Y[1:-1, :-2] + Y[1:-1, 2:])
        w = omega_rel * w_smooth[1:-1, 1:-1]
        Xn[1:-1, 1:-1] = (1.0 - w) * X[1:-1, 1:-1] + w * x_avg
        Yn[1:-1, 1:-1] = (1.0 - w) * Y[1:-1, 1:-1] + w * y_avg
        # Keep periodic boundaries smooth & exact (i in 1..i_le-1 and i_te+1..ni-1)
        for seg in (range(1, i_le), range(i_te + 1, ni)):
            for i in seg:
                xm = 0.25 * (X[i - 1, 0] + X[i + 1, 0] + X[i, 1] + X[i, ny - 1])
                ym = 0.25 * (Y[i - 1, 0] + Y[i + 1, 0] + Y[i, 1] + (Y[i, ny - 1] - pitch))
                Xn[i, 0] = 0.7 * X[i, 0] + 0.3 * xm
                Yn[i, 0] = 0.7 * Y[i, 0] + 0.3 * ym
                Xn[i, ny] = Xn[i, 0]
                Yn[i, ny] = Yn[i, 0] + pitch
        X, Y = Xn, Yn

    # Build Grid2D nodes & cells (CCW check)
    nodes: list[tuple[float, float]] = []
    nid = np.empty((ni + 1, ny + 1), dtype=np.int64)
    for i in range(ni + 1):
        for j in range(ny + 1):
            nid[i, j] = len(nodes)
            nodes.append((float(X[i, j]), float(Y[i, j])))

    cells: list[tuple[int, int, int, int]] = []
    min_area = 1e30
    for i in range(ni):
        for j in range(ny):
            a, b, c, d = int(nid[i, j]), int(nid[i + 1, j]), int(nid[i + 1, j + 1]), int(nid[i, j + 1])
            xa, ya = nodes[a]
            xb, yb = nodes[b]
            xc, yc = nodes[c]
            xd, yd = nodes[d]
            area2 = (xb - xa) * (yc - ya) - (yb - ya) * (xc - xa) + (xc - xa) * (yd - ya) - (yc - ya) * (xd - xa)
            min_area = min(min_area, 0.5 * area2)
            if area2 <= 0.0:
                raise RuntimeError(f"Non-positive cell area at ({i},{j}): area={0.5*area2}")
            cells.append((a, b, c, d))

    def canon(u: int, v: int) -> tuple[int, int]:
        return (u, v) if u < v else (v, u)

    edges_by_patch: dict[str, list[tuple[int, int]]] = {
        "inlet": [canon(int(nid[0, j]), int(nid[0, j + 1])) for j in range(ny)],
        "outlet": [canon(int(nid[ni, j]), int(nid[ni, j + 1])) for j in range(ny)],
        "wall": (
            [canon(int(nid[i, 0]), int(nid[i + 1, 0])) for i in range(i_le, i_te)]
            + [canon(int(nid[i, ny]), int(nid[i + 1, ny])) for i in range(i_le, i_te)]
        ),
        "periodic_lo": (
            [canon(int(nid[i, 0]), int(nid[i + 1, 0])) for i in range(0, i_le)]
            + [canon(int(nid[i, 0]), int(nid[i + 1, 0])) for i in range(i_te, ni)]
        ),
        "periodic_hi": (
            [canon(int(nid[i, ny]), int(nid[i + 1, ny])) for i in range(0, i_le)]
            + [canon(int(nid[i, ny]), int(nid[i + 1, ny])) for i in range(i_te, ni)]
        ),
    }

    dy_ss = float(np.hypot(X[i_le:i_te + 1, 1] - X[i_le:i_te + 1, 0], Y[i_le:i_te + 1, 1] - Y[i_le:i_te + 1, 0]).mean())
    dy_ps = float(np.hypot(X[i_le:i_te + 1, ny] - X[i_le:i_te + 1, ny - 1], Y[i_le:i_te + 1, ny] - Y[i_le:i_te + 1, ny - 1]).mean())

    grid = Grid2D(nodes=nodes, cells=cells, edges_by_patch=edges_by_patch)
    rmesh = extrude_2d(grid, thickness=dz)
    qual = quality_report(rmesh)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_rmesh(out_path, rmesh)

    return {
        "xlsx": str(xlsx_path),
        "out": str(out_path),
        "n_cells": len(cells),
        "ni": ni,
        "ny": ny,
        "c_ax": c_ax,
        "pitch_y": pitch,
        "dy_wall_ss_avg": dy_ss,
        "dy_wall_ps_avg": dy_ps,
        "min_cell_area": min_area,
        "patches": {k: len(v) for k, v in edges_by_patch.items()},
        "quality": {
            "all_volumes_positive": qual["all_volumes_positive"],
            "interior_faces_one_to_one": qual["interior_faces_one_to_one"],
            "boundary_faces_covered_once": qual["boundary_faces_covered_once"],
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--ny", type=int, default=104)
    ap.add_argument("--beta-y", type=float, default=2.8)
    args = ap.parse_args()
    rep = generate_spleen_cascade(args.xlsx, args.out, ny=args.ny, beta_y=args.beta_y)
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
