#!/usr/bin/env python3
"""Generate 2D-extruded O-grid .rmesh files for circular cylinder and NACA0012 URANS benchmarks."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "programs" / "tools"))

from processing.grid2d import Grid2D  # noqa: E402
from processing.rmesh import extrude_2d, quality_report, write_rmesh  # noqa: E402


def geometric_radial_distribution(n_r: int, dr1: float, total_len: float) -> np.ndarray:
    """Return radial arc lengths s[0..n_r] from 0 to total_len with first spacing dr1."""
    if dr1 * n_r >= total_len:
        return np.linspace(0.0, total_len, n_r + 1)
    # Solve dr1 * (q^n_r - 1) / (q - 1) = total_len via bisection
    lo, hi = 1.0 + 1e-9, 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = dr1 * (mid**n_r - 1.0) / (mid - 1.0)
        if val < total_len:
            lo = mid
        else:
            hi = mid
    q = 0.5 * (lo + hi)
    s = np.zeros(n_r + 1, dtype=np.float64)
    for j in range(1, n_r + 1):
        s[j] = dr1 * (q**j - 1.0) / (q - 1.0)
    s[-1] = total_len
    return s


def build_cylinder_ogrid(n_theta: int, n_r: int, diameter: float, r_far: float, dr1: float) -> Grid2D:
    """Build a 2D O-grid around a circular cylinder centered at (0, 0)."""
    r0 = 0.5 * diameter
    s = geometric_radial_distribution(n_r, dr1, r_far - r0)
    radii = r0 + s
    # Counter-clockwise in theta from 0..2pi
    theta = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)

    nodes: list[tuple[float, float]] = []
    for j in range(n_r + 1):
        rj = float(radii[j])
        for i in range(n_theta):
            th = float(theta[i])
            nodes.append((rj * math.cos(th), rj * math.sin(th)))

    def nid(i: int, j: int) -> int:
        return j * n_theta + (i % n_theta)

    cells: list[tuple[int, int, int, int]] = []
    for j in range(n_r):
        for i in range(n_theta):
            # Counter-clockwise quad in (x, y) plane:
            # (i, j) -> (i, j+1) -> (i+1, j+1) -> (i+1, j) has positive area?
            # Check: e_r = (cos, sin), e_th = (-sin, cos), e_r x e_th = +1 > 0!
            # Wait: (i,j) -> (i,j+1) is +e_r, (i,j+1) -> (i+1,j+1) is +e_th => CCW (+z)!
            a = nid(i, j)
            b = nid(i, j + 1)
            c = nid(i + 1, j + 1)
            d = nid(i + 1, j)
            cells.append((a, b, c, d))

    wall_edges: list[tuple[int, int]] = []
    far_edges: list[tuple[int, int]] = []
    for i in range(n_theta):
        u0, v0 = nid(i, 0), nid(i + 1, 0)
        wall_edges.append((min(u0, v0), max(u0, v0)))
        u1, v1 = nid(i, n_r), nid(i + 1, n_r)
        far_edges.append((min(u1, v1), max(u1, v1)))

    return Grid2D(nodes=nodes, cells=cells, edges_by_patch={"wall": wall_edges, "farfield": far_edges})


def naca0012_surface(n_theta: int, chord: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Return closed sharp-TE NACA0012 surface (x, y) ordered CCW starting from TE (x=c)."""
    assert n_theta % 2 == 0
    nh = n_theta // 2
    # Cosine clustering at LE (s=0) and TE (s=1)
    beta = np.linspace(0.0, math.pi, nh + 1)
    xc = 0.5 * (1.0 - np.cos(beta))  # 0 (LE) -> 1 (TE)
    yt = 5.0 * 0.12 * (
        0.2969 * np.sqrt(np.maximum(xc, 0.0))
        - 0.1260 * xc
        - 0.3516 * xc**2
        + 0.2843 * xc**3
        - 0.1036 * xc**4
    )
    yt[0] = 0.0
    yt[-1] = 0.0

    # Upper surface: TE -> LE (indices nh down to 0)
    x_up = xc[::-1]
    y_up = yt[::-1]
    # Lower surface: LE -> TE (indices 1 up to nh-1, excluding LE and TE duplicates)
    x_lo = xc[1:-1]
    y_lo = -yt[1:-1]

    x = np.concatenate([x_up, x_lo]) * chord
    y = np.concatenate([y_up, y_lo]) * chord
    return x, y


def build_naca0012_ogrid(n_theta: int, n_r: int, chord: float, r_far: float, dr1: float) -> Grid2D:
    """Build a smooth wall-orthogonal O-grid around NACA0012 (sharp TE, centered at c/4)."""
    xw, yw = naca0012_surface(n_theta, chord)
    # Shift origin to quarter-chord (0.25*c, 0) for clean farfield centering
    xw = xw - 0.25 * chord

    # Compute smooth outward unit normals along CCW airfoil contour
    # Since contour is CCW (TE -> upper -> LE -> lower -> TE), tangent t = dp/ds,
    # outward normal n = (t_y, -t_x) / |t|
    nx = np.zeros(n_theta)
    ny = np.zeros(n_theta)
    for i in range(n_theta):
        im = (i - 1) % n_theta
        ip = (i + 1) % n_theta
        tx = xw[ip] - xw[im]
        ty = yw[ip] - yw[im]
        # At sharp TE (i=0), average upper/lower tangents points cleanly to +x outward
        if i == 0:
            nx[i], ny[i] = 1.0, 0.0
        else:
            mag = math.hypot(tx, ty)
            nx[i] = ty / mag
            ny[i] = -tx / mag

    # Smooth outward normals slightly near TE to guarantee positive Jacobian everywhere
    for _ in range(3):
        nx_new = nx.copy()
        ny_new = ny.copy()
        for i in range(n_theta):
            im = (i - 1) % n_theta
            ip = (i + 1) % n_theta
            if i == 0:
                continue
            vx = 0.2 * nx[im] + 0.6 * nx[i] + 0.2 * nx[ip]
            vy = 0.2 * ny[im] + 0.6 * ny[i] + 0.2 * ny[ip]
            mag = math.hypot(vx, vy)
            nx_new[i] = vx / mag
            ny_new[i] = vy / mag
        nx, ny = nx_new, ny_new

    # Outer circular boundary parameterized by angle matching airfoil index
    # i=0 is TE (+x, theta=0), going CCW around airfoil -> theta in [0, 2pi)
    theta_far = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)
    xf = r_far * np.cos(theta_far)
    yf = r_far * np.sin(theta_far)

    # Radial stretching fraction xi in [0, 1]
    s = geometric_radial_distribution(n_r, dr1, r_far)
    xi = s / r_far

    # Hermite-blended O-grid: orthogonal near wall (for small xi), smooth transition to circle
    # P(xi) = (1 - xi) * P_w + xi * P_f + xi * (1 - xi)^2 * (r_far * n_w - (P_f - P_w)) * blend
    nodes: list[tuple[float, float]] = []
    for j in range(n_r + 1):
        xj = float(xi[j])
        # Cubic Hermite blending weights: h00(0)=1, h00(1)=0, h10'(0)=1, h10'(1)=0
        h00 = (1.0 - xj) ** 2 * (1.0 + 2.0 * xj)
        h01 = xj * xj * (3.0 - 2.0 * xj)
        h10 = xj * (1.0 - xj) ** 2
        # Tangential scale near wall matches s[j] = xj * r_far
        for i in range(n_theta):
            # Scale normal derivative gently so lines never cross near TE
            m_scale = min(r_far, 1.5 * chord) if xj < 0.2 else r_far
            dx_f = xf[i] - xw[i]
            dy_f = yf[i] - yw[i]
            # Use smooth exponential blend between pure normal marching and linear transfinite
            w_orth = math.exp(-3.5 * xj)
            tx0 = w_orth * (r_far * nx[i]) + (1.0 - w_orth) * dx_f
            ty0 = w_orth * (r_far * ny[i]) + (1.0 - w_orth) * dy_f
            px = h00 * xw[i] + h01 * xf[i] + h10 * tx0
            py = h00 * yw[i] + h01 * yf[i] + h10 * ty0
            nodes.append((float(px), float(py)))

    def nid(i: int, j: int) -> int:
        return j * n_theta + (i % n_theta)

    cells: list[tuple[int, int, int, int]] = []
    for j in range(n_r):
        for i in range(n_theta):
            a = nid(i, j)
            b = nid(i, j + 1)
            c = nid(i + 1, j + 1)
            d = nid(i + 1, j)
            cells.append((a, b, c, d))

    wall_edges: list[tuple[int, int]] = []
    far_edges: list[tuple[int, int]] = []
    for i in range(n_theta):
        u0, v0 = nid(i, 0), nid(i + 1, 0)
        wall_edges.append((min(u0, v0), max(u0, v0)))
        u1, v1 = nid(i, n_r), nid(i + 1, n_r)
        far_edges.append((min(u1, v1), max(u1, v1)))

    return Grid2D(nodes=nodes, cells=cells, edges_by_patch={"wall": wall_edges, "farfield": far_edges})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--geom", choices=["cylinder", "naca0012"], required=True)
    ap.add_argument("--ntheta", type=int, default=160)
    ap.add_argument("--nr", type=int, default=96)
    ap.add_argument("--lref", type=float, default=1.0)
    ap.add_argument("--rfar", type=float, default=25.0)
    ap.add_argument("--dr1", type=float, default=5e-3)
    ap.add_argument("--thickness", type=float, default=1.0)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    if args.geom == "cylinder":
        grid = build_cylinder_ogrid(args.ntheta, args.nr, args.lref, args.rfar, args.dr1)
    else:
        grid = build_naca0012_ogrid(args.ntheta, args.nr, args.lref, args.rfar, args.dr1)

    rmesh = extrude_2d(grid, thickness=args.thickness)
    rep = quality_report(rmesh)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    write_rmesh(args.out, rmesh)
    print(f"Generated {args.out}: geom={args.geom} cells={rmesh.n_cells} nodes={rmesh.n_nodes} rep={rep}")
    if not rep.get("ok", True):
        raise SystemExit(f"Mesh quality check failed: {rep}")


if __name__ == "__main__":
    main()
