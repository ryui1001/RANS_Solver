#!/usr/bin/env python3
"""Plot 2D Blasius flow and pressure fields from single-grid JSON output."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def select_field_record(data: dict, grid_spec: str | None) -> dict:
    if "field_u_over_U" in data and "cell_x" in data:
        return data
    grids = data.get("grids")
    if isinstance(grids, list) and grids:
        with_fields = [g for g in grids if isinstance(g, dict) and "field_u_over_U" in g]
        if with_fields:
            if grid_spec is not None:
                target = grid_spec.strip().lower()
                for g in with_fields:
                    if f"{g.get('nx')}x{g.get('ny')}" == target:
                        return g
                raise ValueError(f"Grid '{grid_spec}' not found with 2D field arrays.")
            return with_fields[-1]
    raise ValueError("JSON does not contain 2D field arrays (field_u_over_U, cell_x, ...).")


def extract_arrays(rec: dict) -> tuple:
    import numpy as np

    nx = int(rec["field_nx"])
    ny = int(rec["field_ny"])
    L = float(rec.get("L", 0.3048))

    cx = np.asarray(rec["cell_x"], dtype=float)
    cy = np.asarray(rec["cell_y"], dtype=float)
    if cx.size == nx * ny and cy.size == nx * ny:
        X = cx.reshape(ny, nx) / L
        Y = cy.reshape(ny, nx) / L
    elif cx.size == nx and cy.size == ny:
        X, Y = np.meshgrid(cx / L, cy / L)
    else:
        raise ValueError(f"Unexpected coordinate array sizes: {cx.size}, {cy.size} for {nx}x{ny}")

    u = np.asarray(rec["field_u_over_U"], dtype=float).reshape(ny, nx)
    v = np.asarray(rec["field_v_over_U"], dtype=float).reshape(ny, nx)
    cp = np.asarray(rec["field_cp"], dtype=float).reshape(ny, nx)
    p_ratio = np.asarray(rec["field_p_over_pinf"], dtype=float).reshape(ny, nx)
    return nx, ny, L, X, Y, u, v, cp, p_ratio


def summarize_field(nx: int, ny: int, X, Y, u, v, cp, p_ratio) -> None:
    import numpy as np

    print(f"Field {nx}x{ny}: x/L in [{X.min():.4f}, {X.max():.4f}], y/L in [{Y.min():.6f}, {Y.max():.4f}]")
    print(f"  u/U_inf  : min={u.min():.6f}, max={u.max():.6f}")
    print(f"  v/U_inf  : min={v.min():.6f}, max={v.max():.6f}")
    print(f"  Cp       : min={cp.min():.6f}, max={cp.max():.6f}")
    print(f"  p/p_inf  : min={p_ratio.min():.8f}, max={p_ratio.max():.8f}")
    # Leading-edge region (x >= 0, first few stations) vs downstream
    plate_mask = X[0, :] >= 0.0
    if np.any(plate_mask):
        le_idx = int(np.argmax(plate_mask))
        print(f"  Leading edge cell x/L={X[0, le_idx]:.4f}: wall-adj Cp={cp[0, le_idx]:.6f}, "
              f"max Cp at x_le={cp[:, le_idx].max():.6f}")
        print(f"  Trailing edge cell x/L={X[0, -1]:.4f}: wall-adj Cp={cp[0, -1]:.6f}, "
              f"max v/U={v[:, -1].max():.6f}")


def plot_fields(rec: dict, out_png: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    nx, ny, _, X, Y, u, v, cp, p_ratio = extract_arrays(rec)
    summarize_field(nx, ny, X, Y, u, v, cp, p_ratio)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    fig.suptitle(f"Blasius Flat-Plate 2D Flow & Pressure Fields ({nx}x{ny})")

    # Panel 1: Pressure Coefficient Cp
    ax00 = axes[0, 0]
    cp_abs = max(abs(float(cp.min())), abs(float(cp.max())), 1e-6)
    pcm00 = ax00.pcolormesh(X, Y, cp, shading="auto", cmap="RdBu_r", vmin=-cp_abs, vmax=cp_abs)
    fig.colorbar(pcm00, ax=ax00, label=r"$C_p = (p - p_\infty)/q_\infty$")
    ax00.set_title(r"Pressure Coefficient $C_p$")
    ax00.set_xlabel(r"$x / L$")
    ax00.set_ylabel(r"$y / L$")
    ax00.grid(True, ls=":", alpha=0.5)

    # Panel 2: Streamwise Velocity u / U_inf
    ax01 = axes[0, 1]
    pcm01 = ax01.pcolormesh(X, Y, u, shading="auto", cmap="viridis", vmin=0.0, vmax=max(1.0, float(u.max())))
    fig.colorbar(pcm01, ax=ax01, label=r"$u / U_\infty$")
    ax01.set_title(r"Streamwise Velocity $u / U_\infty$")
    ax01.set_xlabel(r"$x / L$")
    ax01.set_ylabel(r"$y / L$")
    ax01.grid(True, ls=":", alpha=0.5)

    # Panel 3: Wall-Normal Velocity v / U_inf
    ax10 = axes[1, 0]
    v_abs = max(abs(float(v.min())), abs(float(v.max())), 1e-6)
    pcm10 = ax10.pcolormesh(X, Y, v, shading="auto", cmap="coolwarm", vmin=-v_abs, vmax=v_abs)
    fig.colorbar(pcm10, ax=ax10, label=r"$v / U_\infty$")
    ax10.set_title(r"Wall-Normal Velocity $v / U_\infty$")
    ax10.set_xlabel(r"$x / L$")
    ax10.set_ylabel(r"$y / L$")
    ax10.grid(True, ls=":", alpha=0.5)

    # Panel 4: Near-wall zoomed Streamwise Velocity u / U_inf
    ax11 = axes[1, 1]
    y_zoom = min(0.025, 0.15) if float(Y.max()) <= 0.17 else 0.15
    pcm11 = ax11.pcolormesh(X, Y, u, shading="auto", cmap="viridis", vmin=0.0, vmax=max(1.0, float(u.max())))
    ax11.contour(X, Y, u, levels=[0.5, 0.9, 0.99], colors="white", linewidths=0.8, linestyles=["--", "-.", "-"])
    ax11.set_ylim(0.0, y_zoom)
    fig.colorbar(pcm11, ax=ax11, label=r"$u / U_\infty$")
    ax11.set_title(rf"Near-Wall Streamwise Velocity $u / U_\infty$ ($y/L \leq {y_zoom:.3f}$)")
    ax11.set_xlabel(r"$x / L$")
    ax11.set_ylabel(r"$y / L$")
    ax11.grid(True, ls=":", alpha=0.5)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("json_path", type=Path, help="Path to Blasius single-grid field JSON")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/S5/blasius_field.png"),
        help="Output PNG path (default: results/S5/blasius_field.png)",
    )
    parser.add_argument(
        "--grid",
        type=str,
        default=None,
        help="Grid label such as 64x48 when reading a multi-grid JSON",
    )
    args = parser.parse_args()

    data = json.loads(args.json_path.read_text(encoding="utf-8"))
    rec = select_field_record(data, args.grid)
    plot_fields(rec, args.out)
    print(f"Saved field plot to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
