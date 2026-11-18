#!/usr/bin/env python3
"""Plot Blasius diagnostic profiles (Cf and u/U_inf vs NASA GRC reference)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


def select_grid_record(data: dict, grid_spec: str | None) -> dict:
    if "x_over_L" in data and "cf_num" in data and "u_over_U" in data:
        return data
    grids = data.get("grids")
    if not isinstance(grids, list) or not grids:
        raise ValueError("JSON does not contain profile arrays or a 'grids' list.")
    with_profiles = [g for g in grids if isinstance(g, dict) and "x_over_L" in g]
    if not with_profiles:
        raise ValueError("No grid entry in 'grids' contains profile arrays.")
    if grid_spec is not None:
        target = grid_spec.strip().lower()
        for g in with_profiles:
            label = f"{g.get('nx')}x{g.get('ny')}"
            if label == target:
                return g
        raise ValueError(f"Grid '{grid_spec}' not found in JSON.")
    return with_profiles[-1]


def summarize_profile(rec: dict) -> None:
    nx = rec.get("nx", "?")
    ny = rec.get("ny", "?")
    x_over_l = rec["x_over_L"]
    eta = rec["eta"]
    cf_num = rec["cf_num"]
    cf_ref = rec["cf_ref"]
    err_cf = rec["err_cf"]
    u_num = rec["u_over_U"]
    u_ref = rec["u_ref"]
    err_u = rec["err_u"]

    n_x = len(x_over_l)
    n_eta = len(eta)

    max_cf_idx = max(range(len(err_cf)), key=lambda i: abs(err_cf[i]))
    signed_cf_rel = (cf_num[max_cf_idx] - cf_ref[max_cf_idx]) / cf_ref[max_cf_idx]
    print(f"Grid {nx}x{ny}:")
    print(
        f"  Max |err_cf|: {err_cf[max_cf_idx]:.6f} (signed {signed_cf_rel:+.6f}) "
        f"at x/L={x_over_l[max_cf_idx]:.2f} "
        f"(cf_num={cf_num[max_cf_idx]:.6e}, cf_ref={cf_ref[max_cf_idx]:.6e})"
    )
    print("  Cf per x/L:")
    for xi, xl in enumerate(x_over_l):
        rel_signed = (cf_num[xi] - cf_ref[xi]) / cf_ref[xi]
        print(
            f"    x/L={xl:.1f}: cf_num={cf_num[xi]:.6e}, cf_ref={cf_ref[xi]:.6e}, "
            f"rel_err={err_cf[xi]:.6f} (signed {rel_signed:+.6f})"
        )

    max_u_idx = max(range(len(err_u)), key=lambda i: abs(err_u[i]))
    max_xi = max_u_idx // n_eta
    max_ei = max_u_idx % n_eta
    print(
        f"  Max |err_u|: {abs(err_u[max_u_idx]):.6f} (signed {err_u[max_u_idx]:+.6f}) "
        f"at x/L={x_over_l[max_xi]:.2f}, eta={eta[max_ei]:.2f} "
        f"(u_num={u_num[max_u_idx]:.6f}, u_ref={u_ref[max_u_idx]:.6f})"
    )
    print("  Max |err_u| per x/L:")
    for xi in range(n_x):
        row = err_u[xi * n_eta : (xi + 1) * n_eta]
        ei_loc = max(range(n_eta), key=lambda j: abs(row[j]))
        print(
            f"    x/L={x_over_l[xi]:.1f}: err_u={row[ei_loc]:+.6f} at eta={eta[ei_loc]:.1f}"
        )


def plot_diagnostic(rec: dict, out_png: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    x_over_l = np.asarray(rec["x_over_L"], dtype=float)
    eta = np.asarray(rec["eta"], dtype=float)
    cf_num = np.asarray(rec["cf_num"], dtype=float)
    cf_ref = np.asarray(rec["cf_ref"], dtype=float)
    err_cf = np.asarray(rec["err_cf"], dtype=float)

    n_x = len(x_over_l)
    n_eta = len(eta)
    u_num = np.asarray(rec["u_over_U"], dtype=float).reshape(n_x, n_eta)
    u_ref = np.asarray(rec["u_ref"], dtype=float).reshape(n_x, n_eta)
    err_u = np.asarray(rec["err_u"], dtype=float).reshape(n_x, n_eta)

    nx = rec.get("nx", "?")
    ny = rec.get("ny", "?")

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    fig.suptitle(f"Blasius Flat-Plate Diagnostic ({nx}x{ny})")

    ax00, ax01 = axes[0, 0], axes[0, 1]
    ax10, ax11 = axes[1, 0], axes[1, 1]

    # 1. Cf vs x/L
    ax00.plot(x_over_l, cf_num, "o-", label="Numerical")
    ax00.plot(x_over_l, cf_ref, "s--", label="NASA GRC Reference")
    ax00.set_title(r"Skin-Friction Coefficient $C_f$")
    ax00.set_xlabel(r"$x / L$")
    ax00.set_ylabel(r"$C_f$")
    ax00.grid(True, ls=":")
    ax00.legend()

    # 2. Cf relative error vs x/L
    ax01.plot(x_over_l, err_cf, "o-", label="Relative Error")
    ax01.axhline(0.03, linestyle=":", color="k", label="Limit (0.03)")
    ax01.set_title(r"$C_f$ Relative Error")
    ax01.set_xlabel(r"$x / L$")
    ax01.set_ylabel(r"$|C_f - C_{f,\mathrm{ref}}| / C_{f,\mathrm{ref}}$")
    ax01.grid(True, ls=":")
    ax01.legend()

    colors = plt.cm.viridis(np.linspace(0.0, 0.9, n_x))

    # 3. u/U_inf vs eta
    ax10.plot(eta, u_ref[0], "k--", linewidth=2.0, label="NASA GRC Reference")
    for xi in range(n_x):
        ax10.plot(
            eta,
            u_num[xi],
            "o-",
            markersize=3.5,
            color=colors[xi],
            label=f"x/L={x_over_l[xi]:.1f}",
        )
    ax10.set_title(r"Velocity Profile $u / U_\infty$")
    ax10.set_xlabel(r"$\eta$")
    ax10.set_ylabel(r"$u / U_\infty$")
    ax10.grid(True, ls=":")
    ax10.legend(fontsize="small", ncol=2)

    # 4. u/U_inf error vs eta
    ax11.axhline(0.0, linestyle="--", color="k", linewidth=0.9)
    for xi in range(n_x):
        ax11.plot(
            eta,
            err_u[xi],
            "o-",
            markersize=3.5,
            color=colors[xi],
            label=f"x/L={x_over_l[xi]:.1f}",
        )
    ax11.set_title(r"Velocity Error $(u_{\mathrm{num}} - u_{\mathrm{ref}}) / U_\infty$")
    ax11.set_xlabel(r"$\eta$")
    ax11.set_ylabel(r"$(u_{\mathrm{num}} - u_{\mathrm{ref}}) / U_\infty$")
    ax11.grid(True, ls=":")
    ax11.legend(fontsize="small", ncol=2)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("json_path", type=Path, help="Path to Blasius detail or acceptance JSON")
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("results/S5/blasius_diagnostic.png"),
        help="Output PNG path (default: results/S5/blasius_diagnostic.png)",
    )
    parser.add_argument(
        "--grid",
        type=str,
        default=None,
        help="Grid label such as 64x48 when reading a multi-grid acceptance JSON",
    )
    args = parser.parse_args()

    data = json.loads(args.json_path.read_text(encoding="utf-8"))
    rec = select_grid_record(data, args.grid)
    summarize_profile(rec)
    plot_diagnostic(rec, args.out)
    print(f"Saved plot to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
