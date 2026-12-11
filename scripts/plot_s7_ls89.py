#!/usr/bin/env python3
"""Post-process and plot VKI LS89 turbine cascade (S7-2) RANS results vs experimental data."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

GAMMA = 1.4
R_GAS = 287.058
LS89_PITCH = 0.057499950748948495
LS89_CAX = 0.036956

CASES = [
    ("mur43", "MUR43 (Subsonic, $M_{2,is}=0.840$)", 1.435e6, 9.040496556e5),
    ("mur45", "MUR45 (Subsonic, $M_{2,is}=0.875$)", 1.475e6, 8.9582804875e5),
    ("mur47", "MUR47 (Transonic, $M_{2,is}=1.020$)", 1.596e6, 8.23565127e5),
]


def load_ls89_exp(path: Path) -> dict[str, np.ndarray]:
    rows = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) == 5:
            try:
                rows.append([float(v) for v in parts])
            except ValueError:
                pass
    arr = np.array(rows, dtype=np.float64)
    x_mm, y_mm, s_mm, p_exp, mis_exp = arr.T
    pt_exp = float(p_exp[0])  # stagnation point at S=0
    return {
        "x_cax": x_mm / (LS89_CAX * 1000.0),
        "y_mm": y_mm,
        "s_mm": s_mm,
        "p_pt1": p_exp / pt_exp,
        "mis": mis_exp,
    }


def load_wall_csv(path: Path, pt1: float, p_inf: float, q_inf: float) -> dict[str, np.ndarray]:
    xs, ys, ps = [], [], []
    with path.open() as f:
        for row in csv.DictReader(f):
            xs.append(float(row["x"]))
            ys.append(float(row["y"]))
            ps.append(p_inf + float(row["cp"]) * q_inf)
    x = np.array(xs, dtype=np.float64)
    y = np.array(ys, dtype=np.float64)
    p = np.array(ps, dtype=np.float64)
    x_min, x_max = x.min(), x.max()
    c_ax = x_max - x_min
    x_cax = (x - x_min) / c_ax
    p_pt1 = p / pt1
    mis = np.sqrt(np.maximum(0.0, 2.0 / (GAMMA - 1.0) * (np.power(np.maximum(pt1 / p, 1.0), (GAMMA - 1.0) / GAMMA) - 1.0)))

    # Split into SS and PS via nearest-neighbor closed-loop ordering from LE (argmin x) to TE (argmax x)
    pts = np.column_stack([x, y])
    n = len(pts)
    visited = np.zeros(n, dtype=bool)
    cur = int(np.argmin(x))
    order = [cur]
    visited[cur] = True
    for _ in range(n - 1):
        d2 = np.sum((pts - pts[cur]) ** 2, axis=1)
        d2[visited] = 1e30
        cur = int(np.argmin(d2))
        order.append(cur)
        visited[cur] = True
    order_arr = np.array(order, dtype=np.int64)
    i_te_pos = int(np.argmax(x[order_arr]))
    arc1 = order_arr[:i_te_pos + 1]
    arc2 = np.concatenate([[order_arr[0]], order_arr[i_te_pos:][::-1]])
    # Suction side has higher average isentropic Mach than pressure side
    if mis[arc1].mean() >= mis[arc2].mean():
        ss_idx, ps_idx = arc1, arc2
    else:
        ss_idx, ps_idx = arc2, arc1

    def sort_side(idxs: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        s = np.argsort(x_cax[idxs])
        return x_cax[idxs][s], p_pt1[idxs][s], mis[idxs][s]

    ss_x, ss_p, ss_m = sort_side(ss_idx)
    ps_x, ps_p, ps_m = sort_side(ps_idx)
    return {
        "x_cax": x_cax,
        "y": y,
        "p_pt1": p_pt1,
        "mis": mis,
        "ss_x": ss_x,
        "ss_p": ss_p,
        "ss_m": ss_m,
        "ps_x": ps_x,
        "ps_p": ps_p,
        "ps_m": ps_m,
    }


def compute_errors(exp: dict[str, np.ndarray], sim: dict[str, np.ndarray]) -> dict[str, float]:
    # In VKI LS89 pressureDistribution.dat, rows 0..argmax(S) are suction side, remaining rows are pressure side
    k_max = int(np.argmax(exp["s_mm"]))
    err_m, err_p = [], []
    for i, (xi, pi, mi) in enumerate(zip(exp["x_cax"], exp["p_pt1"], exp["mis"])):
        if i <= k_max:
            m_sim = float(np.interp(xi, sim["ss_x"], sim["ss_m"]))
            p_sim = float(np.interp(xi, sim["ss_x"], sim["ss_p"]))
        else:
            m_sim = float(np.interp(xi, sim["ps_x"], sim["ps_m"]))
            p_sim = float(np.interp(xi, sim["ps_x"], sim["ps_p"]))
        err_m.append(m_sim - mi)
        err_p.append(p_sim - pi)
    em = np.array(err_m)
    ep = np.array(err_p)
    return {
        "n_pts": int(len(em)),
        "mis_mae": float(np.mean(np.abs(em))),
        "mis_rmse": float(np.sqrt(np.mean(em ** 2))),
        "ppt1_mae": float(np.mean(np.abs(ep))),
        "ppt1_rmse": float(np.sqrt(np.mean(ep ** 2))),
    }


def load_field_csv(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    xs, ys, ms = [], [], []
    with path.open() as f:
        for row in csv.DictReader(f):
            xs.append(float(row["x"]))
            ys.append(float(row["y"]))
            u = float(row["u"])
            v = float(row["v"])
            w = float(row["w"])
            rho = float(row["rho"])
            p = float(row["p"])
            a = math.sqrt(max(1e-12, GAMMA * p / max(rho, 1e-12)))
            ms.append(math.sqrt(u * u + v * v + w * w) / a)
    return np.array(xs), np.array(ys), np.array(ms)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", type=Path, default=Path("/tmp/s7_ls89"))
    ap.add_argument("--data-dir", type=Path, default=Path("datasets/benchmarks/ls89/repo/data"))
    ap.add_argument("--out-dir", type=Path, default=Path("/tmp/s7_results"))
    ap.add_argument("--tag", type=str, default="sa")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    metrics: dict[str, dict] = {}
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 8.2), dpi=180, sharex=True)

    for col, (cname, title, pt1, p_exit) in enumerate(CASES):
        exp = load_ls89_exp(args.data_dir / cname / "pressureDistribution.dat")
        meta = json.loads((args.work_dir / f"{cname}_{args.tag}.json").read_text())
        sim = load_wall_csv(args.work_dir / f"{cname}_{args.tag}_wall.csv", pt1, meta["p_inf"], meta["q_inf"])
        err = compute_errors(exp, sim)
        metrics[cname] = {
            "turb": meta["turb"],
            "steps": meta["steps"],
            "converged": meta["converged"],
            "mdot_rel_err": meta["mdot_rel_err"],
            "ht_rel_err": meta["ht_rel_err"],
            "omega_loss": meta["omega_loss"],
            "alpha_out_deg": meta["alpha_out_deg"],
            "yplus_avg": meta["yplus_avg"],
            **err,
        }

        ax_m = axes[0, col]
        ax_m.plot(sim["ss_x"], sim["ss_m"], "-", color="#1f77b4", lw=2.0, label="CFD SS")
        ax_m.plot(sim["ps_x"], sim["ps_m"], "--", color="#ff7f0e", lw=2.0, label="CFD PS")
        ax_m.scatter(exp["x_cax"], exp["mis"], s=28, facecolors="none", edgecolors="k", lw=1.2, zorder=5, label="VKI Exp.")
        ax_m.set_title(title, fontsize=11, fontweight="bold")
        if col == 0:
            ax_m.set_ylabel("Isentropic Mach $M_{is}$", fontsize=10)
        ax_m.grid(True, alpha=0.3)
        ax_m.set_xlim(-0.02, 1.03)
        ax_m.set_ylim(0.0, 1.28)
        ax_m.text(
            0.03, 0.95,
            f"RMSE($M_{{is}}$) = {err['mis_rmse']:.4f}\n"
            f"MAE($M_{{is}}$)  = {err['mis_mae']:.4f}\n"
            f"$\\Delta\\dot{{m}}/\\dot{{m}}$ = {meta['mdot_rel_err']*100:.2f}%\n"
            f"$\\alpha_{{out}}$ = {meta['alpha_out_deg']:.1f}$^\\circ$",
            transform=ax_m.transAxes, va="top", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9),
        )
        if col == 0:
            ax_m.legend(loc="lower right", fontsize=8.5)

        ax_p = axes[1, col]
        ax_p.plot(sim["ss_x"], sim["ss_p"], "-", color="#1f77b4", lw=2.0, label="CFD SS")
        ax_p.plot(sim["ps_x"], sim["ps_p"], "--", color="#ff7f0e", lw=2.0, label="CFD PS")
        ax_p.scatter(exp["x_cax"], exp["p_pt1"], s=28, facecolors="none", edgecolors="k", lw=1.2, zorder=5, label="VKI Exp.")
        ax_p.set_xlabel("$x / c_{ax}$", fontsize=10)
        if col == 0:
            ax_p.set_ylabel("Static / Total Pressure $p / p_{t1}$", fontsize=10)
        ax_p.grid(True, alpha=0.3)
        ax_p.set_ylim(0.38, 1.03)
        ax_p.text(
            0.03, 0.06,
            f"RMSE($p/p_{{t1}}$) = {err['ppt1_rmse']:.4f}\n"
            f"MAE($p/p_{{t1}}$)  = {err['ppt1_mae']:.4f}",
            transform=ax_p.transAxes, va="bottom", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9),
        )

    fig.suptitle(f"VKI LS89 Turbine Cascade Validation ({args.tag.upper()} RANS, MUSCL2+SLAU2, 56.8k cells)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(args.out_dir / "s7_ls89_blade_comparison.png")
    plt.close(fig)

    # Mach contour plot with 2-passage periodic replication
    fig2, axes2 = plt.subplots(1, 3, figsize=(16.0, 5.2), dpi=180, sharex=True, sharey=True)
    levels = np.linspace(0.0, 1.25, 26)
    cf = None
    for col, (cname, title, pt1, p_exit) in enumerate(CASES):
        x, y, m = load_field_csv(args.work_dir / f"{cname}_{args.tag}_field.csv")
        ax = axes2[col]
        for shift in (0.0, LS89_PITCH):
            tri = mtri.Triangulation(x * 1000.0, (y + shift) * 1000.0)
            # Mask long triangulation edges crossing blade cavity
            tris = tri.triangles
            dx = np.max(x[tris], axis=1) - np.min(x[tris], axis=1)
            dy = np.max(y[tris], axis=1) - np.min(y[tris], axis=1)
            tri.set_mask(np.hypot(dx, dy) > 0.0045)
            cf = ax.tricontourf(tri, m, levels=levels, cmap="turbo", extend="max")
            if cname == "mur47":
                ax.tricontour(tri, m, levels=[1.0], colors="white", linewidths=1.0, linestyles="--")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ [mm]", fontsize=10)
        if col == 0:
            ax.set_ylabel("$y$ [mm]", fontsize=10)
        ax.set_xlim(-22, 65)
        ax.set_ylim(-55, 85)
    fig2.subplots_adjust(right=0.91, wspace=0.08, top=0.88)
    cbar_ax = fig2.add_axes([0.925, 0.14, 0.015, 0.72])
    fig2.colorbar(cf, cax=cbar_ax, label="Mach Number $M$")
    fig2.suptitle(f"VKI LS89 Turbine Cascade Mach Contours (2-Passage Periodic View, {args.tag.upper()} RANS)", fontsize=13, fontweight="bold")
    fig2.savefig(args.out_dir / "s7_ls89_mach_contours.png")
    plt.close(fig2)

    (args.out_dir / "s7_ls89_metrics.json").write_text(json.dumps(metrics, indent=2))
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
