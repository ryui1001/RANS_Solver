#!/usr/bin/env python3
"""Compare 3-zone Aachen 1.5-stage turbine GPU SA-neg results against SU2 reference.

Reads:
  - SU2 binary restarts: datasets/benchmarks/su2_aachen/raw/data/solution_flow_{0,1,2}.dat
  - Processed rmesh files: datasets/benchmarks/su2_aachen/processed/aachen_zone_{1,2,3}.rmesh
  - Our solver outputs:   build-cuda/s9_aachen/ (summary.json, band_*.csv, iface_*.csv, surface_*.csv)

Computes:
  - Full-annulus (41 passages) mass flow rate, stage pt ratio, Tt ratio, isentropic efficiency eta_tt
  - Interface conservation metrics (mdot, pt, Tt)
  - Spanwise radial profiles (pt, Tt, p, Mach, yaw angle alpha) at S1 exit, Rotor exit, S2 exit
  - Midspan blade surface pressure / Cp distributions for Stator 1, Rotor, Stator 2
Outputs publication-quality PNG figures + comparison_metrics.json into --out-dir.
"""
import argparse
import csv
import json
import math
import pathlib
import struct
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

GAMMA = 1.4
RGAS = 287.058
CP = GAMMA * RGAS / (GAMMA - 1.0)
N_PASSAGES = 41
PT_IN_REF = 158245.38
TT_IN_REF = 308.26
P_OUT_REF = 110050.96


def read_rmesh_patches(path: pathlib.Path):
    """Read coords, patch names, and boundary face node indices from .rmesh via processing.rmesh."""
    tools_dir = str(pathlib.Path(__file__).resolve().parents[1] / "programs" / "tools")
    if tools_dir not in sys.path:
        sys.path.insert(0, tools_dir)
    from processing.rmesh import read_rmesh
    rm = read_rmesh(path)
    coords = np.asarray(rm.coords, dtype=np.float64).reshape(-1, 3)
    bf = np.asarray(rm.bfaces, dtype=np.int64)
    bface_patch = bf[:, 0].astype(np.int32)
    bface_nodes = bf[:, 1:5]
    return coords, list(rm.patches), bface_patch, bface_nodes


def read_su2_restart(path: pathlib.Path):
    """Read SU2 binary restart solution_flow_*.dat -> dict of 1D float64 arrays per variable."""
    with open(path, "rb") as f:
        magic, nvar, npt, nstep, ext = struct.unpack("<5i", f.read(20))
        assert magic == 535532, f"Bad SU2 magic {magic}"
        names = [f.read(33).split(b"\x00", 1)[0].decode("ascii", "ignore").strip() for _ in range(nvar)]
        data = np.frombuffer(f.read(8 * nvar * npt), dtype=np.float64).reshape(npt, nvar)
    return {name: data[:, i] for i, name in enumerate(names)}


def su2_patch_bands(coords, patches, bface_patch, bface_nodes, su2_data, patch_name, n_bands=24):
    """Compute area- and mass-weighted spanwise profiles from SU2 nodal solution on a patch."""
    pidx = patches.index(patch_name)
    mask = bface_patch == pidx
    fn = bface_nodes[mask]  # (nf, 4)
    p0, p1, p2, p3 = coords[fn[:, 0]], coords[fn[:, 1]], coords[fn[:, 2]], coords[fn[:, 3]]
    fc = 0.25 * (p0 + p1 + p2 + p3)
    # Quad area vector via diagonals
    nvec = 0.5 * np.cross(p2 - p0, p3 - p1)
    area = np.linalg.norm(nvec, axis=1)
    r = np.hypot(fc[:, 0], fc[:, 1])
    th = np.arctan2(fc[:, 1], fc[:, 0])

    # Average conservative vars from 4 face nodes
    rho = su2_data["Density"][fn].mean(axis=1)
    rhou = su2_data["Momentum_x"][fn].mean(axis=1)
    rhov = su2_data["Momentum_y"][fn].mean(axis=1)
    rhow = su2_data["Momentum_z"][fn].mean(axis=1)
    rhoE = su2_data["Energy"][fn].mean(axis=1)

    u = rhou / rho
    v = rhov / rho
    w = rhow / rho
    q2 = u * u + v * v + w * w
    p = (GAMMA - 1.0) * (rhoE - 0.5 * rho * q2)
    T = p / (rho * RGAS)
    a = np.sqrt(np.maximum(GAMMA * RGAS * T, 1.0))
    M = np.sqrt(q2) / a
    fac = 1.0 + 0.5 * (GAMMA - 1.0) * M * M
    pt = p * (fac ** (GAMMA / (GAMMA - 1.0)))
    Tt = T * fac

    u_ax = w
    u_r = u * np.cos(th) + v * np.sin(th)
    u_th = -u * np.sin(th) + v * np.cos(th)
    dm = rho * np.abs(u_ax) * area

    r_min, r_max = float(r.min()), float(r.max())
    edges = np.linspace(r_min, r_max + 1e-12, n_bands + 1)
    rows = []
    for bi in range(n_bands):
        m = (r >= edges[bi]) & (r < edges[bi + 1])
        if not np.any(m):
            continue
        A = float(area[m].sum())
        md = float(dm[m].sum())
        wt = dm[m] if md > 1e-12 else area[m]
        ws = float(wt.sum())
        ua_m = float((u_ax[m] * wt).sum() / ws)
        uth_m = float((u_th[m] * wt).sum() / ws)
        p_m = float((p[m] * area[m]).sum() / A)
        pt_m = float((pt[m] * wt).sum() / ws)
        Tt_m = float((Tt[m] * wt).sum() / ws)
        M_m = float((M[m] * wt).sum() / ws)
        rows.append({
            "r": float((r[m] * area[m]).sum() / A),
            "area": A,
            "mdot": md,
            "p": p_m,
            "pt": pt_m,
            "Tt": Tt_m,
            "u_axial": ua_m,
            "u_theta": uth_m,
            "M": M_m,
            "alpha_deg": math.degrees(math.atan2(uth_m, max(ua_m, 1e-6))),
        })

    tot_m = float(dm.sum())
    tot_pt = float((pt * dm).sum() / tot_m)
    tot_Tt = float((Tt * dm).sum() / tot_m)
    tot_p = float((p * area).sum() / area.sum())
    return rows, {"mdot": tot_m, "pt": tot_pt, "Tt": tot_Tt, "p": tot_p}


def su2_surface_midspan(coords, patches, bface_patch, bface_nodes, su2_data, patch_name):
    pidx = patches.index(patch_name)
    mask = bface_patch == pidx
    fn = bface_nodes[mask]
    fc = 0.25 * (coords[fn[:, 0]] + coords[fn[:, 1]] + coords[fn[:, 2]] + coords[fn[:, 3]])
    r = np.hypot(fc[:, 0], fc[:, 1])
    z = fc[:, 2]
    r_mid = 0.5 * (r.min() + r.max())
    span = r.max() - r.min()
    sel = np.abs(r - r_mid) <= 0.04 * span
    rho = su2_data["Density"][fn[sel]].mean(axis=1)
    rhou = su2_data["Momentum_x"][fn[sel]].mean(axis=1)
    rhov = su2_data["Momentum_y"][fn[sel]].mean(axis=1)
    rhow = su2_data["Momentum_z"][fn[sel]].mean(axis=1)
    rhoE = su2_data["Energy"][fn[sel]].mean(axis=1)
    q2 = (rhou**2 + rhov**2 + rhow**2) / (rho**2)
    p = (GAMMA - 1.0) * (rhoE - 0.5 * rho * q2)
    z_sel = z[sel]
    z_norm = (z_sel - z_sel.min()) / max(z_sel.max() - z_sel.min(), 1e-12)
    return z_norm, p


def read_our_bands_csv(path: pathlib.Path):
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            d = {k: float(v) for k, v in row.items()}
            q = math.sqrt(d["u_axial"]**2 + d["u_radial"]**2 + d["u_theta"]**2)
            a = math.sqrt(max(GAMMA * RGAS * d["T"], 1.0))
            d["M"] = q / a
            d["alpha_deg"] = math.degrees(math.atan2(d["u_theta"], max(d["u_axial"], 1e-6)))
            rows.append(d)
    tot_m = sum(r["mdot"] for r in rows)
    tot_A = sum(r["area"] for r in rows)
    tot_pt = sum(r["mdot"] * r["pt"] for r in rows) / max(tot_m, 1e-12)
    tot_Tt = sum(r["mdot"] * r["Tt"] for r in rows) / max(tot_m, 1e-12)
    tot_p = sum(r["area"] * r["p"] for r in rows) / max(tot_A, 1e-12)
    return rows, {"mdot": tot_m, "pt": tot_pt, "Tt": tot_Tt, "p": tot_p}


def read_our_surface_midspan(path: pathlib.Path):
    xs, ys, zs, ps = [], [], [], []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            xs.append(float(row["x"]))
            ys.append(float(row["y"]))
            zs.append(float(row["z"]))
            ps.append(float(row["p"]))
    x, y, z, p = np.array(xs), np.array(ys), np.array(zs), np.array(ps)
    r = np.hypot(x, y)
    r_mid = 0.5 * (r.min() + r.max())
    span = r.max() - r.min()
    sel = np.abs(r - r_mid) <= 0.04 * span
    z_sel = z[sel]
    z_norm = (z_sel - z_sel.min()) / max(z_sel.max() - z_sel.min(), 1e-12)
    return z_norm, p[sel]


def eta_tt(pt_in, Tt_in, pt_out, Tt_out):
    pr = pt_out / pt_in
    Tt_is = Tt_in * (pr ** ((GAMMA - 1.0) / GAMMA))
    return (Tt_in - Tt_out) / max(Tt_in - Tt_is, 1e-9)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", default="build-cuda/s9_aachen")
    ap.add_argument("--out-dir", default="build-cuda/s9_aachen/plots")
    ap.add_argument("--label", default="RANS_Solver (GPU SA-neg)")
    ap.add_argument("--note", default="")
    ap.add_argument("--baseline-dir", default="", help="Optional second run dir (e.g. No-WF) to overlay")
    ap.add_argument("--baseline-label", default="RANS_Solver (No-WF)")
    args = ap.parse_args()

    root = pathlib.Path(__file__).resolve().parents[1]
    run_dir = root / args.run_dir
    out_dir = root / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    base_dir = (root / args.baseline_dir) if args.baseline_dir else None

    # Load meshes and SU2 reference solutions
    rmesh_paths = [root / f"datasets/benchmarks/su2_aachen/processed/aachen_zone_{i}.rmesh" for i in (1, 2, 3)]
    su2_paths = [root / f"datasets/benchmarks/su2_aachen/raw/data/solution_flow_{i}.dat" for i in (0, 1, 2)]
    meshes = [read_rmesh_patches(p) for p in rmesh_paths]
    su2s = [read_su2_restart(p) for p in su2_paths]

    # Station comparisons: S1 inlet, S1 exit, Rotor exit, S2 exit
    su2_s1_in, su2_s1_in_m = su2_patch_bands(*meshes[0], su2s[0], "INFLOW_STATOR1")
    su2_s1_out, su2_s1_out_m = su2_patch_bands(*meshes[0], su2s[0], "OUTFLOW_STATOR1")
    su2_r1_out, su2_r1_out_m = su2_patch_bands(*meshes[1], su2s[1], "OUTFLOW_ROTOR")
    su2_s2_out, su2_s2_out_m = su2_patch_bands(*meshes[2], su2s[2], "OUTFLOW_STATOR2")

    our_s1_in, our_s1_in_m = read_our_bands_csv(run_dir / "band_stator1_INFLOW_STATOR1.csv")
    our_s1_out, our_s1_out_m = read_our_bands_csv(run_dir / "iface_s1_to_r1_up.csv")
    our_r1_out, our_r1_out_m = read_our_bands_csv(run_dir / "iface_r1_to_s2_up.csv")
    our_s2_out, our_s2_out_m = read_our_bands_csv(run_dir / "band_stator2_OUTFLOW_STATOR2.csv")

    base_stations = None
    if base_dir is not None:
        b_s1_out, _ = read_our_bands_csv(base_dir / "iface_s1_to_r1_up.csv")
        b_r1_out, _ = read_our_bands_csv(base_dir / "iface_r1_to_s2_up.csv")
        b_s2_out, _ = read_our_bands_csv(base_dir / "band_stator2_OUTFLOW_STATOR2.csv")
        base_stations = [b_s1_out, b_r1_out, b_s2_out]

    with open(run_dir / "summary.json") as f:
        our_summary = json.load(f)

    # Global 1.5-stage performance metrics
    our_eta = eta_tt(our_s1_in_m["pt"], our_s1_in_m["Tt"], our_s2_out_m["pt"], our_s2_out_m["Tt"])
    su2_eta = eta_tt(su2_s1_in_m["pt"], su2_s1_in_m["Tt"], su2_s2_out_m["pt"], su2_s2_out_m["Tt"])
    note_str = args.note or "SU2 reference uses STANDARD_WALL_FUNCTION (min y+=5) on this coarse mesh."
    metrics = {
        "note": note_str,
        "full_annulus_passages": N_PASSAGES,
        "rans_solver": {
            "mdot_s1_in_kg_s": our_s1_in_m["mdot"] * N_PASSAGES,
            "mdot_s1_out_kg_s": our_s1_out_m["mdot"] * N_PASSAGES,
            "mdot_r1_out_kg_s": our_r1_out_m["mdot"] * N_PASSAGES,
            "mdot_s2_out_kg_s": our_s2_out_m["mdot"] * N_PASSAGES,
            "pt_ratio_15stage": our_s1_in_m["pt"] / our_s2_out_m["pt"],
            "Tt_ratio_15stage": our_s1_in_m["Tt"] / our_s2_out_m["Tt"],
            "eta_tt_15stage": our_eta,
            "pt_s1_out_Pa": our_s1_out_m["pt"],
            "pt_r1_out_Pa": our_r1_out_m["pt"],
            "pt_s2_out_Pa": our_s2_out_m["pt"],
            "Tt_s2_out_K": our_s2_out_m["Tt"],
            "summary": our_summary,
        },
        "su2_reference": {
            "mdot_s1_in_kg_s": su2_s1_in_m["mdot"] * N_PASSAGES,
            "mdot_s1_out_kg_s": su2_s1_out_m["mdot"] * N_PASSAGES,
            "mdot_r1_out_kg_s": su2_r1_out_m["mdot"] * N_PASSAGES,
            "mdot_s2_out_kg_s": su2_s2_out_m["mdot"] * N_PASSAGES,
            "pt_ratio_15stage": su2_s1_in_m["pt"] / su2_s2_out_m["pt"],
            "Tt_ratio_15stage": su2_s1_in_m["Tt"] / su2_s2_out_m["Tt"],
            "eta_tt_15stage": su2_eta,
            "pt_s1_out_Pa": su2_s1_out_m["pt"],
            "pt_r1_out_Pa": su2_r1_out_m["pt"],
            "pt_s2_out_Pa": su2_s2_out_m["pt"],
            "Tt_s2_out_K": su2_s2_out_m["Tt"],
        },
    }
    with open(out_dir / "comparison_metrics.json", "w") as f:
        json.dump(metrics, f, indent=2)
    print(json.dumps(metrics, indent=2))

    # Figure 1: Spanwise radial profiles at Stator 1 exit, Rotor exit, Stator 2 exit
    fig, axes = plt.subplots(3, 4, figsize=(16, 10.5), sharey=True)
    stations = [
        ("Stator 1 Exit", our_s1_out, su2_s1_out),
        ("Rotor Exit", our_r1_out, su2_r1_out),
        ("Stator 2 Exit", our_s2_out, su2_s2_out),
    ]
    vars_spec = [
        ("pt", "Total Pressure $p_t$ [kPa]", 1e-3),
        ("Tt", "Total Temperature $T_t$ [K]", 1.0),
        ("p", "Static Pressure $p$ [kPa]", 1e-3),
        ("alpha_deg", "Absolute Yaw Angle $\\alpha$ [deg]", 1.0),
    ]
    for ri, (st_title, ob, sb) in enumerate(stations):
        r_o = np.array([b["r"] for b in ob])
        r_s = np.array([b["r"] for b in sb])
        span_o = (r_o - r_o.min()) / max(r_o.max() - r_o.min(), 1e-12)
        span_s = (r_s - r_s.min()) / max(r_s.max() - r_s.min(), 1e-12)
        bb = base_stations[ri] if base_stations is not None else None
        if bb is not None:
            r_b = np.array([b["r"] for b in bb])
            span_b = (r_b - r_b.min()) / max(r_b.max() - r_b.min(), 1e-12)
        for ci, (vk, xlabel, scale) in enumerate(vars_spec):
            ax = axes[ri, ci]
            if bb is not None:
                ax.plot([b[vk] * scale for b in bb], span_b, ":^", ms=3.0, lw=1.3, color="#7f7f7f", alpha=0.85, label=args.baseline_label)
            ax.plot([b[vk] * scale for b in ob], span_o, "-o", ms=3.5, lw=1.8, color="#1f77b4", label=args.label)
            ax.plot([b[vk] * scale for b in sb], span_s, "--s", ms=3.5, lw=1.6, color="#d62728", label="SU2 Ref (SA + WallFunc)")
            ax.grid(True, alpha=0.3)
            if ri == 2:
                ax.set_xlabel(xlabel)
            if ci == 0:
                ax.set_ylabel(f"{st_title}\nNormalized Span $(r-r_h)/(r_s-r_h)$")
            if ri == 0 and ci == 3:
                ax.legend(fontsize=8, loc="best")
    fig.suptitle("Aachen 1.5-Stage Axial Turbine: Spanwise Mixed-Out Profiles (RANS_Solver vs SU2)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_dir / "aachen_spanwise_profiles.png", dpi=180)
    plt.close(fig)

    # Figure 2: Midspan Blade Surface Pressure Distributions (Stator 1, Rotor, Stator 2)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), sharey=False)
    blade_cfg = [
        ("Stator 1 (BLADE1)", 0, "BLADE1", "surface_stator1.csv"),
        ("Rotor (BLADE3)", 1, "BLADE3", "surface_rotor.csv"),
        ("Stator 2 (BLADE3)", 2, "BLADE3", "surface_stator2.csv"),
    ]
    for ax, (title, zi, pname, csv_name) in zip(axes, blade_cfg):
        zn_o, p_o = read_our_surface_midspan(run_dir / csv_name)
        zn_s, p_s = su2_surface_midspan(*meshes[zi], su2s[zi], pname)
        if base_dir is not None and (base_dir / csv_name).exists():
            zn_b, p_b = read_our_surface_midspan(base_dir / csv_name)
            ax.scatter(zn_b, p_b * 1e-3, s=9, alpha=0.5, marker="^", color="#7f7f7f", label=args.baseline_label)
        ax.scatter(zn_o, p_o * 1e-3, s=12, alpha=0.8, color="#1f77b4", label=args.label)
        ax.scatter(zn_s, p_s * 1e-3, s=10, alpha=0.65, marker="x", color="#d62728", label="SU2 Ref (SA + WallFunc)")
        ax.set_title(title)
        ax.set_xlabel("Normalized Axial Chord $(z - z_{LE}) / c_z$")
        ax.set_ylabel("Static Pressure $p$ [kPa]")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle("Aachen 1.5-Stage Axial Turbine: Midspan Blade Surface Pressure", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "aachen_midspan_blade_pressure.png", dpi=180)
    plt.close(fig)
    print(f"Saved plots to {out_dir}")


if __name__ == "__main__":
    main()
