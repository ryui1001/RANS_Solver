#!/usr/bin/env python3
"""Post-process and plot SPLEEN C1 high-speed turbine cascade (S7-3) RANS results vs VKI database."""

from __future__ import annotations

import argparse
import csv
import json
import math
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

GAMMA = 1.4
R_GAS = 287.058
SPLEEN_PITCH = 0.03295073899
SPLEEN_ALPHA_OUT_METAL = 53.8

CASES = [
    ("Re70_M090", "Re70_M090 ($Re_{2,is}=70\\mathrm{k},\\ M_{2,is}=0.90$)", 9520.0, 5628.0, 0.986),
    ("Re120_M090", "Re120_M090 ($Re_{2,is}=120\\mathrm{k},\\ M_{2,is}=0.90$)", 16320.0, 9648.0, 1.002),
]


def read_xlsx_table(path: Path, sheet: str = "xl/worksheets/sheet1.xml") -> tuple[list[str], np.ndarray]:
    with zipfile.ZipFile(path) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
            for si in root.findall("s:si", ns):
                ss.append("".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")))
        ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        root = ET.fromstring(z.read(sheet))
        header: list[str] = []
        rows: list[list[float]] = []
        for idx, r in enumerate(root.findall(".//s:sheetData/s:row", ns)):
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
            if idx == 0:
                header = vals
            else:
                try:
                    rows.append([float(v) for v in vals[:len(header)]])
                except ValueError:
                    pass
    return header, np.array(rows, dtype=np.float64)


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
    # Passage sits between SS (lower wall, smaller y) and PS+pitch (upper wall, larger y)
    y_mid = 0.5 * (y.min() + y.max())
    # Better: group by local y relative to passage midline at same x
    is_ss = np.zeros(len(x), dtype=bool)
    for i in range(len(x)):
        near = np.abs(x_cax - x_cax[i]) < 0.03
        is_ss[i] = y[i] < np.mean(y[near])
    is_ps = ~is_ss

    def sort_side(mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        idx = np.argsort(x_cax[mask])
        return x_cax[mask][idx], p_pt1[mask][idx]

    ss_x, ss_p = sort_side(is_ss)
    ps_x, ps_p = sort_side(is_ps)
    return {"ss_x": ss_x, "ss_p": ss_p, "ps_x": ps_x, "ps_p": ps_p, "x_min": x_min, "c_ax": c_ax}


def load_field_csv(path: Path) -> dict[str, np.ndarray]:
    cols: dict[str, list[float]] = {k: [] for k in ("x", "y", "rho", "u", "v", "w", "p", "T")}
    with path.open() as f:
        for row in csv.DictReader(f):
            for k in cols:
                cols[k].append(float(row[k]))
    d = {k: np.array(v, dtype=np.float64) for k, v in cols.items()}
    v2 = d["u"] ** 2 + d["v"] ** 2 + d["w"] ** 2
    a = np.sqrt(np.maximum(1e-12, GAMMA * d["p"] / np.maximum(d["rho"], 1e-12)))
    d["M"] = np.sqrt(v2) / a
    d["pt"] = d["p"] * np.power(1.0 + 0.5 * (GAMMA - 1.0) * d["M"] ** 2, GAMMA / (GAMMA - 1.0))
    return d


def extract_pl06_profile(field: dict[str, np.ndarray], x_min: float, c_ax: float, pt1: float) -> dict[str, np.ndarray | float]:
    x_pl06 = x_min + 1.5 * c_ax
    # Select cells closest to x = x_pl06
    dx = np.abs(field["x"] - x_pl06)
    tol = max(0.025 * c_ax, np.percentile(dx, 2.0))
    mask = dx <= tol
    y = field["y"][mask]
    rho = field["rho"][mask]
    u = field["u"][mask]
    v = field["v"][mask]
    p = field["p"][mask]
    pt = field["pt"][mask]

    # Sort by y and normalize y/g in [0, 1]
    idx = np.argsort(y)
    y, rho, u, v, p, pt = y[idx], rho[idx], u[idx], v[idx], p[idx], pt[idx]
    yg = (y - y.min()) / SPLEEN_PITCH

    # Kinetic energy loss coefficient ksi (SPLEEN definition)
    gexp = (GAMMA - 1.0) / GAMMA
    num = 1.0 - np.power(np.clip(p / np.maximum(pt, 1e-12), 1e-9, 1.0), gexp)
    den = np.maximum(1e-9, 1.0 - np.power(np.clip(p / pt1, 1e-9, 1.0), gexp))
    ksi = 1.0 - num / den

    # Mass-weighted pitchwise averages at PL06
    w = np.maximum(rho * u, 1e-12)
    w_sum = np.sum(w)
    pt6_avg = float(np.sum(w * pt) / w_sum)
    ps6_avg = float(np.sum(w * p) / w_sum)
    ksi_avg = float(np.sum(w * ksi) / w_sum)
    u_avg = float(np.sum(w * u) / w_sum)
    v_avg = float(np.sum(w * v) / w_sum)
    alpha_out_abs = math.degrees(math.atan2(abs(v_avg), max(u_avg, 1e-12)))
    dev_deg = alpha_out_abs - SPLEEN_ALPHA_OUT_METAL
    return {
        "yg": yg,
        "ksi": ksi,
        "pt6_pt1": pt / pt1,
        "ps6_pt1": p / pt1,
        "ksi_avg": ksi_avg,
        "pt6_pt1_avg": pt6_avg / pt1,
        "ps6_pt1_avg": ps6_avg / pt1,
        "alpha_out_abs_deg": alpha_out_abs,
        "dev_deg": dev_deg,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", type=Path, default=Path("/tmp/s7_spleen"))
    ap.add_argument("--out-dir", type=Path, default=Path("/tmp/s7_results"))
    ap.add_argument("--tag", type=str, default="sa")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    metrics: dict[str, dict] = {}
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.8), dpi=180)

    for col, (cname, title, pt1, p_exit, avdr_exp) in enumerate(CASES):
        meta = json.loads((args.work_dir / f"{cname}_{args.tag}.json").read_text())
        sim_w = load_wall_csv(args.work_dir / f"{cname}_{args.tag}_wall.csv", pt1, meta["p_inf"], meta["q_inf"])
        sim_f = load_field_csv(args.work_dir / f"{cname}_{args.tag}_field.csv")
        pl06 = extract_pl06_profile(sim_f, sim_w["x_min"], sim_w["c_ax"], pt1)

        _, bt_arr = read_xlsx_table(args.work_dir / f"SPLEEN_C1_NC_St000_{cname}_Blade_PT_s4970.xlsx")
        exp_x_signed = bt_arr[:, 1]
        exp_ps_pt1 = bt_arr[:, 3]
        exp_ss_mask = exp_x_signed >= 0.0
        exp_ps_mask = exp_x_signed < 0.0

        # Compute blade Ps/P01 error
        errs = []
        for xs_i, ps_i in zip(exp_x_signed, exp_ps_pt1):
            if xs_i >= 0.0:
                p_sim = float(np.interp(xs_i, sim_w["ss_x"], sim_w["ss_p"]))
            else:
                p_sim = float(np.interp(abs(xs_i), sim_w["ps_x"], sim_w["ps_p"]))
            errs.append(p_sim - ps_i)
        errs_arr = np.array(errs)

        # Midspan PL06 experimental traverse (s5000) & pitchwise-averaged (MeshOD_pa at z/H ~ 0.5)
        _, pl06_s5 = read_xlsx_table(args.work_dir / f"SPLEEN_C1_NC_St000_{cname}_PL06_L5HP_s5000.xlsx")
        exp_yg = pl06_s5[:, 1]
        exp_ksi = pl06_s5[:, 9]
        _, pl06_pa = read_xlsx_table(args.work_dir / f"SPLEEN_C1_NC_St000_{cname}_PL06_L5HP_MeshOD_pa.xlsx")
        i_mid = int(np.argmin(np.abs(pl06_pa[:, 0] - 0.5)))
        exp_dev_mid = float(pl06_pa[i_mid, 2])
        exp_ksi_mid = float(pl06_pa[i_mid, 6])
        exp_p06_mid = float(pl06_pa[i_mid, 4])
        exp_ps6_mid = float(pl06_pa[i_mid, 5])

        # Align wake peak pitchwise for visual overlay
        sim_yg = pl06["yg"]
        sim_ksi = pl06["ksi"]
        peak_sim = float(sim_yg[int(np.argmax(sim_ksi))])
        peak_exp = float(exp_yg[int(np.argmax(exp_ksi))])
        yg_shifted = (sim_yg - peak_sim + peak_exp)
        # Wrap into [exp_yg.min(), exp_yg.min()+1]
        y0 = float(exp_yg.min())
        yg_wrapped = ((yg_shifted - y0) % 1.0) + y0
        order = np.argsort(yg_wrapped)

        metrics[cname] = {
            "turb": meta["turb"],
            "steps": meta["steps"],
            "converged": meta["converged"],
            "mdot_rel_err": meta["mdot_rel_err"],
            "ht_rel_err": meta["ht_rel_err"],
            "yplus_avg": meta["yplus_avg"],
            "blade_ps_pt1_mae": float(np.mean(np.abs(errs_arr))),
            "blade_ps_pt1_rmse": float(np.sqrt(np.mean(errs_arr ** 2))),
            "sim_pl06_ksi_avg": float(pl06["ksi_avg"]),
            "exp_pl06_ksi_mid": exp_ksi_mid,
            "sim_pl06_dev_deg": float(pl06["dev_deg"]),
            "exp_pl06_dev_mid_deg": exp_dev_mid,
            "sim_pl06_p06_p01": float(pl06["pt6_pt1_avg"]),
            "exp_pl06_p06_p01": exp_p06_mid,
            "avdr_sim_2d": 1.0,
            "avdr_exp_mid": avdr_exp,
        }

        # Top row: Blade Ps/P01
        ax_b = axes[0, col]
        ax_b.plot(sim_w["ss_x"], sim_w["ss_p"], "-", color="#1f77b4", lw=2.0, label="CFD SS")
        ax_b.plot(sim_w["ps_x"], sim_w["ps_p"], "--", color="#ff7f0e", lw=2.0, label="CFD PS")
        ax_b.scatter(exp_x_signed[exp_ss_mask], exp_ps_pt1[exp_ss_mask], s=26, facecolors="none", edgecolors="#1f77b4", lw=1.3, label="VKI Exp. SS")
        ax_b.scatter(np.abs(exp_x_signed[exp_ps_mask]), exp_ps_pt1[exp_ps_mask], s=26, marker="^", facecolors="none", edgecolors="#ff7f0e", lw=1.3, label="VKI Exp. PS")
        ax_b.set_title(title, fontsize=11, fontweight="bold")
        ax_b.set_xlabel("$x / c_{ax}$", fontsize=10)
        if col == 0:
            ax_b.set_ylabel("Blade Static Pressure $p_s / p_{01}$", fontsize=10)
        ax_b.grid(True, alpha=0.3)
        ax_b.set_xlim(-0.02, 1.03)
        ax_b.set_ylim(0.50, 1.03)
        ax_b.text(
            0.03, 0.06,
            f"RMSE($p_s/p_{{01}}$) = {metrics[cname]['blade_ps_pt1_rmse']:.4f}\n"
            f"MAE($p_s/p_{{01}}$)  = {metrics[cname]['blade_ps_pt1_mae']:.4f}\n"
            f"$\\Delta\\dot{{m}}/\\dot{{m}}$ = {meta['mdot_rel_err']*100:.2f}%",
            transform=ax_b.transAxes, va="bottom", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9),
        )
        if col == 0:
            ax_b.legend(loc="lower left", bbox_to_anchor=(0.0, 0.25), fontsize=8.0)

        # Bottom row: PL06 pitchwise wake loss profile ksi(y/g)
        ax_w = axes[1, col]
        ax_w.plot(yg_wrapped[order], sim_ksi[order], "-", color="#d62728", lw=2.0, label="CFD PL06 (2D)")
        ax_w.scatter(exp_yg, exp_ksi, s=22, facecolors="none", edgecolors="k", lw=1.1, label="VKI Exp. s5000 (midspan)")
        ax_w.set_xlabel("Pitchwise Coordinate $y / g$ (wake-aligned)", fontsize=10)
        if col == 0:
            ax_w.set_ylabel("Kinetic Energy Loss Coeff. $\\xi$", fontsize=10)
        ax_w.grid(True, alpha=0.3)
        ax_w.text(
            0.03, 0.95,
            f"CFD $\\bar{{\\xi}}$ = {pl06['ksi_avg']:.4f}  (Exp: {exp_ksi_mid:.4f})\n"
            f"CFD $d$ = {pl06['dev_deg']:+.2f}$^\\circ$  (Exp: {exp_dev_mid:+.2f}$^\\circ$)\n"
            f"AVDR: 1.000 (2D) vs {avdr_exp:.3f} (Exp)",
            transform=ax_w.transAxes, va="top", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9),
        )
        if col == 0:
            ax_w.legend(loc="upper right", fontsize=8.5)

    fig.suptitle(f"SPLEEN C1 High-Speed Turbine Cascade Validation ({args.tag.upper()} RANS, MUSCL2+SLAU2)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(args.out_dir / "s7_spleen_c1_comparison.png")
    plt.close(fig)

    # Mach contours (2-passage periodic view)
    fig2, axes2 = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=180, sharex=True, sharey=True)
    levels = np.linspace(0.0, 1.05, 22)
    cf = None
    for col, (cname, title, pt1, p_exit, avdr_exp) in enumerate(CASES):
        f = load_field_csv(args.work_dir / f"{cname}_{args.tag}_field.csv")
        ax = axes2[col]
        for shift in (0.0, SPLEEN_PITCH):
            tri = mtri.Triangulation(f["x"] * 1000.0, (f["y"] + shift) * 1000.0)
            tris = tri.triangles
            dx = np.max(f["x"][tris], axis=1) - np.min(f["x"][tris], axis=1)
            dy = np.max(f["y"][tris], axis=1) - np.min(f["y"][tris], axis=1)
            tri.set_mask(np.hypot(dx, dy) > 0.004)
            cf = ax.tricontourf(tri, f["M"], levels=levels, cmap="turbo", extend="max")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_aspect("equal")
        ax.set_xlabel("$x$ [mm]", fontsize=10)
        if col == 0:
            ax.set_ylabel("$y$ [mm]", fontsize=10)
        ax.axvline(1.5 * 47.614447, color="white", ls="--", lw=1.0, alpha=0.8)
    fig2.subplots_adjust(right=0.90, wspace=0.08, top=0.88)
    cbar_ax = fig2.add_axes([0.92, 0.14, 0.018, 0.72])
    fig2.colorbar(cf, cax=cbar_ax, label="Mach Number $M$")
    fig2.suptitle(f"SPLEEN C1 Cascade Mach Contours (2-Passage Periodic View, PL06 Dashed, {args.tag.upper()} RANS)", fontsize=12.5, fontweight="bold")
    fig2.savefig(args.out_dir / "s7_spleen_c1_mach_contours.png")
    plt.close(fig2)

    (args.out_dir / "s7_spleen_c1_metrics.json").write_text(json.dumps(metrics, indent=2))
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
