#!/usr/bin/env python3
"""Post-process URANS history CSV and VTU snapshots into publication-grade PNGs and GIFs."""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.patches import Circle, Polygon
import numpy as np
from PIL import Image


HIST_COLS = [
    "step", "t", "inner_steps", "gmres_mv", "res0", "res_end",
    "CL", "CD", "CDp", "CDv", "yplus_avg", "gpu_ms",
]


def load_history_csv(path: Path) -> dict[str, np.ndarray]:
    cols: dict[str, list[float]] = {k: [] for k in HIST_COLS}
    with path.open("r", newline="") as f:
        r = csv.reader(f)
        for row in r:
            if not row:
                continue
            try:
                float(row[0])
            except ValueError:
                continue
            for k, v in zip(HIST_COLS, row):
                cols[k].append(float(v))
    return {k: np.asarray(v, dtype=np.float64) for k, v in cols.items()}


def parse_centroid_vtu(path: Path) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    tree = ET.parse(path)
    root = tree.getroot()
    piece = root.find(".//Piece")
    assert piece is not None
    pts_el = piece.find("./Points/DataArray")
    assert pts_el is not None and pts_el.text is not None
    pts = np.fromstring(pts_el.text, sep=" ", dtype=np.float64).reshape(-1, 3)
    x, y = pts[:, 0], pts[:, 1]

    fields: dict[str, np.ndarray] = {}
    for container in ("./PointData/DataArray", "./CellData/DataArray"):
        for da in piece.findall(container):
            name = da.attrib["Name"]
            ncomp = int(da.attrib.get("NumberOfComponents", "1"))
            arr = np.fromstring(da.text or "", sep=" ", dtype=np.float64)
            if ncomp > 1:
                arr = arr.reshape(-1, ncomp)
            fields[name] = arr
    return x, y, fields


def naca0012_poly(aoa_deg: float = 0.0, chord: float = 1.0) -> np.ndarray:
    nh = 120
    beta = np.linspace(0.0, math.pi, nh + 1)
    xc = 0.5 * (1.0 - np.cos(beta))
    yt = 5.0 * 0.12 * (
        0.2969 * np.sqrt(np.maximum(xc, 0.0))
        - 0.1260 * xc
        - 0.3516 * xc**2
        + 0.2843 * xc**3
        - 0.1036 * xc**4
    )
    yt[0] = yt[-1] = 0.0
    x = np.concatenate([xc[::-1], xc[1:-1]]) * chord - 0.25 * chord
    y = np.concatenate([yt[::-1], -yt[1:-1]]) * chord
    return np.column_stack([x, y])


def body_mask(gx: np.ndarray, gy: np.ndarray, geom: str) -> np.ndarray:
    if geom == "cylinder":
        return (gx * gx + gy * gy) <= (0.505 ** 2)
    # NACA0012 centered at quarter-chord (x in [-0.25, 0.75])
    xc = gx + 0.25
    inside_x = (xc >= 0.0) & (xc <= 1.0)
    xc_safe = np.clip(xc, 0.0, 1.0)
    yt = 5.0 * 0.12 * (
        0.2969 * np.sqrt(xc_safe)
        - 0.1260 * xc_safe
        - 0.3516 * xc_safe**2
        + 0.2843 * xc_safe**3
        - 0.1036 * xc_safe**4
    )
    return inside_x & (np.abs(gy) <= yt + 0.003)


def draw_body(ax: plt.Axes, geom: str) -> None:
    if geom == "cylinder":
        ax.add_patch(Circle((0.0, 0.0), 0.5, facecolor="#222222", edgecolor="white", lw=0.8, zorder=10))
    else:
        poly = naca0012_poly()
        ax.add_patch(Polygon(poly, closed=True, facecolor="#222222", edgecolor="white", lw=0.8, zorder=10))


def compute_strouhal(t: np.ndarray, cl: np.ndarray, u_inf: float, l_ref: float, stats_start_step: int, steps: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, float, float, float]:
    mask = steps >= stats_start_step
    if np.sum(mask) < 16:
        mask = np.arange(len(t)) >= len(t) // 2
    ts = t[mask]
    cls = cl[mask]
    dt = float(np.median(np.diff(ts)))
    cl_mean = float(np.mean(cls))
    cl_rms = float(np.sqrt(np.mean((cls - cl_mean) ** 2)))
    cl_amp = float(0.5 * (np.max(cls) - np.min(cls)))
    win = np.hanning(len(cls))
    sig = (cls - cl_mean) * win
    nfft = max(4096, 1 << int(math.ceil(math.log2(len(sig) * 4))))
    spec = np.abs(np.fft.rfft(sig, n=nfft)) ** 2
    freqs = np.fft.rfftfreq(nfft, d=dt)
    st = freqs * l_ref / u_inf
    valid = (st > 0.02) & (st < 2.0)
    idx_pk = int(np.argmax(spec[valid]))
    st_peak = float(st[valid][idx_pk])
    return st_peak, st[valid], spec[valid] / max(float(np.max(spec[valid])), 1e-30), cl_mean, cl_rms, cl_amp


def plot_forces_and_fft(hist: dict[str, np.ndarray], title: str, u_inf: float, l_ref: float,
                        stats_start: int, out_png: Path, ref_st: tuple[float, float] | None = None) -> dict[str, float]:
    t = hist["t"]
    t_star = t * u_inf / l_ref
    steps = hist["step"]
    cl = hist["CL"]
    cd = hist["CD"]

    st_peak, st_arr, psd_norm, cl_mean, cl_rms, cl_amp = compute_strouhal(
        t, cl, u_inf, l_ref, stats_start, steps
    )
    mask = steps >= stats_start
    if np.sum(mask) < 16:
        mask = np.arange(len(t)) >= len(t) // 2
    cd_mean = float(np.mean(cd[mask]))
    cd_rms = float(np.sqrt(np.mean((cd[mask] - cd_mean) ** 2)))

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.5, 8.2), dpi=160)
    fig.suptitle(title, fontsize=13, fontweight="bold")

    t0_stat = float(t_star[mask][0])
    ax1.axvspan(t0_stat, float(t_star[-1]), color="#e8f4fd", alpha=0.7, label="Stats window")
    ax1.plot(t_star, cl, color="#1f77b4", lw=1.3, label=f"$C_L$ (mean={cl_mean:+.4f}, rms={cl_rms:.4f}, amp={cl_amp:.4f})")
    ax1.set_ylabel("$C_L$")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper right", fontsize=9)

    ax2.axvspan(t0_stat, float(t_star[-1]), color="#e8f4fd", alpha=0.7)
    ax2.plot(t_star, cd, color="#d62728", lw=1.3, label=f"$C_D$ (mean={cd_mean:.4f}, rms={cd_rms:.4f})")
    ax2.set_xlabel("Dimensionless convective time $t^* = t U_\\infty / L_{\\mathrm{ref}}$")
    ax2.set_ylabel("$C_D$")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper right", fontsize=9)

    ax3.semilogy(st_arr, np.maximum(psd_norm, 1e-8), color="#2ca02c", lw=1.4, label=f"Peak $St = {st_peak:.4f}$")
    ax3.axvline(st_peak, color="#d62728", ls="--", lw=1.2)
    if ref_st is not None:
        ax3.axvspan(ref_st[0], ref_st[1], color="orange", alpha=0.25, label=f"Ref $St \\in [{ref_st[0]:.3f}, {ref_st[1]:.3f}]$")
    ax3.set_xlim(0.0, 0.8)
    ax3.set_ylim(1e-6, 2.0)
    ax3.set_xlabel("Strouhal number $St = f L_{\\mathrm{ref}} / U_\\infty$")
    ax3.set_ylabel("Normalized PSD of $C_L$")
    ax3.grid(True, which="both", alpha=0.25)
    ax3.legend(loc="upper right", fontsize=9)

    plt.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)
    return {
        "St_peak": st_peak,
        "CL_mean": cl_mean,
        "CL_rms": cl_rms,
        "CL_amp": cl_amp,
        "CD_mean": cd_mean,
        "CD_rms": cd_rms,
    }


def interpolate_field(tri: mtri.Triangulation, val: np.ndarray, gx: np.ndarray, gy: np.ndarray) -> np.ndarray:
    interp = mtri.LinearTriInterpolator(tri, val)
    return np.ma.filled(interp(gx, gy), np.nan)


def plot_flowfields_and_gif(snap_files: list[Path], mean_vtu: Path | None, geom: str, title: str,
                            u_inf: float, l_ref: float, is_turb: bool, out_fields_png: Path,
                            out_gif: Path, xlim: tuple[float, float], ylim: tuple[float, float]) -> None:
    if not snap_files:
        return
    # Build triangulation once on the region of interest
    x0, y0, f0 = parse_centroid_vtu(snap_files[-1])
    pad = 1.0
    roi = (x0 >= xlim[0] - pad) & (x0 <= xlim[1] + pad) & (y0 >= ylim[0] - pad) & (y0 <= ylim[1] + pad)
    xr, yr = x0[roi], y0[roi]
    tri = mtri.Triangulation(xr, yr)

    nx, ny = 360, 180
    gx1 = np.linspace(xlim[0], xlim[1], nx)
    gy1 = np.linspace(ylim[0], ylim[1], ny)
    gx, gy = np.meshgrid(gx1, gy1)
    dx = gx1[1] - gx1[0]
    dy = gy1[1] - gy1[0]
    mask = body_mask(gx, gy, geom)

    def get_vort_mach_extra(vtu_path: Path):
        _, _, f = parse_centroid_vtu(vtu_path)
        u = interpolate_field(tri, f["Velocity"][roi, 0], gx, gy)
        v = interpolate_field(tri, f["Velocity"][roi, 1], gx, gy)
        mach = interpolate_field(tri, f["Mach"][roi], gx, gy)
        extra_key = "mu_t_ratio" if is_turb else "Cp"
        extra = interpolate_field(tri, f[extra_key][roi], gx, gy)
        dvdx = np.gradient(v, dx, axis=1)
        dudy = np.gradient(u, dy, axis=0)
        vort = (dvdx - dudy) * (l_ref / u_inf)
        for arr in (u, v, mach, extra, vort):
            arr[mask] = np.nan
        return u, v, mach, extra, vort

    u_i, v_i, mach_i, extra_i, vort_i = get_vort_mach_extra(snap_files[-1])
    if mean_vtu is not None and mean_vtu.exists():
        u_m, v_m, _, _, _ = get_vort_mach_extra(mean_vtu)
    else:
        u_m, v_m = u_i, v_i

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 7.6), dpi=160)
    fig.suptitle(title, fontsize=13, fontweight="bold")

    vlim = 4.0 if geom == "cylinder" else 6.0
    im0 = axes[0, 0].pcolormesh(gx, gy, np.clip(vort_i, -vlim, vlim), cmap="RdBu_r", vmin=-vlim, vmax=vlim, shading="auto")
    draw_body(axes[0, 0], geom)
    axes[0, 0].set_title("Instantaneous Vorticity $\\omega_z L / U_\\infty$")
    fig.colorbar(im0, ax=axes[0, 0], shrink=0.88)

    im1 = axes[0, 1].pcolormesh(gx, gy, mach_i, cmap="turbo", vmin=0.0, vmax=max(0.32, float(np.nanpercentile(mach_i, 99.5))), shading="auto")
    draw_body(axes[0, 1], geom)
    axes[0, 1].set_title("Instantaneous Mach Number")
    fig.colorbar(im1, ax=axes[0, 1], shrink=0.88)

    umag = u_m / u_inf
    im2 = axes[1, 0].pcolormesh(gx, gy, umag, cmap="coolwarm", vmin=-0.5, vmax=1.35, shading="auto")
    axes[1, 0].streamplot(gx1, gy1, np.nan_to_num(u_m, 0.0), np.nan_to_num(v_m, 0.0), color="k", linewidth=0.55, density=1.3, arrowsize=0.7)
    draw_body(axes[1, 0], geom)
    axes[1, 0].set_title("Time-Averaged Streamwise Velocity $\\overline{u}/U_\\infty$ & Streamlines")
    fig.colorbar(im2, ax=axes[1, 0], shrink=0.88)

    if is_turb:
        vmax_e = max(10.0, float(np.nanpercentile(extra_i, 99.0)))
        im3 = axes[1, 1].pcolormesh(gx, gy, np.clip(extra_i, 0.0, vmax_e), cmap="inferno", vmin=0.0, vmax=vmax_e, shading="auto")
        axes[1, 1].set_title("Instantaneous Eddy Viscosity Ratio $\\mu_t / \\mu$")
    else:
        im3 = axes[1, 1].pcolormesh(gx, gy, np.clip(extra_i, -1.5, 1.1), cmap="viridis", vmin=-1.5, vmax=1.1, shading="auto")
        axes[1, 1].set_title("Instantaneous Pressure Coefficient $C_p$")
    draw_body(axes[1, 1], geom)
    fig.colorbar(im3, ax=axes[1, 1], shrink=0.88)

    for ax in axes.ravel():
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_aspect("equal")
        ax.set_xlabel("$x / L_{\\mathrm{ref}}$")
        ax.set_ylabel("$y / L_{\\mathrm{ref}}$")

    plt.tight_layout()
    fig.savefig(out_fields_png)
    plt.close(fig)

    # Animated vorticity GIF (up to 24 frames from the second half of snapshots)
    use_snaps = snap_files[len(snap_files) // 3 :] if len(snap_files) > 12 else snap_files
    if len(use_snaps) > 24:
        idx = np.linspace(0, len(use_snaps) - 1, 24, dtype=int)
        use_snaps = [use_snaps[i] for i in idx]

    frames: list[Image.Image] = []
    for sp in use_snaps:
        _, _, _, _, vort = get_vort_mach_extra(sp)
        fig_g, ax_g = plt.subplots(figsize=(8.0, 4.0), dpi=110)
        im = ax_g.pcolormesh(gx, gy, np.clip(vort, -vlim, vlim), cmap="RdBu_r", vmin=-vlim, vmax=vlim, shading="auto")
        draw_body(ax_g, geom)
        ax_g.set_xlim(xlim)
        ax_g.set_ylim(ylim)
        ax_g.set_aspect("equal")
        ax_g.set_title(f"{title} — {sp.stem}")
        ax_g.set_xlabel("$x / L_{\\mathrm{ref}}$")
        ax_g.set_ylabel("$y / L_{\\mathrm{ref}}$")
        fig_g.colorbar(im, ax=ax_g, shrink=0.85, label="$\\omega_z L / U_\\infty$")
        fig_g.tight_layout()
        fig_g.canvas.draw()
        buf = np.asarray(fig_g.canvas.buffer_rgba())
        frames.append(Image.fromarray(buf).convert("P", palette=Image.Palette.ADAPTIVE))
        plt.close(fig_g)

    if frames:
        frames[0].save(out_gif, save_all=True, append_images=frames[1:], duration=140, loop=0)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case-dir", type=Path, required=True)
    ap.add_argument("--geom", choices=["cylinder", "naca0012"], required=True)
    ap.add_argument("--title", type=str, required=True)
    ap.add_argument("--uinf", type=float, default=69.442638)
    ap.add_argument("--lref", type=float, default=1.0)
    ap.add_argument("--stats-start", type=int, default=300)
    ap.add_argument("--turb", action="store_true")
    ap.add_argument("--ref-st", type=float, nargs=2, default=None)
    ap.add_argument("--out-prefix", type=Path, required=True)
    args = ap.parse_args()

    hist = load_history_csv(args.case_dir / "history.csv")
    metrics = plot_forces_and_fft(
        hist, args.title, args.uinf, args.lref, args.stats_start,
        Path(f"{args.out_prefix}_forces_fft.png"),
        tuple(args.ref_st) if args.ref_st else None,
    )
    snaps = [Path(p) for p in sorted(glob.glob(str(args.case_dir / "snap_*.vtu")))]
    mean_vtu = args.case_dir / "mean.vtu"
    xlim = (-2.0, 10.0) if args.geom == "cylinder" else (-1.0, 6.0)
    ylim = (-3.0, 3.0) if args.geom == "cylinder" else (-2.0, 2.5)
    plot_flowfields_and_gif(
        snaps, mean_vtu, args.geom, args.title, args.uinf, args.lref, args.turb,
        Path(f"{args.out_prefix}_fields.png"),
        Path(f"{args.out_prefix}_vorticity.gif"),
        xlim, ylim,
    )
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
