#!/usr/bin/env python3
"""Blasius 3 格子の収束曲線を実測データ（results/S5/blasius.json）から描く。

実行:
  uv run --with matplotlib --with numpy python figures/fig_blasius_convergence.py
出力:
  figures/fig_blasius_convergence.pdf
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DATA_PATH = os.path.join(ROOT, "results", "S5", "blasius.json")
OUT_PATH = os.path.join(HERE, "fig_blasius_convergence.pdf")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "figure.dpi": 110,
})

with open(DATA_PATH) as f:
    d = json.load(f)

grids = d["grids"]
labels = [f"{g['nx']}x{g['ny']}" for g in grids]
h_values = [1.0 / g["nx"] for g in grids]
e_u = [g["e_max_u"] for g in grids]
e_cf = [g["e_max_cf"] for g in grids]
ratio = [g["residual_ratio"] for g in grids]

fig, ax = plt.subplots(figsize=(6.8, 4.6))

ax.loglog(h_values, e_u, "o-", color="#0E3A53", linewidth=2.0, markersize=7,
          label="$e_{max}^{u}$ (velocity)", zorder=4)
ax.loglog(h_values, e_cf, "s--", color="#0C6E8C", linewidth=2.0, markersize=7,
          label="$e_{max}^{cf}$ (skin friction)", zorder=4)

# 各データポイントの注釈（並列配置）
offsets = [(10, 4), (12, -14), (10, -10)]
for i, (h, e) in enumerate(zip(h_values, e_u)):
    ax.annotate(f"{labels[i]}\n{e:.1e}", (h, e),
                textcoords="offset points", xytext=offsets[i],
                fontsize=7.5, color="#0E3A53")

# 2次スロープのガイドライン（e_ref 経由、h < h_ref で減少）
h_ref = h_values[-1]; e_ref = e_u[-1]
guide_h = [h_ref * 0.5, h_ref * 1.6]
guide_e = [e_ref * (h / h_ref) ** 2 for h in guide_h]
ax.loglog(guide_h, guide_e, ":", color="#BFD0D8", linewidth=1.6,
          label="approx. order-2 slope", zorder=1)

ax.set_xlabel("Grid spacing $h$ (relative)")
ax.set_ylabel("Max error vs reference")
ax.set_title("Blasius 2D flat plate: convergence of errors\n"
             "(S5 SlauFlux + Upwind4 + OutflowPressure + Newton–Krylov GMRES)")
ax.grid(True, which="both", linestyle=":", linewidth=0.5, color="#BFD0D8", alpha=0.6)
ax.set_xlim(h_values[0] * 1.12, h_values[-1] * 0.78)
ax.set_ylim(5e-4, 5e-2)
ax.legend(loc="lower right", fontsize=8)

fig.tight_layout()
fig.savefig(OUT_PATH, bbox_inches="tight")
print(f"saved: {OUT_PATH}")
print("residual ratios:", [f"{r:.2e}" for r in ratio])
