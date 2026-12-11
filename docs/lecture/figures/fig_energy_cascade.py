import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "IPAexGothic", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False

INK = "#1A1D21"
SLATE = "#4A5568"
MUTED = "#718096"
RULE = "#CBD5E0"
NAVY = "#1E3A5F"
CRIMSON = "#9B2C2C"
TEAL = "#2C7A7B"

# Pope-like model energy spectrum E(k)
k = np.logspace(-1, 4.3, 600)
kL = 1.0
k_eta = 800.0
fL = ((k / kL) / np.sqrt((k / kL) ** 2 + 1.5)) ** (5.0 / 3.0 + 2.0)
f_eta = np.exp(-2.1 * ((k / k_eta) ** 1.35))
E = 2.0 * (k ** (-5.0 / 3.0)) * fL * f_eta

fig, ax = plt.subplots(figsize=(8.2, 4.0), dpi=300)
fig.patch.set_facecolor("white")

# Shaded bands for RANS / LES / DNS coverage
ax.axvspan(0.1, 2.2, color=NAVY, alpha=0.07)
ax.axvspan(2.2, 220.0, color=RULE, alpha=0.25)
ax.axvspan(220.0, 2e4, color=CRIMSON, alpha=0.06)

ax.loglog(k, E, color=NAVY, lw=2.3, label=r"乱流エネルギースペクトル $E(\kappa)$")

# -5/3 reference slope in inertial subrange
k_ref = np.logspace(0.8, 2.0, 50)
E_ref = 3.2 * (k_ref ** (-5.0 / 3.0))
ax.loglog(k_ref, E_ref, color=CRIMSON, lw=1.4, ls="--", label=r"Kolmogorov 則 $\propto \kappa^{-5/3}$")

ax.axvline(2.2, color=SLATE, ls=":", lw=0.9)
ax.axvline(220.0, color=SLATE, ls=":", lw=0.9)

ax.text(0.45, 3.5e-7, "エネルギー保有領域\n（大渦 $\\ell_0$：流れに依存）", fontsize=7.8, color=NAVY, ha="center", linespacing=1.7)
ax.text(22.0, 3.5e-7, "慣性小領域\n（エネルギーカスケード）", fontsize=7.8, color=SLATE, ha="center", linespacing=1.7)
ax.text(2400.0, 4.0e-4, "粘性散逸領域\n（最小渦 $\\eta \\sim Re^{-3/4}$）", fontsize=7.8, color=CRIMSON, ha="center", linespacing=1.7)

# Modeling ranges strictly ABOVE the spectrum peak (E_max ~ 0.65)
ax.annotate("", xy=(0.12, 180.0), xytext=(2.0, 180.0),
            arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.3))
ax.text(2.6, 180.0, "RANS（全変動をモデル化）", fontsize=7.8, color=NAVY, ha="left", va="center")

ax.annotate("", xy=(0.12, 24.0), xytext=(45.0, 24.0),
            arrowprops=dict(arrowstyle="<->", color=TEAL, lw=1.3))
ax.text(58.0, 24.0, "LES（大渦のみ解像）", fontsize=7.8, color=TEAL, ha="left", va="center")

ax.annotate("", xy=(0.12, 2.4), xytext=(1600.0, 2.4),
            arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2))
ax.text(320.0, 3.5, "DNS（最小渦まで直接解像：$N \\sim Re^{9/4}$）", fontsize=7.8, color=INK, ha="center", va="bottom")

ax.set_xlim(0.1, 2e4)
ax.set_ylim(1e-7, 750.0)
ax.set_xlabel(r"波数 $\kappa \sim 2\pi / \ell$（右ほど小さい渦）", fontsize=9.5, color=INK)
ax.set_ylabel(r"乱流エネルギースペクトル $E(\kappa)$", fontsize=9.5, color=INK)
ax.set_title("乱流のエネルギーカスケードと RANS / LES / DNS の解像スケール", fontsize=10.5, color=INK, pad=12)
ax.grid(True, which="major", color=RULE, ls=":", lw=0.7)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_color(SLATE)
ax.spines["bottom"].set_color(SLATE)
ax.tick_params(colors=SLATE, labelsize=8.5)
ax.legend(frameon=True, facecolor="white", edgecolor=RULE, framealpha=0.96, fontsize=7.9, loc="upper right", labelspacing=0.6)

plt.tight_layout()
plt.savefig("figures/fig_energy_cascade.pdf", bbox_inches="tight")
