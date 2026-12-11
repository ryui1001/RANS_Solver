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
NAVY_BG = "#F3F6FA"
CRIMSON = "#9B2C2C"

kappa = 0.41
B = 5.0

u_sp = np.linspace(0.05, 24.0, 500)
ku = kappa * u_sp
y_sp = u_sp + np.exp(-kappa * B) * (np.exp(ku) - 1.0 - ku - 0.5 * ku**2 - (1.0 / 6.0) * ku**3)

y_visc = np.logspace(-1, 1.12, 100)
y_log = np.logspace(1.12, 3.3, 200)

fig, ax = plt.subplots(figsize=(7.8, 4.1), dpi=300)
fig.patch.set_facecolor("white")

ax.axvspan(0.1, 1.0, color=NAVY, alpha=0.09, label=r"壁解像第1セル目標 ($y^+ \leq 1$)")
ax.axvspan(5.0, 30.0, color=RULE, alpha=0.35)

ax.plot(y_sp, u_sp, color=NAVY, lw=2.2, label="乱流境界層の速度分布（Spalding 近似）")
ax.plot(y_visc, y_visc, color=INK, lw=1.2, ls="--", label=r"粘性底層：$u^+ = y^+$")
ax.plot(y_log, (1.0 / kappa) * np.log(y_log) + B, color=CRIMSON, lw=1.2, ls="-.", label=r"対数則：$u^+ = (1/\kappa)\ln y^+ + B$")

ax.text(1.9, 25.8, "粘性底層\n($y^+ < 5$)", fontsize=8.2, color=SLATE, ha="center", va="top", linespacing=1.7)
ax.text(12.2, 25.8, "緩衝層\n($5 < y^+ < 30$)", fontsize=8.2, color=SLATE, ha="center", va="top", linespacing=1.7)
ax.text(260.0, 25.8, "対数則領域\n($30 < y^+ < 300$)", fontsize=8.2, color=SLATE, ha="center", va="top", linespacing=1.7)

ax.annotate(
    "第1セル中心\n($y^+ \\leq 0.2\\text{–}1.0$)",
    xy=(0.55, 0.55),
    xytext=(0.45, 13.5),
    fontsize=7.9,
    color=NAVY,
    ha="center",
    linespacing=1.4,
    zorder=10,
    bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=NAVY, lw=0.75, alpha=0.98),
    arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.95),
)

ax.axvline(5.0, color=MUTED, ls=":", lw=0.9)
ax.axvline(30.0, color=MUTED, ls=":", lw=0.9)

ax.set_xscale("log")
ax.set_xlim(0.1, 2000)
ax.set_ylim(0, 28.0)
ax.set_xlabel(r"無次元壁距離 $y^+ = \rho u_\tau d / \mu$", fontsize=9.5, color=INK)
ax.set_ylabel(r"無次元速度 $u^+ = u / u_\tau$", fontsize=9.5, color=INK)
ax.set_title("乱流境界層の壁則構造と壁解像メッシュの要求水準", fontsize=10.5, color=INK, pad=12)
ax.grid(True, which="major", color=RULE, ls=":", lw=0.7)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_color(SLATE)
ax.spines["bottom"].set_color(SLATE)
ax.tick_params(colors=SLATE, labelsize=8.5)
ax.legend(frameon=True, facecolor="white", edgecolor=RULE, framealpha=0.96, fontsize=7.9, loc="lower right", labelspacing=0.6)

plt.tight_layout()
plt.savefig("figures/fig_boundary_layer_wall.pdf", bbox_inches="tight")
