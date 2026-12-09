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

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.4), dpi=300)
fig.patch.set_facecolor("white")

# Left: SA damping functions f_v1(chi) and f_v2(chi)
chi = np.logspace(-2, 3, 400)
cv1 = 7.1
fv1 = 1.0 / (1.0 + (cv1 / chi) ** 3)
fv2 = 1.0 - chi / (1.0 + chi * fv1)

ax1.plot(chi, fv1, color=NAVY, lw=2.0, label=r"$f_{v1}(\chi) = \frac{\chi^3}{\chi^3 + c_{v1}^3}$")
ax1.plot(chi, fv2, color=CRIMSON, lw=1.8, ls="--", label=r"$f_{v2}(\chi) = 1 - \frac{\chi}{1 + \chi f_{v1}}$")
ax1.axvline(cv1, color=MUTED, ls=":", lw=1.0)
ax1.text(cv1 * 1.15, 0.12, r"$\chi = c_{v1} = 7.1$", fontsize=8.2, color=SLATE)
ax1.axhline(0.0, color=RULE, lw=0.8)
ax1.set_xscale("log")
ax1.set_xlim(0.01, 1000)
ax1.set_ylim(-0.35, 1.12)
ax1.set_title("(a) SA モデルの壁面減衰関数", fontsize=10, color=INK, pad=8)
ax1.set_xlabel(r"粘性比 $\chi = \tilde{\nu} / \nu$", fontsize=9, color=SLATE)
ax1.set_ylabel("関数値", fontsize=9, color=SLATE)
ax1.grid(True, color=RULE, ls=":", lw=0.7)
ax1.legend(frameon=True, facecolor="white", edgecolor=RULE, fontsize=8.2, loc="center right")

# Right: SST blending functions F1 and F2 across a boundary layer (illustrative y/delta profile)
yd = np.linspace(0.0, 1.4, 400)
# Smooth physical-like transition: F1 switches near y/delta ~ 0.5-0.8, F2 stays ~1 deeper into wake
arg1 = np.clip(1.6 * (0.72 / np.maximum(yd, 1e-3)) ** 1.15 - 0.55, 0.0, 5.0)
F1 = np.tanh(arg1 ** 4)
arg2 = np.clip(1.85 * (0.95 / np.maximum(yd, 1e-3)) ** 1.05 - 0.55, 0.0, 5.0)
F2 = np.tanh(arg2 ** 2)

ax2.plot(yd, F1, color=NAVY, lw=2.0, label=r"$F_1$（$k$-$\omega \leftrightarrow k$-$\varepsilon$ 切替）")
ax2.plot(yd, F2, color=TEAL, lw=1.8, ls="--", label=r"$F_2$（SST 剪断応力リミッタ）")
ax2.axvspan(0.0, 0.45, color=NAVY, alpha=0.07)
ax2.text(0.22, 0.25, "$k$-$\\omega$ 領域\n($F_1 \\approx 1$)", fontsize=8.2, color=NAVY, ha="center")
ax2.text(1.12, 0.25, "$k$-$\\varepsilon$ 領域\n($F_1 \\approx 0$)", fontsize=8.2, color=SLATE, ha="center")
ax2.set_xlim(0.0, 1.4)
ax2.set_ylim(-0.05, 1.12)
ax2.set_title("(b) $k$-$\\omega$ SST のブレンド関数 $F_1, F_2$", fontsize=10, color=INK, pad=8)
ax2.set_xlabel(r"境界層厚さで無次元化した壁距離 $y / \delta$", fontsize=9, color=SLATE)
ax2.set_ylabel("ブレンド重み", fontsize=9, color=SLATE)
ax2.grid(True, color=RULE, ls=":", lw=0.7)
ax2.legend(frameon=True, facecolor="white", edgecolor=RULE, fontsize=8.0, loc="upper right")

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SLATE)
    ax.spines["bottom"].set_color(SLATE)
    ax.tick_params(colors=SLATE, labelsize=8.5)

plt.tight_layout(w_pad=2.2)
plt.savefig("figures/fig_turb_functions.pdf", bbox_inches="tight")
