import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "IPAexGothic", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False

INK = "#1A1D21"
SLATE = "#4A5568"
RULE = "#CBD5E0"
NAVY = "#1E3A5F"
CRIMSON = "#9B2C2C"
TEAL = "#2C7A7B"

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.7), dpi=300)
fig.patch.set_facecolor("white")

m = np.linspace(-1.6, 1.6, 400)
beta_p = np.where(m >= 1.0, 1.0, np.where(m <= -1.0, 0.0, 0.25 * (2.0 - m) * (m + 1.0) ** 2))
beta_m = np.where(m >= 1.0, 0.0, np.where(m <= -1.0, 1.0, 0.25 * (2.0 + m) * (m - 1.0) ** 2))
m_abs = np.minimum(1.0, np.abs(m))
chi = (1.0 - m_abs) ** 2

ax1.plot(m, beta_p, color=NAVY, lw=2.0, label=r"$\beta^+(M)$（左重み）")
ax1.plot(m, beta_m, color=SLATE, lw=1.8, ls="--", label=r"$\beta^-(M)$（右重み）")
ax1.plot(m, chi, color=TEAL, lw=1.8, ls="-.", label=r"$\chi = (1 - \bar{M}_o)^2$")
ax1.axvline(-1.0, color=RULE, ls=":", lw=0.9)
ax1.axvline(1.0, color=RULE, ls=":", lw=0.9)
ax1.set_xlim(-1.6, 1.6)
ax1.set_ylim(-0.08, 1.62)
ax1.set_title("(a) SLAU の圧力分割 $\\beta^\\pm$ と散逸関数 $\\chi$", fontsize=10, color=INK, pad=12)
ax1.set_xlabel("界面マッハ数 $M$", fontsize=9, color=SLATE)
ax1.set_ylabel("重み・係数値", fontsize=9, color=SLATE)
ax1.grid(True, color=RULE, ls=":", lw=0.7)
ax1.legend(frameon=True, facecolor="white", edgecolor=RULE, framealpha=0.96, fontsize=7.4, loc="upper center", ncol=2, labelspacing=0.55, columnspacing=1.0)

M = np.logspace(-3, 0, 300)
roe_err = 1.0 / np.maximum(M, 1e-4)
slau_err = 0.5 * M + 0.02 * (M ** 2)

ax2.loglog(M, roe_err, color=CRIMSON, lw=1.9, ls="--", label=r"標準 Roe の圧力散逸比 $\sim O(1/M)$")
ax2.loglog(M, slau_err, color=NAVY, lw=2.1, label=r"SLAU の圧力散逸比 $\sim O(M)$")
ax2.axvspan(1e-3, 0.1, color=NAVY, alpha=0.07)
ax2.text(0.009, 2.6, "低マッハ数領域\n($M < 0.1$)", fontsize=7.9, color=NAVY, ha="center", linespacing=1.65,
         bbox=dict(boxstyle="round,pad=0.45", fc="white", ec=NAVY, lw=0.6, alpha=0.98))
ax2.set_xlim(1e-3, 1.0)
ax2.set_ylim(1e-4, 5e3)
ax2.set_title("(b) 低マッハ数極限での数値散逸スケーリング", fontsize=10, color=INK, pad=12)
ax2.set_xlabel("代表マッハ数 $M$", fontsize=9, color=SLATE)
ax2.set_ylabel("相対数値散逸スケール（模式）", fontsize=9, color=SLATE)
ax2.grid(True, which="major", color=RULE, ls=":", lw=0.7)
ax2.legend(frameon=True, facecolor="white", edgecolor=RULE, framealpha=0.96, fontsize=7.5, loc="lower right", labelspacing=0.6)

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SLATE)
    ax.spines["bottom"].set_color(SLATE)
    ax.tick_params(colors=SLATE, labelsize=8.5)

plt.tight_layout(w_pad=2.4)
plt.savefig("figures/fig_slau_lowmach.pdf", bbox_inches="tight")
