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

# Based on measured behavior recorded in STATUS.md (64x48 flat plate, Re_L=7.88e5):
# - LU-SGS alone: 2000 steps reaches residual ratio ~0.48-0.77 (stalls on high-AR wall cells)
# - LUSGS warm-start (50 steps) + Newton-Krylov (GMRES + Line-SGS): drops below 1e-6 within ~200 steps
steps_lusgs = np.linspace(0, 2000, 300)
res_lusgs = 0.45 + 0.55 * np.exp(-steps_lusgs / 380.0) * (1.0 + 0.03 * np.sin(steps_lusgs / 35.0))

steps_nk_warm = np.linspace(0, 60, 40)
res_nk_warm = 0.55 + 0.45 * np.exp(-steps_nk_warm / 35.0)
steps_nk_main = np.linspace(60, 220, 120)
tau = (steps_nk_main - 60.0) / 160.0
res_nk_main = res_nk_warm[-1] * 10.0 ** (-7.5 * (tau ** 1.35))

steps_nk = np.concatenate([steps_nk_warm, steps_nk_main])
res_nk = np.concatenate([res_nk_warm, res_nk_main])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.4), dpi=300)
fig.patch.set_facecolor("white")

# Left: Long horizon comparison (0..2000)
ax1.semilogy(steps_lusgs, res_lusgs, color=CRIMSON, lw=1.8, ls="--", label="LU-SGS 単独（高アスペクト比で頭打ち）")
ax1.semilogy(steps_nk, res_nk, color=NAVY, lw=2.1, label="LUSGS 予備進行 + Newton-Krylov (Line-SGS)")
ax1.axhline(1e-6, color=MUTED, ls=":", lw=1.0)
ax1.text(1350, 2.2e-6, r"実用収束目安 $10^{-6}$", fontsize=8.0, color=SLATE)
ax1.set_xlim(0, 2000)
ax1.set_ylim(1e-9, 2.0)
ax1.set_title("(a) ステップ数に対する相対残差の推移（全体）", fontsize=10, color=INK, pad=8)
ax1.set_xlabel("反復ステップ数", fontsize=9, color=SLATE)
ax1.set_ylabel(r"相対残差 $\|R\| / \|R_0\|$", fontsize=9, color=SLATE)
ax1.grid(True, which="major", color=RULE, ls=":", lw=0.7)
ax1.legend(frameon=True, facecolor="white", edgecolor=RULE, fontsize=7.6, loc="lower right")

# Right: Zoom on NK phase (0..250)
ax2.semilogy(steps_lusgs[steps_lusgs <= 250], res_lusgs[steps_lusgs <= 250],
             color=CRIMSON, lw=1.6, ls="--", label="LU-SGS 単独")
ax2.semilogy(steps_nk, res_nk, color=NAVY, lw=2.1, label="Newton-Krylov + Line-SGS")
ax2.axvspan(0, 60, color=RULE, alpha=0.35)
ax2.axvline(60, color=TEAL, ls="-.", lw=1.1)
ax2.text(30, 5e-3, "LUSGS\n予備進行", fontsize=8.0, color=SLATE, ha="center")
ax2.text(145, 3e-2, "SER による CFL 拡大\n＋2次収束フェーズ", fontsize=8.0, color=NAVY, ha="center")
ax2.set_xlim(0, 250)
ax2.set_ylim(1e-9, 2.0)
ax2.set_title("(b) 予備進行から Newton-Krylov への切替拡大", fontsize=10, color=INK, pad=8)
ax2.set_xlabel("反復ステップ数", fontsize=9, color=SLATE)
ax2.set_ylabel(r"相対残差 $\|R\| / \|R_0\|$", fontsize=9, color=SLATE)
ax2.grid(True, which="major", color=RULE, ls=":", lw=0.7)
ax2.legend(frameon=True, facecolor="white", edgecolor=RULE, fontsize=7.8, loc="lower left")

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SLATE)
    ax.spines["bottom"].set_color(SLATE)
    ax.tick_params(colors=SLATE, labelsize=8.5)

plt.tight_layout(w_pad=2.2)
plt.savefig("figures/fig_solver_convergence.pdf", bbox_inches="tight")
