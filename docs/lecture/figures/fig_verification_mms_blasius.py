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

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8), dpi=300)
fig.patch.set_facecolor("white")

h_mms = np.array([1.0 / 32.0, 1.0 / 64.0, 1.0 / 128.0])
err_sa_mms = np.array([9.2180841e-07, 2.2920102e-07, 5.7553736e-08])
ref2 = err_sa_mms[0] * (h_mms / h_mms[0]) ** 2
ref1 = err_sa_mms[0] * (h_mms / h_mms[0]) ** 1

ax1.loglog(h_mms, err_sa_mms, "o-", color=NAVY, lw=2.0, ms=6,
           label=r"SA 輸送 MMS 実測 ($p_{\mathrm{obs}} = 2.001$)")
ax1.loglog(h_mms, ref2, "--", color=SLATE, lw=1.3, label=r"理論 2 次精度 $O(h^2)$")
ax1.loglog(h_mms, ref1, ":", color=MUTED, lw=1.2, label=r"参考 1 次精度 $O(h)$")
offsets = [(-26, -13), (-26, -13), (-28, -13)]
for h, e, lbl, off in zip(h_mms, err_sa_mms, ["$32^2$", "$64^2$", "$128^2$"], offsets):
    ax1.annotate(lbl, (h, e), textcoords="offset points", xytext=off, fontsize=8.2, color=INK,
                 bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.9))
ax1.set_xlim(1.0 / 22.0, 1.0 / 165.0)
ax1.set_ylim(2.0e-8, 3.2e-6)
ax1.set_title("(a) 固定速度場 SA 輸送 MMS の格子収束", fontsize=10, color=INK, pad=12)
ax1.set_xlabel("代表格子幅 $h = 1/N$", fontsize=9, color=SLATE)
ax1.set_ylabel(r"$L_2$ 誤差 $\| \tilde{\nu}_h - \tilde{\nu}_{\mathrm{exact}} \|_2$", fontsize=9, color=SLATE)
ax1.grid(True, which="major", color=RULE, ls=":", lw=0.7)
ax1.legend(frameon=True, facecolor="white", edgecolor=RULE, framealpha=0.96, fontsize=7.4, loc="lower left", labelspacing=0.6)

labels = [
    "Blasius $u$\n(S5)",
    "Blasius $C_f$\n(S5)",
    "SA連成 $v$\n(S6-MMS)",
    "SA連成 $\\tilde{\\nu}$\n(S6-MMS)",
    "SST連成 $k$\n(S6-MMS)",
    "SST連成 $\\omega$\n(S6-MMS)",
]
orders = [1.964, 1.845, 2.020, 1.976, 2.018, 1.984]
colors = [SLATE, SLATE, NAVY, NAVY, TEAL, TEAL]

x = np.arange(len(labels))
bars = ax2.bar(x, orders, width=0.56, color=colors, alpha=0.88, edgecolor=INK, lw=0.6)
ax2.axhline(2.0, color=CRIMSON, ls="--", lw=1.3, label="理論 2 次精度 ($p = 2.0$)")
ax2.axhspan(1.95, 2.05, color=CRIMSON, alpha=0.09, label="MMS 厳格許容帯 ($2.0 \\pm 0.05$)")
for bar, val in zip(bars, orders):
    ax2.text(
        bar.get_x() + bar.get_width() / 2.0,
        val + 0.09,
        f"{val:.3f}",
        ha="center",
        va="bottom",
        fontsize=7.6,
        color=INK,
        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88),
    )

ax2.set_xticks(x)
ax2.set_xticklabels(labels, fontsize=7.2, color=SLATE, linespacing=1.35)
ax2.set_ylim(0.0, 2.95)
ax2.set_title("(b) S5・S6 検証における実測空間収束次数 $p_{\\mathrm{obs}}$", fontsize=10, color=INK, pad=12)
ax2.set_ylabel("実測収束次数 $p_{\\mathrm{obs}}$", fontsize=9, color=SLATE)
ax2.grid(True, axis="y", color=RULE, ls=":", lw=0.7)
ax2.legend(frameon=True, facecolor="white", edgecolor=RULE, framealpha=0.96, fontsize=7.3, loc="upper center", ncol=2, labelspacing=0.55, columnspacing=1.0)

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SLATE)
    ax.spines["bottom"].set_color(SLATE)
    ax.tick_params(colors=SLATE, labelsize=8.5)

plt.tight_layout(w_pad=2.4)
plt.savefig("figures/fig_verification_mms_blasius.pdf", bbox_inches="tight")
