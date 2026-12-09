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

rng = np.random.default_rng(42)
t = np.linspace(0.0, 10.0, 600)

# Synthetic turbulent signal (multi-frequency + smoothed noise)
raw_noise = rng.normal(0.0, 1.0, len(t))
kernel = np.exp(-0.5 * (np.linspace(-2.5, 2.5, 19)) ** 2)
kernel /= kernel.sum()
fluc_u = (
    0.55 * np.sin(2.3 * t)
    + 0.35 * np.sin(5.7 * t + 0.8)
    + 0.25 * np.cos(11.2 * t - 0.4)
    + 0.75 * np.convolve(raw_noise, kernel, mode="same")
)
fluc_u -= np.mean(fluc_u)
u_mean = 4.0
u_inst = u_mean + fluc_u

# Compressible density correlated with velocity fluctuation
rho_mean = 1.2
fluc_rho = 0.22 * (fluc_u / np.std(fluc_u)) * 0.6 + 0.06 * np.sin(3.4 * t)
fluc_rho -= np.mean(fluc_rho)
rho_inst = rho_mean + fluc_rho
u_favre = np.mean(rho_inst * u_inst) / np.mean(rho_inst)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.3), dpi=300)
fig.patch.set_facecolor("white")

# Left: Reynolds decomposition
ax1.plot(t, u_inst, color=NAVY, lw=1.1, label=r"瞬時速度 $u(t)$")
ax1.axhline(u_mean, color=INK, lw=1.5, ls="--", label=r"時間平均 $\overline{u}$")
ax1.fill_between(t, u_mean, u_inst, color=NAVY, alpha=0.12)
idx = 215
ax1.annotate(
    "",
    xy=(t[idx], u_inst[idx]),
    xytext=(t[idx], u_mean),
    arrowprops=dict(arrowstyle="<->", color=CRIMSON, lw=1.3),
)
ax1.text(
    t[idx] + 0.18,
    0.5 * (u_inst[idx] + u_mean),
    r"$u'(t)$",
    color=CRIMSON,
    fontsize=10,
    va="center",
)
ax1.set_title("(a) Reynolds 分解：$u = \\overline{u} + u'$", fontsize=10, color=INK, pad=8)
ax1.set_xlabel("時間 $t$", fontsize=9, color=SLATE)
ax1.set_ylabel("速度 $u$", fontsize=9, color=SLATE)
ax1.set_ylim(1.8, 6.2)
ax1.grid(True, color=RULE, ls=":", lw=0.7)
ax1.legend(frameon=True, facecolor="white", edgecolor=RULE, fontsize=8.5, loc="upper right")

# Right: Compressible correlation & Favre average
ax2.plot(t, u_inst, color=SLATE, lw=0.9, alpha=0.75, label=r"瞬時速度 $u(t)$")
ax2.axhline(u_mean, color=INK, lw=1.3, ls="--", label=rf"Reynolds 平均 $\overline{{u}} = {u_mean:.2f}$")
ax2.axhline(u_favre, color=TEAL, lw=1.7, ls="-", label=rf"Favre 平均 $\tilde{{u}} = \overline{{\rho u}}/\overline{{\rho}} = {u_favre:.2f}$")
ax2_r = ax2.twinx()
ax2_r.plot(t, rho_inst, color=CRIMSON, lw=0.85, ls="-.", alpha=0.7, label=r"瞬時密度 $\rho(t)$")
ax2_r.set_ylabel(r"密度 $\rho$", fontsize=9, color=CRIMSON)
ax2_r.tick_params(axis="y", colors=CRIMSON, labelsize=8)
ax2_r.spines["right"].set_color(CRIMSON)
ax2_r.spines["top"].set_visible(False)

ax2.set_title("(b) 密度変動がある場合の Reynolds 平均と Favre 平均", fontsize=10, color=INK, pad=8)
ax2.set_xlabel("時間 $t$", fontsize=9, color=SLATE)
ax2.set_ylabel("速度 $u$", fontsize=9, color=SLATE)
ax2.set_ylim(1.8, 6.2)
ax2.grid(True, color=RULE, ls=":", lw=0.7)

lines1, labels1 = ax2.get_legend_handles_labels()
lines2, labels2 = ax2_r.get_legend_handles_labels()
ax2.legend(
    lines1 + lines2,
    labels1 + labels2,
    frameon=True,
    facecolor="white",
    edgecolor=RULE,
    fontsize=7.8,
    loc="upper right",
)

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SLATE)
    ax.spines["bottom"].set_color(SLATE)
    ax.tick_params(colors=SLATE, labelsize=8.5)

plt.tight_layout(w_pad=2.2)
plt.savefig("figures/fig_reynolds_favre.pdf", bbox_inches="tight")
