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

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.5), dpi=300)
fig.patch.set_facecolor("white")

# Left: 1D reconstruction on cell centers (step + smooth bump)
xc = np.arange(0, 10) + 0.5
q = np.array([0.2, 0.2, 0.2, 1.0, 1.0, 0.95, 0.72, 0.42, 0.25, 0.22])

# Plot cell boundaries
for xb in range(0, 11):
    ax1.axvline(xb, color=RULE, lw=0.6, ls=":")

# Plot cell averages (1st order)
for i in range(len(xc)):
    ax1.plot([i, i + 1], [q[i], q[i]], color=MUTED, lw=1.4, label="1次風上（セル内一定）" if i == 0 else None)

# Compute central slope & Van Albada limited slope
for i in range(1, len(xc) - 1):
    dm = q[i] - q[i - 1]
    dp = q[i + 1] - q[i]
    slope_unlim = 0.5 * (dm + dp)
    # Van Albada symmetric limiter
    eps = 1e-6
    va = (2.0 * dm * dp + eps) / (dm * dm + dp * dp + eps)
    va = max(0.0, va)
    slope_lim = va * slope_unlim
    ax1.plot([i, i + 1], [q[i] - 0.5 * slope_unlim, q[i] + 0.5 * slope_unlim],
             color=CRIMSON, lw=1.1, ls="--", alpha=0.85,
             label="制限なし MUSCL（不連続で振動）" if i == 1 else None)
    ax1.plot([i, i + 1], [q[i] - 0.5 * slope_lim, q[i] + 0.5 * slope_lim],
             color=NAVY, lw=2.0,
             label="制限付き MUSCL（Van Albada）" if i == 1 else None)

ax1.scatter(xc, q, color=INK, s=18, zorder=5)
ax1.annotate("不連続での\nオーバーシュート", xy=(3.0, 1.22), xytext=(0.45, 1.24),
             fontsize=7.8, color=CRIMSON,
             arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9))
ax1.set_xlim(0, 10)
ax1.set_ylim(-0.05, 1.42)
ax1.set_title("(a) 1次元セル内再構成の比較", fontsize=10, color=INK, pad=8)
ax1.set_xlabel("セル位置 $x / \\Delta x$", fontsize=9, color=SLATE)
ax1.set_ylabel("物理量 $q$", fontsize=9, color=SLATE)
ax1.legend(frameon=True, facecolor="white", edgecolor=RULE, fontsize=7.6, loc="lower left")

# Right: Limiter functions in Sweby diagram
r = np.linspace(0.0, 4.0, 400)
phi_minmod = np.maximum(0.0, np.minimum(1.0, r))
phi_va = (r * r + r) / (r * r + 1.0)
phi_vk = (r * r + 2.0 * r) / (r * r + r + 2.0)  # Venkatakrishnan limit (eta -> 0)
phi_superbee = np.maximum(0.0, np.maximum(np.minimum(2.0 * r, 1.0), np.minimum(r, 2.0)))

# Sweby 2nd-order TVD region
tvd_low = phi_minmod
tvd_high = np.minimum(2.0 * r, 2.0)
ax2.fill_between(r, tvd_low, tvd_high, color=RULE, alpha=0.35, label="Sweby 2次 TVD 領域")

ax2.plot(r, phi_vk, color=NAVY, lw=2.0, label="Venkatakrishnan ($\\eta \\to 0$)")
ax2.plot(r, phi_va, color=TEAL, lw=2.0, ls="-.", label="Van Albada")
ax2.plot(r, phi_minmod, color=SLATE, lw=1.3, ls="--", label="Minmod")
ax2.plot(r, phi_superbee, color=CRIMSON, lw=1.1, ls=":", label="Superbee")

ax2.set_xlim(0.0, 4.0)
ax2.set_ylim(0.0, 2.25)
ax2.set_title("(b) 勾配比 $r$ に対する制限関数 $\\phi(r)$", fontsize=10, color=INK, pad=8)
ax2.set_xlabel("隣接勾配比 $r$", fontsize=9, color=SLATE)
ax2.set_ylabel(r"制限関数 $\phi(r)$", fontsize=9, color=SLATE)
ax2.grid(True, color=RULE, ls=":", lw=0.7)
ax2.legend(frameon=True, facecolor="white", edgecolor=RULE, fontsize=7.8, loc="lower right")

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SLATE)
    ax.spines["bottom"].set_color(SLATE)
    ax.tick_params(colors=SLATE, labelsize=8.5)

plt.tight_layout(w_pad=2.2)
plt.savefig("figures/fig_muscl_limiters.pdf", bbox_inches="tight")
