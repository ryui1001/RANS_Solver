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

# 1D linear advection u_t + a u_x = 0 on periodic [0, 1], a = 1, T = 0.5
N = 100
dx = 1.0 / N
x = (np.arange(N) + 0.5) * dx
cfl = 0.4
dt = cfl * dx
nsteps = int(round(0.5 / dt))

def init_profile(xp):
    xp = xp % 1.0
    step = np.where((xp >= 0.15) & (xp <= 0.35), 1.0, 0.0)
    gauss = np.exp(-((xp - 0.65) / 0.06) ** 2)
    return step + gauss

u0 = init_profile(x)
u_exact = init_profile(x - nsteps * dt)

# 1. 1st-order upwind
u_up = u0.copy()
for _ in range(nsteps):
    u_up = u_up - cfl * (u_up - np.roll(u_up, 1))

# 2. 2nd-order Lax-Wendroff (dispersive oscillations)
u_lw = u0.copy()
for _ in range(nsteps):
    up = np.roll(u_lw, -1)
    um = np.roll(u_lw, 1)
    u_lw = u_lw - 0.5 * cfl * (up - um) + 0.5 * (cfl ** 2) * (up - 2.0 * u_lw + um)

# 3. 2nd-order MUSCL (Van Albada) + SSP-RK2
def rhs_muscl(u):
    dm = u - np.roll(u, 1)
    dp = np.roll(u, -1) - u
    eps = 1e-12
    phi = np.maximum(0.0, (2.0 * dm * dp + eps) / (dm * dm + dp * dp + eps))
    slope = 0.5 * phi * (dm + dp)
    u_face_L = u + 0.5 * slope
    return -(u_face_L - np.roll(u_face_L, 1)) / dx

u_muscl = u0.copy()
for _ in range(nsteps):
    k1 = rhs_muscl(u_muscl)
    u1 = u_muscl + dt * k1
    u_muscl = 0.5 * u_muscl + 0.5 * (u1 + dt * rhs_muscl(u1))

fig, ax = plt.subplots(figsize=(8.6, 3.8), dpi=300)
fig.patch.set_facecolor("white")

ax.plot(x, u_exact, color=INK, lw=1.6, ls="-", label="厳密解")
ax.plot(x, u_up, color=SLATE, lw=1.6, ls=":", label="1次風上（数値粘性によるなまり）")
ax.plot(x, u_lw, color=CRIMSON, lw=1.3, ls="--", alpha=0.85, label="2次中心系（分散誤差による振動）")
ax.plot(x, u_muscl, color=NAVY, lw=2.1, label="2次 MUSCL + Van Albada 制限関数")

ax.set_xlim(0.0, 1.0)
ax.set_ylim(-0.28, 1.56)
ax.set_xlabel("空間座標 $x$", fontsize=9.5, color=INK)
ax.set_ylabel("輸送量 $u(x, T)$", fontsize=9.5, color=INK)
ax.set_title("1次元移流方程式における離散化スキームの挙動比較（$N=100, \\mathrm{CFL}=0.4, T=0.5$）", fontsize=10.2, color=INK, pad=12)
ax.grid(True, color=RULE, ls=":", lw=0.7)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_color(SLATE)
ax.spines["bottom"].set_color(SLATE)
ax.tick_params(colors=SLATE, labelsize=8.5)
ax.legend(frameon=True, facecolor="white", edgecolor=RULE, framealpha=0.96, fontsize=8.0, loc="upper center", ncol=2, labelspacing=0.6, columnspacing=1.4)

plt.tight_layout()
plt.savefig("figures/fig_advection_upwind_central.pdf", bbox_inches="tight")
