#!/usr/bin/env python3
"""SA 輸送 MMS の収束・クリップ診断プロットを mms_sa.json から作る。"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("json_path", type=Path)
    parser.add_argument("--out", type=Path, default=Path("results/S6/sa_mms_convergence.png"))
    args = parser.parse_args()

    data = json.loads(args.json_path.read_text(encoding="utf-8"))
    nu = data["nu_hat"]
    levels = data["levels"]
    grids = data["grids"]

    print(f"[{data['stage']}] grids={grids}")
    for lev in levels:
        print(
            f"  N={lev['n']}: steps={lev['steps']} drop={lev['drop_digits']:.2f} "
            f"E_L2={lev['E_L2']:.4e} E_Linf={lev['E_Linf']:.4e} "
            f"clip_total={lev['clip_cells_total']} clip_steps={lev['clip_steps']}"
        )
    print(f"  p_obs(L2)={nu['p_obs_L2']:.4f}  p_obs(Linf)={nu['p_obs_Linf']:.4f}")
    print(f"  pairs(L2)={nu['p_obs_pairs_L2']}  pairs(Linf)={nu['p_obs_pairs_Linf']}")

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib が無いためプロットを生成せず、要約のみ出力する。")
        return 0

    fig, (ax_err, ax_clip) = plt.subplots(1, 2, figsize=(11, 4))
    ax_err.loglog(grids, nu["E_L2"], "o-", label=f"E_L2 (p={nu['p_obs_L2']:.3f})")
    ax_err.loglog(grids, nu["E_Linf"], "s-", label=f"E_Linf (p={nu['p_obs_Linf']:.3f})")
    e0 = nu["E_L2"][0]
    for order, style in ((1, ":"), (2, "--")):
        ax_err.loglog(
            grids,
            [e0 * (grids[0] / n) ** order for n in grids],
            style,
            color="gray",
            label=f"slope {order}",
        )
    ax_err.set_xlabel("N (cells per side)")
    ax_err.set_ylabel("nu_hat error")
    ax_err.set_title("SA transport MMS: spatial convergence")
    ax_err.grid(True, which="both", ls=":")
    ax_err.legend(fontsize="small")

    x = range(len(grids))
    ax_clip.bar([i - 0.2 for i in x], [lev["clip_cells_total"] for lev in levels],
                width=0.4, label="clip_cells_total")
    ax_clip.bar([i + 0.2 for i in x], [lev["clip_steps"] for lev in levels],
                width=0.4, label="clip_steps")
    ax_clip.set_xticks(list(x), [str(n) for n in grids])
    ax_clip.set_xlabel("N (cells per side)")
    ax_clip.set_ylabel("count")
    ax_clip.set_title("Clip activation counters")
    ax_clip.grid(True, axis="y", ls=":")
    ax_clip.legend(fontsize="small")

    fig.tight_layout()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=150)
    print(f"plot: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
