#!/usr/bin/env python3
"""Plot Blasius skin-friction and MMS/Euler convergence curves from JSON outputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def summarize(data: dict) -> None:
    stage = data.get("stage", "unknown")
    print(f"[{stage}] keys={sorted(data.keys())}")
    if stage == "Blasius":
        print(
            f"  grid={data['nx']}x{data['ny']} steps={data['steps']} "
            f"res: {data['initial_residual_l2']:.4e} -> {data['final_residual_l2']:.4e}"
        )
    elif stage == "S5-MMS":
        for case in ("A01", "A02"):
            c = data[case]
            print(f"  {case}: grids={data['grids']} E={c['E']} p_obs={c['p_obs']:.4f}")
    elif stage == "Euler":
        print(f"  grids={data['grids']} E={data['E']} p_obs={data['p_obs']:.4f}")


def plot_json(data: dict, out_png: Path | None) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; printed summary instead.")
        return

    stage = data.get("stage", "")
    fig, ax = plt.subplots(figsize=(6, 4))
    if stage == "Blasius" and data.get("x_cf"):
        ax.plot(data["x_cf"], data["cf_num"], "o-", label="Solver Cf")
        ax.plot(data["x_cf"], data["cf_blasius"], "--", label="Blasius 0.664/sqrt(Re_x)")
        ax.set_xlabel("x [m]")
        ax.set_ylabel("Cf")
        ax.set_title("Flat-Plate Skin Friction")
    elif stage == "S5-MMS":
        ax.loglog(data["grids"], data["A01"]["E"], "o-", label=f"A01 (p={data['A01']['p_obs']:.2f})")
        ax.loglog(data["grids"], data["A02"]["E"], "s-", label=f"A02 (p={data['A02']['p_obs']:.2f})")
        ax.set_xlabel("N")
        ax.set_ylabel("Residual L2")
        ax.set_title("Navier-Stokes MMS Convergence")
    elif stage == "Euler":
        ax.loglog(data["grids"], data["E"], "o-", label=f"Euler (p={data['p_obs']:.2f})")
        ax.set_xlabel("N")
        ax.set_ylabel("Density L2 Error")
        ax.set_title("Euler Acoustic Wave Convergence")
    ax.grid(True, which="both", ls=":")
    ax.legend()
    fig.tight_layout()
    if out_png is not None:
        fig.savefig(out_png, dpi=150)
    else:
        plt.show()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("json_path", type=Path)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()
    data = json.loads(args.json_path.read_text(encoding="utf-8"))
    summarize(data)
    if args.out is not None:
        plot_json(data, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
