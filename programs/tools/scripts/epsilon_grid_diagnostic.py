#!/usr/bin/env python3
"""S3-A-04 epsilon-scaling diagnostic across V5 grids.

Runs the S3 harness once per grid in its diagnostic-only mode

    s3_euler_cli verify --eps-grid N --out FILE

and merges the measured ratios into one JSON record together with the exact
command, the requested grid and the SHA256 of the binary that produced it.
Nothing is hand-written: every ratio in the output was parsed from a fresh
harness run in this invocation.

The gate itself is NOT evaluated here and no threshold is applied. The approved
A-04 gate uses the coarsest approved V5 grid (N=64) from the unmodified full
run in results/S3/verify.json; this record exists to show how the two-amplitude
ratio behaves on finer grids, where the physical O(eps^2) floor eventually
dominates the linear truncation error.

Standard library only.
"""
import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

DEFAULT_GRIDS = (32, 64, 128, 256, 2048)
EPS_PAIR = (1e-4, 1e-5)
BAND = (9.5, 10.5)
GATE_GRID = 64


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_one(binary: Path, grid: int, workdir: Path) -> tuple[dict, str]:
    out = workdir / f"eps_grid_{grid}.json"
    cmd = [str(binary), "verify", "--eps-grid", str(grid), "--out", str(out)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise SystemExit(f"grid {grid}: harness exited {proc.returncode}")
    if not out.exists():
        raise SystemExit(f"grid {grid}: harness wrote no output file")
    data = json.loads(out.read_text())
    if data.get("mode") != "epsilon_grid_diagnostic":
        raise SystemExit(f"grid {grid}: unexpected mode {data.get('mode')!r}")
    if int(data.get("eps_grid", -1)) != grid:
        raise SystemExit(
            f"grid {grid}: harness echoed eps_grid={data.get('eps_grid')!r}"
        )
    if list(data.get("eps_pair", [])) != list(EPS_PAIR):
        raise SystemExit(f"grid {grid}: unexpected eps_pair")
    scaling = data.get("epsilon_scaling")
    if not isinstance(scaling, dict):
        raise SystemExit(f"grid {grid}: missing epsilon_scaling")
    for scheme in ("Rusanov", "Roe"):
        entry = scaling.get(scheme)
        if not isinstance(entry, dict):
            raise SystemExit(f"grid {grid}: missing scheme {scheme}")
        for key in ("rho_ratio", "p_ratio", "e_1e4_rho_l2", "e_1e5_rho_l2"):
            if key not in entry:
                raise SystemExit(f"grid {grid}/{scheme}: missing {key}")
    return data, " ".join(cmd)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--binary", required=True, type=Path,
                    help="path to the built s3_euler_cli")
    ap.add_argument("--out", required=True, type=Path,
                    help="destination JSON record")
    ap.add_argument("--grids", nargs="+", type=int, default=list(DEFAULT_GRIDS),
                    help=f"V5 grids to measure (default: {list(DEFAULT_GRIDS)})")
    args = ap.parse_args()

    binary = args.binary.resolve()
    if not binary.is_file():
        raise SystemExit(f"no such binary: {binary}")
    if len(set(args.grids)) != len(args.grids):
        raise SystemExit("duplicate grid requested")

    digest = sha256(binary)
    measurements: dict[str, dict] = {}
    commands: dict[str, str] = {}
    with tempfile.TemporaryDirectory(prefix="s3-eps-grid-") as tmp:
        workdir = Path(tmp)
        for grid in args.grids:
            data, cmd = run_one(binary, int(grid), workdir)
            commands[str(grid)] = cmd
            measurements[str(grid)] = data["epsilon_scaling"]
            print(f"measured N={grid} rho_ratio(Roe)="
                  f"{data['epsilon_scaling']['Roe']['rho_ratio']:.6f}",
                  flush=True)

    record = {
        "description": (
            "S3-A-04 diagnostic: eps scaling at several grids; only the N=64 "
            "coarsest approved V5 grid feeds the gate."
        ),
        "generated_by": "programs/tools/scripts/epsilon_grid_diagnostic.py",
        "binary": {"path": str(binary), "sha256": digest},
        "command": f"{binary} verify --eps-grid <N> --out <FILE>",
        "commands": commands,
        "grids": list(args.grids),
        "gate_grid": GATE_GRID,
        "band": list(BAND),
        "eps_pair": list(EPS_PAIR),
        "T": "default V5 one period",
        "measurements": measurements,
        "notes": [
            "No threshold is applied here; the gate is evaluated from the "
            "unmodified full run in results/S3/verify.json.",
            "N=128 exceeds the approved [9.5, 10.5] band; that is recorded, "
            "not gated.",
            "On fine grids the physical O(eps^2) floor dominates, so the "
            "two-amplitude ratio departs from 10 by design.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
