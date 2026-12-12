#!/usr/bin/env python3
"""Convert a multi-zone (or single-zone) 3D SU2 ASCII hexahedral mesh to per-zone .rmesh files."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "programs" / "tools"))
from processing.rmesh import RMesh, write_rmesh  # noqa: E402


def hex_signed_vol(coords: list[float], n: list[int]) -> float:
    """Quick signed volume proxy using triple product at vertex 0: (p1-p0)x(p3-p0).(p4-p0)."""
    p0 = coords[3 * n[0] : 3 * n[0] + 3]
    p1 = coords[3 * n[1] : 3 * n[1] + 3]
    p3 = coords[3 * n[3] : 3 * n[3] + 3]
    p4 = coords[3 * n[4] : 3 * n[4] + 3]
    ax, ay, az = p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]
    bx, by, bz = p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]
    cx, cy, cz = p4[0] - p0[0], p4[1] - p0[1], p4[2] - p0[2]
    return (ay * bz - az * by) * cx + (az * bx - ax * bz) * cy + (ax * by - ay * bx) * cz


def parse_su2_multizone(path: Path) -> list[tuple[int, RMesh]]:
    zones: list[tuple[int, RMesh]] = []
    with path.open("r", encoding="utf-8") as f:
        cur_zone = 1
        cur_elems: list[list[int]] = []
        cur_coords: list[float] = []
        cur_patches: list[str] = []
        cur_bfaces: list[tuple[int, int, int, int, int]] = []
        has_data = False

        def flush_zone() -> None:
            nonlocal cur_elems, cur_coords, cur_patches, cur_bfaces, has_data
            if not has_data:
                return
            flipped = 0
            flat_cells: list[int] = []
            for n in cur_elems:
                if hex_signed_vol(cur_coords, n) < 0.0:
                    n = [n[4], n[5], n[6], n[7], n[0], n[1], n[2], n[3]]
                    flipped += 1
                flat_cells.extend(n)
            rm = RMesh(
                coords=cur_coords,
                cells=flat_cells,
                patches=cur_patches,
                bfaces=cur_bfaces,
                source=f"{path.name}:zone{cur_zone}",
            )
            print(
                f"Zone {cur_zone}: nodes={rm.n_nodes} cells={rm.n_cells} "
                f"bfaces={rm.n_bfaces} patches={rm.patches} flipped={flipped}"
            )
            zones.append((cur_zone, rm))
            cur_elems = []
            cur_coords = []
            cur_patches = []
            cur_bfaces = []
            has_data = False

        while True:
            line = f.readline()
            if not line:
                break
            s = line.strip()
            if not s or s.startswith("%"):
                continue
            if s.startswith("IZONE="):
                flush_zone()
                cur_zone = int(s.split("=", 1)[1].strip())
            elif s.startswith("NELEM="):
                has_data = True
                ne = int(s.split("=", 1)[1].strip())
                cur_elems = []
                for _ in range(ne):
                    toks = f.readline().split()
                    etype = int(toks[0])
                    if etype != 12:
                        raise ValueError(f"Unsupported SU2 element type {etype} (expected 12=HEX)")
                    cur_elems.append([int(toks[k]) for k in range(1, 9)])
            elif s.startswith("NPOIN="):
                has_data = True
                np_ = int(s.split("=", 1)[1].strip().split()[0])
                cur_coords = []
                for _ in range(np_):
                    toks = f.readline().split()
                    cur_coords.extend((float(toks[0]), float(toks[1]), float(toks[2])))
            elif s.startswith("NMARK="):
                nmark = int(s.split("=", 1)[1].strip())
                for _ in range(nmark):
                    tag_line = ""
                    while not tag_line.startswith("MARKER_TAG="):
                        tag_line = f.readline().strip()
                    tag = tag_line.split("=", 1)[1].strip()
                    el_line = ""
                    while not el_line.startswith("MARKER_ELEMS="):
                        el_line = f.readline().strip()
                    n_be = int(el_line.split("=", 1)[1].strip())
                    pidx = len(cur_patches)
                    cur_patches.append(tag)
                    for _ in range(n_be):
                        toks = f.readline().split()
                        etype = int(toks[0])
                        if etype != 9:
                            raise ValueError(f"Unsupported SU2 bface type {etype} (expected 9=QUAD)")
                        cur_bfaces.append(
                            (pidx, int(toks[1]), int(toks[2]), int(toks[3]), int(toks[4]))
                        )
        flush_zone()
    return zones


def main() -> None:
    ap = argparse.ArgumentParser(description="Convert multi-zone SU2 hex mesh to .rmesh files")
    ap.add_argument("--input", required=True, help="Input .su2 file")
    ap.add_argument("--out-dir", required=True, help="Output directory")
    ap.add_argument("--prefix", default="zone", help="Output filename prefix (default: zone)")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    zones = parse_su2_multizone(Path(args.input))
    for zidx, rm in zones:
        out_path = out_dir / f"{args.prefix}_{zidx}.rmesh"
        write_rmesh(out_path, rm)
        print(f"  wrote {out_path} ({out_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
