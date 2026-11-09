#!/usr/bin/env python3
"""S1 acceptance fixture tool: byte-level negative cases.

Builds the corrupted-file cases listed in fixtures/negative.json.  Structural cases (invalid
element index, unsupported element type, degenerate geometry, bad boundary-condition range) are
built by the companion tool ``s1_fixture_builder --negative``; this script only does byte-level
operations, because those do not need the CGNS library.

    make_negative.py --reference-dir DIR --case NAME --work DIR [--level 0]
    make_negative.py --reference-dir DIR --all --work DIR [--level 0]
    make_negative.py --list

Every case here is derived from a public TMR file whose SHA256 is frozen in
fixtures/tmr_expected.json.  The reference tree is opened read-only and never written.

Exit codes: 0 ok, 2 usage, 4 environment error (mirrors docs/s1_design.md section 10.3).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys

CASES = {
    # name: (operation, argument, human description)
    "neg_truncated_empty": ("truncate", 0, "zero-length file: the ADF header cannot be read"),
    "neg_truncated_header_only": ("truncate", 50, "50 bytes: partial ADF header"),
    "neg_truncated_midfile": ("truncate", 1000, "1000 bytes: header plus part of one block"),
    "neg_adf_tag_corrupted": ("patch", (64, 0x20), "ADF block byte patched: tag check fires"),
    "neg_extended_extra_bytes": ("extend", 2_000_000, "file padded past the size the ADF header records"),
}


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def reference_name(name: str) -> str:
    """Reference file name; only the public TMR *_vol.cgns files are accepted."""
    if not name.endswith("_vol.cgns") or "/" in name:
        raise ValueError(f"not a TMR volume file name: {name}")
    return name


def reference_file(reference_dir: str, name: str) -> str:
    path = os.path.join(reference_dir, reference_name(name))
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    return path


def build(case: str, reference_dir: str, work: str, source: str) -> dict:
    if case not in CASES:
        raise KeyError(f"unknown byte-level case: {case}")
    op, arg, description = CASES[case]
    src = reference_file(reference_dir, source)
    dst = os.path.join(work, case + ".cgns")
    os.makedirs(work, exist_ok=True)
    shutil.copyfile(src, dst)
    if op == "truncate":
        with open(dst, "r+b") as fh:
            fh.truncate(int(arg))
    elif op == "extend":
        with open(dst, "r+b") as fh:
            fh.truncate(int(arg))  # sparse growth: content of the original header is untouched
    elif op == "patch":
        offset, value = arg
        size = os.path.getsize(dst)
        if offset >= size:
            raise ValueError("patch offset outside the file")
        with open(dst, "r+b") as fh:
            fh.seek(offset)
            fh.write(bytes([value]))
    else:  # pragma: no cover - guarded by CASES
        raise AssertionError(op)
    return {
        "case": case,
        "description": description,
        "source": os.path.basename(src),
        "source_sha256": sha256(src),
        "path": dst,
        "bytes": os.path.getsize(dst),
        "sha256": sha256(dst),
    }


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference-dir", help="TMR root (default $TMR_ROOT)")
    ap.add_argument("--case", help="one case name")
    ap.add_argument("--all", action="store_true", help="build every byte-level case")
    ap.add_argument("--work", default=".", help="output directory (never the reference tree)")
    ap.add_argument("--source", default="grid5x45x21_vol.cgns", help="reference TMR file (default: coarsest hex)")
    ap.add_argument("--list", action="store_true", help="list case names and exit")
    args = ap.parse_args(argv)

    if args.list:
        for k, v in CASES.items():
            print(f"{k}\t{v[0]}({v[1]})\t{v[2]}")
        return 0

    reference = args.reference_dir or os.environ.get("TMR_ROOT", "")
    if not reference or not os.path.isdir(reference):
        print("make_negative: no readable --reference-dir (set TMR_ROOT)", file=sys.stderr)
        return 4
    if os.path.realpath(args.work) == os.path.realpath(reference):
        print("make_negative: refusing to write into the reference tree", file=sys.stderr)
        return 2
    if not args.case and not args.all:
        print("make_negative: give --case NAME or --all", file=sys.stderr)
        return 2

    try:
        names = list(CASES) if args.all else [args.case]
        records = [build(n, reference, args.work, args.source) for n in names]
    except (FileNotFoundError, KeyError, ValueError, OSError) as exc:
        print(f"make_negative: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(records, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
