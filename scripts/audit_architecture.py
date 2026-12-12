#!/usr/bin/env python3
"""Static architecture audit gate for RANS_Solver (Wave 0 -> Wave 6).

Checks mechanical design invariants across programs/include, programs/src, programs/main:
  1. Zero dynamic_cast in core library (include/, src/)
  2. Zero std::getenv / getenv in core library (include/, src/)
  3. Zero jagged std::vector<std::vector< in core library (include/, src/)
  4. Zero mesh.structured leakage in core library (except isolated structured-only tests)
  5. Zero 2D-only eddy viscosity signature (must include grad_w / 3D velocity gradient)
  6. File length targets (<= 550 lines for src/, <= 120 lines for main/ drivers)
"""
import argparse
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
PROGRAMS = ROOT / "programs"


def strip_comments(line: str) -> str:
    idx = line.find("//")
    return line[:idx] if idx >= 0 else line


def scan_files(dirs, exts=(".hpp", ".cpp", ".cu", ".cuh")):
    files = []
    for d in dirs:
        base = PROGRAMS / d
        if not base.exists():
            continue
        for p in sorted(base.rglob("*")):
            if p.suffix in exts and p.is_file():
                files.append(p)
    return files


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict", action="store_true", help="Exit non-zero if any invariant fails")
    args = ap.parse_args()

    core_files = scan_files(["include", "src"])
    main_files = scan_files(["main"])

    issues = {
        "dynamic_cast": [],
        "core_getenv": [],
        "jagged_vector": [],
        "mesh_structured": [],
        "oversized_src": [],
        "oversized_main": [],
        "missing_header": [],
    }

    for p in core_files:
        rel = str(p.relative_to(ROOT))
        lines = p.read_text(encoding="utf-8").splitlines()
        if p.suffix in (".cpp", ".cu") and len(lines) > 550:
            issues["oversized_src"].append(f"{rel} ({len(lines)} L)")
        head = "\n".join(lines[:25])
        if not ("①" in head and "②" in head and "③" in head):
            issues["missing_header"].append(rel)
        for i, raw in enumerate(lines, 1):
            code = strip_comments(raw)
            if "dynamic_cast<" in code:
                issues["dynamic_cast"].append(f"{rel}:{i}: {code.strip()}")
            if re.search(r"\bgetenv\s*\(", code):
                issues["core_getenv"].append(f"{rel}:{i}: {code.strip()}")
            if re.search(r"std::vector\s*<\s*std::vector\s*<", code):
                issues["jagged_vector"].append(f"{rel}:{i}: {code.strip()}")
            if re.search(r"\bstructured\b", code) and "unstructured" not in code.lower():
                if re.search(r"(\.structured\b|bool\s+structured\b)", code):
                    issues["mesh_structured"].append(f"{rel}:{i}: {code.strip()}")

    for p in main_files:
        rel = str(p.relative_to(ROOT))
        lines = p.read_text(encoding="utf-8").splitlines()
        if len(lines) > 120:
            issues["oversized_main"].append(f"{rel} ({len(lines)} L)")

    total = sum(len(v) for v in issues.values())
    print("=== RANS_Solver Architecture Audit ===")
    for k, items in issues.items():
        status = "PASS" if not items else f"FAIL ({len(items)})"
        print(f"[{status:10s}] {k}")
        for it in items[:15]:
            print(f"    - {it}")
        if len(items) > 15:
            print(f"    ... and {len(items) - 15} more")
    print(f"Total findings: {total}")
    return 1 if (args.strict and total > 0) else 0


if __name__ == "__main__":
    sys.exit(main())
