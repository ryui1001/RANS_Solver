#!/usr/bin/env python3
"""S1 acceptance fixture tool: analytical meshes as plain-text mesh files.

Reads fixtures/analytical.json and writes one ``fixtures/meshes/<id>.msh`` file per fixture that
carries an explicit geometry description, so that the analytical references are also exercised
through the *reader* (tools/build_fixture_cases.cpp turns a .msh file into CGNS/ADF).

Coordinates are copied verbatim from the fixture (exact decimal strings), so the written values
are the binary64 rounding of the intended rationals and never a second rounding of a rounded
value.  Fixtures whose ``kind`` is structural or roundtrip_only describe library behaviour rather
than a mesh and are skipped.

    export_msh.py [--fixtures fixtures/analytical.json] [--out fixtures/meshes]

Exit codes: 0 ok, 2 bad input.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

# element type -> vertices per cell, matching docs/s1_design.md section 5
VERTEX_COUNT = {"HEXA_8": 8, "TETRA_4": 4}


def cell_vertices(cell: list) -> list[tuple]:
    return [tuple(v) for v in cell]


def build_records(fixture: dict) -> tuple[str, list[str], list[list[int]]]:
    """returns (element_type, unique vertex strings, 1-based cell index lists)"""
    element = fixture["element"]
    if element not in VERTEX_COUNT:
        raise ValueError(f"{fixture['id']}: unsupported element type {element}")
    kind = fixture["kind"]
    if kind in ("single_cell_hex", "single_cell_tet"):
        cells = [cell_vertices(fixture["inputs"]["vertices"])]
    elif kind == "shared_face_pair":
        cells = [cell_vertices(c) for c in fixture["inputs"]["cells"]]
    else:
        raise ValueError(f"{fixture['id']}: kind {kind} has no mesh representation")
    for cell in cells:
        if len(cell) != VERTEX_COUNT[element]:
            raise ValueError(f"{fixture['id']}: cell with {len(cell)} vertices, expected {VERTEX_COUNT[element]}")

    order: dict[tuple, int] = {}
    for cell in cells:
        for v in cell:
            order.setdefault(v, len(order) + 1)  # first appearance wins; 1-based CGNS numbering
    vertices = [None] * len(order)
    for v, i in order.items():
        vertices[i - 1] = v
    return element, vertices, [[order[v] for v in cell] for cell in cells]


def write_msh(path: str, fixture: dict, element: str, vertices: list[str], cells: list[list[int]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"# S1 analytical fixture {fixture['id']} ({fixture['kind']})\n")
        fh.write("# coordinates are the exact decimal strings from analytical.json\n")
        fh.write(f"note {fixture['expected'].get('reference', '')}\n")
        fh.write(f"zone {fixture['id']}\n")
        fh.write(f"family {fixture['id']}_family\n")
        fh.write(f"nodes {len(vertices)}\n")
        for i, (x, y, z) in enumerate(vertices, start=1):
            fh.write(f"vertex {i} {x} {y} {z}\n")
        fh.write(f"cells {element} {len(cells)}\n")
        for i, cell in enumerate(cells, start=1):
            fh.write(f"cell {i} {' '.join(str(v) for v in cell)}\n")


def main(argv: list[str]) -> int:
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fixtures", default=os.path.join(here, "..", "fixtures", "analytical.json"))
    ap.add_argument("--out", default=os.path.join(here, "..", "fixtures", "meshes"))
    args = ap.parse_args(argv)

    try:
        with open(args.fixtures, encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, json.JSONDecodeError) as exc:
        print(f"export_msh: {exc}", file=sys.stderr)
        return 2
    os.makedirs(args.out, exist_ok=True)

    written, skipped = [], []
    for fixture in data["fixtures"]:
        try:
            element, vertices, cells = build_records(fixture)
        except ValueError:
            skipped.append(fixture["id"])
            continue
        path = os.path.join(args.out, fixture["id"] + ".msh")
        write_msh(path, fixture, element, vertices, cells)
        written.append(f"{fixture['id']}.msh")
    print(json.dumps({"written": written, "skipped_structural_kinds": skipped}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
