#!/usr/bin/env python3
"""Integration regression test for Blasius measurement grid labels.

Run with: python3 test_blasius_grid_labels.py EXECUTABLE DATASET_DIR OUTPUT_JSON
"""

import json
import os
import subprocess
import sys

APPROVED_GRID_SERIES = [[64, 48], [128, 64], [256, 96]]


def grid_series(entries):
    return [[entry["nx"], entry["ny"]] for entry in entries]


def run_case(executable, dataset, output, grid_index):
    env = os.environ.copy()
    env["S5_BLAS_MAXSTEPS"] = "1"
    if grid_index is None:
        env.pop("S5_BLAS_GRID", None)
    else:
        env["S5_BLAS_GRID"] = str(grid_index)
    subprocess.run(
        [executable, "blasius", "--dataset", dataset, "--out", output],
        env=env,
        check=True,
        stdout=subprocess.DEVNULL,
        timeout=90,
    )

    with open(output, encoding="utf-8") as stream:
        return json.load(stream)


def verify_result(result):
    selected = result["grids"][-1]
    finest_label = f'{selected["nx"]}x{selected["ny"]}'
    c06 = result["cases"]["S5-C-06"]
    r07 = result["blasius"]["S5-R-07"]
    per_grid = r07["per_grid"]
    expected_r07_label = (
        f'{per_grid[0]["nx"]}x{per_grid[0]["ny"]}'
        if len(per_grid) == 1
        else "all_grids"
    )
    labels = {
        "reference_comparison.grid": result["reference_comparison"]["grid"],
        "S5-C-06d.grid": c06["subcriteria"]["S5-C-06d"]["grid"],
        "S5-C-06e.grid": c06["subcriteria"]["S5-C-06e"]["grid"],
    }
    mismatches = {
        name: label
        for name, label in labels.items()
        if label != finest_label
    }
    if r07["grid"] != expected_r07_label:
        mismatches["S5-R-07.grid"] = r07["grid"]
    if mismatches:
        raise AssertionError(
            f"measurement labels {mismatches}; finest={finest_label}, "
            f"R-07 aggregate scope={expected_r07_label}"
        )

    # These are approved criteria metadata, not measurement labels.
    assert c06["grids"] == [[64, 48], [128, 64], [256, 96]]
    assert c06["subcriteria"]["S5-C-06d"]["thresholds"] == {
        "e_max": 0.02,
        "e_l2": 0.01,
    }
    assert c06["subcriteria"]["S5-C-06e"]["thresholds"] == {
        "e_max": 0.03,
        "e_l2": 0.02,
    }
    assert result["blasius"]["S5-R-07"]["threshold"] == 1e-10

    # R-07 contains component-wise maxima over the reported grid set.
    for aggregate, component in (
        ("d_mass", "d_mass"),
        ("d_mom", "d_mom"),
        ("d_energy", "d_energy"),
    ):
        assert r07[aggregate] == max(g[component] for g in per_grid)
    return finest_label, expected_r07_label


def verify_approved_full_grid_series(result):
    actual_grids = grid_series(result["grids"])
    r07_grids = grid_series(result["blasius"]["S5-R-07"]["per_grid"])
    assert actual_grids == APPROVED_GRID_SERIES, (
        f"actual result grids {actual_grids} != approved "
        f"{APPROVED_GRID_SERIES}"
    )
    assert r07_grids == APPROVED_GRID_SERIES, (
        f"R-07 per_grid {r07_grids} != approved {APPROVED_GRID_SERIES}"
    )


def main():
    if len(sys.argv) != 4:
        raise SystemExit(
            "usage: test_blasius_grid_labels.py EXECUTABLE DATASET_DIR OUTPUT_JSON"
        )
    executable, dataset, output = sys.argv[1:]
    single = run_case(executable, dataset, output, grid_index=1)
    single_finest, single_r07 = verify_result(single)

    full_output = os.path.splitext(output)[0] + "_full.json"
    full = run_case(executable, dataset, full_output, grid_index=None)
    full_finest, full_r07 = verify_result(full)
    verify_approved_full_grid_series(full)
    assert single_finest == "128x64"
    assert single_r07 == "128x64"
    assert full_finest == "256x96"
    assert full_r07 == "all_grids"
    print(
        "PASS: reference/C-06 labels follow the finest grid; R-07 scopes are "
        "128x64 and all_grids; criteria unchanged"
    )


if __name__ == "__main__":
    main()
