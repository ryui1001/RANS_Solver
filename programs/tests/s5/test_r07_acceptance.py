#!/usr/bin/env python3
"""Regression tests for independent S5-R-07 grid-accounting acceptance."""

from pathlib import Path
import math
import sys
import unittest


sys.path.insert(0, str(Path(__file__).resolve().parent))
import acceptance  # noqa: E402


GRID_SERIES = [(64, 48), (128, 64), (256, 96)]
COMPONENTS = ("d_mass", "d_mom", "d_energy")
COVERAGE_FAILURE = (
    "S5-R-07: per_grid must contain each approved C-06 grid exactly once")


def valid_r07_entry():
    per_grid = [
        {
            "nx": nx,
            "ny": ny,
            "d_mass": mass,
            "d_mom": momentum,
            "d_energy": energy,
            # R-07 is a conservation gate; convergence is checked by C-06b.
            "converged": False,
        }
        for (nx, ny), mass, momentum, energy in zip(
            GRID_SERIES,
            (1e-12, 2e-12, 3e-12),
            (4e-12, 5e-12, 6e-12),
            (7e-13, 8e-13, 9e-13),
        )
    ]
    return {
        # Existing result records may label this with the finest grid even
        # though per_grid contains the full series; coverage comes from data.
        "grid": "256x96",
        "d_mass": 3e-12,
        "d_mom": 6e-12,
        "d_energy": 9e-13,
        "per_grid": per_grid,
    }


def evaluate(entry):
    failures = []
    evidence = {}
    acceptance.evaluate_conservation(entry, "S5-R-07", failures, evidence)
    return failures, evidence


def refresh_aggregates(entry):
    for component in COMPONENTS:
        entry[component] = max(row[component] for row in entry["per_grid"])


class S5R07AcceptanceTests(unittest.TestCase):
    def test_accepts_full_grid_values_without_gating_convergence(self):
        failures, evidence = evaluate(valid_r07_entry())

        self.assertEqual([], failures)
        self.assertEqual(3e-12, evidence["d_mass"])
        self.assertEqual(6e-12, evidence["d_mom"])
        self.assertEqual(9e-13, evidence["d_energy"])

    def test_rejects_single_grid_aggregate_only_false_pass(self):
        entry = valid_r07_entry()
        entry["per_grid"] = [entry["per_grid"][1]]
        entry["d_mass"] = entry["per_grid"][0]["d_mass"]
        entry["d_mom"] = entry["per_grid"][0]["d_mom"]
        entry["d_energy"] = entry["per_grid"][0]["d_energy"]

        failures, _ = evaluate(entry)

        self.assertTrue(failures, "one-grid evidence must not pass R-07")

    def test_rejects_missing_and_duplicate_grid_coverage(self):
        missing = valid_r07_entry()
        missing["per_grid"].pop()
        refresh_aggregates(missing)
        duplicate = valid_r07_entry()
        duplicate["per_grid"][2] = dict(duplicate["per_grid"][1])
        refresh_aggregates(duplicate)

        for malformed in (missing, duplicate):
            with self.subTest(per_grid=malformed["per_grid"]):
                failures, _ = evaluate(malformed)
                self.assertEqual([COVERAGE_FAILURE], failures)

    def test_rejects_grid_dimensions_outside_float_range(self):
        huge_integer = 10 ** 1000
        self.assertIsNone(acceptance.as_num(huge_integer))

        entry = valid_r07_entry()
        entry["per_grid"][0]["nx"] = huge_integer

        failures, _ = evaluate(entry)

        self.assertEqual(
            ["S5-R-07: per_grid[0] has invalid nx/ny", COVERAGE_FAILURE],
            failures,
        )

    def test_rejects_nonfinite_per_grid_measurement(self):
        entry = valid_r07_entry()
        entry["per_grid"][1]["d_energy"] = float("nan")

        failures, _ = evaluate(entry)

        self.assertTrue(any("d_energy" in failure for failure in failures))

    def test_rejects_understated_aggregate_even_when_grid_values_pass(self):
        entry = valid_r07_entry()
        entry["d_mass"] = math.nextafter(entry["d_mass"], 0.0)

        failures, _ = evaluate(entry)

        self.assertTrue(any("d_mass" in failure for failure in failures))

    def test_recomputes_threshold_from_each_grid_not_aggregate(self):
        entry = valid_r07_entry()
        entry["per_grid"][1]["d_mom"] = 2e-10
        entry["d_mom"] = 6e-12

        failures, _ = evaluate(entry)

        self.assertTrue(
            any("d_mom" in failure and ">" in failure for failure in failures),
            "the per-grid maximum above 1e-10 must fail R-07",
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
