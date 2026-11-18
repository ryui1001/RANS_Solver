#!/usr/bin/env python3
"""Self-tests and CLI runner for independent S5 phase-1 equivalence checks.

All CLI invocations must run inside the approved sandbox, for example:

    python3 /tmp/opencode/s5-phase1/run-sandbox.py \\
      python3 -B /work/programs/tests/s5/test_phase1_equivalence.py \\
      --capture-reference --baseline /build/phase1-baseline-cli \\
      --out-dir /build/phase1-reference
"""

import argparse
import sys
import unittest

from s5_phase1_equivalence import (
    SCENARIOS,
    _reject_duplicate_keys,
    _redact_walltime_values,
    _validate_output,
    capture_reference,
    compare_candidate,
    compare_payloads,
)


class PayloadComparatorTests(unittest.TestCase):
    @staticmethod
    def _newton_payload(steps=2, aborted=False):
        return {
            "grids": [{
                "nx": 64,
                "ny": 48,
                "solver": "newton_kgmres",
                "steps": steps,
                "aborted": aborted,
            }],
            "reference": {"available": False},
        }

    def test_numerical_payload_difference_is_rejected(self):
        differences = compare_payloads(
            {"residual": 1.0}, {"residual": 1.000000000001}
        )
        self.assertTrue(differences)

    def test_missing_field_is_rejected(self):
        differences = compare_payloads(
            {"steps": 3, "residual": 0.25}, {"steps": 3}
        )
        self.assertTrue(differences)

    def test_step_count_difference_is_rejected(self):
        differences = compare_payloads({"steps": 3}, {"steps": 4})
        self.assertTrue(differences)

    def test_convergence_and_abort_changes_are_rejected(self):
        reference = {"converged": False, "aborted": False, "steps": 3}
        for field, altered in (("converged", True), ("aborted", True)):
            with self.subTest(field=field):
                candidate = dict(reference)
                candidate[field] = altered
                self.assertTrue(compare_payloads(reference, candidate))

    def test_boolean_is_not_equivalent_to_numeric_one(self):
        self.assertTrue(compare_payloads({"converged": True}, {"converged": 1}))

    def test_duplicate_json_fields_are_unambiguous(self):
        self.assertEqual(
            _reject_duplicate_keys([("pass", True), ("pass", True)]),
            {"pass": True},
        )
        with self.assertRaises(ValueError):
            _reject_duplicate_keys([("pass", True), ("pass", False)])

    def test_only_walltime_values_are_ignored(self):
        reference = {
            "grid": {"steps": 3, "walltime": 0.5, "residual": 0.25}
        }
        candidate = {
            "grid": {"steps": 3, "walltime": 900.0, "residual": 0.25}
        }
        self.assertEqual(compare_payloads(reference, candidate), [])
        self.assertTrue(compare_payloads(
            {"walltime": 0.5}, {"elapsed": 0.5}
        ))

    def test_captured_payload_discards_walltime_values(self):
        payload = {"walltime": 1.25, "nested": [{"walltime": 8.0, "steps": 3}]}
        _redact_walltime_values(payload)
        self.assertEqual(payload, {
            "walltime": None, "nested": [{"walltime": None, "steps": 3}]
        })

    def test_newton_scenarios_accept_two_nonaborted_steps(self):
        for mode in range(7):
            with self.subTest(mode=mode):
                _validate_output(
                    f"blasius_newton_mode_{mode}", self._newton_payload()
                )

    def test_newton_scenarios_reject_fewer_than_two_steps(self):
        for mode in range(7):
            with self.subTest(mode=mode):
                with self.assertRaisesRegex(ValueError, "at least two Newton steps"):
                    _validate_output(
                        f"blasius_newton_mode_{mode}",
                        self._newton_payload(steps=1),
                    )

    def test_newton_scenarios_reject_abort(self):
        for mode in range(7):
            with self.subTest(mode=mode):
                with self.assertRaisesRegex(ValueError, "aborted"):
                    _validate_output(
                        f"blasius_newton_mode_{mode}",
                        self._newton_payload(aborted=True),
                    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--self-test", action="store_true")
    action.add_argument("--capture-reference", action="store_true")
    action.add_argument("--compare", action="store_true")
    parser.add_argument("--baseline", help="retained old CLI executable")
    parser.add_argument("--candidate", help="new CLI executable")
    parser.add_argument("--reference-dir", help="captured baseline artifact directory")
    parser.add_argument("--out-dir", help="new, dedicated artifact output directory")
    args = parser.parse_args(argv)

    if args.self_test:
        result = unittest.main(argv=[sys.argv[0]], exit=False)
        return 0 if result.result.wasSuccessful() else 1

    if not args.out_dir:
        parser.error("--out-dir is required for CLI runs")
    if args.capture_reference:
        if not args.baseline or args.candidate or args.reference_dir:
            parser.error("--capture-reference requires --baseline only")
        capture_reference(args.baseline, args.out_dir)
        print(f"Reference artifacts: {args.out_dir}")
        return 0

    if not args.candidate or not args.reference_dir or args.baseline:
        parser.error("--compare requires --candidate and --reference-dir only")
    failures = compare_candidate(args.candidate, args.reference_dir, args.out_dir)
    if failures:
        print(f"FAIL: {len(failures)} of {len(SCENARIOS)} scenarios differ")
        return 1
    print(f"PASS: all {len(SCENARIOS)} S5 CLI scenarios match")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
