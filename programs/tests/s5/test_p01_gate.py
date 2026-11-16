import importlib.util
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

SOURCE = Path(os.environ.get(
    'S5_ACCEPTANCE_SOURCE', Path(__file__).with_name('acceptance.py')))
REQUIRED = (
    's5_kernel_tests', 's5_mesh_tests', 's5_operator_tests',
    's5_identity_cli', 's5_mms_cli', 's5_cases_cli', 's5_blasius_cli',
)
spec = importlib.util.spec_from_file_location('acceptance_under_test', SOURCE)
acceptance = importlib.util.module_from_spec(spec)
spec.loader.exec_module(acceptance)


def ctest_file(names, skip_name=None, dual_label_name=None):
    lines = []
    for name in names:
        if name == skip_name:
            lines.append(f'add_test({name} "/usr/bin/echo" "SKIP_ME")')
            lines.append(f'set_tests_properties({name} PROPERTIES LABELS "s5" SKIP_REGULAR_EXPRESSION "SKIP_ME")')
        elif name == dual_label_name:
            lines.append(f'add_test({name} "/usr/bin/true")')
            lines.append(f'set_tests_properties({name} PROPERTIES LABELS "s5;measure5")')
        else:
            lines.append(f'add_test({name} "/usr/bin/true")')
            lines.append(f'set_tests_properties({name} PROPERTIES LABELS "s5")')
    return '\n'.join(lines) + ('\n' if lines else '')


def run_gate(names, skip_name=None, dual_label_name=None):
    with TemporaryDirectory(prefix='s5-p01-regression-') as tmp:
        root = Path(tmp)
        build = root / 'build'
        build.mkdir()
        (build / 'CTestTestfile.cmake').write_text(
            ctest_file(names, skip_name, dual_label_name))
        return acceptance.eval_process_gate('S5-P-01', root, {})


class P01CoverageTests(unittest.TestCase):
    def test_empty_ctest_registration_fails(self):
        failures, evidence = run_gate(())
        self.assertTrue(failures, f'empty registration passed: {evidence}')
        self.assertEqual(evidence.get('s5_label_tests'), 0)

    def test_partial_s5_registration_fails(self):
        names = REQUIRED[:-1]
        failures, evidence = run_gate(names)
        self.assertTrue(failures, f'missing s5_blasius_cli passed: {evidence}')
        self.assertEqual(evidence.get('s5_label_tests'), len(names))

    def test_all_required_s5_tests_pass(self):
        failures, evidence = run_gate(REQUIRED)
        self.assertEqual(failures, [])
        self.assertEqual(evidence.get('s5_label_tests'), len(REQUIRED))
        self.assertEqual(evidence.get('ctest_s5_exit'), 0)

    def test_skipped_required_s5_test_fails(self):
        failures, evidence = run_gate(REQUIRED, 's5_blasius_cli')
        self.assertTrue(failures, f'skipped test passed: {evidence}')

    def test_dual_labeled_s5_measurement_test_is_allowed(self):
        names = REQUIRED + ('s5_blasius_full_measurement',)
        failures, evidence = run_gate(
            names, dual_label_name='s5_blasius_full_measurement')
        self.assertEqual(failures, [])
        self.assertIn('s5_blasius_full_measurement',
                      evidence.get('s5_label_test_names', []))

    def test_unstarted_additional_registered_s5_test_fails(self):
        extra = 's5_future_test'
        s5_names = REQUIRED + (extra,)
        listing = ''.join(
            f'  Test #{index}: {name}\n'
            for index, name in enumerate(s5_names, start=1))
        started = ''.join(
            f'    Start {index}: {name}\n'
            for index, name in enumerate(REQUIRED, start=1))
        passed = ''.join(
            f'{index}/7 Test #{index}: {name} ........ Passed 0.00 sec\n'
            for index, name in enumerate(REQUIRED, start=1))

        def fake_run_cmd(argv, root, timeout=30):
            if '-N' in argv and 'measure5' in argv:
                return 0, 'No tests were found!!!\n'
            if '-N' in argv and 's5' in argv:
                return 0, listing
            if '-L' in argv and 's5' in argv:
                return 0, started + passed + '100% tests passed\n'
            raise AssertionError(f'unexpected gate command: {argv}')

        with TemporaryDirectory(prefix='s5-p01-unstarted-') as tmp:
            with patch.object(acceptance, 'run_cmd', side_effect=fake_run_cmd):
                failures, evidence = acceptance.eval_process_gate(
                    'S5-P-01', Path(tmp), {})
        self.assertEqual(evidence.get('s5_label_tests'), len(s5_names))
        started_names = evidence.get('ctest_s5_started_names')
        if started_names is not None:
            self.assertEqual(started_names, sorted(REQUIRED))
        self.assertTrue(
            any('registered S5 tests were not executed' in failure
                for failure in failures),
            f'unstarted additional S5 test was not identified: {failures}; '
            f'evidence={evidence}')


if __name__ == '__main__':
    unittest.main(verbosity=2)
