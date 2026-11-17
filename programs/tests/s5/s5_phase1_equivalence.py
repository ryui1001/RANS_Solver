"""Strict JSON comparison and sandboxed old/new CLI scenario definitions.

This module deliberately does not measure or profile elapsed time. The only
payload field omitted from value comparison is the solver-reported
``walltime``; its presence/schema must still match between runs.
"""

import json
import math
import os
from pathlib import Path
import subprocess


FORMAT_VERSION = 1
_ENV_PASSTHROUGH = ("PATH", "HOME", "LC_ALL", "S3_THREADS")


def _newton_scenario(mode):
    return {
        "name": f"blasius_newton_mode_{mode}",
        "args": ["blasius"],
        "env": {
            "S5_BLAS_GRID": "0",
            "S5_BLAS_MAXSTEPS": "2",
            "S5_BLAS_NEWTON": "1",
            "S5_BLAS_WARM": "2",
            "S5_NEWTON_GMRES": "2",
            "S5_NEWTON_GMRES_MAX": "2",
            "S5_NEWTON_PRECOND": str(mode),
        },
    }


SCENARIOS = [
    {"name": "identity", "args": ["identity"], "env": {}},
    {
        "name": "cases",
        "args": ["cases"],
        "env": {"S5_VERIFY_CAP": "3"},
    },
    {"name": "mms", "args": ["mms"], "env": {}},
    {
        "name": "blasius_lusgs",
        "args": ["blasius"],
        "env": {
            "S5_BLAS_GRID": "0",
            "S5_BLAS_MAXSTEPS": "3",
            "S5_BLAS_NEWTON": "0",
        },
    },
] + [_newton_scenario(mode) for mode in range(7)]


def _scenario_manifest():
    return [{
        "name": scenario["name"],
        "args": scenario["args"],
        "env": scenario["env"],
    } for scenario in SCENARIOS]


def _difference(path, message):
    location = ".".join(str(part) for part in path) or "$"
    return f"{location}: {message}"


def compare_payloads(reference, candidate):
    """Return all strict JSON-tree differences except walltime values.

    Numeric JSON values are compared exactly (with bool kept distinct from
    numbers). This is an equivalence check, not an acceptance-tolerance test.
    Dictionary keys, list lengths/order, flags, counts, strings, and nulls are
    all significant. ``walltime`` is ignored only when present in both trees;
    a missing/added ``walltime`` key remains a schema difference.
    """
    differences = []

    def visit(left, right, path):
        if isinstance(left, dict) and isinstance(right, dict):
            left_keys = set(left)
            right_keys = set(right)
            for key in sorted(left_keys - right_keys):
                differences.append(_difference(path + (key,), "field missing from candidate"))
            for key in sorted(right_keys - left_keys):
                differences.append(_difference(path + (key,), "unexpected candidate field"))
            for key in sorted(left_keys & right_keys):
                if key != "walltime":
                    visit(left[key], right[key], path + (key,))
            return

        if isinstance(left, list) and isinstance(right, list):
            if len(left) != len(right):
                differences.append(_difference(
                    path, f"list length {len(right)} != reference {len(left)}"))
            for index, (left_item, right_item) in enumerate(zip(left, right)):
                visit(left_item, right_item, path + (index,))
            return

        if isinstance(left, bool) or isinstance(right, bool):
            if type(left) is not type(right) or left != right:
                differences.append(_difference(path, f"{right!r} != reference {left!r}"))
            return

        numeric_left = isinstance(left, (int, float))
        numeric_right = isinstance(right, (int, float))
        if numeric_left or numeric_right:
            if not (numeric_left and numeric_right):
                differences.append(_difference(path, f"type {type(right).__name__} != "
                                         f"reference {type(left).__name__}"))
            elif not (math.isfinite(left) and math.isfinite(right)):
                differences.append(_difference(path, "non-finite numeric value"))
            elif left != right:
                differences.append(_difference(path, f"{right!r} != reference {left!r}"))
            return

        if type(left) is not type(right) or left != right:
            differences.append(_difference(path, f"{right!r} != reference {left!r}"))

    visit(reference, candidate, ())
    return differences


def _redact_walltime_values(payload):
    """Retain the walltime schema while discarding its nondeterministic value."""
    if isinstance(payload, dict):
        for key, value in payload.items():
            if key == "walltime":
                payload[key] = None
            else:
                _redact_walltime_values(value)
    elif isinstance(payload, list):
        for value in payload:
            _redact_walltime_values(value)


def _reject_json_constant(value):
    raise ValueError(f"non-standard JSON numeric constant {value}")


def _reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            if result[key] != value:
                raise ValueError(f"conflicting duplicate JSON key {key!r}")
            continue
        result[key] = value
    return result


def _load_json(path):
    with Path(path).open("r", encoding="utf-8") as stream:
        return json.load(stream, parse_constant=_reject_json_constant,
                          object_pairs_hook=_reject_duplicate_keys)


def _validate_output(name, payload):
    """Assert each bounded scenario actually exercised the requested path."""
    if name == "cases":
        expected = {f"S5-C-{number:02d}" for number in (1, 2, 3, 4, 5, 7)}
        actual = set(payload.get("cases", {}))
        if actual != expected:
            raise ValueError(f"cases payload IDs {sorted(actual)} != {sorted(expected)}")
    elif name == "identity":
        identities = payload.get("identities", {})
        conservation = payload.get("conservation", {})
        if len(identities) != 12 or len(conservation) != 6:
            raise ValueError("identity payload is missing identity/conservation entries")
    elif name == "mms":
        mms = payload.get("mms", {})
        if not all(f"S5-A-{number:02d}" in mms for number in range(1, 5)):
            raise ValueError("MMS payload is missing A-01..A-04 entries")
    elif name.startswith("blasius_"):
        grids = payload.get("grids", [])
        if len(grids) != 1 or (grids[0].get("nx"), grids[0].get("ny")) != (64, 48):
            raise ValueError(f"{name} did not run only the bounded 64x48 grid")
        expected_solver = "newton_kgmres" if "_newton_" in name else "implicit_lu_sgs"
        if grids[0].get("solver") != expected_solver:
            raise ValueError(f"{name} solver {grids[0].get('solver')!r} != "
                             f"{expected_solver!r}")
        if name == "blasius_lusgs" and grids[0].get("steps", 0) < 2:
            raise ValueError("LU-SGS bounded run did not execute repeated steps")
        if name.startswith("blasius_newton_mode_"):
            steps = grids[0].get("steps")
            if isinstance(steps, bool) or not isinstance(steps, int) or steps < 2:
                raise ValueError(f"{name} must complete at least two Newton steps")
            if grids[0].get("aborted") is not False:
                raise ValueError(f"{name} Newton solve aborted or lacks aborted=false")
        reference = payload.get("reference", {})
        if reference.get("available") is not False:
            raise ValueError("Blasius reference data unexpectedly visible in sandbox")


def _child_environment(scenario):
    env = {name: os.environ[name] for name in _ENV_PASSTHROUGH
           if name in os.environ}
    env.update(scenario["env"])
    return env


def _run_cli(executable, scenario, output_dir):
    executable = Path(executable)
    if not executable.is_file() or not os.access(executable, os.X_OK):
        raise ValueError(f"CLI is not an executable file: {executable}")

    name = scenario["name"]
    payload_path = output_dir / f"{name}.json"
    stderr_path = output_dir / f"{name}.stderr.log"
    for path in (payload_path, stderr_path):
        if path.exists():
            raise FileExistsError(f"refusing to overwrite artifact: {path}")

    command = [str(executable), *scenario["args"], "--out", str(payload_path)]
    # The bounded Blasius cases intentionally run without a --dataset argument.
    with stderr_path.open("x", encoding="utf-8") as stderr:
        result = subprocess.run(command, env=_child_environment(scenario),
                                stdout=subprocess.DEVNULL, stderr=stderr,
                                check=False)
    if result.returncode != 0:
        tail = stderr_path.read_text(encoding="utf-8", errors="replace")[-4000:]
        raise RuntimeError(f"{name} CLI exited {result.returncode}; stderr tail:\n{tail}")
    if not payload_path.is_file():
        raise RuntimeError(f"{name} CLI succeeded without creating {payload_path}")
    payload = _load_json(payload_path)
    if not isinstance(payload, dict):
        raise ValueError(f"{name} CLI payload is not a JSON object")
    _validate_output(name, payload)
    _redact_walltime_values(payload)
    with payload_path.open("w", encoding="utf-8") as stream:
        json.dump(payload, stream, separators=(",", ":"), sort_keys=True)
        stream.write("\n")
    return payload


def _manifest(executable):
    return {
        "format_version": FORMAT_VERSION,
        "reference_executable": str(Path(executable)),
        "comparison": "exact JSON values; only walltime values omitted",
        "scenarios": _scenario_manifest(),
    }


def capture_reference(executable, output_dir):
    """Run the retained baseline CLI and store non-formal comparison payloads."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=False)
    for scenario in SCENARIOS:
        _run_cli(executable, scenario, output_dir)
        print(f"CAPTURED {scenario['name']}")
    manifest_path = output_dir / "manifest.json"
    with manifest_path.open("x", encoding="utf-8") as stream:
        json.dump(_manifest(executable), stream, indent=2, sort_keys=True)
        stream.write("\n")


def compare_candidate(executable, reference_dir, output_dir):
    """Run a candidate CLI and compare it against a captured static baseline."""
    reference_dir = Path(reference_dir)
    manifest_path = reference_dir / "manifest.json"
    manifest = _load_json(manifest_path)
    expected_manifest = _manifest(manifest.get("reference_executable", ""))
    if manifest != expected_manifest:
        raise ValueError("reference manifest does not match this driver's scenarios")

    output_dir = Path(output_dir)
    if output_dir.resolve() == reference_dir.resolve():
        raise ValueError("candidate output directory must differ from reference directory")
    output_dir.mkdir(parents=True, exist_ok=False)
    failures = []
    for scenario in SCENARIOS:
        candidate = _run_cli(executable, scenario, output_dir)
        reference = _load_json(reference_dir / f"{scenario['name']}.json")
        differences = compare_payloads(reference, candidate)
        if differences:
            failures.append((scenario["name"], differences))
            print(f"FAIL {scenario['name']}: {len(differences)} difference(s)")
            for difference in differences:
                print(f"  {difference}")
        else:
            print(f"PASS {scenario['name']}")
    return failures
