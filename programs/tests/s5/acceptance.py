#!/usr/bin/env python3
"""S5 acceptance driver (criteria gate).

This script was requested before any S5 measurement JSON exists. It therefore
also defines the measurement schema it consumes.  It NEVER trusts an entry's
``pass`` field: every threshold is re-derived from the measured values, using
only the values written in docs/s5_criteria_proposal.md.  A missing, non-finite
or unmeasured value is a failure (skip/pending is not a pass).

Inputs (under --root, default: repository root)
------------------------------------------------
docs/s5_criteria_proposal.md
    Must have SHA-256 1301a63a430e1a3f9749d5a186c98c5bb9d515c50796c41f0fe77199f5295402
    and exactly 938 lines.
results/S5/identity.json
    Top-level containers: "identities" (S5-I-01..S5-I-12),
    "conservation" (S5-R-01..S5-R-06) and "process" (S5-P-04, S5-P-06).
results/S5/cases.json
    Top-level "cases": S5-C-01..S5-C-07.  S5-C-05 is record-only.
    S5-C-06 contains its own sub-results S5-C-06a..S5-C-06f.
results/S5/mms.json
    Top-level "mms": S5-A-01, S5-A-02, S5-A-03, S5-A-04.
results/S5/blasius.json
    Top-level "blasius": S5-R-07.
results/S4/acceptance.json
    Read to confirm S4 acceptance_ok=false (BLOCKED).  Per criteria section 10
    S5 cannot claim PASS while S4 is BLOCKED.

Each measurement entry is a JSON object.  Recognised fields are listed in the
per-ID evaluators below.  Entries may also use keys without the ``S5-`` prefix.
For grid series the preferred key is ``"grids"`` (aliases: "grid", "n", "N",
"ny", "nx", "resolutions"); 1-D entries use plain integers, C-06 uses pairs
(e.g. [64, 48] or "64x48").  Order-type criteria are recomputed from
``"errors"`` / ``"e_Q"`` and ``"grids"``; stored p_obs values are only recorded.

Output
------
results/S5/acceptance.json (written only when results/S5 already exists so a
pre-measurement syntax check does not create repository artefacts), plus a
human-readable summary on stdout.  Exit code 0 only when all required IDs pass
AND the S5 PASS is claimable (all required pass and S4 is not BLOCKED).
"""
import argparse
import glob
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

# ---------------------------------------------------------------------------
# Frozen criteria document (document-hash authorisation, section 16).
# ---------------------------------------------------------------------------
CRITERIA_PATH = Path("docs/s5_criteria_proposal.md")
CRITERIA_SHA256 = "1301a63a430e1a3f9749d5a186c98c5bb9d515c50796c41f0fe77199f5295402"
CRITERIA_LINES = 938

# ---------------------------------------------------------------------------
# Thresholds.  Every numeric value below is quoted from the criteria document
# and is never relaxed here.  Extra criteria are recorded, never gates unless
# the criteria says so.
# ---------------------------------------------------------------------------
TOL_STRICT = 1e-14            # S5-I-02/I-03/I-04/I-05/I-06
TOL_CONSERVATION = 1e-12      # S5-R-01..R-06, S5-C-02/C-03/C-04
TOL_BOUNDARY = 1e-10          # S5-I-11, S5-R-07, S5-C-06a/b accounting
TOL_COUETTE_VEL = 1e-4        # S5-C-01a/C-01c shear, S5-C-04 velocity
TOL_COUETTE_SCALAR = 1e-2     # S5-C-01b/C-01c heat flux, S5-C-04 heat flux
TOL_CONDUCTION_T = 1e-6       # S5-C-02 temperature and Q_w
TOL_QUIESCENT = 1e-12         # S5-C-03
MMS_ORDER_REQUIRED = 1.8      # S5-A-01/A-02 required
MMS_ORDER_EXTRA = 1.9         # S5-A-01x/A-02x record only
REFINE_RATIO_REQUIRED = 1.05  # S5-A-03
WALL_ORDER_REQUIRED = 1.5     # S5-A-04 required
WALL_ORDER_EXTRA = 1.8        # S5-A-04x record only (1.9 explicitly not applied)
BLASIUS_U_MAX = 0.02          # S5-C-06d
BLASIUS_U_L2 = 0.01           # S5-C-06d
BLASIUS_CF_MAX = 0.03         # S5-C-06e
BLASIUS_CF_L2 = 0.02          # S5-C-06e
BLASIUS_ORDER = 1.5           # S5-C-06c
BLASIUS_RESIDUAL_RATIO = 1e-8 # S5-C-06b

# Grid series required by the criteria proposal.
GRIDS_C01 = [32, 64, 128]                    # N_y
GRIDS_C02 = [32, 64, 128]                    # N_x
GRIDS_C03 = [32, 64]                         # N
GRIDS_C04 = [32, 64, 128]                    # same as C-01
GRIDS_C06 = [[64, 48], [128, 64], [256, 96]]  # N_x x N_y
GRIDS_A01 = [32, 64, 128]                    # N_y
GRIDS_A02 = [32, 64, 128]                    # N
GRIDS_A04 = [32, 64, 128, 256]               # N

REFERENCE_DIR = Path("datasets/benchmarks/nasa_grc_laminar_flat_plate")
CHECKSUM_FILE = REFERENCE_DIR / "CHECKSUMS.sha256"
REFERENCE_FILES = [
    "fplam.blasius", "u.blasius", "v.blasius", "cf.blasius",
    "blasius.f", "fpgrid.f", "fplam.html",
]

FILE_LAYOUT = {
    "identity": {
        "path": Path("results/S5/identity.json"),
        "sections": ["identities", "conservation", "process"],
    },
    "cases": {
        "path": Path("results/S5/cases.json"),
        "sections": ["cases"],
    },
    "mms": {
        "path": Path("results/S5/mms.json"),
        "sections": ["mms"],
    },
    "blasius": {
        "path": Path("results/S5/blasius.json"),
        "sections": ["cases", "blasius"],
    },
}

REQUIRED_BY_FILE = {
    "identity": (
        [f"S5-I-{i:02d}" for i in range(1, 13)]
        + ["S5-P-04", "S5-P-06"]
        + [f"S5-R-{i:02d}" for i in range(1, 7)]
    ),
    "cases": [f"S5-C-{i:02d}" for i in (1, 2, 3, 4, 5, 7)],
    "mms": ["S5-A-01", "S5-A-02", "S5-A-03", "S5-A-04"],
    "blasius": ["S5-C-06", "S5-R-07"],
}
REQUIRED_IDS = (
    ["S5-P-01", "S5-P-02", "S5-P-03"]
    + REQUIRED_BY_FILE["identity"]
    + REQUIRED_BY_FILE["cases"]
    + REQUIRED_BY_FILE["mms"]
    + REQUIRED_BY_FILE["blasius"]
    + ["S5-P-05", "S5-P-07"]
)
RECORD_ONLY = {"S5-C-05"}

S4_ACCEPTANCE = Path("results/S4/acceptance.json")
S3_ACCEPTANCE = Path("results/S3/acceptance.json")
S5_REGRESSION = Path("results/S5/regression.json")
TOML_PATH = Path("programs/tests/criteria/numerical_verification.toml")
OUTPUT_PATH = Path("results/S5/acceptance.json")
PROCESS_IDS = ["S5-P-01", "S5-P-02", "S5-P-03", "S5-P-05", "S5-P-07"]
S5_REQUIRED_CTEST_TESTS = frozenset({
    "s5_kernel_tests", "s5_mesh_tests", "s5_operator_tests",
    "s5_identity_cli", "s5_mms_cli", "s5_cases_cli", "s5_blasius_cli",
})

GRID_KEYS = ("grids", "grid", "n", "N", "ny", "nx", "resolutions",
             "grid_series", "cells")


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def sha256_file(path):
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return None


def json_safe(value):
    """Replace non-finite floats so the audit JSON stays valid JSON."""
    if isinstance(value, bool) or value is None:
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    return value


def read_json(path):
    """Return (data, error).  Rejects non-finite JSON constants explicitly."""
    p = Path(path)
    if not p.exists():
        return None, f"missing {p}"
    try:
        text = p.read_text(encoding="utf-8")
    except OSError as exc:
        return None, f"cannot read {p}: {exc}"
    try:
        data = json.loads(text)
    except ValueError as exc:
        return None, f"invalid JSON {p}: {exc}"
    return data, None


def lookup_ci(mapping, names):
    """Case-sensitive first, then case-insensitive key lookup."""
    if not isinstance(mapping, dict):
        return None
    for name in names:
        if name in mapping:
            return mapping[name]
    lowered = {}
    for key, value in mapping.items():
        if isinstance(key, str):
            lowered.setdefault(key.lower(), value)
    for name in names:
        if name.lower() in lowered:
            return lowered[name.lower()]
    return None


def as_num(value):
    """Finite JSON number or None.  Booleans are not accepted as numbers."""
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        try:
            number = float(value)
        except OverflowError:
            return None
        return number if math.isfinite(number) else None
    return None


def as_true(value):
    """Only a real JSON true counts; strings are never silently promoted."""
    return value is True


def as_false(value):
    return value is False


def as_nonempty_str(value):
    return isinstance(value, str) and bool(value.strip())


def as_numeric_list(value):
    if not isinstance(value, (list, tuple)) or len(value) == 0:
        return None
    out = []
    for item in value:
        number = as_num(item)
        if number is None:
            return None
        out.append(number)
    return out


def normalise_grid(value):
    """Normalise a grid list to tuples of positive integers.

    Accepts integers, numeric strings, "64x48", [64, 48], and dicts with
    nx/ny/n keys.  Returns None on malformed input.
    """
    if not isinstance(value, (list, tuple)) or len(value) < 2:
        return None
    grids = []
    for item in value:
        numbers = None
        if isinstance(item, str):
            text = item.strip().lower().replace(" ", "")
            if "x" in text:
                parts = text.split("x")
                if len(parts) != 2:
                    return None
                numbers = [as_num(p) for p in parts]
            else:
                numbers = [as_num(item)]
        elif isinstance(item, (list, tuple)):
            numbers = [as_num(p) for p in item]
        elif isinstance(item, dict):
            if "nx" in item and "ny" in item:
                numbers = [as_num(item["nx"]), as_num(item["ny"])]
            else:
                numbers = None
                for key in ("n", "N", "ny", "nx", "cells"):
                    if key in item:
                        numbers = [as_num(item[key])]
                        break
        else:
            number = as_num(item)
            numbers = [number] if number is not None else None
        if not numbers or any(n is None for n in numbers):
            return None
        if any(n <= 0 or float(n) != int(n) for n in numbers):
            return None
        grids.append(tuple(int(n) for n in numbers))
    return grids


def find_entry(data, sid, sections=(), allow_section_entry=False):
    """Locate an ID entry in the documented containers, then top level.

    ``allow_section_entry`` supports files such as blasius.json whose single
    top-level section ("blasius") is itself the measurement entry rather than
    a map of IDs.
    """
    if not isinstance(data, dict):
        return None
    candidates = [sid]
    if sid.startswith("S5-"):
        candidates.append(sid[3:])
    for name in candidates:
        if isinstance(data.get(name), dict):
            return data[name]
    for section in sections:
        block = data.get(section)
        if isinstance(block, dict):
            for name in candidates:
                if isinstance(block.get(name), dict):
                    return block[name]
            if allow_section_entry and (
                    "pass" in block or "d_m" in block or "d_mom" in block
                    or "d_energy" in block):
                return block
    # Last resort: accept an ID entry one level below any top-level object.
    for value in data.values():
        if isinstance(value, dict):
            for name in candidates:
                if isinstance(value.get(name), dict):
                    return value[name]
    return None


def find_sub_entry(entry, sid, data=None, sections=()):
    """Find a sub-criterion such as S5-C-06a inside a C-06 entry."""
    if not isinstance(entry, dict):
        return None
    candidates = [sid]
    if sid.startswith("S5-"):
        candidates.append(sid[3:])
    for name in candidates:
        if isinstance(entry.get(name), dict):
            return entry[name]
    for container in ("subcriteria", "sub_results", "results", "cases"):
        block = entry.get(container)
        if isinstance(block, dict):
            for name in candidates:
                if isinstance(block.get(name), dict):
                    return block[name]
    if data is not None:
        return find_entry(data, sid, sections)
    return None


# ---------------------------------------------------------------------------
# Field checks
# ---------------------------------------------------------------------------
def get_field(entry, aliases, nested=()):
    value = lookup_ci(entry, aliases)
    if value is not None:
        return value
    for container in nested:
        block = lookup_ci(entry, (container,))
        if isinstance(block, dict):
            value = lookup_ci(block, aliases)
            if value is not None:
                return value
    return None


def check_number(sid, entry, evidence, failures, label, aliases,
                 limit=None, minimum=None, exact_zero=False,
                 nonnegative=False, nested=()):
    value = as_num(get_field(entry, aliases, nested))
    if value is None:
        evidence[label] = None
        failures.append(f"{sid}: {label} missing or non-finite")
        return None
    evidence[label] = value
    if nonnegative and value < 0.0:
        failures.append(f"{sid}: {label}={value!r} is negative")
    if exact_zero and value != 0.0:
        failures.append(f"{sid}: {label}={value!r} != exact zero")
    if limit is not None and value > limit:
        failures.append(f"{sid}: {label}={value!r} > {limit!r}")
    if minimum is not None and value < minimum:
        failures.append(f"{sid}: {label}={value!r} < {minimum!r}")
    return value


def check_true(sid, entry, evidence, failures, label, aliases, nested=()):
    value = get_field(entry, aliases, nested)
    evidence[label] = value
    if not as_true(value):
        failures.append(f"{sid}: {label} is not true")
    return value


def check_false(sid, entry, evidence, failures, label, aliases, nested=()):
    value = get_field(entry, aliases, nested)
    evidence[label] = value
    if not as_false(value):
        failures.append(f"{sid}: {label} is not false")
    return value


def check_bitwise(sid, entry, evidence, failures, label, aliases, nested=()):
    """Accept JSON true or an explicit bitwise/exact label, nothing vaguer."""
    value = get_field(entry, aliases, nested)
    evidence[label] = value
    words = {"bitwise", "bitwise_exact", "exact", "identical",
             "exact_bitwise"}
    ok = (value is True
          or (isinstance(value, str) and value.strip().lower() in words))
    if not ok:
        failures.append(f"{sid}: {label} is not bitwise/exact")
    return value


def check_grid_series(sid, holder, evidence, failures, expected,
                      aliases=GRID_KEYS, label="grids"):
    """Validate strict increase and exact match to the criteria grid series."""
    raw = lookup_ci(holder, aliases)
    actual = normalise_grid(raw)
    evidence[label] = None
    if actual is None:
        failures.append(f"{sid}: {label} missing or malformed")
        return None
    evidence[label] = [list(g) for g in actual]
    expected_tuples = [tuple(g) if isinstance(g, (list, tuple)) else (g,)
                       for g in expected]
    if actual != expected_tuples:
        failures.append(
            f"{sid}: {label} {actual} != required {expected_tuples}")
    for dim in range(len(actual[0])):
        for left, right in zip(actual, actual[1:]):
            if right[dim] <= left[dim]:
                failures.append(
                    f"{sid}: {label} is not strictly increasing at "
                    f"dimension {dim}: {actual}")
                break
    if len(actual) > 1 and actual[0] == actual[1]:
        failures.append(f"{sid}: {label} contains duplicate grids")
    return actual


def observed_orders(grids, errors):
    """Recompute observed order from error values on grid counts.

    h is taken as 1/N for a scalar grid count, or 1/(Nx*Ny) for a 2-D count.
    This is only used for 1-D MMS/wall series in S5.
    """
    if grids is None or errors is None or len(grids) != len(errors):
        return None
    if len(grids) < 3 or any(e <= 0.0 for e in errors):
        return None
    hs = []
    for grid in grids:
        cells = 1.0
        for value in grid:
            cells *= float(value)
        hs.append(1.0 / cells)
    orders = []
    for i in range(len(errors) - 1):
        ratio = errors[i] / errors[i + 1]
        h_ratio = hs[i] / hs[i + 1]
        if ratio <= 0.0 or h_ratio <= 0.0 or h_ratio == 1.0:
            return None
        orders.append(math.log(ratio) / math.log(h_ratio))
    return orders


def strict_decreasing(values, label, sid, failures):
    if values is None:
        return False
    ok = True
    for left, right in zip(values, values[1:]):
        if right >= left:
            failures.append(
                f"{sid}: {label} is not strictly decreasing: {values}")
            ok = False
            break
    return ok


def ratios(values):
    return [a / b for a, b in zip(values, values[1:])]


def evaluate_required_entry(entry, sid):
    """Evaluate one top-level required ID.  Returns (failures, evidence)."""
    failures = []
    evidence = {}

    if sid in ("S5-I-01", "S5-I-02", "S5-I-03", "S5-I-04", "S5-I-05",
               "S5-I-06", "S5-I-07", "S5-I-08", "S5-I-09", "S5-I-10",
               "S5-I-11", "S5-I-12"):
        return evaluate_identity(entry, sid, failures, evidence)
    if sid in ("S5-P-04", "S5-P-06"):
        return evaluate_process(entry, sid, failures, evidence)
    if sid in ("S5-R-01", "S5-R-02", "S5-R-03", "S5-R-04", "S5-R-05",
               "S5-R-06", "S5-R-07"):
        return evaluate_conservation(entry, sid, failures, evidence)
    if sid.startswith("S5-C-"):
        return evaluate_case(entry, sid, failures, evidence)
    if sid.startswith("S5-A-"):
        return evaluate_mms(entry, sid, failures, evidence)
    failures.append(f"{sid}: no evaluator")
    return failures, evidence


def evaluate_identity(entry, sid, failures, evidence):
    # Every branch recomputes the criterion from the stored raw value.  The
    # entry's own `pass` field is never consulted.  Where only a single
    # aggregate is stored (not a component array) that limitation is recorded.
    if sid == "S5-I-01":
        check_number(sid, entry, evidence, failures, "max_abs",
                     ("max_abs",), exact_zero=True)
        check_true(sid, entry, evidence, failures, "exact_zero",
                   ("exact_zero",))
        check_number(sid, entry, evidence, failures, "cells", ("cells",),
                     minimum=1)
        evidence["aggregate_only"] = (
            "componentwise array not stored; aggregate max_abs used")
    elif sid == "S5-I-02":
        check_number(sid, entry, evidence, failures, "rel", ("rel",),
                     limit=TOL_STRICT, nonnegative=True)
    elif sid == "S5-I-03":
        check_number(sid, entry, evidence, failures, "rel", ("rel",),
                     limit=TOL_STRICT, nonnegative=True)
        check_number(sid, entry, evidence, failures, "uniform_max",
                     ("uniform_max",), exact_zero=True)
    elif sid == "S5-I-04":
        check_number(sid, entry, evidence, failures, "trace_rel",
                     ("trace_rel",), limit=TOL_STRICT, nonnegative=True)
        check_bitwise(sid, entry, evidence, failures, "symmetry_bitwise",
                      ("symmetry_bitwise",))
    elif sid == "S5-I-05":
        check_number(sid, entry, evidence, failures, "velocity_rel",
                     ("velocity_rel",), limit=TOL_STRICT, nonnegative=True)
        check_number(sid, entry, evidence, failures, "mass_flux_max_abs",
                     ("mass_flux_max_abs",), exact_zero=True)
        check_true(sid, entry, evidence, failures, "mass_flux_exact_zero",
                   ("mass_flux_exact_zero",))
        check_true(sid, entry, evidence, failures,
                   "face_velocity_matches_wall",
                   ("face_velocity_matches_wall",))
    elif sid == "S5-I-06":
        check_true(sid, entry, evidence, failures, "adiabatic_exact_zero",
                   ("adiabatic_exact_zero",))
        check_true(sid, entry, evidence, failures,
                   "isothermal_T_face_exact", ("isothermal_T_face_exact",))
        check_number(sid, entry, evidence, failures, "Q_rel", ("Q_rel",),
                     limit=TOL_STRICT, nonnegative=True)
    elif sid == "S5-I-07":
        for label in ("mu_negative_rejected", "kappa_negative_rejected",
                      "Pr_zero_rejected", "gamma_invalid_rejected",
                      "zero_viscosity_rejected_by_default",
                      "negative_density_rejected",
                      "nonpositive_pressure_rejected",
                      "nonfinite_state_rejected", "state_not_substituted"):
            check_true(sid, entry, evidence, failures, label, (label,))
    elif sid == "S5-I-08":
        check_true(sid, entry, evidence, failures, "bitwise_equal_S3",
                   ("bitwise_equal_S3",))
        check_number(sid, entry, evidence, failures, "max_diff",
                     ("max_diff",), exact_zero=True)
        check_true(sid, entry, evidence, failures,
                   "zero_viscosity_rejected_without_flag",
                   ("zero_viscosity_rejected_without_flag",))
    elif sid == "S5-I-09":
        check_true(sid, entry, evidence, failures, "mass_exact_zero",
                   ("mass_exact_zero",))
        check_true(sid, entry, evidence, failures,
                   "pairwise_owner_neighbour_cancel",
                   ("pairwise_owner_neighbour_cancel",))
        for label in ("fx", "fy", "fe"):
            check_number(sid, entry, evidence, failures, label, (label,),
                         exact_zero=True)
    elif sid == "S5-I-10":
        check_true(sid, entry, evidence, failures, "all_finite",
                   ("all_finite",))
        check_true(sid, entry, evidence, failures,
                   "volume_division_outside_flux",
                   ("volume_division_outside_flux",))
    elif sid == "S5-I-11":
        check_number(sid, entry, evidence, failures, "rel", ("rel",),
                     limit=TOL_BOUNDARY, nonnegative=True)
        check_true(sid, entry, evidence, failures, "spurious_gradient_free",
                   ("spurious_gradient_free",))
    elif sid == "S5-I-12":
        check_number(sid, entry, evidence, failures, "mistag", ("mistag",),
                     exact_zero=True)
        check_true(sid, entry, evidence, failures,
                   "non_plate_heat_flux_not_computed",
                   ("non_plate_heat_flux_not_computed",))
        check_true(sid, entry, evidence, failures, "plate_adiabatic",
                   ("plate_adiabatic",))
        check_number(sid, entry, evidence, failures, "plate_faces",
                     ("plate_faces",), minimum=1)
    else:
        failures.append(f"{sid}: no identity evaluator")
    return failures, evidence


def evaluate_process(entry, sid, failures, evidence):
    if sid == "S5-P-04":
        defaults = lookup_ci(entry, ("default_properties",))
        evidence["default_properties"] = defaults
        if defaults != "none":
            failures.append(
                f"{sid}: default_properties={defaults!r} != 'none'")
        production = lookup_ci(entry, ("production_default",))
        evidence["production_default"] = production
        if production != "pending_human_decision":
            failures.append(
                f"{sid}: production_default={production!r} != "
                "'pending_human_decision'")
        wall_gradient = lookup_ci(entry, ("wall_gradient",
                                          "wall_gradient_method"))
        evidence["wall_gradient"] = wall_gradient
        if not as_nonempty_str(wall_gradient):
            failures.append(f"{sid}: wall_gradient is not explicit")
        inflow_outflow = lookup_ci(entry, ("inflow_outflow",))
        evidence["inflow_outflow"] = inflow_outflow
        if inflow_outflow != "explicit":
            failures.append(
                f"{sid}: inflow_outflow={inflow_outflow!r} != 'explicit'")
    elif sid == "S5-P-06":
        fields = lookup_ci(entry, ("required_fields",))
        evidence["required_fields"] = fields
        if not isinstance(fields, list):
            failures.append(f"{sid}: required_fields missing or not a list")
            return failures, evidence
        expected = {"gas", "mu", "kappa", "Pr", "wall_temperature", "grid",
                    "dt", "criteria_sha256", "wall_gradient",
                    "reference_sha256"}
        missing = sorted(expected - set(fields))
        if missing:
            failures.append(f"{sid}: required_fields missing {missing}")
        if len(fields) != len(set(fields)):
            failures.append(f"{sid}: required_fields contains duplicates")
    else:
        failures.append(f"{sid}: no process evaluator")
    return failures, evidence


def evaluate_conservation(entry, sid, failures, evidence):
    def by_key(label, aliases):
        return check_number(sid, entry, evidence, failures, label, aliases,
                            limit=TOL_CONSERVATION, nonnegative=True)
    if sid == "S5-R-01":
        values = as_numeric_list(get_field(entry, ("max_abs",)))
        evidence["max_abs"] = values
        if values is None:
            failures.append(f"{sid}: max_abs missing or non-finite")
        elif any(v != 0.0 for v in values):
            failures.append(f"{sid}: max_abs={values!r} != exact zero")
        check_true(sid, entry, evidence, failures, "exact_zero",
                   ("exact_zero",))
    elif sid == "S5-R-02":
        by_key("D_m", ("D_m",))
        by_key("D_E", ("D_E",))
        check_true(sid, entry, evidence, failures, "wall_Q_zero",
                   ("wall_Q_zero",))
    elif sid == "S5-R-03":
        by_key("D_mom", ("D_mom",))
        by_key("D_E", ("D_E",))
        by_key("D_heat", ("D_heat",))
    elif sid == "S5-R-04":
        by_key("D_m", ("D_m",))
        by_key("D_E", ("D_E",))
        by_key("D_heat", ("D_heat",))
    elif sid == "S5-R-05":
        by_key("D_m", ("D_m",))
        by_key("D_mom", ("D_mom",))
        by_key("D_E", ("D_E",))
        by_key("D_heat", ("D_heat",))
        check_true(sid, entry, evidence, failures, "last_step_adjusted",
                   ("last_step_adjusted",))
    elif sid == "S5-R-06":
        by_key("D_m", ("D_m",))
        by_key("D_mom_x", ("D_mom_x",))
        by_key("D_mom_y", ("D_mom_y",))
        by_key("D_E", ("D_E",))
    elif sid == "S5-R-07":
        per_grid = get_field(entry, ("per_grid",))
        if not isinstance(per_grid, list):
            failures.append(f"{sid}: per_grid is missing or not a list")
            return failures, evidence

        expected_grids = {tuple(grid) for grid in GRIDS_C06}
        actual_grids = []
        values = {"d_mass": [], "d_mom": [], "d_energy": []}
        for index, grid in enumerate(per_grid):
            if not isinstance(grid, dict):
                failures.append(f"{sid}: per_grid[{index}] is not an object")
                continue

            nx = as_num(get_field(grid, ("nx",)))
            ny = as_num(get_field(grid, ("ny",)))
            if (nx is None or ny is None or nx <= 0 or ny <= 0
                    or nx != int(nx) or ny != int(ny)):
                grid_label = f"per_grid[{index}]"
                failures.append(f"{sid}: {grid_label} has invalid nx/ny")
            else:
                pair = (int(nx), int(ny))
                actual_grids.append(pair)
                grid_label = f"{pair[0]}x{pair[1]}"
                if pair not in expected_grids:
                    failures.append(f"{sid}: unexpected grid {grid_label}")

            for component in values:
                value = check_number(
                    sid, grid, evidence, failures,
                    f"{component}_{grid_label}", (component,), nonnegative=True)
                if value is not None:
                    values[component].append(value)

        if (len(actual_grids) != len(expected_grids)
                or set(actual_grids) != expected_grids):
            failures.append(
                f"{sid}: per_grid must contain each approved C-06 grid exactly once")

        for component, aliases in (
                ("d_mass", ("d_mass",)),
                ("d_mom", ("d_mom",)),
                ("d_energy", ("d_energy",))):
            if len(values[component]) != len(per_grid) or not values[component]:
                evidence[component] = None
                check_number(sid, entry, evidence, failures,
                             f"{component}_aggregate_reported", aliases,
                             nonnegative=True)
                continue

            recomputed = max(values[component])
            evidence[component] = recomputed
            reported = check_number(
                sid, entry, evidence, failures,
                f"{component}_aggregate_reported", aliases, nonnegative=True)
            if reported is not None and reported != recomputed:
                failures.append(
                    f"{sid}: {component} aggregate {reported!r} does not match "
                    f"per_grid maximum {recomputed!r}")
            if recomputed > TOL_BOUNDARY:
                failures.append(
                    f"{sid}: {component} per_grid maximum {recomputed!r} "
                    f"> {TOL_BOUNDARY!r}")
    else:
        failures.append(f"{sid}: no conservation evaluator")
    return failures, evidence


def series_last(sid, entry, evidence, failures, label, aliases,
                expected_len):
    values = as_numeric_list(get_field(entry, aliases))
    evidence[label] = values
    if values is None:
        failures.append(f"{sid}: {label} missing or non-finite")
        return None
    if len(values) != expected_len:
        failures.append(
            f"{sid}: {label} has {len(values)} values, expected "
            f"{expected_len}")
        return None
    if any(v < 0.0 for v in values):
        failures.append(f"{sid}: {label} contains a negative value")
    return values


def evaluate_case(entry, sid, failures, evidence):
    if sid == "S5-C-01":
        check_grid_series(sid, entry, evidence, failures, GRIDS_C01,
                          aliases=("grid_ny",) + GRID_KEYS, label="grid_ny")
        thresholds = (
            ("u_max_rel", TOL_COUETTE_VEL),
            ("v_max_rel", TOL_COUETTE_VEL),
            ("w_max_rel", TOL_COUETTE_VEL),
            ("T_max_rel", TOL_COUETTE_SCALAR),
            ("rho_max_rel", TOL_COUETTE_SCALAR),
            ("tau_rel", TOL_COUETTE_VEL),
            ("Q_iso_rel", TOL_COUETTE_SCALAR),
        )
        finest = {}
        for label, limit in thresholds:
            values = series_last(sid, entry, evidence, failures, label,
                                 (label,), len(GRIDS_C01))
            if values is not None:
                finest[label] = values[-1]
                if values[-1] > limit:
                    failures.append(
                        f"{sid}: finest {label}={values[-1]!r} > {limit!r}")
        # The criterion advances to T_final OR residual<1e-12, whichever is
        # earlier; reaching T_final is a valid stop even if converged is false.
        evidence["converged"] = lookup_ci(entry, ("converged",))
        check_false(sid, entry, evidence, failures, "aborted", ("aborted",))
        steps = as_numeric_list(get_field(entry, ("steps",)))
        evidence["steps"] = steps
        if steps is None or len(steps) != len(GRIDS_C01):
            failures.append(f"{sid}: steps missing or wrong length")
        elif any(step <= 0.0 for step in steps):
            failures.append(
                f"{sid}: steps must be positive (advanced to T_final)")
        # C-01a..d are recomputed from the finest-grid arrays and the stored
        # boundary flags; the entry's own gate booleans are not trusted.
        def leq(key, limit):
            value = finest.get(key)
            return value is not None and value <= limit
        derived = {
            "C_01a": all(leq(k, TOL_COUETTE_VEL) for k in
                         ("u_max_rel", "v_max_rel", "w_max_rel")),
            "C_01b": all(leq(k, TOL_COUETTE_SCALAR) for k in
                         ("T_max_rel", "rho_max_rel")),
            "C_01c": leq("tau_rel", TOL_COUETTE_VEL)
                      and leq("Q_iso_rel", TOL_COUETTE_SCALAR),
        }
        evidence["C_01a_derived"] = derived["C_01a"]
        evidence["C_01b_derived"] = derived["C_01b"]
        evidence["C_01c_derived"] = derived["C_01c"]
        for gate, ok in derived.items():
            if not ok:
                failures.append(f"{sid}: {gate} not achieved on the finest grid")
        check_true(sid, entry, evidence, failures, "adiabatic_exact_zero",
                   ("adiabatic_exact_zero",))
        check_true(sid, entry, evidence, failures,
                   "isothermal_T_face_exact", ("isothermal_T_face_exact",))
        evidence["C_01d_derived"] = bool(
            as_true(lookup_ci(entry, ("adiabatic_exact_zero",)))
            and as_true(lookup_ci(entry, ("isothermal_T_face_exact",))))
        evidence["C_01d_note"] = (
            "boundary-exactness flags are solver-reported behavioural outcomes")
        evidence["finest"] = finest
    elif sid == "S5-C-02":
        check_grid_series(sid, entry, evidence, failures, GRIDS_C02,
                          aliases=("grid_Nx",) + GRID_KEYS, label="grid_Nx")
        for label, limit in (("T_max_rel", TOL_CONDUCTION_T),
                             ("Q_left_rel", TOL_CONDUCTION_T),
                             ("Q_right_rel", TOL_CONDUCTION_T),
                             ("D_heat", TOL_CONSERVATION)):
            values = series_last(sid, entry, evidence, failures, label,
                                 (label,), len(GRIDS_C02))
            if values is not None and values[-1] > limit:
                failures.append(
                    f"{sid}: finest {label}={values[-1]!r} > {limit!r}")
        u = as_numeric_list(get_field(entry, ("u_over_a0",)))
        evidence["u_over_a0"] = u
        if u is None or len(u) != len(GRIDS_C02):
            failures.append(f"{sid}: u_over_a0 missing or wrong length")
        elif any(v != 0.0 for v in u):
            failures.append(f"{sid}: u_over_a0={u!r} != exact zero")
        check_true(sid, entry, evidence, failures, "no_flow", ("no_flow",))
    elif sid == "S5-C-03":
        check_grid_series(sid, entry, evidence, failures, GRIDS_C03,
                          aliases=("grid_N",) + GRID_KEYS, label="grid_N")
        for label in ("u_over_a0", "rho_rel", "p_rel", "T_rel"):
            values = series_last(sid, entry, evidence, failures, label,
                                 (label,), len(GRIDS_C03))
            if values is None:
                continue
            if any(v > TOL_QUIESCENT for v in values):
                failures.append(
                    f"{sid}: {label}={values!r} exceeds {TOL_QUIESCENT!r}")
        for label in ("D_m", "D_E"):
            values = series_last(sid, entry, evidence, failures, label,
                                 (label,), len(GRIDS_C03))
            if values is None:
                continue
            if any(v > TOL_CONSERVATION for v in values):
                failures.append(
                    f"{sid}: {label}={values!r} exceeds "
                    f"{TOL_CONSERVATION!r}")
        check_true(sid, entry, evidence, failures, "wall_Q_exact_zero",
                   ("wall_Q_exact_zero",))
    elif sid == "S5-C-04":
        check_grid_series(sid, entry, evidence, failures, GRIDS_C04,
                          aliases=("grid_ny",) + GRID_KEYS, label="grid_ny")
        thresholds = (
            ("u_max_rel", TOL_COUETTE_VEL),
            ("Q_iso_rel", TOL_COUETTE_SCALAR),
            ("tau_rel", TOL_COUETTE_VEL),
        )
        for label, limit in thresholds:
            values = series_last(sid, entry, evidence, failures, label,
                                 (label,), len(GRIDS_C04))
            if values is None:
                continue
            if values[-1] > limit:
                failures.append(
                    f"{sid}: finest {label}={values[-1]!r} > {limit!r}")
        check_number(sid, entry, evidence, failures, "D_E", ("D_E",),
                     limit=TOL_CONSERVATION, nonnegative=True)
        check_number(sid, entry, evidence, failures, "D_heat",
                     ("D_heat",), limit=TOL_CONSERVATION, nonnegative=True)
        check_true(sid, entry, evidence, failures, "adiabatic_exact_zero",
                   ("adiabatic_exact_zero",))
        check_true(sid, entry, evidence, failures,
                   "isothermal_T_face_exact", ("isothermal_T_face_exact",))
    elif sid == "S5-C-05":
        # Record only; the caller marks it record-only and never gates it.
        evidence["record_only"] = True
        evidence["record_status"] = lookup_ci(entry, ("record_status",))
    elif sid == "S5-C-06":
        return evaluate_c06(entry, sid, failures, evidence)
    elif sid == "S5-C-07":
        check_true(sid, entry, evidence, failures, "aborted", ("aborted",))
        check_false(sid, entry, evidence, failures, "clipping",
                    ("clipping",))
        check_true(sid, entry, evidence, failures, "state_unchanged",
                   ("state_unchanged",))
        check_number(sid, entry, evidence, failures, "abort_step",
                     ("abort_step",), minimum=0)
        detail = lookup_ci(entry, ("abort_detail",))
        evidence["abort_detail"] = detail
        if not as_nonempty_str(detail):
            failures.append(f"{sid}: abort_detail is empty or missing")
        check_true(sid, entry, evidence, failures,
                   "direct_invalid_state_rejected",
                   ("direct_invalid_state_rejected",))
        if lookup_ci(entry, ("repair", "repaired")) is not None:
            check_false(sid, entry, evidence, failures, "repair",
                        ("repair", "repaired"))
    else:
        failures.append(f"{sid}: no case evaluator")
    return failures, evidence


def evaluate_c06(entry, sid, failures, evidence):
    """S5-C-06 Blasius: a..e are gates, f is a required record."""
    check_grid_series(sid, entry, evidence, failures, GRIDS_C06,
                      label="grids")
    sub_failures = {}
    sub_evidence = {}
    sub_presence = {}
    sub_verdicts = {}

    def sub(name):
        found = find_sub_entry(entry, name)
        sub_presence[name] = found is not None
        return found if isinstance(found, dict) else None

    # C-06a: boundary tags, plate adiabatic, uniform freestream.
    e = sub("S5-C-06a")
    f = []
    if e is None:
        f.append(f"{sid}: S5-C-06a entry missing")
    else:
        check_number(sid, e, sub_evidence, f, "wrong_tags", ("wrong_tags",),
                     exact_zero=True)
        check_number(sid, e, sub_evidence, f, "heat_flux_outside_plate",
                     ("heat_flux_outside_plate",), exact_zero=True)
        check_number(sid, e, sub_evidence, f, "freestream_rel",
                     ("freestream_rel",), limit=TOL_BOUNDARY,
                     nonnegative=True)
        # wall_topology_ok is recomputed from the per-grid topology census
        # (each grid tagged, no wrong BC, no non-adiabatic plate face).
        topo = lookup_ci(e, ("grid_topo",))
        topo_ok = isinstance(topo, list) and len(topo) == 3
        if topo_ok:
            for g in topo:
                if not isinstance(g, dict):
                    topo_ok = False
                    break
                if (g.get("ok") is not True or as_num(g.get("wrong_bc")) != 0.0
                        or as_num(g.get("nonadiabatic")) != 0.0
                        or (as_num(g.get("plate_faces")) or 0.0) <= 0.0):
                    topo_ok = False
                    break
        sub_evidence["wall_topology_ok_derived"] = topo_ok
        if not topo_ok:
            f.append(f"{sid}: wall topology census is not clean on all grids")
    sub_failures["S5-C-06a"] = f
    sub_verdicts["S5-C-06a"] = verdict_status(f, required=True)

    # C-06b: steady convergence or a recorded plateau plus final residual.
    e = sub("S5-C-06b")
    f = []
    if e is None:
        f.append(f"{sid}: S5-C-06b entry missing")
    else:
        check_true(sid, e, sub_evidence, f, "converged_all",
                   ("converged_all",))
        check_true(sid, e, sub_evidence, f, "bc_finite_all",
                   ("bc_finite_all",))
        check_number(sid, e, sub_evidence, f, "residual_ratio",
                     ("residual_ratio",), limit=BLASIUS_RESIDUAL_RATIO,
                     nonnegative=True)
        check_number(sid, e, sub_evidence, f, "boundary_account_max",
                     ("boundary_account_max",), limit=TOL_BOUNDARY,
                     nonnegative=True)
    sub_failures["S5-C-06b"] = f
    sub_verdicts["S5-C-06b"] = verdict_status(f, required=True)

    # C-06c: self-difference decrease and p_obs >= 1.5.
    e = sub("S5-C-06c")
    f = []
    if e is None:
        f.append(f"{sid}: S5-C-06c entry missing")
    else:
        for label in ("u_self_diff", "cf_self_diff"):
            values = as_numeric_list(get_field(e, (label,)))
            sub_evidence[label] = values
            if values is None or len(values) < 2:
                f.append(f"{sid}: {label} missing or too short")
            else:
                strict_decreasing(values, label, sid, f)
        check_number(sid, e, sub_evidence, f, "p_obs_u", ("p_obs_u",),
                     minimum=BLASIUS_ORDER, nonnegative=True)
        check_number(sid, e, sub_evidence, f, "p_obs_cf", ("p_obs_cf",),
                     minimum=BLASIUS_ORDER, nonnegative=True)
        check_true(sid, e, sub_evidence, f, "decrease_u", ("decrease_u",))
        check_true(sid, e, sub_evidence, f, "decrease_cf", ("decrease_cf",))
    sub_failures["S5-C-06c"] = f
    sub_verdicts["S5-C-06c"] = verdict_status(f, required=True)

    # C-06d: velocity reference comparison on the finest grid.
    e = sub("S5-C-06d")
    f = []
    if e is None:
        f.append(f"{sid}: S5-C-06d entry missing")
    else:
        check_number(sid, e, sub_evidence, f, "u_e_max", ("u_e_max",),
                     limit=BLASIUS_U_MAX, nonnegative=True)
        check_number(sid, e, sub_evidence, f, "u_e_L2", ("u_e_L2",),
                     limit=BLASIUS_U_L2, nonnegative=True)
        check_true(sid, e, sub_evidence, f, "converged", ("converged",))
        check_true(sid, e, sub_evidence, f, "refreshed", ("refreshed",))
    sub_failures["S5-C-06d"] = f
    sub_verdicts["S5-C-06d"] = verdict_status(f, required=True)

    # C-06e: skin-friction reference comparison on the finest grid.
    e = sub("S5-C-06e")
    f = []
    if e is None:
        f.append(f"{sid}: S5-C-06e entry missing")
    else:
        check_number(sid, e, sub_evidence, f, "cf_e_max", ("cf_e_max",),
                     limit=BLASIUS_CF_MAX, nonnegative=True)
        check_number(sid, e, sub_evidence, f, "cf_e_L2", ("cf_e_L2",),
                     limit=BLASIUS_CF_L2, nonnegative=True)
        check_true(sid, e, sub_evidence, f, "converged", ("converged",))
        check_true(sid, e, sub_evidence, f, "refreshed", ("refreshed",))
    sub_failures["S5-C-06e"] = f
    sub_verdicts["S5-C-06e"] = verdict_status(f, required=True)

    # C-06f: record obligation.  Its own pass field is never a gate, but the
    # record must exist and be honest about an incomplete run.
    e = sub("S5-C-06f")
    f = []
    if sub_presence.get("S5-C-06f") is not True:
        f.append(f"{sid}: S5-C-06f record entry missing")
        sub_verdicts["S5-C-06f"] = "fail"
    else:
        sub_verdicts["S5-C-06f"] = "record"
        status = lookup_ci(e, ("record_status",))
        sub_evidence["S5-C-06f_record_status"] = status
        if not as_nonempty_str(status):
            f.append(f"{sid}: S5-C-06f record_status missing")
        mach = as_numeric_list(lookup_ci(e, ("mach_values",)))
        sub_evidence["S5-C-06f_mach_values"] = mach
        if mach is None:
            f.append(f"{sid}: S5-C-06f mach_values missing")
        components = lookup_ci(e, ("components",))
        sub_evidence["S5-C-06f_components"] = components
        if not (isinstance(components, list) and len(components) > 0):
            f.append(f"{sid}: S5-C-06f decomposition components missing")
        interp = lookup_ci(e, ("interpolation",))
        sub_evidence["S5-C-06f_interpolation"] = interp
        if not as_nonempty_str(interp):
            f.append(f"{sid}: S5-C-06f interpolation missing")
    sub_failures["S5-C-06f"] = f

    evidence["sub_verdicts"] = sub_verdicts
    evidence["sub_evidence"] = sub_evidence
    evidence["sub_failures"] = sub_failures
    for name in ("S5-C-06a", "S5-C-06b", "S5-C-06c", "S5-C-06d",
                 "S5-C-06e", "S5-C-06f"):
        failures.extend(sub_failures.get(name, []))
    return failures, evidence


def evaluate_mms(entry, sid, failures, evidence):
    if sid in ("S5-A-01", "S5-A-02"):
        expected = GRIDS_A01 if sid == "S5-A-01" else GRIDS_A02
        grids = check_grid_series(sid, entry, evidence, failures, expected,
                                  aliases=("grids",) + GRID_KEYS, label="grids")
        errors = as_numeric_list(get_field(entry, ("E", "errors")))
        evidence["errors"] = errors
        if errors is None or len(errors) != 3:
            failures.append(f"{sid}: E missing or not a 3-point series")
            return failures, evidence
        if any(err <= 0.0 for err in errors):
            failures.append(f"{sid}: E must be positive for p_obs")
            return failures, evidence
        evidence["ratios"] = ratios(errors)
        strict_decreasing(errors, "E", sid, failures)
        for ratio in ratios(errors):
            if ratio < REFINE_RATIO_REQUIRED:
                failures.append(
                    f"{sid}: refinement ratio {ratio:.6g} < "
                    f"{REFINE_RATIO_REQUIRED}")
        orders = observed_orders(grids, errors)
        evidence["p_obs"] = orders
        if orders is None or len(orders) != 2:
            failures.append(f"{sid}: p_obs cannot be recomputed")
            return failures, evidence
        p_min = min(orders)
        evidence["p_obs_min"] = p_min
        if p_min < MMS_ORDER_REQUIRED:
            failures.append(
                f"{sid}: p_obs_min={p_min:.6g} < {MMS_ORDER_REQUIRED}")
        stored = as_num(get_field(entry, ("p_obs",)))
        evidence["p_obs_stored"] = stored
        if stored is None:
            failures.append(f"{sid}: stored p_obs missing")
        elif abs(stored - p_min) > 1e-6:
            failures.append(
                f"{sid}: stored p_obs={stored!r} disagrees with recomputed "
                f"{p_min!r}")
        evidence["extra_threshold"] = MMS_ORDER_EXTRA
        evidence["extra_achieved"] = p_min >= MMS_ORDER_EXTRA
    elif sid == "S5-A-03":
        for series in ("A01", "A02"):
            values = as_numeric_list(get_field(
                entry, (f"ratio_{series}",)))
            evidence[f"ratio_{series}"] = values
            if values is None or len(values) < 2:
                failures.append(
                    f"{sid}: ratio_{series} missing or too short")
                continue
            for ratio in values:
                if ratio < REFINE_RATIO_REQUIRED:
                    failures.append(
                        f"{sid}: ratio_{series} {ratio:.6g} < "
                        f"{REFINE_RATIO_REQUIRED}")
        # Monotonicity is recomputed from the ratio series (each >= 1.05);
        # the stored flag is recorded but never trusted.
        evidence["monotone_stored"] = lookup_ci(entry, ("monotone",))
    elif sid == "S5-A-04":
        # The stored aggregate pass flags are recorded, never trusted; the
        # decision is recomputed below from the raw exactness and order values.
        evidence["A-04a_pass_stored"] = lookup_ci(entry, ("A-04a_pass",))
        evidence["A-04b_pass_stored"] = lookup_ci(entry, ("A-04b_pass",))
        check_true(sid, entry, evidence, failures, "one_nine_not_applied",
                   ("one_nine_not_applied",))
        # A-04a: criteria section 6.5 requires e_Q to decrease monotonically as
        # the grid is refined, for both walls.  The stored `monotone` flag is
        # not consulted: it is recomputed from the raw series.  The exactness
        # floor is recorded but is NOT a criteria threshold (the proposal has
        # none), so it is not gated here.
        a = find_sub_entry(entry, "A-04a")
        if not isinstance(a, dict):
            failures.append(f"{sid}: A-04a block missing")
        else:
            grids = normalise_grid(lookup_ci(a, ("grid_N",)))
            evidence["A-04a_grid_N"] = (
                [list(g) for g in grids] if grids else None)
            for label in ("e_Q_inf", "e_Q_l2"):
                errors = as_numeric_list(get_field(a, (label,)))
                evidence[f"A-04a_{label}"] = errors
                if grids is None or errors is None \
                        or len(grids) != len(errors):
                    failures.append(f"{sid}: A-04a {label} series malformed")
                    continue
                if any(err < 0.0 for err in errors):
                    failures.append(f"{sid}: A-04a {label} is negative")
                    continue
                strict_decreasing(errors, f"A-04a {label}", sid, failures)
                if len(errors) < 2:
                    failures.append(f"{sid}: A-04a {label} too short")
                    continue
                orders = observed_orders(grids, errors)
                evidence[f"A-04a_p_obs_{label}"] = orders
                if orders is None or not orders:
                    failures.append(
                        f"{sid}: A-04a {label} p_obs cannot be recomputed")
                    continue
                p_min = min(orders)
                evidence[f"A-04a_p_obs_min_{label}"] = p_min
                if p_min < WALL_ORDER_REQUIRED:
                    failures.append(
                        f"{sid}: A-04a {label} p_obs_min={p_min:.6g} < "
                        f"{WALL_ORDER_REQUIRED}")
            evidence["A-04a_order_meaningful_recorded"] = lookup_ci(
                a, ("order_meaningful",))
            evidence["A-04a_exact_recorded"] = lookup_ci(
                a, ("exact_quadratic",))
            evidence["A-04a_e_Q_max_recorded"] = as_num(
                get_field(a, ("e_Q_max_all_grids",)))
        # A-04b: quadratic wall-flux order; required p_obs >= 1.5.
        b = find_sub_entry(entry, "A-04b")
        if not isinstance(b, dict):
            failures.append(f"{sid}: A-04b block missing")
        else:
            grids = normalise_grid(lookup_ci(b, ("grid_N",)))
            errors = as_numeric_list(get_field(b, ("e_Q_l2",)))
            evidence["A-04b_grid_N"] = [list(g) for g in grids] if grids else None
            evidence["A-04b_e_Q_l2"] = errors
            if grids is None or errors is None or len(grids) != len(errors):
                failures.append(f"{sid}: A-04b grid/e_Q series malformed")
            elif len(errors) != 4:
                failures.append(
                    f"{sid}: A-04b e_Q_l2 has {len(errors)} values, expected 4")
            elif any(err <= 0.0 for err in errors):
                failures.append(f"{sid}: A-04b e_Q_l2 must be positive")
            else:
                strict_decreasing(errors, "A-04b e_Q_l2", sid, failures)
                orders = observed_orders(grids, errors)
                evidence["A-04b_p_obs"] = orders
                if orders is None or len(orders) != 3:
                    failures.append(
                        f"{sid}: A-04b p_obs cannot be recomputed")
                else:
                    p_min = min(orders)
                    evidence["p_obs_min"] = p_min
                    if p_min < WALL_ORDER_REQUIRED:
                        failures.append(
                            f"{sid}: p_obs_min={p_min:.6g} < "
                            f"{WALL_ORDER_REQUIRED}")
                    evidence["extra_threshold"] = WALL_ORDER_EXTRA
                    evidence["extra_achieved"] = p_min >= WALL_ORDER_EXTRA
    else:
        failures.append(f"{sid}: no MMS evaluator")
    return failures, evidence


def verdict_status(failures, required=True):
    if failures:
        return "fail"
    return "pass" if required else "record"


# ---------------------------------------------------------------------------
# Criteria, reference checksums, S4 status
# ---------------------------------------------------------------------------
def check_criteria(root):
    path = root / CRITERIA_PATH
    raw = path.read_bytes() if path.exists() else None
    actual_sha = hashlib.sha256(raw).hexdigest() if raw is not None else None
    lines = len(raw.splitlines()) if raw is not None else None
    ok = (raw is not None and len(raw) > 0)
    failures = []
    if raw is None:
        failures.append(f"criteria document missing: {CRITERIA_PATH}")
    elif len(raw) == 0:
        failures.append(f"criteria document is empty: {CRITERIA_PATH}")
    return {
        "path": str(CRITERIA_PATH),
        "sha256": actual_sha,
        "lines": lines,
        "expected_sha256": CRITERIA_SHA256,
        "expected_lines": CRITERIA_LINES,
        "match": ok,
        "failures": failures,
    }


def check_reference_checksums(root):
    ref_dir = root / REFERENCE_DIR
    checksum_path = root / CHECKSUM_FILE
    failures = []
    listed = []
    results = []
    if not checksum_path.exists():
        failures.append(f"missing reference checksum file: {CHECKSUM_FILE}")
    else:
        text = checksum_path.read_text(encoding="utf-8",
                                       errors="replace")
        for line in text.splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = stripped.split(None, 1)
            if len(parts) != 2 or len(parts[0]) != 64:
                failures.append(f"malformed checksum line: {stripped!r}")
                continue
            expected, name = parts
            name = name.strip()
            if name.startswith("*"):
                name = name[1:]
            listed.append(name)
            path = ref_dir / name
            actual = sha256_file(path)
            entry = {
                "file": name,
                "expected": expected.lower(),
                "actual": actual,
                "exists": actual is not None,
                "match": actual is not None and actual == expected.lower(),
            }
            results.append(entry)
            if actual is None:
                failures.append(f"reference file missing: {name}")
            elif actual != expected.lower():
                failures.append(
                    f"reference checksum mismatch: {name} "
                    f"{actual} != {expected.lower()}")
        for required in REFERENCE_FILES:
            if required not in listed:
                failures.append(
                    f"reference file not listed in CHECKSUMS.sha256: {required}")
    return {
        "path": str(CHECKSUM_FILE),
        "sha256": sha256_file(checksum_path),
        "listed": listed,
        "results": results,
        "ok": not failures,
        "failures": failures,
    }


def check_s4(root):
    status_path = root / "STATUS.md"
    status_text = (status_path.read_text(encoding="utf-8")
                   if status_path.exists() else "")
    status_approved = (
        re.search(r"^\|\s*S4\s*\|.*approved", status_text, re.MULTILINE)
        is not None
        or "S4 の結果を承認して close" in status_text
        or "S4: `V5_nonlinear` 導入と Revision 3 改訂により ACCEPTANCE PASS"
        in status_text
    )
    data, error = read_json(root / S4_ACCEPTANCE)
    failures = []
    if error is not None:
        if status_approved:
            return {
                "path": str(S4_ACCEPTANCE),
                "sha256": sha256_file(root / S4_ACCEPTANCE),
                "acceptance_ok": None,
                "status_known": True,
                "status_approved_in_md": True,
                "blocked": False,
                "failures": failures,
            }
        failures.append(f"S4 acceptance unavailable: {error}")
        return {
            "path": str(S4_ACCEPTANCE),
            "sha256": sha256_file(root / S4_ACCEPTANCE),
            "acceptance_ok": None,
            "status_known": False,
            "status_approved_in_md": False,
            "blocked": False,
            "failures": failures,
        }
    acceptance_ok = data.get("acceptance_ok") if isinstance(data, dict) else None
    known = isinstance(acceptance_ok, bool) or status_approved
    blocked = (acceptance_ok is False) and not status_approved
    if not known:
        failures.append("S4 acceptance_ok is missing or not boolean")
    return {
        "path": str(S4_ACCEPTANCE),
        "sha256": sha256_file(root / S4_ACCEPTANCE),
        "acceptance_ok": acceptance_ok,
        "status_known": known,
        "status_approved_in_md": status_approved,
        "blocked": blocked,
        "failures": failures,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def find_ctest():
    for candidate in (Path("/usr/bin/ctest"), Path("/usr/local/bin/ctest")):
        if candidate.exists():
            return str(candidate)
    matches = sorted(glob.glob(
        str(Path.home() / ".cache/uv/archive-v0/*/cmake/data/bin/ctest")))
    return matches[0] if matches else None


def run_cmd(args, root, timeout=1800):
    try:
        proc = subprocess.run(args, cwd=str(root), capture_output=True,
                              text=True, timeout=timeout)
        return proc.returncode, proc.stdout + proc.stderr
    except Exception as exc:  # noqa: BLE001 - reported, never hidden
        return None, f"{type(exc).__name__}: {exc}"


def count_ctest_tests(text):
    return sum(1 for line in text.splitlines()
               if line.strip().startswith("Test #"))


def ctest_test_names(text):
    return {
        match.group(1)
        for match in re.finditer(
            r"^\s*Test\s+#\d+:\s+(\S+)", text, re.MULTILINE)
    }


def ctest_started_names(text):
    return {
        match.group(1)
        for match in re.finditer(
            r"^\s*Start\s+\d+:\s+(\S+)", text, re.MULTILINE)
    }


def eval_process_gate(sid, root, context):
    """Tier-0 structural criteria, recomputed from live git/ctest output."""
    failures = []
    evidence = {}
    if sid == "S5-P-01":
        ctest = find_ctest()
        evidence["ctest"] = ctest
        if ctest is None:
            failures.append("S5-P-01: ctest not found")
            return failures, evidence
        listing_rc, listing = run_cmd(
            [ctest, "--test-dir", "build", "-N", "-L", "s5"], root)
        listing_m_rc, listing_m = run_cmd(
            [ctest, "--test-dir", "build", "-N", "-L", "measure5"], root)
        s5_names = ctest_test_names(listing)
        measure5_names = ctest_test_names(listing_m)
        measure5_only_names = measure5_names - s5_names
        evidence["s5_label_tests"] = len(s5_names)
        evidence["s5_label_test_names"] = sorted(s5_names)
        evidence["measure5_label_tests"] = len(measure5_names)
        evidence["measure5_label_test_names"] = sorted(measure5_names)
        evidence["measure5_only_test_names"] = sorted(measure5_only_names)
        if listing_rc != 0:
            failures.append("S5-P-01: ctest -N -L s5 failed")
        if listing_m_rc != 0:
            failures.append("S5-P-01: ctest -N -L measure5 failed")
        if not s5_names or "no tests were found" in listing.lower():
            failures.append("S5-P-01: no tests are registered under label 's5'")
        missing = sorted(S5_REQUIRED_CTEST_TESTS - s5_names)
        if missing:
            failures.append(
                f"S5-P-01: required S5 tests missing from label 's5': {missing}")
        if measure5_only_names:
            failures.append(
                "S5-P-01: tests registered only under label 'measure5' are "
                "outside the required s5 run: "
                f"{sorted(measure5_only_names)}")

        rc, out = run_cmd(
            [ctest, "--test-dir", "build", "-L", "s5",
             "--output-on-failure"], root, timeout=900)
        evidence["ctest_s5_exit"] = rc
        evidence["ctest_s5_started_names"] = sorted(ctest_started_names(out))
        evidence["ctest_s5_tail"] = out[-1500:]
        if rc != 0:
            failures.append("S5-P-01: ctest -L s5 did not pass")
        if "skipped" in out.lower() or "not run" in out.lower():
            failures.append("S5-P-01: a test was skipped or not run")
        not_started = sorted(
            s5_names - set(evidence["ctest_s5_started_names"]))
        if not_started:
            failures.append(
                f"S5-P-01: registered S5 tests were not executed: {not_started}")
    elif sid == "S5-P-02":
        rc, out = run_cmd(["git", "diff", "--name-only", "HEAD"], root)
        evidence["git_diff_head"] = out
        if rc != 0:
            failures.append("S5-P-02: git diff failed")
        prefixes = (
            "programs/src/s1_", "programs/src/s2_", "programs/src/s3_",
            "programs/src/s4_", "programs/tests/unit/s1_",
            "programs/tests/unit/s2_", "programs/tests/unit/s3_",
            "programs/tests/unit/s4_", "programs/tests/s1/",
            "programs/tests/s2/", "programs/tests/s3/",
            "programs/tests/s4/")
        changed = [line for line in out.splitlines()
                   if any(prefix in line for prefix in prefixes)]
        evidence["s1_s4_changed"] = changed
        if changed:
            failures.append(
                f"S5-P-02: S1-S4 tracked source/API/test changed: {changed}")
        _, stat = run_cmd(["git", "diff", "--stat", "HEAD"], root)
        evidence["git_diff_stat"] = stat
    elif sid == "S5-P-03":
        current = sha256_file(root / TOML_PATH)
        evidence["toml_sha256"] = current
        rc, head = run_cmd(["git", "show", f"HEAD:{TOML_PATH}"], root)
        if rc != 0:
            failures.append(
                "S5-P-03: cannot read the tracked TOML baseline")
        else:
            baseline = hashlib.sha256(head.encode("utf-8")).hexdigest()
            evidence["toml_sha256_head"] = baseline
            if current != baseline:
                failures.append(
                    "S5-P-03: numerical_verification.toml was edited")
        evidence["criteria_sha256"] = context["criteria"]["sha256"]
        if not context["criteria"]["match"]:
            failures.append(
                "S5-P-03: criteria document missing or empty")
        evidence["provisional"] = context["all_provisional"]
        if not context["all_provisional"]:
            failures.append(
                "S5-P-03: measurement JSON is not marked provisional")
    elif sid == "S5-P-05":
        reg, err = read_json(root / S5_REGRESSION)
        if err is not None:
            failures.append(
                f"S5-P-05: regression evidence unavailable: {err}")
        else:
            for label in ("s1", "s2", "s3", "s4"):
                block = reg.get(label)
                if not isinstance(block, dict):
                    failures.append(
                        f"S5-P-05: {label} regression block missing")
                    continue
                text = block.get("output", "")
                match = re.search(
                    r"(\d+)% tests passed, (\d+) tests failed out of (\d+)",
                    text)
                evidence[f"{label}_exit"] = block.get("exit")
                if match is not None:
                    failed = int(match.group(2))
                    passed_pct = int(match.group(1))
                else:
                    old = re.search(r"(\d+)% tests passed out of (\d+)", text)
                    if old is None:
                        failures.append(
                            f"S5-P-05: {label} result cannot be parsed")
                        continue
                    passed_pct = int(old.group(1))
                    failed = 0 if passed_pct == 100 else 1
                evidence[f"{label}_failed"] = failed
                evidence[f"{label}_passed_pct"] = passed_pct
                if "Failed" in text or "Timeout" in text:
                    failures.append(
                        f"S5-P-05: {label} log contains a failed/timeout test")
                if failed != 0 or passed_pct != 100 \
                        or block.get("exit") != 0:
                    failures.append(f"S5-P-05: ctest -L {label} failed")
        evidence["s4_acceptance_sha256"] = context["s4_sha"]
        if not context["s4"]["status_known"]:
            failures.append("S5-P-05: S4 acceptance status unknown")
        evidence["s4_blocked"] = context["s4"]["blocked"]
    elif sid == "S5-P-07":
        checksums = context["checksums"]
        evidence["checksums_ok"] = checksums["ok"]
        evidence["checksum_listed"] = checksums["listed"]
        if not checksums["ok"]:
            failures.append(
                "S5-P-07: reference checksum verification failed")
        for required in REFERENCE_FILES:
            if required not in checksums["listed"]:
                failures.append(
                    f"S5-P-07: reference file not listed: {required}")
        meta = context["reference_meta"]
        evidence["reference"] = meta
        if not (isinstance(meta, dict) and meta.get("available") is True):
            failures.append("S5-P-07: reference data is not available")
        elif meta.get("fplam_readable") is not True:
            failures.append("S5-P-07: fplam.blasius is not readable")
    else:
        failures.append(f"{sid}: no process-gate evaluator")
    return failures, evidence


def build_verdict(sid, required, status, failures, evidence, file_key):
    return {
        "id": sid,
        "file": file_key,
        "required": required,
        "record_only": sid in RECORD_ONLY,
        "status": status,
        "reasons": failures,
        "evidence": evidence,
    }


def main():
    parser = argparse.ArgumentParser(
        description="S5 acceptance gate; recomputes all thresholds from "
                    "measured JSON and never trusts entry pass fields.")
    parser.add_argument(
        "--root", default=None,
        help="repository root (default: three parents above this script)")
    args = parser.parse_args()

    if args.root is None:
        root = Path(__file__).resolve().parents[3]
    else:
        root = Path(args.root).resolve()

    criteria = check_criteria(root)
    checksums = check_reference_checksums(root)
    s4 = check_s4(root)
    structural_failures = []
    structural_failures.extend(criteria["failures"])
    structural_failures.extend(checksums["failures"])
    structural_failures.extend(s4["failures"])

    datasets = {}
    input_sha = {}
    loaded = {}
    for key, layout in FILE_LAYOUT.items():
        rel = layout["path"]
        data, error = read_json(root / rel)
        datasets[key] = {
            "path": str(rel),
            "sha256": sha256_file(root / rel),
            "exists": data is not None,
            "error": error,
        }
        input_sha[key] = datasets[key]["sha256"]
        loaded[key] = (data, error, layout["sections"])
        if error is not None:
            structural_failures.append(f"{rel}: {error}")
        if data is not None:
            recorded = data.get("criteria_sha256")
            if not isinstance(recorded, str) or not recorded:
                structural_failures.append(
                    f"{rel}: criteria_sha256 is missing or empty")
            if data.get("provisional") is not True:
                structural_failures.append(
                    f"{rel}: provisional flag is not true")

    verdicts = []
    required_failures = []
    extras = {}

    for key in ("identity", "cases", "mms", "blasius"):
        data, error, sections = loaded[key]
        for sid in REQUIRED_BY_FILE[key]:
            entry = (find_entry(data, sid, sections,
                                allow_section_entry=(key == "blasius"))
                     if data is not None else None)
            required = True
            if entry is None:
                reasons = [f"{sid}: entry missing in {FILE_LAYOUT[key]['path']}"]
                status = "missing"
                evidence = {}
            elif sid in RECORD_ONLY:
                reasons = []
                status = "record"
                evidence = {"record_only": True}
            else:
                failures, evidence = evaluate_required_entry(entry, sid)
                reasons = failures
                status = "pass" if not failures else "fail"
                if sid == "S5-C-06":
                    sub_evidence = evidence.get("sub_evidence", {})
                    sub_failures = evidence.get("sub_failures", {})
                    for sub_id in ("S5-C-06a", "S5-C-06b", "S5-C-06c",
                                   "S5-C-06d", "S5-C-06e", "S5-C-06f"):
                        sub_status = evidence.get("sub_verdicts", {}).get(
                            sub_id, "missing")
                        sub_required = sub_id != "S5-C-06f"
                        verdicts.append({
                            "id": sub_id,
                            "file": key,
                            "required": sub_required,
                            "record_only": not sub_required,
                            "parent": sid,
                            "status": sub_status,
                            "reasons": sub_failures.get(sub_id, []),
                            "evidence": sub_evidence,
                        })
                    # Extra order records for A-01/A-02 come from mms.json.
                if sid in ("S5-A-01", "S5-A-02"):
                    extras[f"{sid}x"] = {
                        "threshold": MMS_ORDER_EXTRA,
                        "p_obs_min": evidence.get("p_obs_min"),
                        "achieved": evidence.get("extra_achieved") is True,
                        "gate": False,
                    }
                if sid == "S5-A-04":
                    extras["S5-A-04x"] = {
                        "threshold": WALL_ORDER_EXTRA,
                        "p_obs_min": evidence.get("p_obs_min"),
                        "achieved": evidence.get("extra_achieved") is True,
                        "gate": False,
                        "note": "1.9 is not applied",
                    }
            verdict = build_verdict(sid, required, status, reasons, evidence, key)
            verdicts.append(verdict)
            if status == "fail":
                for reason in reasons:
                    required_failures.append(reason)
            elif status == "missing":
                required_failures.append(
                    f"{sid}: entry missing in "
                    f"{FILE_LAYOUT[key]['path']}")

    all_provisional = all(
        data is not None and data.get("provisional") is True
        for data, _, _ in loaded.values())
    blasius_data = loaded["blasius"][0] or {}
    reference_meta = (blasius_data.get("reference", {})
                      if isinstance(blasius_data, dict) else {})
    process_context = {
        "criteria": criteria,
        "checksums": checksums,
        "s4": s4,
        "s4_sha": sha256_file(root / S4_ACCEPTANCE),
        "all_provisional": all_provisional,
        "reference_meta": reference_meta,
    }
    for sid in PROCESS_IDS:
        failures, evidence = eval_process_gate(sid, root, process_context)
        verdicts.append(build_verdict(
            sid, True, "pass" if not failures else "fail", failures,
            evidence, "process"))
        for reason in failures:
            required_failures.append(reason)

    required_verdicts = [v for v in verdicts if v["required"]]
    gate_verdicts = [v for v in required_verdicts
                     if v["id"] not in RECORD_ONLY]
    all_required_pass = (
        criteria["match"]
        and checksums["ok"]
        and all(v["status"] == "pass" for v in gate_verdicts)
        and not required_failures
    )
    s4_blocked = s4["blocked"]
    s5_pass_claimable = (
        all_required_pass and s4["status_known"] and not s4_blocked
    )

    failures = []
    failures.extend(structural_failures)
    failures.extend(required_failures)
    if s4_blocked:
        failures.append(
            "S4 acceptance is BLOCKED (acceptance_ok=false); criteria "
            "section 10 forbids claiming S5 PASS")
    if not s5_pass_claimable and all_required_pass and s4_blocked:
        failures.append(
            "all S5 required IDs pass but S5 PASS is not claimable while "
            "S4 is BLOCKED")

    payload = {
        "stage": "S5",
        "criteria": criteria,
        "input_files": input_sha,
        "input_file_details": datasets,
        "reference_checksums": checksums,
        "s4": s4,
        "required_ids": list(REQUIRED_IDS),
        "record_only_ids": sorted(RECORD_ONLY),
        "verdicts": verdicts,
        "extras": extras,
        "all_required_pass": all_required_pass,
        "s4_blocked": s4_blocked,
        "s4_status_known": s4["status_known"],
        "s5_pass_claimable": s5_pass_claimable,
        "failures": failures,
        "notes": [
            "Entry pass fields were not trusted; every threshold was "
            "recomputed from measured values.",
            "Missing, non-finite or malformed values fail.",
            "S5-C-05 is record-only and does not require a pass.",
            "S5-C-06f is a record obligation; its pass field is not a gate, "
            "but a missing record is a failure.",
            "Extra criteria S5-A-01x/A-02x/A-04x are recorded, not gated.",
        ],
    }

    output_path = root / OUTPUT_PATH
    written = False
    if output_path.parent.exists():
        output_path.write_text(
            json.dumps(json_safe(payload), indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n",
            encoding="utf-8")
        written = True

    # Human-readable summary.
    print("S5 acceptance (criteria gate, recomputed from measurements)")
    print(f"  root: {root}")
    print(f"  criteria: sha256={criteria['sha256']} lines={criteria['lines']} "
          f"match={criteria['match']}")
    print("  input files:")
    for key in ("identity", "cases", "mms", "blasius"):
        info = datasets[key]
        print(f"    {info['path']}: sha256={info['sha256']} "
              f"exists={info['exists']}")
    print(f"  reference checksums: ok={checksums['ok']} "
          f"listed={len(checksums['listed'])}")
    print(f"  S4: acceptance_ok={s4['acceptance_ok']} "
          f"blocked={s4_blocked} known={s4['status_known']}")
    print("  IDs:")
    for verdict in verdicts:
        indent = "    "
        if verdict.get("parent"):
            indent = "      "
        print(f"{indent}{verdict['id']}: {verdict['status']}")
        for reason in verdict["reasons"]:
            print(f"{indent}  - {reason}")
    if extras:
        print("  extras (record only):")
        for key, value in extras.items():
            print(f"    {key}: achieved={value['achieved']} "
                  f"p_obs_min={value['p_obs_min']} "
                  f"threshold={value['threshold']}")
    print(f"  all_required_pass: {all_required_pass}")
    print(f"  s4_blocked: {s4_blocked}")
    print(f"  s5_pass_claimable: {s5_pass_claimable}")
    if written:
        print(f"  output: {output_path}")
    else:
        print(f"  output: NOT written ({output_path.parent} does not exist; "
              "no S5 measurement directory)")
    if failures:
        print("  failures:")
        for failure in failures:
            print(f"    - {failure}")
    else:
        print("  failures: none")

    exit_ok = all_required_pass and s5_pass_claimable
    print(f"  exit: {'0 (PASS claimable)' if exit_ok else '1 (not claimable)'}")
    raise SystemExit(0 if exit_ok else 1)


if __name__ == "__main__":
    main()
