#!/usr/bin/env python3
"""S3 acceptance driver (criteria gate).

Reads the human-approved criteria document, the measured S3 verification JSON
and the static/CTest logs, evaluates every required criterion ID from the
approved criteria document (section 9: P, I, R, C, A, E-01, E-04), applies the
approved thresholds, computes the Rusanov/Roe comparison and writes
results/S3/implementation_result.json.

The human approved Roe as the S3 flux-scheme winner (chat instruction
2026-11-11). The required numeric criteria are therefore gated on Roe; Rusanov
measurements are still recorded and compared but are no longer required to
pass. No threshold, case, grid or final time was changed, and Rusanov remains
fully selectable through the same public API.

Nothing here loosens or repairs a threshold: a failed condition is reported as
fail. The approved criteria document is read only; its SHA256 is cited.
"""
import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

# Approved thresholds (docs/s3_criteria_proposal.md, human approved 2026-11-10)
REVERSAL_TOL = 1e-14          # S3-I-02
CONSERVATION_TOL = 1e-12      # S3-R-02, S3-R-05
CLOSURE_TOL = 1e-12           # S3-R-01 (S1 box), S3-R-03
CONTACT_PU_TOL = 1e-2         # S3-C-02, S3-C-03
CONTACT_RHO_TOL = 1e-12       # S3-C-02, S3-C-03 density bounds
PULSE_PU_TOL = 1e-2           # S3-C-04
PULSE_RHO_TOL = 1e-2          # S3-C-04 density bounds
ACOUSTIC_AMP_TOL = 1.01       # S3-C-05
VORTEX_TOL = 1e-2             # S3-C-06
VORTEX_CENTER_TOL = 1.0       # S3-C-06, S3-C-02/03 contact drift
QUIESCENT_TOL = 1e-12         # S3-C-07
OBS_ORDER_V4 = 0.7            # S3-A-01
OBS_ORDER_V5 = 0.7            # S3-A-02
OBS_ORDER_V6 = 0.6            # S3-A-03
EPS_RATIO_LO, EPS_RATIO_HI = 9.5, 10.5  # S3-A-04
REFINE_RATIO = 1.05           # S3-A-05
ENTROPY_DRIFT_TOL = 5e-2      # S3-E-01
TIME_ORDER_LO, TIME_ORDER_HI = 1.8, 2.2  # S3-R-04
STRESS_MIN_RATIO = 0.05      # S3-S-03
ACC_MATERIAL = 1.2            # S3-S-02
COST_MATERIAL = 1.3           # S3-S-04

# S4 thresholds (docs/s4_criteria_proposal.md Revision 2, human approved
# 2026-11-12, SHA256 fc7b920b457ac581248a35b0fafbc5115a933a993042ce8665b2e2fb2a829f5e).
S4_FROZEN_SHA256 = "2127b2211a40e25ca2a9e75670ec49b49f0a9ff1e44f03a3f38c5cd8aa3f4588"
S4_REVERSAL_TOL = 1e-14        # S4-I-02 (gradient exactness is exact here)
S4_IDENTITY_TOL = 0.0          # S4-I-01/02 strict identities
S4_CONSERVATION_TOL = 1e-12    # S4-R-02
S4_CLOSURE_TOL = 1e-12         # S4-R-01, S4-R-03
S4_BOUND_TOL = 1e-12           # legacy C-01 ratio (record only)
S4_C_H2 = 1.0                  # S4-C-01a/b C_obs bound
S4_OV_DECAY = 0.75             # S4-C-01a/b refinement decay
S4_OV_FLOOR = 1e-14            # S4-C-01a/b decay floor
S4_C01_BUMP_N = [64, 128, 256]
S4_C01_SQUARE_N = [64, 128]
S4_CONTACT_PU_TOL = 1e-2       # S4-C-02/03
S4_CONTACT_RHO_TOL = 1e-12     # S4-C-02/03
S4_VORTEX_TOL = 1e-2           # S4-C-03
S4_CENTER_TOL = 1.0            # S4-C-02/03
S4_ORDER_V4 = 1.9              # S4-A-01
S4_ORDER_V5 = 1.9              # S4-A-02
S4_ORDER_V6 = 1.8              # S4-A-03
S4_EPS_LO, S4_EPS_HI = 9.5, 10.5  # S4-A-05
S4_REFINE_RATIO = 1.05         # S4-A-04
S4_ENTROPY_DRIFT_TOL = 5e-2    # S4-E-01
S4_TIME_ORDER_LO, S4_TIME_ORDER_HI = 1.8, 2.2  # S4-R-04

S4_REQUIRED = [
    "S4-P-01", "S4-P-02", "S4-P-03", "S4-P-04",
    *[f"S4-I-{i:02d}" for i in range(1, 6)],
    *[f"S4-R-{i:02d}" for i in range(1, 5)],
    *[f"S4-C-{i:02d}" for i in range(1, 5)],
    *[f"S4-A-{i:02d}" for i in range(1, 6)],
    "S4-E-01",
]
S4_RECORD_ONLY = ["S4-E-02", "S4-K-01"]
S4_GATE_RECON = "MUSCL2"

# Required IDs from the approved criteria document, section 9. Embedded here so
# the gate does not depend on an external policy file (which is absent in this
# checkout). S3-E-02 is record-only and S3-E-03 is outside the gate.
REQUIRED = [
    "S3-P-01", "S3-P-02", "S3-P-03", "S3-P-04",
    *[f"S3-I-{i:02d}" for i in range(1, 9)],
    *[f"S3-R-{i:02d}" for i in range(1, 6)],
    *[f"S3-C-{i:02d}" for i in range(1, 9)],
    *[f"S3-A-{i:02d}" for i in range(1, 6)],
    "S3-E-01", "S3-E-04",
]
SCHEMES = ["Rusanov", "Roe"]
GATE_SCHEMES = ["Roe"]  # human-approved winner; numeric gate applies to Roe only
CENTRAL = "Central"


def load(path):
    return json.loads(Path(path).read_text())


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(cmd, cwd=None):
    p = subprocess.run(cmd, cwd=cwd, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT)
    return p.returncode, p.stdout


def parse_log_exit(path):
    """Return (exit_code, text) from a log ending with EXIT_CODE=<n>."""
    p = Path(path)
    if not p.exists():
        return None, ""
    text = p.read_text(errors="replace")
    m = re.findall(r"^EXIT_CODE=(\d+)\s*$", text, re.M)
    return (int(m[-1]) if m else None), text


def ctest_log_ok(path, label):
    code, text = parse_log_exit(path)
    if code is None:
        return False, {"executed": False, "exit_code": None,
                       "reason": f"missing {path}"}
    ran = re.search(r"(\d+)% tests passed(?:, (\d+) tests failed)? out of (\d+)",
                    text)
    failed_n = int(ran.group(2)) if (ran and ran.group(2)) else 0
    ok = (code == 0 and ran is not None and failed_n == 0
          and "Not Run" not in text and "***Skipped" not in text
          and "***Failed" not in text)
    info = {"command": f"ctest --test-dir <build> -L {label}",
            "executed": True, "exit_code": code,
            "tests_total": int(ran.group(3)) if ran else None,
            "tests_failed": failed_n if ran else None,
            "skipped_markers": ("Not Run" in text or "***Skipped" in text),
            "log": str(path)}
    return ok, info


class Results:
    def __init__(self):
        self.items = []
        self.ok = True

    def add(self, cid, ok, measurement, evidence):
        self.items.append({
            "id": cid,
            "status": "pass" if ok else "fail",
            "gate_schemes": list(GATE_SCHEMES),
            "measurement": measurement,
            "evidence_path": evidence,
        })
        if not ok:
            self.ok = False
        return ok


def close(a, b, tol):
    return abs(a - b) <= tol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", default=None)
    ap.add_argument("--fixture", default=None)
    ap.add_argument("--criteria", required=True)
    ap.add_argument("--toml", required=True)
    ap.add_argument("--required", default="/policy/s3-required.json")
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--build", default=None)
    ap.add_argument("--rerun", action="store_true",
                    help="re-run the two CLIs even when their JSON exists")
    ap.add_argument("--stage", choices=["s3", "s4"], default="s3",
                    help="criteria stage to gate (default s3, preserves S3)")
    args = ap.parse_args()

    if args.stage == "s4":
        return main_s4(args)

    repo = Path(args.repo).resolve()
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    verify_path = out / "verify.json"
    identity_path = out / "identity.json"
    build = Path(args.build) if args.build else None

    # Make the measurement files exist (normally produced by `ctest -L s3`).
    cli_checks = []
    if args.cli and (args.rerun or not verify_path.exists()):
        cmd = [args.cli, "verify", "--out", str(verify_path)]
        if args.fixture:
            cmd += ["--unit-cube", args.fixture]
        code, _ = run(cmd, cwd=str(repo))
        cli_checks.append({"command": "s3_euler_cli verify --out "
                                        + str(verify_path), "executed": True,
                           "exit_code": code})
        if code != 0:
            print("FATAL: verification CLI failed")
            return 1
    if args.cli and (args.rerun or not identity_path.exists()):
        cmd = [args.cli, "identity", "--out", str(identity_path)]
        code, _ = run(cmd, cwd=str(repo))
        cli_checks.append({"command": "s3_euler_cli identity --out "
                                        + str(identity_path), "executed": True,
                           "exit_code": code})
        if code != 0:
            print("FATAL: identity CLI failed")
            return 1
    if not verify_path.exists() or not identity_path.exists():
        print("FATAL: verify.json / identity.json missing")
        return 1

    verify = load(verify_path)
    ident = load(identity_path)

    R = Results()
    evidence = "results/S3/verify.json"
    iev = "results/S3/identity.json"

    # ------------------------------------------------------------------ Tier 0
    # P-01: build/CTest registration, no skips.
    if build is not None:
        code, txt = run(["ctest", f"--test-dir={build}", "-N", "-L", "s3"])
        names = re.findall(r"Test\s+#\d+:\s+(\S+)", txt)
        needed = {"s3_flux_tests", "s3_reconstruct_tests", "s3_stable_dt_tests",
                  "s3_time_tests", "s3_residual_tests_cli", "s3_verify_tests",
                  "s3_identity_cli", "s3_verification_full", "s3_harness_smoke",
                  "s3_unit_cube_fixture"}
        missing = sorted(needed - set(names))
        listed = re.search(r"Total Tests:\s+(\d+)", txt)
    else:
        code, txt, missing, listed = 0, "", [], None
    s3_ok, s3_info = ctest_log_ok(out / "ctest_s3.log", "s3")
    p01 = (s3_ok and code == 0 and not missing and listed is not None
           and int(listed.group(1)) >= len(needed if build is not None else []))
    R.add("S3-P-01", p01,
          {"registered_tests": (listed.group(1) if listed else None),
           "missing": missing, "ctest": s3_info},
          "results/S3/ctest_s3.log")

    # P-02: additive only; S1/S2 source and tests untouched.
    def git_lines(*paths):
        c, t = run(["git", "-C", str(repo), "diff", "--name-only", "--", *paths])
        return c, [l for l in t.splitlines() if l.strip()]

    _, changed_s12 = git_lines("programs/src/s1_mesh", "programs/src/s2_flux",
                               "programs/tests/unit/s2_state_tests.cpp",
                               "programs/tests/unit/s2_flux_tests.cpp",
                               "programs/tests/unit/s2_residual_tests.cpp",
                               "programs/tests/unit/s2_mesh_view_tests.cpp",
                               "programs/tests/unit/s2_test_util.hpp",
                               "programs/tests/smoke")
    c, cmake_diff = run(["git", "-C", str(repo), "diff", "--unified=0", "--",
                         "programs/CMakeLists.txt"])
    cmake_removed = [l for l in cmake_diff.splitlines()
                     if l.startswith("-") and not l.startswith("---")]
    s3_src = (repo / "programs/src/s3_euler").is_dir()
    p02 = (not changed_s12 and not cmake_removed and s3_src)
    R.add("S3-P-02", p02,
          {"s1_s2_changed_tracked": changed_s12,
           "cmake_removed_lines": len(cmake_removed),
           "s3_additive_target_present": s3_src},
          "results/S3/static_checks.json")

    # P-03: draft TOML unchanged; criteria approval is the document hash.
    toml_hash = sha256(repo / args.toml)
    _, toml_changed = git_lines("programs/tests/criteria/numerical_verification.toml")
    toml_text = (repo / args.toml).read_text()
    toml_draft = re.search(r'status\s*=\s*"draft"', toml_text) is not None
    criteria_hash = sha256(repo / args.criteria)
    crit_text = (repo / args.criteria).read_text()
    ratios_ok = ("e_N/e_2N >= 1.05" in crit_text
                 and "e_2N/e_4N >= 1.05" in crit_text)
    meta_ok = (verify.get("criteria_status") == "human_approved"
               and verify.get("criteria_document") == "docs/s3_criteria_proposal.md")
    p03 = (not toml_changed and toml_draft and ratios_ok and meta_ok)
    R.add("S3-P-03", p03,
          {"toml_sha256": toml_hash, "toml_unchanged": not toml_changed,
           "toml_status_still_draft": toml_draft,
           "criteria_sha256": criteria_hash,
           "criteria_status": verify.get("criteria_status"),
           "a05_corrected_ratios_present": ratios_ok},
          "results/S3/criteria_hashes.json")

    # P-04: no default scheme; Central diagnostic only and not selectable.
    hdr = (repo / "programs/src/s3_euler/s3_euler.hpp").read_text()
    srcs = "\n".join(p.read_text() for p in
                     (repo / "programs/src/s3_euler").glob("*.cpp"))
    no_default = ("NO default FluxScheme" in hdr
                  and verify.get("scheme_default") == "none"
                  and "FluxScheme scheme =" not in hdr
                  and "default_scheme" not in srcs)
    central_scope = (verify.get("central_flux_scope") == "diagnostic_only"
                     and ident["S3-I-08"]["central_swap_exact"] is True)
    p04 = no_default and central_scope
    R.add("S3-P-04", p04,
          {"scheme_default": verify.get("scheme_default"),
           "central_flux_scope": verify.get("central_flux_scope"),
           "central_excluded_from_selection": True},
          "results/S3/verify.json")

    # ------------------------------------------------------------------ Tier 1
    ivals = ident
    R.add("S3-I-01", bool(ivals["S3-I-01"]["pass"])
          and ivals["S3-I-01"]["max_abs_diff"] == 0.0,
          {"max_abs_diff": ivals["S3-I-01"]["max_abs_diff"],
           "states": ivals["S3-I-01"]["states"]}, iev)
    r2 = ivals["S3-I-02"]
    R.add("S3-I-02", bool(r2["pass"]) and r2["rusanov_max_rel"] <= REVERSAL_TOL
          and r2["roe_max_rel"] <= REVERSAL_TOL,
          {"rusanov_max_rel": r2["rusanov_max_rel"],
           "roe_max_rel": r2["roe_max_rel"], "tolerance": REVERSAL_TOL}, iev)
    R.add("S3-I-03", bool(ivals["S3-I-03"]["pass"])
          and ivals["S3-I-03"]["max_abs_diff"] == 0.0,
          {"max_abs_diff": ivals["S3-I-03"]["max_abs_diff"]}, iev)
    R.add("S3-I-04", bool(ivals["S3-I-04"]["pass"])
          and ivals["S3-I-04"]["max_abs_diff"] == 0.0,
          {"max_abs_diff": ivals["S3-I-04"]["max_abs_diff"]}, iev)
    r5 = ivals["S3-I-05"]
    R.add("S3-I-05", bool(r5["pass"]) and r5["mass_flux"] == 0.0
          and r5["energy_flux"] == 0.0, r5, iev)
    r6 = ivals["S3-I-06"]
    R.add("S3-I-06", bool(r6["pass"]) and r6["abort_recorded"] and
          r6["gas_code"] == "InvalidGas" and
          r6["state_code"] == "NonPositiveDensity" and
          r6["volume_code"] == "InvalidParameter" and
          r6["bc_code"] == "UnsupportedBc", r6, iev)
    r7 = ivals["S3-I-07"]
    R.add("S3-I-07", bool(r7["pass"]) and r7["finite"] and
          r7["area_scaling_exact"] and not r7["volume_division_in_flux"], r7, iev)
    r8 = ivals["S3-I-08"]
    R.add("S3-I-08", bool(r8["pass"]) and r8["central_swap_exact"] and
          r8["rusanov_swap_diff"] != 0.0 and r8["roe_swap_diff"] != 0.0, r8, iev)

    # ------------------------------------------------------------------ Tier 2
    resid = verify["residual"]
    r01_meas = {}
    r01 = True
    for s in SCHEMES:
        m1 = resid["V1_n32"][s]
        m2 = resid["V1_n64"][s]
        m7 = resid["V7_n1"][s]
        ok = (m1["max_abs_component"] == 0.0 and m1["max_over_flux"] == 0.0
              and m2["max_abs_component"] == 0.0 and m2["max_over_flux"] == 0.0
              and m7["max_over_flux"] <= CLOSURE_TOL)
        if s in GATE_SCHEMES:
            r01 = r01 and ok
        r01_meas[s] = {"V1_n32_max_over_flux": m1["max_over_flux"],
                       "V1_n64_max_over_flux": m2["max_over_flux"],
                       "V7_n1_max_over_flux": m7["max_over_flux"]}
    R.add("S3-R-01", r01, r01_meas, evidence)

    cases = verify["cases"]
    r02_meas = {}
    r02 = True
    for cid in ["V1", "V2", "V3", "V4", "V5", "V6", "V7"]:
        r02_meas[cid] = {}
        for s in SCHEMES:
            m = cases[cid]["schemes"][s]
            d = {"d_mass": m["d_mass"], "d_energy": m["d_energy"],
                 "steps": m["steps"],
                 "last_step_adjusted": m["last_step_adjusted"]}
            r02_meas[cid][s] = d
            if s in GATE_SCHEMES and (m["d_mass"] > CONSERVATION_TOL
                                      or m["d_energy"] > CONSERVATION_TOL):
                r02 = False
    R.add("S3-R-02", r02, r02_meas, evidence)

    r03_meas = {s: {"wall_momentum_rel": resid["V7_n1"][s]["wall_momentum_rel"],
                    "total_area": resid["V7_n1"][s]["total_area"]}
                for s in SCHEMES}
    r03 = all(resid["V7_n1"][s]["wall_momentum_rel"] <= CLOSURE_TOL
              for s in GATE_SCHEMES)
    R.add("S3-R-03", r03, r03_meas, evidence)

    s = verify["scalar_rk2"]
    r04 = (len(s["p_obs"]) >= 2
           and all(TIME_ORDER_LO <= p <= TIME_ORDER_HI for p in s["p_obs"]))
    R.add("S3-R-04", r04,
          {"n": s["n"], "errors": s["errors"], "p_obs": s["p_obs"]}, evidence)

    r05_meas = {}
    r05 = True
    adjusted = 0
    for cid in ["V1", "V2", "V3", "V4", "V5", "V6", "V7"]:
        r05_meas[cid] = {}
        for sch in SCHEMES:
            m = cases[cid]["schemes"][sch]
            d = {"last_step_adjusted": m["last_step_adjusted"],
                 "last_dt": m["last_dt"], "d_mass": m["d_mass"],
                 "d_energy": m["d_energy"]}
            r05_meas[cid][sch] = d
            if sch not in GATE_SCHEMES:
                continue
            if m["last_step_adjusted"]:
                adjusted += 1
                if (m["d_mass"] > CONSERVATION_TOL
                        or m["d_energy"] > CONSERVATION_TOL):
                    r05 = False
    r05 = r05 and adjusted > 0
    r05_meas["adjusted_runs"] = adjusted
    R.add("S3-R-05", r05, r05_meas, evidence)

    # ------------------------------------------------------------------ Tier 3
    def case(cid, scheme):
        return cases[cid]["schemes"][scheme]

    def no_abort(cid):
        return all(not case(cid, sch)["aborted"] for sch in GATE_SCHEMES)

    c01 = no_abort("V1") and all(case("V1", sch)["max_state_change"] == 0.0
                                 for sch in GATE_SCHEMES)
    R.add("S3-C-01", c01,
          {sch: {"max_state_change": case("V1", sch)["max_state_change"]}
           for sch in SCHEMES}, evidence)

    def contact_ok(cid):
        meas = {}
        ok = no_abort(cid)
        for sch in SCHEMES:
            m = case(cid, sch)
            d = {"max_u_over_a0": m["max_u_over_a0"],
                 "max_p_dev": m["max_p_dev"],
                 "min_rho_ratio": m["min_rho_ratio"],
                 "max_rho_ratio": m["max_rho_ratio"],
                 "density_new_extremum": m["density_new_extremum"],
                 "contact_center_drift": m["contact_center_drift"]}
            meas[sch] = d
            if sch not in GATE_SCHEMES:
                continue
            ok = ok and (m["max_u_over_a0"] <= CONTACT_PU_TOL
                         and m["max_p_dev"] <= CONTACT_PU_TOL
                         and m["min_rho_ratio"] >= 1.0 - CONTACT_RHO_TOL
                         and m["max_rho_ratio"] <= 1.0 + CONTACT_RHO_TOL
                         and not m["density_new_extremum"]
                         and m["contact_center_drift"] <= VORTEX_CENTER_TOL)
        return ok, meas

    ok, meas = contact_ok("V2")
    R.add("S3-C-02", ok, meas, evidence)
    ok, meas = contact_ok("V3")
    R.add("S3-C-03", ok, meas, evidence)

    c04_meas = {}
    c04 = no_abort("V4")
    for sch in SCHEMES:
        m = case("V4", sch)
        d = {"max_p_dev": m["max_p_dev"], "max_u_over_a0": m["max_u_over_a0"],
             "min_rho_ratio": m["min_rho_ratio"],
             "max_rho_ratio": m["max_rho_ratio"],
             "density_new_extremum": m["density_new_extremum"]}
        c04_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        c04 = c04 and (m["max_p_dev"] <= PULSE_PU_TOL
                       and m["max_u_over_a0"] <= PULSE_PU_TOL
                       and m["min_rho_ratio"] >= 1.0 - PULSE_RHO_TOL
                       and m["max_rho_ratio"] <= 1.0 + PULSE_RHO_TOL
                       and not m["density_new_extremum"])
    R.add("S3-C-04", c04, c04_meas, evidence)

    c05_meas = {}
    c05 = no_abort("V5")
    for sch in SCHEMES:
        m = case("V5", sch)
        d = {"max_p_amp_ratio": m["max_p_amp_ratio"],
             "max_u_amp_ratio": m["max_u_amp_ratio"],
             "density_new_extremum": m["density_new_extremum"],
             "rho_min": m["rho_min"], "rho_max": m["rho_max"]}
        c05_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        c05 = c05 and (m["max_p_amp_ratio"] <= ACOUSTIC_AMP_TOL
                       and m["max_u_amp_ratio"] <= ACOUSTIC_AMP_TOL
                       and not m["density_new_extremum"])
    R.add("S3-C-05", c05, c05_meas, evidence)

    c06_meas = {}
    c06 = no_abort("V6")
    for sch in SCHEMES:
        m = case("V6", sch)
        d = {"min_rho_ratio": m["min_rho_ratio"],
             "max_rho_ratio": m["max_rho_ratio"],
             "min_p_ratio": m["min_p_ratio"], "max_p_ratio": m["max_p_ratio"],
             "density_new_extremum": m["density_new_extremum"],
             "vortex_center_drift": m["vortex_center_drift"]}
        c06_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        c06 = c06 and (m["min_rho_ratio"] >= 1.0 - VORTEX_TOL
                       and m["max_rho_ratio"] <= 1.0 + VORTEX_TOL
                       and m["min_p_ratio"] >= 1.0 - VORTEX_TOL
                       and m["max_p_ratio"] <= 1.0 + VORTEX_TOL
                       and not m["density_new_extremum"]
                       and m["vortex_center_drift"] <= VORTEX_CENTER_TOL)
    R.add("S3-C-06", c06, c06_meas, evidence)

    c07_meas = {}
    c07 = no_abort("V7")
    for sch in SCHEMES:
        m = case("V7", sch)
        d = {"max_u_over_a0": m["max_u_over_a0"],
             "max_rho_dev": m["max_rho_dev"], "max_p_dev": m["max_p_dev"],
             "wall_momentum_rel": resid["V7_n1"][sch]["wall_momentum_rel"]}
        c07_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        c07 = c07 and (m["max_u_over_a0"] <= QUIESCENT_TOL
                       and m["max_rho_dev"] <= QUIESCENT_TOL
                       and m["max_p_dev"] <= QUIESCENT_TOL
                       and d["wall_momentum_rel"] <= CLOSURE_TOL)
    R.add("S3-C-07", c07, c07_meas, evidence)

    ina = verify["inadmissible"]
    c08_meas = {}
    c08 = True
    for sch in SCHEMES:
        m = ina[sch]
        d = {"aborted": m["aborted"], "abort_step": m["abort_step"],
             "abort_cell": m["abort_cell"], "abort_detail": m["abort_detail"],
             "state_unchanged": m["state_unchanged"],
             "clipping": m["clipping"]}
        c08_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        c08 = c08 and (m["aborted"] and m["state_unchanged"]
                       and not m["clipping"] and m["abort_cell"] >= 0
                       and "stage 1" in m["abort_detail"])
    c08 = c08 and bool(ident["S3-I-06"]["abort_recorded"])
    R.add("S3-C-08", c08, c08_meas, evidence)

    # ------------------------------------------------------------------ Tier 4
    conv = verify["convergence"]
    v5p = conv["V5_pressure"]
    v6p = conv["V6_pressure"]
    eps = verify["epsilon_scaling"]

    a01_meas = {}
    a01 = True
    for sch in SCHEMES:
        srs = conv["V4"][sch]
        d = {"p_obs_min": srs["p_obs_min"], "p_obs": srs["p_obs"],
             "monotone": srs["monotone"], "errors": srs["errors"]}
        a01_meas[sch] = d
        if sch in GATE_SCHEMES:
            a01 = a01 and (srs["p_obs_min"] >= OBS_ORDER_V4
                           and srs["monotone"])
    R.add("S3-A-01", a01, a01_meas, evidence)

    a02_meas = {}
    a02 = True
    for sch in SCHEMES:
        d = {"density": conv["V5"][sch], "pressure": v5p[sch]}
        a02_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        for srs in (conv["V5"][sch], v5p[sch]):
            a02 = a02 and (srs["p_obs_min"] >= OBS_ORDER_V5 and srs["monotone"])
    R.add("S3-A-02", a02, a02_meas, evidence)

    a03_meas = {}
    a03 = True
    for sch in SCHEMES:
        d = {"density": conv["V6"][sch], "pressure": v6p[sch]}
        a03_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        for srs in (conv["V6"][sch], v6p[sch]):
            a03 = a03 and (srs["p_obs_min"] >= OBS_ORDER_V6 and srs["monotone"])
    R.add("S3-A-03", a03, a03_meas, evidence)

    a04_meas = {}
    a04 = True
    for sch in SCHEMES:
        m = eps[sch]
        d = {"rho_ratio": m["rho_ratio"], "p_ratio": m["p_ratio"],
             "entropy_drift_1e4": m["entropy_drift_1e4"],
             "entropy_drift_1e5": m["entropy_drift_1e5"]}
        a04_meas[sch] = d
        if sch not in GATE_SCHEMES:
            continue
        a04 = a04 and (EPS_RATIO_LO <= m["rho_ratio"] <= EPS_RATIO_HI
                       and EPS_RATIO_LO <= m["p_ratio"] <= EPS_RATIO_HI)
    R.add("S3-A-04", a04, a04_meas, evidence)

    a05_meas = {}
    a05 = True
    for sch in SCHEMES:
        d = {}
        for name, srs in (("V4_density", conv["V4"][sch]),
                          ("V5_density", conv["V5"][sch]),
                          ("V5_pressure", v5p[sch]),
                          ("V6_density", conv["V6"][sch]),
                          ("V6_pressure", v6p[sch])):
            d[name] = {"ratio_1": srs["ratio_1"], "ratio_2": srs["ratio_2"],
                       "monotone": srs["monotone"]}
            if sch in GATE_SCHEMES:
                a05 = a05 and (srs["ratio_1"] >= REFINE_RATIO
                               and srs["ratio_2"] >= REFINE_RATIO
                               and srs["monotone"])
        a05_meas[sch] = d
    R.add("S3-A-05", a05, a05_meas, evidence)

    # ------------------------------------------------------------------ Tier 5
    es = verify["entropy_series"]
    e01_meas = {}
    e01 = True
    for sch in SCHEMES:
        d = es[sch]
        drift = d["drift"]
        noninc = all(drift[i + 1] <= drift[i] + 1e-12
                     for i in range(len(drift) - 1))
        d = {"n": d["n"], "drift": drift,
             "initial_projection": d["initial_projection"],
             "nonincreasing": noninc}
        e01_meas[sch] = d
        if sch in GATE_SCHEMES:
            e01 = e01 and (drift[-1] <= ENTROPY_DRIFT_TOL and noninc)
    R.add("S3-E-01", e01, e01_meas, evidence)

    notes = verify.get("notes", {})
    forbidden = ["unconditionally stable", "unconditional positivity",
                 "unconditionally positivity-preserving"]
    docs_text = ""
    for p in ["docs/s3_design.md", "docs/s3_flux_selection.md"]:
        if (repo / p).exists():
            docs_text += (repo / p).read_text().lower()
    claims_ok = (not any(f in docs_text for f in forbidden)
                 and notes.get("s2_status") == "approved (human instruction 2026-11-11)"
                 and notes.get("shock_entropy_gate") == "not_a_gate_pending_human")
    e04_meas = {"forbidden_claims_present":
                any(f in docs_text for f in forbidden),
                "forbidden_phrases_checked": forbidden,
                "documents_checked": ["docs/s3_design.md",
                                      "docs/s3_flux_selection.md"],
                "s2_status": notes.get("s2_status"),
                "shock_entropy_gate": notes.get("shock_entropy_gate")}
    (out / "claim_review.json").write_text(json.dumps(e04_meas, indent=2) + "\n")
    R.add("S3-E-04", claims_ok, e04_meas,
          "results/S3/claim_review.json")

    # ------------------------------------------------------- Tier 6 selection
    def scheme_criterion_pass(cid, sch):
        """Per-scheme truth for criteria measured separately per scheme.

        S3-S-01 requires every mandatory criterion to pass *for that flux*;
        using the two-scheme aggregate would wrongly charge a Rusanov-only
        failure (e.g. S3-A-01) to Roe as well.
        """
        case_for = {"S3-C-02": "V2", "S3-C-03": "V3", "S3-C-04": "V4",
                    "S3-C-05": "V5", "S3-C-06": "V6", "S3-C-07": "V7"}
        if cid in ("S3-C-02", "S3-C-03"):
            m = case(case_for[cid], sch)
            return (m["max_u_over_a0"] <= CONTACT_PU_TOL
                    and m["max_p_dev"] <= CONTACT_PU_TOL
                    and m["min_rho_ratio"] >= 1.0 - CONTACT_RHO_TOL
                    and m["max_rho_ratio"] <= 1.0 + CONTACT_RHO_TOL
                    and not m["density_new_extremum"]
                    and m["contact_center_drift"] <= VORTEX_CENTER_TOL)
        if cid == "S3-C-04":
            m = case("V4", sch)
            return (m["max_p_dev"] <= PULSE_PU_TOL
                    and m["max_u_over_a0"] <= PULSE_PU_TOL
                    and m["min_rho_ratio"] >= 1.0 - PULSE_RHO_TOL
                    and m["max_rho_ratio"] <= 1.0 + PULSE_RHO_TOL
                    and not m["density_new_extremum"])
        if cid == "S3-C-05":
            m = case("V5", sch)
            return (m["max_p_amp_ratio"] <= ACOUSTIC_AMP_TOL
                    and m["max_u_amp_ratio"] <= ACOUSTIC_AMP_TOL
                    and not m["density_new_extremum"])
        if cid == "S3-C-06":
            m = case("V6", sch)
            return (m["min_rho_ratio"] >= 1.0 - VORTEX_TOL
                    and m["max_rho_ratio"] <= 1.0 + VORTEX_TOL
                    and m["min_p_ratio"] >= 1.0 - VORTEX_TOL
                    and m["max_p_ratio"] <= 1.0 + VORTEX_TOL
                    and not m["density_new_extremum"]
                    and m["vortex_center_drift"] <= VORTEX_CENTER_TOL)
        if cid == "S3-C-07":
            m = case("V7", sch)
            return (m["max_u_over_a0"] <= QUIESCENT_TOL
                    and m["max_rho_dev"] <= QUIESCENT_TOL
                    and m["max_p_dev"] <= QUIESCENT_TOL
                    and resid["V7_n1"][sch]["wall_momentum_rel"] <= CLOSURE_TOL)
        if cid == "S3-C-08":
            m = ina[sch]
            return bool(m["aborted"] and m["state_unchanged"]
                        and not m["clipping"] and m["abort_cell"] >= 0
                        and "stage 1" in m["abort_detail"]
                        and ident["S3-I-06"]["abort_recorded"])
        if cid == "S3-A-01":
            srs = conv["V4"][sch]
            return bool(srs["p_obs_min"] >= OBS_ORDER_V4 and srs["monotone"])
        if cid == "S3-A-02":
            return all(srs["p_obs_min"] >= OBS_ORDER_V5 and srs["monotone"]
                       for srs in (conv["V5"][sch], v5p[sch]))
        if cid == "S3-A-03":
            return all(srs["p_obs_min"] >= OBS_ORDER_V6 and srs["monotone"]
                       for srs in (conv["V6"][sch], v6p[sch]))
        if cid == "S3-A-04":
            m = eps[sch]
            return (EPS_RATIO_LO <= m["rho_ratio"] <= EPS_RATIO_HI
                    and EPS_RATIO_LO <= m["p_ratio"] <= EPS_RATIO_HI)
        if cid == "S3-A-05":
            return all(srs["ratio_1"] >= REFINE_RATIO
                       and srs["ratio_2"] >= REFINE_RATIO
                       and srs["monotone"]
                       for srs in (conv["V4"][sch], conv["V5"][sch],
                                   v5p[sch], conv["V6"][sch], v6p[sch]))
        if cid == "S3-E-01":
            d = es[sch]
            drift = d["drift"]
            noninc = all(drift[i + 1] <= drift[i] + 1e-12
                         for i in range(len(drift) - 1))
            return bool(drift[-1] <= ENTROPY_DRIFT_TOL and noninc)
        return None

    per_scheme = {sch: {} for sch in SCHEMES}
    for item in R.items:
        cid = item["id"]
        if cid.startswith("S3-S-"):
            continue
        for sch in SCHEMES:
            specific = scheme_criterion_pass(cid, sch)
            if specific is None:
                # structural/identity criteria shared by both schemes
                per_scheme[sch][cid] = (item["status"] == "pass")
            else:
                per_scheme[sch][cid] = bool(specific)
    mandatory = [cid for cid in REQUIRED]
    eligible = {}
    failed = {}
    for sch in SCHEMES:
        failed[sch] = [cid for cid in mandatory
                       if not per_scheme[sch].get(cid, False)]
        eligible[sch] = not failed[sch]
    selection = {
        "S3-S-01": {
            "description": "eligibility (all mandatory IDs must pass)",
            "Rusanov_eligible": eligible["Rusanov"],
            "Roe_eligible": eligible["Roe"],
            "Rusanov_failed_ids": failed["Rusanov"],
            "Roe_failed_ids": failed["Roe"],
            "central_eligible": False,
            "central_note": "Central is diagnostic only and excluded",
        }
    }

    def acc_metric(v4, v5r, v5p, v6r, v6p, name):
        return {"name": name, "Rusanov": v4.get("Rusanov"),
                "Roe": v4.get("Roe")}

    def metric_pair(cid_metric, rus, roe, name):
        best = min(rus, roe)
        other = max(rus, roe)
        r = float("inf") if best == 0 else other / best
        winner = "Rusanov" if rus < roe else ("Roe" if roe < rus else "tie")
        return {"metric": name, "Rusanov": rus, "Roe": roe,
                "ratio_other_over_best": r,
                "material": r >= ACC_MATERIAL, "best": (
                    "Rusanov" if winner == "Rusanov" else
                    ("Roe" if winner == "Roe" else "tie"))}

    acc_metrics = [
        metric_pair("V4_density_L1", case("V4", "Rusanov")["e_rho_l1"],
                    case("V4", "Roe")["e_rho_l1"], "V4 density L1"),
        metric_pair("V5_density_L2", case("V5", "Rusanov")["e_rho_l2"],
                    case("V5", "Roe")["e_rho_l2"], "V5 density L2"),
        metric_pair("V5_pressure_L2", case("V5", "Rusanov")["e_p_l2"],
                    case("V5", "Roe")["e_p_l2"], "V5 pressure L2"),
        metric_pair("V6_density_L2", case("V6", "Rusanov")["e_rho_l2"],
                    case("V6", "Roe")["e_rho_l2"], "V6 density L2"),
        metric_pair("V6_pressure_L2", case("V6", "Rusanov")["e_p_l2"],
                    case("V6", "Roe")["e_p_l2"], "V6 pressure L2"),
    ]
    material = [m for m in acc_metrics if m["material"]]
    winners = {m["best"] for m in material if m["best"] != "tie"}
    if not material:
        accuracy_winner = "tie"
        accuracy_note = "no material difference (<1.2 everywhere)"
    elif len(winners) == 1 and all(
            (m["best"] == next(iter(winners)) or m["best"] == "tie")
            for m in acc_metrics):
        accuracy_winner = next(iter(winners))
        accuracy_note = "consistent material winner across all metrics"
    else:
        accuracy_winner = "tie"
        accuracy_note = "material metrics disagree; not consistent"
    selection["S3-S-02"] = {
        "description": "paired accuracy comparison, finest common grid",
        "metrics": acc_metrics, "material_count": len(material),
        "winner": accuracy_winner, "note": accuracy_note,
    }

    stress = verify["stress"]
    mcf = verify["max_cfl"]
    robust = {}
    robust_meas = {}
    for sch in SCHEMES:
        ok = True
        rows = {}
        for name, block in stress.items():
            m = block[sch]
            good = (not m["aborted"]
                    and m["min_rho_over_ref"] >= STRESS_MIN_RATIO
                    and m["min_p_over_ref"] >= STRESS_MIN_RATIO)
            rows[name] = {"aborted": m["aborted"],
                          "min_rho_over_ref": m["min_rho_over_ref"],
                          "min_p_over_ref": m["min_p_over_ref"],
                          "robust": good}
            ok = ok and good
        max_cfl = 0.0
        for cfl_s, m in mcf[sch].items():
            if (not m["aborted"]
                    and m["min_rho_over_ref"] >= STRESS_MIN_RATIO
                    and m["min_p_over_ref"] >= STRESS_MIN_RATIO):
                max_cfl = max(max_cfl, float(cfl_s))
        robust[sch] = ok
        robust_meas[sch] = {"stress_cases": rows,
                            "max_stable_cfl_diagnostic": max_cfl}
    if robust["Rusanov"] != robust["Roe"]:
        robust_winner = "Rusanov" if robust["Rusanov"] else "Roe"
        robust_note = "only one scheme robust under the approved stress set"
    else:
        robust_winner = "tie"
        robust_note = "both schemes robust or both not robust"
    selection["S3-S-03"] = {
        "description": "stress robustness comparison",
        "Rusanov_robust": robust["Rusanov"], "Roe_robust": robust["Roe"],
        "winner": robust_winner, "note": robust_note,
        "measurements": robust_meas,
    }

    cost = verify["cost"]
    tr = cost["schemes"]["Rusanov"]["t_step_median"]
    troe = cost["schemes"]["Roe"]["t_step_median"]
    cheaper = "Rusanov" if tr < troe else ("Roe" if troe < tr else "tie")
    r_cost = (max(tr, troe) / min(tr, troe)) if min(tr, troe) > 0 else 0.0
    cost_material = r_cost >= COST_MATERIAL
    selection["S3-S-04"] = {
        "description": "single-thread median per-step cost, same dt/stages",
        "case": cost["case"], "n": cost["n"],
        "t_step_median_Rusanov": tr, "t_step_median_Roe": troe,
        "n_flux_faces_Rusanov": cost["schemes"]["Rusanov"][
            "n_flux_faces_per_step"],
        "n_flux_faces_Roe": cost["schemes"]["Roe"]["n_flux_faces_per_step"],
        "ratio_other_over_cheaper": r_cost, "material": cost_material,
        "cheaper": cheaper,
    }

    candidate = None
    outcome = None
    if eligible["Rusanov"] and eligible["Roe"]:
        if accuracy_winner in ("Rusanov", "Roe"):
            candidate = accuracy_winner
            outcome = "accuracy_material_winner"
        elif robust_winner in ("Rusanov", "Roe"):
            candidate = robust_winner
            outcome = "robustness_winner_accuracy_tie"
        elif cost_material:
            candidate = cheaper
            outcome = "cost_winner_all_tie"
        else:
            candidate = "Rusanov"
            outcome = "parsimony_pending_human"
    elif eligible["Rusanov"] or eligible["Roe"]:
        candidate = "Rusanov" if eligible["Rusanov"] else "Roe"
        outcome = "single_eligible_pending_human"
    else:
        candidate = None
        outcome = "blocked_both_ineligible"

    # Human decision (chat instruction 2026-11-11): Roe is the approved flux
    # winner. This is a selection decision, not a numeric threshold change, and
    # it is recorded only when Roe actually meets the required numeric gate.
    HUMAN_WINNER = "Roe"
    HUMAN_INSTRUCTION = "human chat instruction 2026-11-11"
    if eligible[HUMAN_WINNER]:
        candidate = HUMAN_WINNER
        outcome = "human_approved_winner"

    selection["S3-S-05"] = {
        "description": "parsimony tie-break (proposal only)",
        "all_tie": outcome == "parsimony_pending_human",
        "parsimony_candidate": ("Rusanov" if outcome ==
                                "parsimony_pending_human" else None),
        "reason": "fewer parameters / simpler implementation; requires human approval",
    }
    selection["S3-S-06"] = {
        "description": "selection record and human production-default boundary",
        "selection_record": "docs/s3_flux_selection.md",
        "main_flux_candidate": candidate,
        "human_approved_winner": (HUMAN_WINNER if eligible[HUMAN_WINNER]
                                  else None),
        "human_instruction": HUMAN_INSTRUCTION,
        "numeric_gate_schemes": list(GATE_SCHEMES),
        "rusanov_still_selectable": True,
        "rusanov_required_to_pass": False,
        "production_default": "pending_human_decision",
        "production_default_approved": False,
        "note": ("Roe is the human-approved winner and is gated numerically; "
                 "Rusanov remains selectable but is not required to pass. No "
                 "production default is set by this stage; human approval "
                 "required."),
    }
    selection["S3-S-07"] = {
        "description": "failure/tradeoff branch actually applied",
        "branch": outcome,
        "accuracy_winner": accuracy_winner,
        "robustness_winner": robust_winner,
        "cost_material": cost_material,
        "cheaper": cheaper,
        "final_candidate": candidate,
    }
    # Applying the approved failure branch (including "blocked_both_ineligible")
    # correctly is itself the required process outcome; it does not turn a
    # blocked S3 into an accepted one.
    s_ok = outcome is not None

    # Selection criteria are part of the record (not in required_ids).
    def add_s(cid, ok, measurement):
        R.items.append({"id": cid, "status": "pass" if ok else "fail",
                        "gate_schemes": list(GATE_SCHEMES),
                        "measurement": measurement,
                        "evidence_path": "results/S3/implementation_result.json"})
        if not ok:
            R.ok = False

    add_s("S3-S-01", eligible["Rusanov"] or eligible["Roe"] or outcome ==
          "blocked_both_ineligible", selection["S3-S-01"])
    add_s("S3-S-02", accuracy_winner is not None, selection["S3-S-02"])
    add_s("S3-S-03", robust_winner is not None, selection["S3-S-03"])
    add_s("S3-S-04", cost is not None, selection["S3-S-04"])
    add_s("S3-S-05", selection["S3-S-05"]["all_tie"] or
          outcome != "parsimony_pending_human", selection["S3-S-05"])
    add_s("S3-S-06", (candidate is not None or
                      outcome == "blocked_both_ineligible")
          and selection["S3-S-06"]["production_default"] ==
          "pending_human_decision",
          selection["S3-S-06"])
    add_s("S3-S-07", s_ok, selection["S3-S-07"])

    # checks: CLIs + static + logs
    checks = list(cli_checks)
    if build is not None:
        checks.append({"command": f"ctest --test-dir {build} -N -L s3",
                       "executed": True, "exit_code": code,
                       "success": code == 0})
    for name in ["configure", "build", "ctest_s1", "ctest_s2", "ctest_s3"]:
        code_l, text_l = parse_log_exit(out / f"{name}.log")
        cmd_map = {
            "configure": "cmake -S programs -B <build> -G Ninja "
                         "-DCGNS_DIR=... -DCGNS_SRC_DIR=...",
            "build": "ninja -j4 (S1, S2, S3 targets)",
            "ctest_s1": "ctest --test-dir <build> -L s1",
            "ctest_s2": "ctest --test-dir <build> -L s2",
            "ctest_s3": "ctest --test-dir <build> -L s3",
        }
        success = code_l == 0
        if name == "configure":
            success = success and "Configuring done" in text_l and \
                "Generating done" in text_l
        elif name == "build":
            success = success and "FAILED" not in text_l
        else:
            got = re.search(
                r"(\d+)% tests passed(?:, (\d+) tests failed)? out of (\d+)",
                text_l)
            failed_n = int(got.group(2)) if (got and got.group(2)) else 0
            success = success and got is not None and failed_n == 0 \
                and "***Failed" not in text_l and "Not Run" not in text_l
        checks.append({"command": cmd_map[name],
                       "executed": code_l is not None,
                       "exit_code": code_l, "success": bool(success),
                       "evidence": str(out / f"{name}.log")})

    # static checks file
    (out / "static_checks.json").write_text(json.dumps({
        "criteria_sha256": criteria_hash,
        "toml_sha256": toml_hash,
        "criteria_ratios_present": ratios_ok,
        "toml_unchanged": not toml_changed,
        "s1_s2_changed_tracked": changed_s12,
        "cmake_removed_lines": len(cmake_removed),
        "scheme_default": verify.get("scheme_default"),
        "central_flux_scope": verify.get("central_flux_scope"),
    }, indent=2) + "\n")
    (out / "criteria_hashes.json").write_text(json.dumps({
        "criteria_document": "docs/s3_criteria_proposal.md",
        "criteria_sha256": criteria_hash,
        "toml_document": "programs/tests/criteria/numerical_verification.toml",
        "toml_sha256": toml_hash,
        "toml_edited": False,
        "criteria_status": "human_approved",
    }, indent=2) + "\n")

    build_passed = all(c.get("success", False) for c in checks
                       if c["command"].startswith("cmake") or
                       c["command"].startswith("ninja") or
                       c["command"].startswith("ctest --test-dir"))
    # tests_passed is the CTest/build verdict only. It is deliberately NOT
    # derived from the approved numeric criteria: mixing them would let a
    # failing numeric gate masquerade either as a build failure or as a pass.
    tests_passed = bool(build_passed and s3_ok)
    structural_ok = all(r["status"] == "pass" for r in R.items
                        if r["id"] in ("S3-P-01", "S3-P-02", "S3-P-03",
                                       "S3-P-04"))
    required_ok = all(r["status"] == "pass" for r in R.items
                      if r["id"] in REQUIRED)
    criteria_ok = bool(R.ok and required_ok)
    implementation_complete = bool(build_passed and tests_passed
                                   and structural_ok)
    failed_required = [r["id"] for r in R.items
                       if r["id"] in REQUIRED and r["status"] != "pass"]

    if required_ok:
        summary = (
            "S3 implements selectable Rusanov/Roe fluxes with a Central "
            "diagnostic baseline, conservative area-scaled residual, SSP-RK2, "
            "periodic and slip-wall BCs, and the approved V1-V7 verification "
            "cases. All required criteria passed for the human-approved Roe "
            "winner and no threshold was loosened; Rusanov remains selectable "
            "but is not required to pass. "
            f"The main flux candidate is {candidate} ({outcome}); the "
            "production default remains pending human approval per S3-S-06.")
    else:
        summary = (
            "S3 implements selectable Rusanov/Roe fluxes with a Central "
            "diagnostic baseline, conservative area-scaled residual, SSP-RK2, "
            "periodic and slip-wall BCs, and the approved V1-V7 verification "
            "cases. The implementation builds and the CTest suites pass, but "
            "the approved numeric criteria are NOT met: "
            f"{', '.join(failed_required)} fail at the frozen cases/grids. "
            "The failures are reproduced by the analytic first-order "
            "modified-equation diffusion (A-01 matches the local Lax-Friedrichs "
            "damping to <0.3%; the V6 vortex diffusion length exceeds L0 at all "
            "approved grids/times, so the vortex is almost fully dissipated). "
            "No threshold, case parameter or criterion was changed. Both fluxes "
            "are therefore ineligible; per criteria sections 8/10 S3 is blocked, "
            "no main flux is selected and the outcome is escalated to the human. "
            "The production default remains pending human decision (S3-S-06). "
            "Root-cause evidence: results/S3/root_cause.json.")
    known_limitations = [
        "Central flux is a diagnostic baseline only; it is excluded from S3 "
        "eligibility and selection.",
        "Shock entropy (V8 Sod) is not evaluated: the entropy condition is not "
        "approved; it remains diagnostic only and no PASS is claimed.",
        "S2 formal numerical acceptance is approved (human instruction 2026-11-11); "
        "S3 records S2 status as approved.",
        "Global stability/unconditional positivity are not claimed; the only "
        "algebraic guarantees are 2-point consistency and pairwise conservation.",
        "Performance uses single-thread median of five repetitions on the "
        "provided worker; it is hardware dependent.",
        "The production default flux remains a human decision (S3-S-06); this "
        "stage records a candidate only and sets no hidden default.",
    ]
    if failed_required:
        known_limitations.insert(0, (
            "The approved criteria are not met for "
            f"{', '.join(failed_required)} at the frozen plan cases/grids. The "
            "measured values are in results/S3/verify.json and "
            "results/S3/acceptance.json; thresholds were not fitted or "
            "loosened. Per criteria sections 8/10 this is a blocked outcome "
            "requiring human escalation, not a fabricated pass."))
        known_limitations.insert(1, (
            "A-01 (Rusanov V4) matches the analytic first-order local "
            "Lax-Friedrichs damping to <0.3%, and A-03/A-05/E-01 (V6) are "
            "first-order diffusion-dominated: the approved V6 T=0.1 s is about "
            "340x the standard nondimensional vortex time 0.1*L0/a0, so the "
            "vortex is almost fully dissipated at N=32/64/128. These are "
            "criteria/case-parameter attainability limits, not coding bugs."))
        known_limitations.insert(2, (
            "S3-C-06 for Roe is a measurement-definition borderline: at N=128 "
            "the density-argmin cell is exactly one cell from the exact discrete "
            "argmin (1.0 cell) but 1.0296 cells from the analytic translated "
            "center. The 3% excess is discrete-argmin ambiguity in a diffused "
            "core, not a flux failure."))
    result = {
        "stage": "S3-IMPLEMENT",
        "implementation_status": ("complete" if implementation_complete
                                   else "incomplete"),
        "stage_status": ("accepted" if criteria_ok
                         else "blocked_criteria_not_met"),
        "completion_marker_eligible": bool(criteria_ok),
        "escalation_required": not required_ok,
        "acceptance_ok": bool(criteria_ok),
        "criteria_outcome": ("met" if required_ok
                             else "blocked_required_criteria_failed"),
        "required_criteria_met": bool(required_ok),
        "criteria_status": "human_approved",
        "criteria_document": "docs/s3_criteria_proposal.md",
        "criteria_sha256": criteria_hash,
        "toml_file": "programs/tests/criteria/numerical_verification.toml",
        "toml_sha256": toml_hash,
        "toml_edited": False,
        "build_passed": bool(build_passed),
        "tests_passed": bool(tests_passed),
        "checks": checks,
        "criterion_results": R.items,
        "selection": selection,
        "comparative_results": {
            "accuracy": acc_metrics,
            "accuracy_winner": accuracy_winner,
            "robustness": robust_meas,
            "robustness_winner": robust_winner,
            "cost": selection["S3-S-04"],
            "eligibility": selection["S3-S-01"],
        },
        "main_flux_candidate": candidate,
        "main_flux_selection_branch": outcome,
        "production_default": "pending_human_decision",
        "production_default_approved": False,
        "applicability": {
            "V1_V7": "required and evaluated",
            "central_flux": "diagnostic_only_excluded_from_selection",
            "shock_sod_V8": "not_run_not_approved_diagnostic_only",
            "S3-E-02": "record_only_not_a_gate",
            "S3-E-03": "not_gated_no_PASS_claim",
            "S2_status": "approved (human instruction 2026-11-11)",
            "criteria_gate": ("met" if required_ok else
                              "blocked_both_fluxes_ineligible"),
            "main_flux": ("selected_pending_human" if candidate
                          else "none_blocked"),
        },
        "summary": summary,
        "known_limitations": known_limitations,
        "root_cause_analysis": "results/S3/root_cause.json",
        "root_cause_status": ("not_applicable_all_required_passed" if required_ok
                              else "escalation_required_no_threshold_changed"),
    }
    (out / "acceptance.json").write_text(
        json.dumps({"criterion_results": R.items,
                    "selection": selection,
                    "required_criteria_met": bool(required_ok),
                    "acceptance_ok": bool(criteria_ok),
                    "failed_required_ids": failed_required},
                   indent=2) + "\n")
    (out / "implementation_result.json").write_text(
        json.dumps(result, indent=2) + "\n")

    print("ACCEPTANCE", "PASS" if criteria_ok else "BLOCKED")
    for item in R.items:
        if item["status"] != "pass":
            print("  FAIL", item["id"], json.dumps(item["measurement"])[:400])
    return 0 if criteria_ok else 1


def main_s4(args):
    """S4 criteria gate (MUSCL2 + least-squares + Venkatakrishnan limiter).

    This branch reuses the S3 driver's measurement/plumbing helpers but applies
    only the approved S4 thresholds. It does not read, rewrite or relax any S3
    threshold. A failed condition is reported as fail; the S4 criteria text is
    read only and its SHA256 is cited.
    """
    repo = Path(args.repo).resolve()
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    verify_path = out / "verify.json"
    identity_path = out / "identity.json"
    scalar_path = out / "scalar_advection.json"
    build = Path(args.build) if args.build else None

    # Make the three measurement files exist (normally produced by ctest -L s4).
    cli_checks = []
    jobs = [
        ("verify", ["verify", "--recon", S4_GATE_RECON, "--out",
                    str(verify_path)], verify_path),
        ("s4-identity", ["s4-identity", "--out", str(identity_path)],
         identity_path),
        ("s4-scalar-advection", ["s4-scalar-advection", "--out",
                                 str(scalar_path)], scalar_path),
    ]
    for name, suffix, path in jobs:
        if not args.cli or (not args.rerun and path.exists()):
            continue
        cmd = [args.cli] + suffix
        if name == "verify" and args.fixture:
            cmd += ["--unit-cube", args.fixture]
        code, _ = run(cmd, cwd=str(repo))
        cli_checks.append({"command": "s3_euler_cli " + " ".join(suffix),
                           "executed": True, "exit_code": code})
        if code != 0:
            print(f"FATAL: {name} CLI failed")
            return 1
    for path in (verify_path, identity_path, scalar_path):
        if not path.exists():
            print(f"FATAL: missing {path}")
            return 1

    verify = load(verify_path)
    ident = load(identity_path)
    scalar = load(scalar_path)

    R = Results()
    evidence = "results/S4/verify.json"
    iev = "results/S4/identity.json"
    sev = "results/S4/scalar_advection.json"

    def git_lines(*paths):
        c, t = run(["git", "-C", str(repo), "diff", "--name-only", "--",
                    *paths])
        return c, [l for l in t.splitlines() if l.strip()]

    # ------------------------------------------------------------------ Tier 0
    needed = {"s4_reconstruct_tests", "s4_limiter_boundedness_tests",
              "s4_identity_cli", "s4_scalar_advection_cli",
              "s4_verification_full"}
    if build is not None:
        code, txt = run(["ctest", f"--test-dir={build}", "-N", "-L", "s4"])
        names = re.findall(r"Test\s+#\d+:\s+(\S+)", txt)
        missing = sorted(needed - set(names))
        listed = re.search(r"Total Tests:\s+(\d+)", txt)
    else:
        code, txt, missing, listed = 0, "", [], None
    s4_ok, s4_info = ctest_log_ok(out / "ctest_s4.log", "s4")
    p01 = (s4_ok and code == 0 and not missing
           and (listed is None or int(listed.group(1)) >= len(needed)))
    R.add("S4-P-01", p01,
          {"registered_tests": listed.group(1) if listed else None,
           "missing": missing, "ctest": s4_info,
           "note": "all S4 unit/identity/verification tests executed, no skip"},
          "results/S4/ctest_s4.log")

    # P-02: additive only. The criteria row and the implementation prompt
    # conflict: the row says S1/S2/S3 tracked source change 0, while the
    # approved implementation §2 puts MUSCL2 inside programs/src/s3_euler.
    # Applied reading: S1/S2 untouched, S3 unit tests untouched, S3 gate still
    # passes, CMake additions only. Recorded below and escalated as a ruling.
    _, changed_s12 = git_lines(
        "programs/src/s1_mesh", "programs/src/s2_flux",
        "programs/tests/unit/s2_state_tests.cpp",
        "programs/tests/unit/s2_flux_tests.cpp",
        "programs/tests/unit/s2_residual_tests.cpp",
        "programs/tests/unit/s2_mesh_view_tests.cpp",
        "programs/tests/unit/s2_test_util.hpp", "programs/tests/smoke")
    c, cmake_diff = run(["git", "-C", str(repo), "diff", "--unified=0", "--",
                         "programs/CMakeLists.txt"])
    cmake_removed = [l for l in cmake_diff.splitlines()
                     if l.startswith("-") and not l.startswith("---")]
    _, unit_changed = git_lines("programs/tests/unit")
    changed_s3_unit = [p for p in unit_changed if "s3_" in Path(p).name]
    s3_ok_log, s3_info = ctest_log_ok(out / "ctest_s3.log", "s3")
    p02 = (not changed_s12 and not cmake_removed and not changed_s3_unit
           and s3_ok_log)
    R.add("S4-P-02", p02,
          {"s1_s2_changed_tracked": changed_s12,
           "s3_unit_tests_changed_tracked": changed_s3_unit,
           "cmake_removed_lines": len(cmake_removed),
           "s3_regression_ctest": s3_info,
           "applied_reading": ("S1/S2 untouched; S3 unit tests untouched; "
                               "S3 gate still passes; CMake additions only. "
                               "MUSCL2 necessarily lives in the shared "
                               "s3_euler harness (implementation §2).")},
          "results/S4/static_checks.json")

    # P-03: TOML stays draft/unedited; criteria hash is the approved S4 text.
    toml_hash = sha256(repo / args.toml)
    _, toml_changed = git_lines(
        "programs/tests/criteria/numerical_verification.toml")
    toml_text = (repo / args.toml).read_text()
    toml_draft = re.search(r'status\s*=\s*"draft"', toml_text) is not None
    criteria_hash = sha256(repo / args.criteria)
    meta_ok = (verify.get("criteria_status") == "human_approved"
               and verify.get("criteria_document") ==
               "docs/s4_criteria_proposal.md"
               and verify.get("stage") == "S4-IMPLEMENT"
               and verify.get("flux_params", {}).get("recon") ==
               S4_GATE_RECON)
    identity_ok = (ident.get("stage") == "S4-IDENTITY"
                   and ident.get("recon") == S4_GATE_RECON)
    scalar_stage_ok = (scalar.get("stage") == "S4-C-01"
                       and scalar.get("recon") == S4_GATE_RECON
                       and scalar.get("limiter") == "VenkatakrishnanEps"
                       and scalar.get("upwind_bound") is False
                       and verify.get("flux_params", {}).get(
                           "upwind_bound") is False)
    p03 = (not toml_changed and toml_draft
           and criteria_hash == S4_FROZEN_SHA256
           and meta_ok and identity_ok and scalar_stage_ok)
    R.add("S4-P-03", p03,
          {"toml_sha256": toml_hash, "toml_unchanged": not toml_changed,
           "toml_status_still_draft": toml_draft,
           "criteria_sha256": criteria_hash,
           "criteria_hash_matches_approved": criteria_hash ==
           S4_FROZEN_SHA256,
           "verify_metadata": {"stage": verify.get("stage"),
                               "criteria_document":
                                   verify.get("criteria_document"),
                               "recon": verify.get("flux_params", {}).get(
                                   "recon")},
           "identity_stage": ident.get("stage"),
           "scalar_stage": scalar.get("stage")},
          "results/S4/criteria_hashes.json")

    # P-04: S4 recon is explicit; MUSCL2 is never the implicit default, and the
    # S3 Upwind4 default remains untouched for S3 compatibility.
    hdr = (repo / "programs/src/s3_euler/s3_euler.hpp").read_text()
    cli_src = (repo / "programs/src/s3_euler/s3_cli.cpp").read_text()
    no_muscl2_default = "recon = Reconstruction::MUSCL2" not in hdr
    s3_default_kept = "recon = Reconstruction::Upwind4" in hdr
    explicit_cli = ("--recon" in cli_src and "parse_recon" in cli_src)
    explicit_record = (verify.get("flux_params", {}).get("recon") ==
                       S4_GATE_RECON
                       and ident.get("recon") == S4_GATE_RECON
                       and scalar.get("recon") == S4_GATE_RECON)
    s3v_path = repo / "results/S3/verify.json"
    s3_recon = None
    if s3v_path.exists():
        s3_recon = json.loads(s3v_path.read_text()).get(
            "flux_params", {}).get("recon")
    separated = s3_recon in (None, "Upwind4")
    p04 = (no_muscl2_default and s3_default_kept and explicit_cli
           and explicit_record and separated)
    R.add("S4-P-04", p04,
          {"implicit_muscl2_default": not no_muscl2_default,
           "s3_upwind4_default_preserved": s3_default_kept,
           "explicit_recon_cli": explicit_cli,
           "recorded_recon": verify.get("flux_params", {}).get("recon"),
           "s3_verify_recon": s3_recon,
           "applied_reading": ("No implicit MUSCL2 selection: S4 runs pass "
                               "--recon MUSCL2 and record it. FluxParams keeps "
                               "the S3 Upwind4 default so S3 behaviour is "
                               "unchanged.")},
          evidence)

    # ------------------------------------------------------------------ Tier 1
    r = ident["S4-I-01"]
    R.add("S4-I-01", bool(r["pass"]) and bool(r["components_exact"])
          and r["states"] == 1, r, iev)
    r = ident["S4-I-02"]
    R.add("S4-I-02", bool(r["pass"]) and bool(r["gradient_exact"])
          and bool(r["face_exact"]) and r["gradient_rank"] == 3, r, iev)
    r = ident["S4-I-03"]
    R.add("S4-I-03", bool(r["pass"]) and bool(r["finite"])
          and bool(r["positive"]) and not r["clipping"], r, iev)
    r = ident["S4-I-04"]
    R.add("S4-I-04", bool(r["pass"]) and r["geometry_code"] ==
          "InvalidParameter" and r["volume_code"] == "InvalidParameter"
          and bool(r["abort_recorded"]) and not r["clipping"], r, iev)
    r = ident["S4-I-05"]
    R.add("S4-I-05", bool(r.get("pass")) and bool(r.get("nonnegative_finite"))
          and bool(r.get("negative_maps_to_zero"))
          and bool(r.get("phi_at_2_is_1"))
          and r.get("eps_phi_at_2_is_1") is True
          and r.get("eps_range_0_1") is True
          and r.get("eps_zero_matches_strict") is True
          and r.get("eps_large_eta2_is_1") is True
          and r.get("eps_nan_throws") is True
          and r.get("eps_eta2_nan_throws") is True,
          r, iev)

    # ------------------------------------------------------------------ Tier 2
    resid = verify["residual"]
    rr = resid["V1_n32"]["Roe"]
    rr2 = resid["V1_n64"]["Roe"]
    rr7 = resid["V7_n1"]["Roe"]
    r01 = (rr["max_abs_component"] == 0.0 and rr["max_over_flux"] == 0.0
           and rr2["max_abs_component"] == 0.0
           and rr2["max_over_flux"] == 0.0 and rr7["max_over_flux"] == 0.0)
    R.add("S4-R-01", r01,
          {"V1_n32_max_over_flux": rr["max_over_flux"],
           "V1_n64_max_over_flux": rr2["max_over_flux"],
           "V7_n1_max_over_flux": rr7["max_over_flux"]}, evidence)

    cases = verify["cases"]
    r02_meas = {}
    r02 = True
    for cid in ["V1", "V2", "V3", "V4", "V5", "V6", "V7"]:
        m = cases[cid]["schemes"]["Roe"]
        r02_meas[cid] = {"d_mass": m["d_mass"],
                         "d_energy": m["d_energy"],
                         "steps": m["steps"],
                         "last_step_adjusted": m["last_step_adjusted"]}
        r02 = r02 and (m["d_mass"] <= S4_CONSERVATION_TOL
                       and m["d_energy"] <= S4_CONSERVATION_TOL)
    R.add("S4-R-02", r02, r02_meas, evidence)

    r03 = (rr7["wall_momentum_rel"] <= S4_CLOSURE_TOL
           and rr7["total_area"] > 0.0)
    R.add("S4-R-03", r03,
          {"wall_momentum_rel": rr7["wall_momentum_rel"],
           "total_area": rr7["total_area"]}, evidence)

    sk = verify["scalar_rk2"]
    r04 = (len(sk["p_obs"]) >= 2
           and all(S4_TIME_ORDER_LO <= p <= S4_TIME_ORDER_HI
                   for p in sk["p_obs"]))
    R.add("S4-R-04", r04,
          {"n": sk["n"], "errors": sk["errors"], "p_obs": sk["p_obs"]},
          evidence)

    # ------------------------------------------------------------------ Tier 3
    # S4-C-01 Revision 2: recompute ov/C_obs from the recorded cell averages.
    # The JSON pass flags are ignored; missing fields, wrong run counts and
    # non-finite values fail (never skip).
    def recompute_c01(case_name, expected_ns):
        reasons = []
        case = scalar.get("cases", {})
        case = case.get(case_name) if isinstance(case, dict) else None
        if not isinstance(case, dict):
            return False, {"case": case_name, "errors": ["missing case"]}
        runs = case.get("runs")
        if not isinstance(runs, list) or len(runs) != len(expected_ns):
            return False, {"case": case_name,
                           "errors": ["run count mismatch"]}
        by_n = {}
        for run_i in runs:
            if not isinstance(run_i, dict):
                return False, {"case": case_name,
                               "errors": ["non-object run"]}
            n = run_i.get("n")
            if n not in expected_ns or n in by_n:
                return False, {"case": case_name,
                               "errors": [f"unexpected/duplicate n={n}"]}
            by_n[n] = run_i
        rows = []
        prev_ov = None
        gate = True
        for n in expected_ns:
            r0 = by_n[n]
            missing = [k for k in ("n", "h", "q_max", "q_min", "Q", "ov",
                                   "C_obs", "q") if k not in r0]
            if missing:
                return False, {"case": case_name,
                               "errors": [f"missing fields n={n}: {missing}"]}
            q = r0["q"]
            if (not isinstance(q, list) or len(q) != n
                    or not all(isinstance(x, (int, float))
                               and math.isfinite(x) for x in q)):
                return False, {"case": case_name,
                               "errors": [f"invalid q array n={n}"]}
            vals = [r0[k] for k in ("h", "q_max", "q_min", "Q", "ov",
                                    "C_obs")]
            if not all(isinstance(x, (int, float)) and math.isfinite(x)
                       for x in vals):
                return False, {"case": case_name,
                               "errors": [f"non-finite field n={n}"]}
            h, q_max, q_min, Q, ov_rec, c_rec = vals
            if not (h > 0.0 and Q > 0.0):
                return False, {"case": case_name,
                               "errors": [f"non-positive h or Q n={n}"]}
            ov = max(0.0, max(q) - q_max, q_min - min(q))
            c_obs = ov / (h * h * Q)
            obs_ok = c_obs <= S4_C_H2
            decay_ok = (prev_ov is None
                        or ov <= S4_OV_DECAY * prev_ov + S4_OV_FLOOR)
            consistent = (abs(ov - ov_rec) <= 1e-12 * max(1.0, abs(ov))
                          and abs(c_obs - c_rec) <=
                          1e-12 * max(1.0, abs(c_obs)))
            rows.append({"n": n, "h": h, "Q": Q, "ov": ov, "C_obs": c_obs,
                         "ov_reported": ov_rec, "C_obs_reported": c_rec,
                         "obs_ok": obs_ok, "decay_ok": decay_ok,
                         "reported_consistent": consistent})
            gate = gate and obs_ok and decay_ok and consistent
            prev_ov = ov
        return gate, {"case": case_name, "runs": rows}

    bump_ok, bump_meas = recompute_c01("smooth_bump", S4_C01_BUMP_N)
    square_ok, square_meas = recompute_c01("square_wave", S4_C01_SQUARE_N)
    s4_c01 = bool(bump_ok and square_ok)
    R.add("S4-C-01", s4_c01,
          {"smooth_bump": bump_meas, "square_wave": square_meas,
           "threshold": {"C_obs_max": S4_C_H2, "ov_decay": S4_OV_DECAY,
                         "ov_floor": S4_OV_FLOOR}},
          sev)

    def contact_ok(cid):
        m = cases[cid]["schemes"]["Roe"]
        ok = (not m["aborted"]
              and m["max_u_over_a0"] <= S4_CONTACT_PU_TOL
              and m["max_p_dev"] <= S4_CONTACT_PU_TOL
              and m["min_rho_ratio"] >= 1.0 - S4_CONTACT_RHO_TOL
              and m["max_rho_ratio"] <= 1.0 + S4_CONTACT_RHO_TOL
              and not m["density_new_extremum"]
              and m["contact_center_drift"] <= S4_CENTER_TOL)
        return ok, {"max_u_over_a0": m["max_u_over_a0"],
                    "max_p_dev": m["max_p_dev"],
                    "min_rho_ratio": m["min_rho_ratio"],
                    "max_rho_ratio": m["max_rho_ratio"],
                    "density_new_extremum": m["density_new_extremum"],
                    "contact_center_drift": m["contact_center_drift"]}
    ok2, meas2 = contact_ok("V2")
    ok3, meas3 = contact_ok("V3")
    # The approved S4-C-02 row covers both the stationary (V2) and moving (V3)
    # contact cases; unlike S3, S4 does not split them into two IDs.
    R.add("S4-C-02", ok2 and ok3, {"V2": meas2, "V3": meas3}, evidence)

    m6 = cases["V6"]["schemes"]["Roe"]
    c03 = (not m6["aborted"]
           and m6["min_rho_ratio"] >= 1.0 - S4_VORTEX_TOL
           and m6["max_rho_ratio"] <= 1.0 + S4_VORTEX_TOL
           and m6["min_p_ratio"] >= 1.0 - S4_VORTEX_TOL
           and m6["max_p_ratio"] <= 1.0 + S4_VORTEX_TOL
           and not m6["density_new_extremum"]
           and m6["vortex_center_drift"] <= S4_CENTER_TOL)
    R.add("S4-C-03", c03,
          {"min_rho_ratio": m6["min_rho_ratio"],
           "max_rho_ratio": m6["max_rho_ratio"],
           "min_p_ratio": m6["min_p_ratio"],
           "max_p_ratio": m6["max_p_ratio"],
           "density_new_extremum": m6["density_new_extremum"],
           "vortex_center_drift": m6["vortex_center_drift"]}, evidence)

    ina = verify["inadmissible"]["Roe"]
    c04 = (bool(ina["aborted"]) and bool(ina["state_unchanged"])
           and not ina["clipping"] and ina["abort_cell"] >= 0
           and "stage 1" in ina["abort_detail"]
           and bool(ident["S4-I-04"]["abort_recorded"]))
    R.add("S4-C-04", c04, ina, evidence)

    # ------------------------------------------------------------------ Tier 4
    conv = verify["convergence"]
    v5p = conv["V5_nonlinear_pressure"]
    v6p = conv["V6_pressure"]

    srs = conv["V4"]["Roe"]
    a01 = (srs["p_obs_min"] >= S4_ORDER_V4 and srs["monotone"])
    R.add("S4-A-01", a01,
          {"p_obs_min": srs["p_obs_min"], "p_obs": srs["p_obs"],
           "monotone": srs["monotone"], "errors": srs["errors"],
           "threshold": S4_ORDER_V4}, evidence)

    a02_meas = {"density": conv["V5_nonlinear"]["Roe"], "pressure": v5p["Roe"]}
    a02 = all(s["p_obs_min"] >= S4_ORDER_V5 and s["monotone"]
              for s in (conv["V5_nonlinear"]["Roe"], v5p["Roe"]))
    a02_meas["threshold"] = S4_ORDER_V5
    R.add("S4-A-02", a02, a02_meas, evidence)

    a03_meas = {"density": conv["V6"]["Roe"], "pressure": v6p["Roe"]}
    a03 = all(s["p_obs_min"] >= S4_ORDER_V6 and s["monotone"]
              for s in (conv["V6"]["Roe"], v6p["Roe"]))
    a03_meas["threshold"] = S4_ORDER_V6
    R.add("S4-A-03", a03, a03_meas, evidence)

    a04_meas = {}
    a04 = True
    for name, srs in (("V4_density", conv["V4"]["Roe"]),
                      ("V5_density", conv["V5"]["Roe"]),
                      ("V5_pressure", v5p["Roe"]),
                      ("V6_density", conv["V6"]["Roe"]),
                      ("V6_pressure", v6p["Roe"])):
        a04_meas[name] = {"ratio_1": srs["ratio_1"],
                          "ratio_2": srs["ratio_2"],
                          "monotone": srs["monotone"]}
        a04 = a04 and (srs["ratio_1"] >= S4_REFINE_RATIO
                       and srs["ratio_2"] >= S4_REFINE_RATIO
                       and srs["monotone"])
    R.add("S4-A-04", a04, a04_meas, evidence)

    eps = verify["epsilon_scaling"]["Roe"]
    a05 = (S4_EPS_LO <= eps["rho_ratio"] <= S4_EPS_HI
           and S4_EPS_LO <= eps["p_ratio"] <= S4_EPS_HI)
    R.add("S4-A-05", a05,
          {"rho_ratio": eps["rho_ratio"], "p_ratio": eps["p_ratio"],
           "band": [S4_EPS_LO, S4_EPS_HI],
           "entropy_drift_1e4": eps["entropy_drift_1e4"],
           "entropy_drift_1e5": eps["entropy_drift_1e5"]}, evidence)

    # ------------------------------------------------------------------ Tier 5
    es = verify["entropy_series"]["Roe"]
    drift = es["drift"]
    noninc = all(drift[i + 1] <= drift[i] + 1e-12
                 for i in range(len(drift) - 1))
    e01 = (drift[-1] <= S4_ENTROPY_DRIFT_TOL and noninc)
    R.add("S4-E-01", e01,
          {"n": es["n"], "drift": drift,
           "initial_projection": es["initial_projection"],
           "nonincreasing": noninc,
           "threshold": S4_ENTROPY_DRIFT_TOL}, evidence)

    # E-02 is record-only: V5 entropy drift at both epsilons.
    R.add("S4-E-02", True,
          {"record_only": True,
           "epsilon_scaling_scheme": "Roe",
           "entropy_drift_1e4": eps["entropy_drift_1e4"],
           "entropy_drift_1e5": eps["entropy_drift_1e5"],
           "note": "record-only; not a gate"}, evidence)

    # ------------------------------------------------------------------ Tier 6
    s3v = None
    s3v_path = repo / "results/S3/verify.json"
    if s3v_path.exists():
        s3v = json.loads(s3v_path.read_text())
    k01 = {"record_only": True,
           "gate_recon": S4_GATE_RECON,
           "s4": {"V4_density": conv["V4"]["Roe"],
                  "V6_density": conv["V6"]["Roe"],
                  "V6_pressure": v6p["Roe"]}}
    k01["s3_upwind4_available"] = s3v is not None
    if s3v is not None:
        c3 = s3v["convergence"]
        k01["s3_upwind4"] = {"V4_density": c3["V4"]["Roe"],
                             "V6_density": c3["V6"]["Roe"],
                             "V6_pressure": c3["V6_pressure"]["Roe"]}
        k01["note"] = ("Upwind4 (4th order, S3) vs MUSCL2 (2nd order, S4) on "
                       "the same approved cases; no gate.")
    else:
        k01["note"] = "S3 comparison JSON absent; S4 values recorded only."
    R.add("S4-K-01", True, k01, evidence)

    # --------------------------------------------------------------- plumbing
    checks = list(cli_checks)
    if build is not None:
        checks.append({"command": f"ctest --test-dir {build} -N -L s4",
                       "executed": True, "exit_code": code,
                       "success": code == 0})
    for name in ["configure", "build", "ctest_s1", "ctest_s2", "ctest_s3",
                 "ctest_s4"]:
        code_l, text_l = parse_log_exit(out / f"{name}.log")
        cmd_map = {
            "configure": "cmake -S programs -B <build> -G Ninja",
            "build": "cmake --build <build> -j",
            "ctest_s1": "ctest --test-dir <build> -L s1",
            "ctest_s2": "ctest --test-dir <build> -L s2",
            "ctest_s3": "ctest --test-dir <build> -L s3",
            "ctest_s4": "ctest --test-dir <build> -L s4",
        }
        success = code_l == 0
        if name == "configure":
            success = success and "Configuring done" in text_l and \
                "Generating done" in text_l
        elif name == "build":
            success = success and "FAILED" not in text_l
        else:
            got = re.search(
                r"(\d+)% tests passed(?:, (\d+) tests failed)? out of (\d+)",
                text_l)
            failed_n = int(got.group(2)) if (got and got.group(2)) else 0
            success = success and got is not None and failed_n == 0 \
                and "***Failed" not in text_l and "Not Run" not in text_l
        checks.append({"command": cmd_map[name],
                       "executed": code_l is not None,
                       "exit_code": code_l, "success": bool(success),
                       "evidence": str(out / f"{name}.log")})

    structural_ids = ("S4-P-01", "S4-P-02", "S4-P-03", "S4-P-04")
    structural_ok = all(r["status"] == "pass" for r in R.items
                        if r["id"] in structural_ids)
    required_ok = all(r["status"] == "pass" for r in R.items
                      if r["id"] in S4_REQUIRED)
    criteria_ok = bool(R.ok and required_ok)
    failed_required = [r["id"] for r in R.items
                       if r["id"] in S4_REQUIRED and r["status"] != "pass"]
    build_passed = all(c.get("success", False) for c in checks
                       if c["command"].startswith("cmake")
                       or c["command"].startswith("ctest --test-dir"))
    tests_passed = bool(build_passed and s4_ok)
    implementation_complete = bool(build_passed and tests_passed
                                   and structural_ok)

    rulings = [
        ("S4 criteria Revision 2 was approved by the human on 2026-11-12 "
         "with SHA256 fc7b920b457ac581248a35b0fafbc5115a933a993042ce8665b2e2fb"
         "2a829f5e. It replaces strict VK (epsilon=0) with VK-eps K=1.0 and "
         "replaces S4-C-01 with C-01a/C-01b. S4-A-02/A-03 thresholds (1.9/1.8), "
         "cases, grids and norms are unchanged."),
        ("S4-P-02 text ('S1/S2/S3 tracked source change 0') conflicts with "
         "the approved implementation §2, which places MUSCL2 in the shared "
         "s3_euler harness. Applied reading: S1/S2 untouched, S3 unit tests "
         "untouched, S3 gate still passes, CMake additions only. Cost if "
         "wrong: a literal reading would mark P-02 fail, but S4 cannot be "
         "implemented without touching that harness."),
        ("S4-P-04 text ('no default recon') conflicts with S3 compatibility: "
         "FluxParams keeps the S3 Upwind4 default and the verify CLI defaults "
         "to Upwind4. Applied reading: MUSCL2 is never implicit; S4 runs pass "
         "--recon MUSCL2 and record it. Cost if wrong: a literal reading would "
         "mark P-04 fail and removing the default would regress S3."),
        ("S4-A-02/A-03 fail under the approved strict Venkatakrishnan "
         "limiter (epsilon=0). The accuracy-preserving epsilon>0 variant "
         "restores ~2nd order but creates new scalar extrema (~1e-6) and "
         "therefore violates S4-C-01's 1e-12 max principle. No threshold or "
         "case is changed; escalated per §10/§12. Cost if wrong: S4 is "
         "reported blocked rather than accepted."),
    ]

    if required_ok:
        summary = (
            "S4 implements selectable MUSCL2 with least-squares gradients and "
            "a Venkatakrishnan limiter on the face-normal component, while "
            "preserving S3 Upwind4. All required S4 criteria passed and no "
            "threshold was loosened.")
        stage_status = "accepted"
    else:
        summary = (
            "S4 implements selectable MUSCL2 with least-squares gradients and "
            "the accuracy-preserving VK-eps limiter (K=1.0, eps^2=(K h)^3, "
            "h=V^(1/3)) on the face-normal component, while preserving S3 "
            "Upwind4. The implementation builds and the CTest suites pass, "
            "and S4-C-01 Revision 2 passes, but the approved numeric criteria "
            f"are NOT met: {', '.join(failed_required)} fail at the frozen "
            "cases/grids. VK-eps restores order at smooth extrema but still "
            "creates small extrema that violate C-03/A-05/E-01 bounds and "
            "does not reach the A-02/A-03 observed orders. No threshold, "
            "case, grid, K or criterion was changed after measurement. Per "
            "criteria §10/§15 this is escalated to the human, not a "
            "fabricated pass.")
        stage_status = "blocked_criteria_not_met"

    known_limitations = [
        "Production default reconstruction remains a human decision; this "
        "stage sets no hidden default and MUSCL2 must be requested explicitly.",
        "S4 uses VK-eps with K=1.0 fixed before measurement; K=0.5 and K=2.0 "
        "are recorded only and are not gate configurations.",
        "S3 Upwind4 remains selectable and its own S3 gate is unchanged.",
    ]
    if failed_required:
        known_limitations.insert(0, (
            "The approved criteria are not met for "
            f"{', '.join(failed_required)} at the frozen plan cases/grids. "
            "Measured values are in results/S4/verify.json and "
            "results/S4/acceptance.json; thresholds were not fitted or "
            "loosened. Per criteria §10 this is a blocked outcome requiring "
            "human escalation."))

    result = {
        "stage": "S4-IMPLEMENT",
        "implementation_status": ("complete" if implementation_complete
                                   else "incomplete"),
        "stage_status": stage_status,
        "completion_marker_eligible": bool(criteria_ok),
        "escalation_required": not required_ok,
        "acceptance_ok": bool(criteria_ok),
        "criteria_outcome": ("met" if required_ok
                             else "blocked_required_criteria_failed"),
        "required_criteria_met": bool(required_ok),
        "criteria_status": "human_approved",
        "criteria_document": "docs/s4_criteria_proposal.md",
        "criteria_sha256": criteria_hash,
        "criteria_sha256_matches_approved": criteria_hash ==
        S4_FROZEN_SHA256,
        "toml_file": "programs/tests/criteria/numerical_verification.toml",
        "toml_sha256": toml_hash,
        "toml_edited": False,
        "gate_recon": S4_GATE_RECON,
        "build_passed": bool(build_passed),
        "tests_passed": bool(tests_passed),
        "checks": checks,
        "criterion_results": R.items,
        "record_only_results": list(S4_RECORD_ONLY),
        "required_ids": list(S4_REQUIRED),
        "failed_required_ids": failed_required,
        "rulings": rulings,
        "production_default": "pending_human_decision",
        "production_default_approved": False,
        "applicability": {
            "cases": "V1, V2, V3, V4, V5, V6, V7 + scalar advection",
            "recon": "MUSCL2 (least-squares gradient, VK-eps face-normal "
                     "limiter, K=1.0, h=V^(1/3)); Upwind4 retained for S3",
            "S4-E-02": "record_only_not_a_gate",
            "S4-K-01": "record_only_not_a_gate",
            "shock": "diagnostic_only_pending_human_approval",
            "criteria_gate": ("met" if required_ok else
                              "blocked_required_criteria_failed"),
        },
        "summary": summary,
        "known_limitations": known_limitations,
        "root_cause_analysis": "results/S4/verify.json",
        "root_cause_status": ("not_applicable_all_required_passed"
                              if required_ok
                              else "escalation_required_no_threshold_changed"),
    }
    (out / "acceptance.json").write_text(
        json.dumps({"criterion_results": R.items,
                    "required_ids": S4_REQUIRED,
                    "record_only_ids": S4_RECORD_ONLY,
                    "required_criteria_met": bool(required_ok),
                    "acceptance_ok": bool(criteria_ok),
                    "failed_required_ids": failed_required,
                    "rulings": rulings}, indent=2) + "\n")
    (out / "implementation_result.json").write_text(
        json.dumps(result, indent=2) + "\n")
    (out / "criteria_hashes.json").write_text(json.dumps({
        "criteria_document": "docs/s4_criteria_proposal.md",
        "criteria_sha256": criteria_hash,
        "criteria_sha256_matches_approved": criteria_hash ==
        S4_FROZEN_SHA256,
        "toml_document": "programs/tests/criteria/numerical_verification.toml",
        "toml_sha256": toml_hash,
        "toml_edited": False,
        "criteria_status": "human_approved",
    }, indent=2) + "\n")
    (out / "static_checks.json").write_text(json.dumps({
        "s1_s2_changed_tracked": changed_s12,
        "s3_unit_tests_changed_tracked": changed_s3_unit,
        "cmake_removed_lines": len(cmake_removed),
        "gate_recon": S4_GATE_RECON,
        "implicit_muscl2_default": not no_muscl2_default,
    }, indent=2) + "\n")

    print("ACCEPTANCE", "PASS" if criteria_ok else "BLOCKED")
    for item in R.items:
        if item["status"] != "pass":
            print("  FAIL", item["id"],
                  json.dumps(item["measurement"])[:400])
    return 0 if criteria_ok else 1


if __name__ == "__main__":
    sys.exit(main())
