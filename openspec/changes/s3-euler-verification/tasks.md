# Tasks: s3-euler-verification

Status: implementation, build and CTest complete; approved numeric criteria
**blocked** (both fluxes ineligible). Check boxes describe executed work, not a
stage PASS. No production default is set.

## 1. Read and freeze inputs

- [x] Read the human-approved S3 criteria and implementation plan.
- [x] Record criteria SHA256 `f50328d7…a4ddf57`; keep the TOML draft unchanged.
- [x] Confirm the A-05 coarse/fine ratio correction is present in both documents.

## 2. Flux and residual implementation

- [x] `FluxScheme` and explicit selection, no default; Central diagnostic only.
- [x] Rusanov local Lax–Friedrichs with `speed_safety = 1.0`.
- [x] Roe with `delta = 0.1 a_tilde`, acoustic-only Harten fix.
- [x] Physical/central wrappers and `s2::physical_flux` consistency.
- [x] Conservative area-scaled residual; periodic pairing; slip-wall flux.
- [x] Located aborts, no clipping/floor/repair.

## 3. Time integration and BCs

- [x] SSP-RK2 (Heun), common minimum `dt`, last-step adjustment.
- [x] Translational periodic x/y/z.
- [x] Adiabatic slip wall, 6-face S1 `unit_cube` path with synthetic fallback.
- [x] Inadmissible-state abort probe (stage/step/cell recorded; state unchanged).

## 4. Verification harness

- [x] V1 uniform flow, V2 stationary contact, V3 moving contact.
- [x] V4 smooth density pulse, V5 linearized acoustic, V6 isentropic vortex.
- [x] V7 wall-bounded quiescent box.
- [x] Cell-average exact solutions (2×2×2 Gauss), norms and `p_obs`.
- [x] Conservation, entropy drift, ε scaling, residual closure, stress, cost,
      CFL sweep and diagnostic Central swap.
- [x] Identity probes S3-I-01..08.

## 5. Tests, build and CMake

- [x] `programs/tests/unit/s3_flux_tests.cpp`.
- [x] `programs/tests/unit/s3_time_tests.cpp`.
- [x] `programs/tests/unit/s3_residual_tests.cpp`.
- [x] `programs/tests/unit/s3_verify_tests.cpp`.
- [x] `programs/tests/s3/acceptance.py`.
- [x] Additive `programs/CMakeLists.txt` targets and `-L s3` registrations.
- [x] Fresh Release configure/build/CTest: S1 14/14, S2 7/7, S3 8/8 pass.

## 6. Gate, evidence and honest outcome

- [x] Run the full approved V1–V7 verification (`verify.json`, 600.55 s).
- [x] Run `acceptance.py` on the frozen criteria; every required ID evaluated.
- [x] Record failures honestly: `S3-C-02`, `S3-C-03`, `S3-C-06`, `S3-A-01`,
      `S3-A-03`, `S3-A-05`, `S3-E-01`.
- [x] Record S3-S-01..07, comparative accuracy/robustness/cost, aborts and CFL.
- [x] Write `docs/s3_design.md` and `docs/s3_flux_selection.md`.
- [x] Write `results/S3/implementation_result.json` with truthful criterion
      statuses, `main_flux_candidate = null` and
      `production_default = pending_human_decision`.
- [x] Escalate per criteria §10; do not fabricate a pass or select a default.

## 7. Not in this change

- [ ] MUSCL/reconstruction/limiters (S4).
- [ ] Viscosity/heat conduction, turbulence, rotation, multizone, GPPS.
- [ ] General inlet/outlet/far-field/characteristic BCs.
- [ ] Gated shock-entropy criterion and Sod acceptance.
- [ ] Production-default approval (human decision, pending).
