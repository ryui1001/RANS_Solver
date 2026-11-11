# Tasks: s3-euler-verification

Status: implementation, build, CTest and the approved numeric gate are complete.
Roe is the human-approved S3 flux winner and every required criterion passes for
Roe; Rusanov remains selectable but is not required to pass. No production
default is set. Check boxes describe executed work; the gate result is recorded
in `results/S3/acceptance.json`.

The fixed 4th-order reconstruction and contact sensor were introduced by the
implementation agent without prior approval and retroactively approved by the
human on 2026-11-11 (design D9). The S3 PASS therefore covers "Roe + Upwind4
reconstruction", not the parent commit's first-order configuration;
`FluxParams::recon` remains `Upwind4` by default.

## 1. Read and freeze inputs

- [x] Read the human-approved S3 criteria and implementation plan.
- [x] Record criteria SHA256
      `3281200466b697b67418bacc9be70b6df29792ba716ba52ed6722df84de633f9`;
      keep the TOML draft unchanged
      (`1868e07019fa7e25d5e1a7be25646f4202b44f062a4fbb2f8550c00ee06b42b7`).
- [x] Confirm the A-05 coarse/fine ratio correction is present in both documents.

## 2. Flux and residual implementation

- [x] `FluxScheme` and explicit selection, no default; Central diagnostic only.
- [x] Rusanov local Lax–Friedrichs with `speed_safety = 1.0`.
- [x] Roe with `delta = 0.1 a_tilde`, acoustic-only Harten fix.
- [x] Physical/central wrappers and `s2::physical_flux` consistency.
- [x] Conservative area-scaled residual; periodic pairing; slip-wall flux.
- [x] Located aborts, no clipping/floor/repair.
- [x] Fixed 4th-order one-sided reconstruction (`Upwind4`, default) with a
      per-face contact sensor and an initial-state-only run detector, plus
      face-state rejection (`rho>0`, `p>0`, finite) that aborts instead of
      clipping. Introduced without prior approval; **retroactively approved by
      the human on 2026-11-11** (design D9). Covered by `s3_reconstruct_tests`.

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
- [x] `programs/tests/unit/s3_reconstruct_tests.cpp` (review addition).
- [x] `programs/tests/unit/s3_stable_dt_tests.cpp` (review addition).
- [x] `programs/tests/unit/s3_verify_tests.cpp`.
- [x] `programs/tests/s3/acceptance.py`.
- [x] Additive `programs/CMakeLists.txt` targets and `-L s3` registrations.
- [x] Fresh Release configure/build/CTest: S1 14/14, S2 7/7, S3 10/10 pass,
      0 skips (`ctest -L s3` total 288.05 s).

## 6. Gate, evidence and accepted outcome

- [x] Run the full approved V1–V7 verification (`verify.json`, 268.16 s;
      `ctest -L s3` total 288.05 s with the two review tests).
- [x] Run `acceptance.py` on the frozen criteria; every required ID evaluated.
- [x] Record the human-approved Roe winner and gate the numeric criteria on Roe.
- [x] Verify all required IDs pass for Roe; record Rusanov C-02/C-03 contact
      drifts as comparison data (not a PASS requirement).
- [x] Record S3-S-01..07, comparative accuracy/robustness/cost, aborts and CFL.
- [x] Measure S3-A-04 on the coarsest approved V5 grid (N=64) and record the
      physical O(ε²) fine-grid floor in `epsilon_grid_diagnostic.json`.
- [x] Write `docs/s3_design.md` and `docs/s3_flux_selection.md`.
- [x] Write `results/S3/implementation_result.json` with truthful criterion
      statuses, `main_flux_candidate = Roe` and
      `production_default = pending_human_decision`.
- [x] Do not fabricate a pass or select a production default.

## 6a. Performance work

- [x] Cache the mesh-level stencils, normals, boundary tables and periodic
      pairing in one `ResidualAssembler` per step sequence.
- [x] Make `stable_dt` allocation-free and reuse the cached assembler data.
- [x] Share non-validating primitive/flux kernels between the public entry
      points and the assembler; keep the public validating APIs.
- [x] Confirm unchanged numerics (V6 N=32 `steps = 1449`,
      `l2rho = 0.00434741`) and reduce `s3_verification_full` to 268.16 s
      (`ctest -L s3` 288.05 s total, 10/10 pass). The rise from the earlier
      244.36 s/263.73 s/8/8 baseline is the face-state validation and the
      checked `stable_dt` conversion; measured gate values are unchanged.

## 7. Not in this change

- [ ] MUSCL slope-limited reconstruction/limiters (S4). The fixed 4th-order
      one-sided reconstruction is in S3 via the 2026-11-11 retroactive approval
      (D9), not an S4 task.
- [ ] Viscosity/heat conduction, turbulence, rotation, multizone, GPPS.
- [ ] General inlet/outlet/far-field/characteristic BCs.
- [ ] Gated shock-entropy criterion and Sod acceptance.
- [ ] Production-default approval (human decision, pending).
