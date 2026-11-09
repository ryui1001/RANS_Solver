# Tasks: s2-conservative-flux

Status: S2 implementation and tests complete; numerical acceptance pending
human approval. Check boxes describe executed work, not formal stage PASS.

## 1. Plan and design

- [x] Read roadmap S2, old plan, S1 interfaces and OpenSpec.
- [x] Research EOS/flux choices from available literature and record decisions.
- [x] Replace `docs/s2_implementation_plan.md`; write `docs/s2_design.md`.
- [x] Write proposed (unapproved) metrics in `docs/s2_criteria_proposal.md`.

## 2. State and EOS

- [x] `IdealGas`, `Conservative`, `Primitive`, `S2Error`, `Diagnostics`.
- [x] `primitive_to_conservative` and `conservative_to_primitive`.
- [x] Pressure, temperature and sound-speed diagnostics.
- [x] Validation: finite gas/state, `gamma > 1`, `R > 0`, `rho > 0`, `p > 0`,
      tiny positive accepted, no clipping.

## 3. Interface flux and residual

- [x] `FaceGeometry` with owner/neighbour, owner-outward area vector and area.
- [x] Area-scaled physical flux and central/symmetric numerical flux.
- [x] Owner `+F`, neighbour `-F` residual assembly; boundary faces skipped.
- [x] Global conservation and per-face cancellation diagnostics.

## 4. S1 mesh adapter

- [x] Read-only `LightCensus` adapter; no S1 source/test modification.
- [x] Owner < neighbour, boundary `neighbour = -1`, positive finite area.
- [x] Cross-check counts and closed-surface area on S1 fixtures.

## 5. Tests and CMake

- [x] `programs/tests/unit/s2_state_tests.cpp`
- [x] `programs/tests/unit/s2_flux_tests.cpp`
- [x] `programs/tests/unit/s2_mesh_view_tests.cpp`
- [x] `programs/tests/unit/s2_residual_tests.cpp`
- [x] Register `s2_flux` and `-L s2` CTest tests in `programs/CMakeLists.txt`,
      including `FIXTURES_SETUP s2_mesh_fixtures` so the S2 label is
      self-contained in a fresh build directory.
- [x] Run configure/build/CTest and S1 regression tests (final 23/23 full,
      7/7 `-L s2`, plus ASan/UBSan 7/7).
- [x] Self-review, fix concrete failures (fresh-build S2 fixture dependency),
      record verification results.

## 6. Completion record

- [x] `results/S2/implementation_result.json` with
      `criteria_status = pending_human_approval`, `stage_accepted = false`.

## 7. Not in this change

- [ ] S3 time stepping, analytic Euler verification, entropy verification.
- [ ] Boundary ghost states, MUSCL/limiters, viscosity, turbulence, rotation,
      multizone, benchmarks, GPPS.
