# Proposal: s2-conservative-flux

## Why

S1 mesh IO is complete and independently accepted. S2 must establish the
conservative state, EOS and interface flux needed by the S3 Euler verification
without inventing S3 time stepping or S4 reconstruction. The roadmap explicitly
requires the EOS assumptions and flux family to be researched and recorded, and
forbids treating "central" in the stage title as an automatic default.

## What Changes

- Add `programs/src/s2_flux/` with a dimensional calorically perfect ideal-gas
  EOS, conservative/primitive conversion, diagnostics, a read-only mesh-face
  adapter, area-scaled physical and central/symmetric fluxes, and minimum cell
  residual assembly.
- Add S2 CTest unit/property tests under `programs/tests/unit/s2_*` and
  `programs/tests/s2/` and register the `s2_flux` library in
  `programs/CMakeLists.txt`.
- Record the researched EOS/flux decisions, units and limitations in
  `docs/s2_design.md`, the plan in `docs/s2_implementation_plan.md`, and
  proposed but unapproved metrics/tolerances in `docs/s2_criteria_proposal.md`.

## Impact

- S1 source, S1 tests and approved S1 criteria are unchanged.
- No time stepping, boundary ghosts, MUSCL/limiters, viscosity, turbulence,
  rotation, multizone coupling, benchmarks or GPPS are added.
- S2 numerical criteria remain draft/pending; implementation is not a stage
  acceptance and S3 is not started.
