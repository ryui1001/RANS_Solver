## Context

S3 sits above the S2 conservative state/EOS/flux contract and below the future
S4 reconstruction stage. The human approved the S3 criteria and plan on
2026-11-10 and authorized exactly this implementation. The stage must be
selectable-flux, conservative, testable, and honest about the approved gate.

## Goals / Non-Goals

**Goals**
- Runtime-selected Rusanov and Roe fluxes, with Central retained only as a
  diagnostic baseline.
- Conservative area-scaled residual, SSP-RK2, periodic and slip-wall BCs.
- V1–V7 analytic verification, strict identities, refinement/entropy/stress/
  cost measurements, and an evidence-based comparison.
- No hidden default; the production default remains a human decision.
- Apply the frozen criteria exactly; report a blocked outcome if they fail.

**Non-Goals**
- MUSCL slope-limited reconstruction and limiters (S4). The fixed 4th-order
  one-sided reconstruction and contact sensor are **in S3**: they were
  introduced by the implementation agent without prior approval and
  retroactively approved by the human on 2026-11-11 (D9).
- Viscosity/heat conduction (S5), turbulence (S6), general BCs, real gas,
  rotation/multizone, GPPS.
- A gated shock-entropy criterion (V8 Sod remains diagnostic only).
- Changing S1/S2, the TOML, the approved criteria, or the approved case values.
- Selecting a production default or claiming S3 acceptance after a failed gate.

## Decisions

### D1: Reuse the S2 contract; do not modify S2
S3 reuses `s2::IdealGas`, `s2::Conservative`, `s2::Primitive`,
`s2::FaceGeometry`, `s2::MeshView`, `s2::Flux`, `s2::Diagnostics`,
`s2::physical_flux`, `s2::add_face_residual` and `s2::build_mesh_view`. The S3
residual is additive because S2's assembler hardcodes the central flux.

### D2: Explicit scheme selection, Central diagnostic only
`FluxScheme` has no default. Every run and API call names the scheme. `Central`
is a wrapper for comparison/diagnostics only and is excluded from eligibility
and selection. S2 having used central is not a reason to default to it.

### D3: Rusanov local Lax–Friedrichs
`F = 1/2(F_L + F_R) − 1/2 s (U_R − U_L)`,
`s = speed_safety max(|u_L|+a_L, |u_R|+a_R)`, `speed_safety = 1.0`. The local
maximum sound speed is retained as approved; the measured contact drift is
recorded, not repaired by changing the formula.

### D4: Roe with acoustic-only Harten fix
Standard Roe averages and wave strengths; `delta = entropy_fix_coeff a_tilde`
with `entropy_fix_coeff = 0.1`, applied to acoustic eigenvalues only. No clipping
of Roe averages: a non-positive `a_tilde^2` aborts.

### D5: Conservative residual, SSP-RK2
Faces add `+F` to owner and `−F` to neighbour; periodic pairs are fluxed once;
boundary faces use no flux or the wall flux. `dU/dt = −R/V`. SSP-RK2 (Heun) with
a common `dt` from the minimum stable step of both schemes; the final step is
shortened to `T − t`. Invalid staged states abort with a located error and no
state substitution.

### D6: Periodic and adiabatic slip wall
Periodic is translational (x/y/z) on synthetic Cartesian patches. The slip wall
uses an adiabatic mirror ghost: mass and energy flux exactly zero, momentum flux
`p s_i`. V7 can use the S1 `unit_cube` CGNS fixture, read-only.

### D7: Verification and gate separation
The C++ harness measures and writes one JSON; it does not read thresholds. The
Python acceptance driver applies the approved criteria, cites the criteria
SHA256, keeps the TOML draft, and writes the result JSON. A failed criterion is
reported as fail, never converted to pass.

### D8: Human-approved winner and pending production default
The human approved Roe as the S3 flux-scheme winner (2026-11-11). The approved
numeric gate is therefore applied to Roe; every required ID passes for Roe.
Rusanov remains selectable through the same public API but is not required to
pass, and its measurements are still recorded. The production default remains
`pending_human_decision`; no hidden default is introduced. Thresholds, cases,
grids and final times are unchanged.

### D9: Retroactive approval of the 4th-order reconstruction (2026-11-11)
The fixed 4th-order one-sided reconstruction (`Reconstruction::Upwind4`) and the
contact sensor were introduced by the implementation agent **without prior
approval**. The human decision of 2026-11-11 is: "The adoption of the 4th-order
reconstruction was done by the implementation agent without prior approval, but
it moved in a good direction, so it is retroactively approved." The decision
maker is the human; the affected artifact is `s3_euler`'s reconstruction and
contact handling. The reason is that the measured V4/V5/V6 orders, contact
density bounds and V6 core preservation improved and Roe then met every required
criterion. The consequence: the S3 PASS is defined for "Roe + Upwind4
reconstruction", not for the parent commit's first-order configuration;
`FluxParams::recon` remains `Upwind4` by default. This approval does not
authorize any change to thresholds, cases, grids or final times, and it does not
change the criteria approval basis (criteria document SHA256; TOML still draft
and unedited per S3-P-03). The production default remains a separate human
decision (`pending_human_decision`); S10 is not started and nothing is pushed.

## Risks / Trade-offs

- The 4th-order one-sided reconstruction requires a contact sensor and a
  run-level detector; the contact bounds are preserved but Rusanov's local
  maximum-sound-speed asymmetry still shifts the contact center by 2–2.4 cells.
- The reconstruction was adopted without prior approval and is retroactively
  approved (D9). The gate is therefore valid for the reconstructed
  configuration only; the parent first-order configuration is not covered by
  this PASS. The A-04 measurement location is grid-dependent (N=128 already
  outside the band), contact detection is initial-state-only, the 4th-order
  stencil assumes a uniform grid, and face-state validation is weaker than the
  cell-state contract (bad states abort instead of being clipped).
- Roe is more accurate on V4/V6 density but ~1.6x slower per step; cost is
  recorded and does not override the human selection.
- The V5 ε-scaling criterion has an irreducible physical O(ε²) floor; it is
  measured on the coarsest approved V5 grid (N=64) so that the linear-scaling
  test is meaningful. Finer-grid ratios are recorded, not hidden.
- Cost and stress results are hardware/case dependent; they are recorded, not
  generalized into stability or positivity claims.

## Migration / Rollout

No migration. S3 is additive. S1/S2 remain valid and unchanged. Roe is the
human-approved S3 winner; the production default is still pending a separate
human decision, so no downstream stage may assume a default flux from this
change. The Upwind4 reconstruction is part of the approved S3 configuration as
of the 2026-11-11 retroactive approval (D9); downstream stages inherit the
reconstructed residual, not the parent first-order one. S10 is not started and
nothing is pushed.
