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
- MUSCL/reconstruction/limiters (S4), viscosity/heat conduction (S5),
  turbulence (S6), general BCs, real gas, rotation/multizone, GPPS.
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

### D8: Blocked outcome and escalation
The approved criteria are not met at the frozen cases/grids by a correct
first-order scheme: both fluxes are ineligible. Per criteria §8/§10, S3 is
blocked, no main flux is selected, the production default stays pending, and the
outcome is escalated. Thresholds, cases and scope are not changed.

## Risks / Trade-offs

- First-order Rusanov/Roe diffusion is large relative to the compact V4/V6
  features at the approved grids; the measured accuracy gate fails.
- Local Rusanov asymmetry shifts the contact center by 2–2.4 cells at the
  approved density ratio.
- Roe is more accurate on V4/V6 density and ~16% slower per step; neither can
  overcome the eligibility failure.
- Cost and stress results are hardware/case dependent; they are recorded, not
  generalized into stability or positivity claims.

## Migration / Rollout

No migration. S3 is additive. S1/S2 remain valid and unchanged. The S3 flux
selection is blocked pending a human decision; no downstream stage may assume a
default flux from this change.
