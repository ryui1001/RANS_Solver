# Proposal: s3-euler-verification

## Why

The human approved the S3 criteria and the S3 implementation plan on 2026-11-10
and authorized implementation (AGENTS.md, latest instruction). S3 must turn the
S2 conservative state/EOS/residual contract into a runnable Euler verification
stage with selectable Rusanov and Roe fluxes, explicit time stepping, boundary
conditions, the approved V1–V7 cases, and an evidence-based flux comparison. The
approved criteria must be applied exactly as frozen; implementation must not
invent a default flux or a production default.

## Retroactive approval (2026-11-11)

The fixed 4th-order one-sided reconstruction and the contact sensor were
introduced by the implementation agent **without prior approval**. The human
decision of 2026-11-11: "The adoption of the 4th-order reconstruction was done
by the implementation agent without prior approval, but it moved in a good
direction, so it is retroactively approved." The affected artifact is
`s3_euler`'s residual reconstruction and contact handling. The reason is that
the measured V4/V5/V6 orders, contact density bounds and V6 core preservation
improved and Roe then met every required criterion. The consequence is that the
S3 PASS is defined for "Roe + Upwind4 reconstruction" and **not** for the parent
commit's first-order configuration; `FluxParams::recon` remains `Upwind4` by
default. This approval does not change any threshold, case, grid or final time,
does not change the criteria approval basis (criteria document SHA256; TOML
still draft and unedited per S3-P-03), and does not select a production default
(`pending_human_decision`). S10 is not started and nothing is pushed.

## What Changes

- Add `programs/src/s3_euler/` with:
  - `FluxScheme` (`Rusanov`, `Roe`, diagnostic-only `Central`) and explicit
    caller selection with no default;
  - Rusanov (local Lax–Friedrichs, `speed_safety = 1.0`) and Roe fluxes with a
    Harten entropy fix (`delta = 0.1 a_tilde`, acoustic only);
  - a conservative, area-scaled face residual that reuses `s2::physical_flux`,
    `s2::add_face_residual`, `s2::build_mesh_view` and the S2 EOS;
  - a fixed 4th-order one-sided face reconstruction (`Upwind4`, default) with a
    per-face contact sensor and an initial-state-only run detector, adopted
    without prior approval and retroactively approved on 2026-11-11;
  - SSP-RK2 (Heun), common minimum stable `dt`, last-step adjustment, located
    aborts with no clipping;
  - periodic and adiabatic slip-wall BCs;
  - an analytic V1–V7 verification harness with convergence, entropy,
    ε-scaling, residual, stress, cost, CFL and inadmissible-state probes.
- Add S3 unit/property tests and `-L s3` CTest registrations, plus a Python
  acceptance gate that applies the approved criteria without changing them.
- Add this OpenSpec change and the S3 design/selection records.

## Impact

- S1 and S2 source, public APIs and trusted tests are unchanged; S2 is
  recorded as approved (human instruction 2026-11-11).
- `programs/tests/criteria/numerical_verification.toml` is untouched and remains
  `status = "draft"`; approval is cited by the criteria document SHA256.
- MUSCL slope-limited reconstruction/limiters, viscosity, general BCs, real
  gas, gated shock entropy, turbulence, rotation, multizone, GPPS and
  benchmarks remain out of scope. The fixed 4th-order reconstruction is part of
  S3 by the retroactive approval above; it is not an S4 MUSCL scheme.
- The reconstruction carries recorded limitations: A-04 is grid-dependent
  (N=128 already outside the approved band), contact detection is
  initial-state-only, the 4th-order stencil assumes a uniform grid, and
  face-state validation is weaker than the cell-state contract (a bad state
  aborts instead of being clipped).
- The human approved Roe as the S3 flux-scheme winner (2026-11-11). The numeric
  gate applies to Roe, and every required ID passes for Roe. Rusanov remains
  selectable but is not required to pass. No production default is selected;
  it remains pending a separate human decision. No criterion was relaxed and no
  PASS was fabricated.
