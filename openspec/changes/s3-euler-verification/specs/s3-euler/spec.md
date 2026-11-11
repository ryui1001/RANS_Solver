# S3 Euler flux and verification specification

Status: implemented; Roe is the human-approved S3 flux winner and passes the
approved numeric criteria. The PASS is defined for **Roe with the fixed
Upwind4 4th-order reconstruction plus contact sensor**, which the implementation
agent introduced without prior approval and the human retroactively approved on
2026-11-11 (design D9); it is not a PASS for the parent commit's first-order
configuration. `FluxParams::recon` remains `Upwind4` by default, and no
threshold, case, grid or final time was changed by that approval. The criteria
approval basis remains the `docs/s3_criteria_proposal.md` SHA256 with
`numerical_verification.toml` draft/unedited (S3-P-03). The production default
remains pending a separate human decision; S10 is not started and nothing is
pushed.

## Requirements

### R-S3-1 Selectable dissipative fluxes

The library SHALL provide runtime selection among `Rusanov`, `Roe` and
diagnostic-only `Central`, with no default scheme. Rusanov SHALL be the local
Lax–Friedrichs flux `1/2(F_L+F_R) − 1/2 s (U_R−U_L)` with
`speed_safety = 1.0`. Roe SHALL use Roe averages and a Harten entropy fix
`delta = 0.1 a_tilde` on acoustic eigenvalues only. Central SHALL NOT be
eligible for selection or treated as a main-flux candidate.

#### Scenario: no default
- Given a caller that does not name a scheme
- When a residual or verification is requested
- Then the API does not silently choose Central or any other scheme.

#### Scenario: two-point consistency
- Given identical left/right states
- Then Rusanov and Roe reduce exactly to `s2::physical_flux`.

#### Scenario: reversal plus swap
- Given swapped states and the reversed face vector
- Then the flux is antisymmetric within `1e-14`; L/R swap symmetry is not
  imposed on the dissipative fluxes.

### R-S3-2 Conservative residual and boundaries

The residual SHALL add the area-scaled face flux to the owner and subtract it
from the neighbour, SHALL flux a periodic pair once, and SHALL use an adiabatic
slip wall with zero mass/energy flux and momentum flux `p s_i`. The flux SHALL
NOT divide by cell volume.

#### Scenario: pairwise cancellation
- Given one interior or periodic face
- Then the owner's and neighbour's contributions sum exactly to zero.

#### Scenario: quiescent slip wall
- Given a uniform quiescent state and a wall face
- Then mass and energy flux are exactly zero and momentum flux is `p s_i`.

### R-S3-3 SSP-RK2 time integration, aborts and no repair

The solver SHALL advance with explicit SSP-RK2 (Heun), a common `dt` from the
minimum stable step of the two schemes, and a final step adjusted to `T − t`.
Invalid gas/state/volume/BC and non-positive staged density or pressure SHALL
abort with a located error; no clipping, flooring or substituted state SHALL be
produced.

#### Scenario: inadmissible staged state
- Given a staged state with non-positive density or pressure
- Then the run aborts at the recorded step/cell, `aborted = true`, the output
  state is unchanged and no clipping occurs.

### R-S3-4 Verification cases

The harness SHALL measure V1 uniform flow, V2 stationary contact, V3 moving
contact, V4 smooth density pulse, V5 linearized acoustic, V6 isentropic vortex
and V7 wall-bounded quiescent box using the frozen plan parameters, cell-average
exact solutions, the criteria norms, conservation, entropy drift, ε scaling,
residual closure, stress, CFL and cost.

#### Scenario: V1 residual
- Given a periodic Cartesian uniform flow
- Then the residual is exactly zero and the state is bitwise unchanged.

#### Scenario: accuracy series
- Given the approved grids for V4/V5/V6
- Then mean errors and observed orders are computed and reported, including
  failures, without reading gate thresholds in the C++ harness.

### R-S3-5 Gate and evidence

The Python acceptance driver SHALL read the approved criteria document SHA256,
keep `numerical_verification.toml` draft and unedited, evaluate every required ID
in section 9 of the approved criteria, apply the frozen thresholds, and write the
result JSON with checks, evidence paths, selection outcomes, summary, limitations
and `main_flux_candidate`. A failed criterion SHALL be reported as `fail`.

#### Scenario: failed mandatory criterion
- Given a measured value outside an approved threshold
- Then the result records `fail` for that ID and does not claim eligibility.

### R-S3-6 Selection and default boundary

The comparison SHALL compute per-flux eligibility, paired accuracy, robustness
and cost under the approved rules. A flux is eligible only if all mandatory
criteria pass for it. When the human approves a flux winner, the numeric gate
SHALL apply to that scheme, the other scheme SHALL remain selectable, and its
measurements SHALL still be recorded. If both fluxes are ineligible and no
winner is approved, S3 SHALL NOT pass, SHALL NOT select a main flux, and SHALL
escalate to the human. The production default SHALL remain
`pending_human_decision`; no hidden default is permitted.

#### Scenario: human-approved winner
- Given Roe is approved as the S3 flux winner and every required ID passes for
  Roe
- Then `main_flux_candidate = Roe`, the gate applies to Roe, Rusanov remains
  selectable but is not required to pass, and the production default is pending
  human decision.

#### Scenario: both ineligible and no approved winner
- Given the measured S3 criteria and no human-approved winner
- Then `main_flux_candidate = null`, the branch is
  `blocked_both_ineligible`, and the production default is pending human
  decision.

### R-S3-7 Honest reporting of entropy and stability limits

The stage SHALL NOT claim unconditional stability, unconditional positivity, a
gated shock-entropy PASS, or an S2 PASS that was not approved. Entropy results
SHALL be limited to the measured smooth V6 drift; V8 Sod SHALL remain diagnostic
only. Algebraic claims SHALL be limited to 2-point consistency and pairwise
conservation. S2 status SHALL be recorded as approved only per the human
instruction of 2026-11-11.

#### Scenario: claim review
- Given the S3 design and selection documents
- Then no forbidden unconditional claim is present and S2/V8 statuses are
  recorded as approved-per-instruction / not gated.

### R-S3-8 Immutability of frozen inputs

The implementation SHALL NOT modify S1/S2 source, public APIs or trusted tests,
SHALL NOT edit the criteria TOML, and SHALL NOT modify the approved criteria or
plan documents. Approval SHALL be cited by the criteria document hash.

#### Scenario: static check
- Given the final tree
- Then the S1/S2 tracked source diff is empty, the TOML hash is unchanged and
  still `status = "draft"`, and CMake changes are additive.
