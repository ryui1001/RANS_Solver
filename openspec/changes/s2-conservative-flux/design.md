## Context

S2 sits between the accepted S1 mesh layer and S3 Euler verification. Its job is
to make a defensible, testable residual-building layer: state representation,
EOS, interface flux, and conservation bookkeeping. The roadmap requires explicit
decisions on EOS assumptions and on the flux family; neither is approved by
choosing the easiest option or by the stage title.

## Goals / Non-Goals

**Goals**
- Dimensional conservative and primitive states with one documented ideal-gas
  EOS and no hidden clipping.
- Zeroth-order central/symmetric interface flux with exact uniform-flow
  consistency and exact owner/neighbour conservation bookkeeping.
- Read-only S1 mesh-to-face adapter with exact census cross-checks on small
  S1 fixtures.
- Structured diagnostics and meaningful unit/property tests.

**Non-Goals**
- S3 time integration, steady state, entropy production, analytic Euler
  verification, boundary ghost states, shocks.
- S4 reconstruction/limiters, S5 viscosity, S6 turbulence, S7 multizone,
  S8 rotation, S9/S10.
- Benchmark comparison and numerical acceptance; criteria remain pending.

## Decisions

### D1: Calorically perfect ideal gas, constant gamma and R
`p = rho R T`, `p = (gamma-1)(rho E - 0.5 rho |u|^2)`, `T = p/(rho R)`,
`a = sqrt(gamma p/rho)`. Evidence: Blazek (026), §2.4.1, PDF p. 41,
Eqs. (2.26)–(2.29). Assumptions and applicability are documented in
`docs/s2_design.md` §2. `gamma > 1`, `R > 0`, both finite. Defaults
`gamma = 1.4`, `R = 287.05` are examples, not approved universal constants.

### D2: Central/symmetric flux selected after comparison
Compared with skew-symmetric split forms (no unique compressible zeroth-order
definition without further entropy choices) and Rusanov/Lax–Friedrichs
(requires a characteristic-speed dissipation term not authorized as decided in
S2). Selected central average because it is parameter-free, exactly consistent
for uniform flow and gives exact face-pair cancellation. Blazek (026), §3.1.5,
PDF pp. 64–65 documents odd-even decoupling and the need for artificial
dissipation in central schemes, so S2 claims no stability/positivity/shock
capture. Rusanov/Roe are S3+ candidates.

### D3: Owner-outward area vector, area-scaled flux, undivided residual
Owner is the lower flat cell index, neighbour the higher. `s` is the owner
outward area vector; `area = ||s||`. Flux components are `rho(u·s)`,
`rho u_i(u·s) + p s_i`, `(rho E + p)(u·s)` in kg/s, N, W. Residual is
`owner += F`, `neighbour -= F`; no volume division and no time integration.
Boundary faces (`neighbour = -1`) are listed but not fluxed.

### D4: Reuse S1 internals read-only
`LightCensus` from `s1_geom_internal.hpp` supplies exact cells/faces/owners.
S2 recomputes its own owner-outward face vectors from the documented S1 loops
with compensated accumulation; it does not change S1. Tests cross-check cell,
interior and boundary counts and closed-surface area balance against S1 fixtures.

### D5: Diagnostics, not repair
`S2Error` carries a code, location and message. Conversions validate gas,
finiteness, `rho > 0`, `p > 0`; failures are reported, never clipped, floored or
silently replaced. Tiny positive values are accepted.

## Risks / Trade-offs

- Central flux is non-dissipative and unsuitable for time marching without S3
  stabilisation; this is explicit, not hidden.
- S2 reuses an S1 internal header; any S1 refactor that moves `LightCensus`
  would require an S2 adapter update. S1 is frozen for this task.
- Proposed tolerances are engineering values pending human approval; the tests
  demonstrate exact identities and measured floating residuals only.

## Migration / Rollback

Additive: remove `src/s2_flux`, `tests/unit/s2_*`, `tests/s2` and the S2 CMake
block to roll back. S1 remains usable.

## Open Questions

- S2 criteria approval and final numerical tolerances (human-only).
- Whether S3 adopts Rusanov, Roe or another stabilised flux; outside S2.
