# S2 criteria proposal — APPROVED (human instruction 2026-11-11)

Status: `approved`, `criteria_status = human_approved`. S2 formally accepted as PASS by human instruction (2026-11-11). Thresholds remain as proposed; numerical_verification.toml thresholds still empty (shared file, not edited per S2 scope). S2 is now formally approved as PASS. `programs/tests/criteria/numerical_verification.toml` remains draft with empty thresholds (shared file; not edited per S2 scope). Executed tests below are evidence of
implementation behaviour, not formal numerical acceptance.

## Proposed exact invariants (no tolerance)

These are structural identities and should be required exactly (bitwise) where
IEEE-754 operations permit:

1. All S2 tests execute; skip is not pass; build and test registration cover the
   state, flux, mesh-view and residual paths.
2. Owner is the lower flat cell index; every interior face has exactly two
   owners; boundary faces have `neighbour = -1`; the face set matches the S1
   census on the small fixtures.
3. Quiescent uniform flow (`u=v=w=0`): mass flux and energy flux are exactly
   `+0.0`; momentum flux is exactly `p*s_i`.
4. Uniform moving flow: `central_flux(U,U) == physical_flux(U)` per component.
5. L/R swap gives the same central flux; normal reversal negates every
   physical-flux component.
6. One interior face: owner residual `+F` and neighbour residual `-F` sum
   exactly to zero per component.
7. Invalid gas, non-finite state, non-positive density/pressure and bad face
   geometry raise structured errors; no clipping or repair is observed.

## Proposed floating metrics (pending approval)

| Metric | Proposed tolerance | Rationale |
|---|---|---|
| `eos_roundtrip_rel` | `1e-14` | Same formulas both directions, SI doubles; this is a few ulp for air-like states (`rho~1.2`, `p~1e5`, `|u|~30`) and far above measured rounding. |
| `uniform_central_rel` | `0` (exact comparison) | `0.5*(a+a)=a` for finite normal values; should be bitwise. |
| `closed_residual_rel` | `1e-12` | Global sum cancels face-by-face; residual is summation-order rounding normalised by `sum |F|`. Proposed engineering bound; must be confirmed after independent measurement. |
| `mesh_geom_rel` | `1e-12` | Closed-surface `|sum s| / sum |s|` and area positivity on S1 fixtures; S1 itself uses `1e-12` for closure. Independent of S1 approval. |
| `tiny_positive_accept` | exact | Smallest positive finite density/pressure is accepted; no machine-epsilon floor. |

All tolerances above are proposals. `closed_residual_rel` especially must be
replaced by a measured, human-approved value before S2 can be accepted. The
shared `programs/tests/criteria/numerical_verification.toml` remains draft with
empty thresholds and is not edited here.

## Proposed verification quantities to record

- EOS round-trip: density/velocity exactness, pressure relative error, `T`, `a`.
- Flux: componentwise values for quiescent, uniform-moving, swapped and
  reversed cases; area power-of-two scaling.
- Residual: per-face cancellation bits, global residual / total absolute flux,
  number of interior/boundary faces.
- Mesh view: cells, interior faces, boundary faces, minimum/maximum area,
  closed-surface relative sum on `unit_cube`, `interior_pair_hexes`,
  `interior_pair_tets`.
- Diagnostics: counts and first locations for each rejected invalid state.

## Non-goals of this proposal

- No stability, positivity, entropy or shock-capturing criterion is proposed for
  the non-dissipative central flux. Those belong to S3+ after a stabilised flux
  is selected and tested.
- No benchmark or experimental comparison is proposed for S2.
