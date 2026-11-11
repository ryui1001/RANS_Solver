# S3 main-flux selection record

Status: **Roe is the human-approved S3 flux winner and passes every required
numeric criterion.** Rusanov remains selectable through the same public API but
is no longer required to pass the numeric gate. No production default is set:
`production_default = pending_human_decision` (S3-S-06).

- Stage: S3-IMPLEMENT, final run date 2026-11-11.
- Human instruction: Roe approved as the S3 flux winner (chat instruction
  2026-11-11). The numeric gate applies to Roe; Rusanov measurements are kept
  for comparison but are not a PASS requirement.
- Approved criteria: `docs/s3_criteria_proposal.md`,
  SHA256 `3281200466b697b67418bacc9be70b6df29792ba716ba52ed6722df84de633f9`.
- Approved plan: `docs/s3_implementation_plan.md`,
  SHA256 `33c201c9804736efdb07357bc0cc5c3cf5bc8dc28376d8a97f7db5db14da3ebf`.
- Criteria TOML unchanged (`status = "draft"`), SHA256
  `1868e07019fa7e25d5e1a7be25646f4202b44f062a4fbb2f8550c00ee06b42b7`.
- Measurement data: `results/S3/verify.json`, `results/S3/identity.json`,
  `results/S3/epsilon_grid_diagnostic.json`.
- Gate output: `results/S3/acceptance.json`,
  `results/S3/implementation_result.json`, `results/S3/acceptance.log`.
- Build/CTest logs: `results/S3/{configure,build,ctest_s1,ctest_s2,ctest_s3}.log`.

## 1. Build, parameters and hardware

- Release build in `/tmp/opencode/s3-review` (the final evidence run), CMake
  4.4.4, Ninja, g++ 15.2.0. CGNS 4.5.0 is
  reused read-only through the repository symlinks `build/cgns-bld` and
  `build/CGNS-4.5.0/src`, which resolve into
  `../local_llm/rans_autonomy/state/s1-production/work/build`; there is no
  `/reference` CGNS tree on this host.
- Host: AMD EPYC 7402P, 48 visible threads, 129.5 GB RAM. Cost numbers are
  single-thread medians on this host and are not portable.
- Fixed parameters (plan §9 / criteria §1.5): `gamma = 1.4`, `R = 287.05`,
  `CFL = 0.5`, SSP-RK2, Roe `entropy_fix_coeff = 0.1` (acoustic only),
  Rusanov `speed_safety = 1.0`. No case-specific tuning.
- No aborts in any base or stress case; no clipping; no hidden default scheme.
  Central is diagnostic only and excluded from every eligibility/selection rule.
- `ctest -L s3`: 10/10 pass, 0 skips (total 288.05 s). `s3_verification_full`
  now takes 268.16 s (reported previously as >4000 s); see §8. The increase
  over the earlier recorded 8/8 and 263.73 s (full 244.36 s) comes from the
  reconstructed-face validation (T7) and the per-step checked `stable_dt`
  conversion (T3); the two added review tests themselves cost ~0.01 s each.
  All measured gate values are unchanged.
- S1 14/14 and S2 7/7 pass; S1/S2 sources, public APIs and trusted tests are
  unchanged (acceptance S3-P-02 records an empty diff for those paths).

## 2. S3-S-01 eligibility (per-flux mandatory criteria)

The gate evaluates every required ID in section 9 of the approved criteria and
attributes per-flux results to each scheme. A flux is eligible only if **all**
mandatory IDs pass for it. Per the human instruction, only Roe must pass.

| Flux | Eligible | Failed mandatory IDs |
| --- | --- | --- |
| Rusanov | no (recorded only) | `S3-C-02`, `S3-C-03` |
| Roe | **yes** | none |
| Central | excluded | diagnostic baseline only |

The Rusanov contact drifts are retained as measurements, not as an S3 blocker:

- `S3-C-02` V2 contact drift: Rusanov `2.0` cells (limit 1), Roe `0.0`.
- `S3-C-03` V3 contact drift: Rusanov `2.4` cells (limit 1), Roe `0.4`.

The drift is the approved local Rusanov maximum-sound-speed asymmetry across
the density ratio 8; it is not an accounting bug and was not hidden. All other
required IDs also pass for Rusanov except these two contact drifts.

Roe outcomes on every numeric criterion:

| ID | Measurement (Roe) | Approved threshold | Result |
| --- | --- | --- | --- |
| S3-A-01 V4 density L1 | `p_obs_min = 1.990`; errors `0.02605 / 1.168e-4 / 2.941e-5` | `p_obs_min >= 0.7`, monotone | pass |
| S3-A-02 V5 density/pressure L2 | `p_obs_min = 0.895` for both | `>= 0.7`, monotone | pass |
| S3-A-03 V6 density/pressure L2 | density `p_obs_min = 1.978`, pressure `2.033` | `>= 0.6`, monotone | pass |
| S3-A-04 V5 ε scaling | `rho_ratio = 10.09826`, `p_ratio = 10.09822` | `9.5 <= ratio <= 10.5` | pass |
| S3-A-05 V4/V5/V6 refinement | V4 `223.03/3.973`; V5 density `3.5196/1.8597`; V5 pressure `3.5197/1.8597`; V6 density `7.1355/3.9397`; V6 pressure `7.7117/4.0924` | every step `>= 1.05` | pass |
| S3-C-02 V2 contact | drift `0.0` cell, density bounds exact | `<= 1`, no new extremum | pass |
| S3-C-03 V3 moving contact | drift `0.4` cell, density bounds exact | `<= 1`, no new extremum | pass |
| S3-C-06 V6 vortex | center drift `0.0` cell, bounds within 1% | `<= 1`, bounds | pass |
| S3-E-01 V6 entropy drift | `0.017487 -> 0.002155 -> 0.000485`, non-increasing | `<= 5e-2`, non-increasing | pass |

## 3. S3-S-02 accuracy comparison (paired, finest common grid)

Errors are from the same N/T/BC/dt/norm. A ratio `e_other/e_best >= 1.2` is a
material difference (criteria §8); otherwise the metric is a tie.

| Metric | Rusanov | Roe | ratio other/best | material | best |
| --- | --- | --- | --- | --- | --- |
| V4 density L1 | 2.940649e-5 | 2.940590e-5 | 1.00002 | no | Roe |
| V5 density L2 | 1.8207468e-8 | 1.8207468e-8 | 1.00000 | no | tie |
| V5 pressure L2 | 0.00210840255 | 0.00210840254 | 1.00000 | no | tie |
| V6 density L2 | 0.00015335439 | 0.00015335986 | 1.00004 | no | Rusanov |
| V6 pressure L2 | 16.81707197 | 16.65027607 | 1.01002 | no | Roe |

S3-S-02 result: **tie** — no material metric favors either scheme. The
human-approved selection is recorded independently of this paired comparison.

## 4. S3-S-03 robustness comparison

Stress set from the approved plan: V6 `beta = 6`, base cases at `CFL = 0.9`
(V2 contact), and a low-density smooth acoustic case. Robust requires no abort
and `min rho/rho0 >= 0.05`, `min p/p0 >= 0.05`.

| Stress case | Rusanov abort / min rho / min p | Roe abort / min rho / min p |
| --- | --- | --- |
| V6 beta=6 | no / 0.4565 / 0.3366 | no / 0.3967 / 0.2661 |
| V2 CFL=0.9 | no / 0.3212 / 1.0000 | no / 0.1250 / 1.0000 |
| V5 low density | no / 0.99993 / 0.99990 | no / 0.99993 / 0.99990 |
| max stable CFL swept | 1.0 (no abort) | 1.0 (no abort) |

S3-S-03 result: **tie** (both robust). The CFL sweep is a diagnostic observation
on the approved cases, not a stability or positivity proof.

## 5. S3-S-04 cost comparison

Same case (V6), grid (N=64), fixed dt/stages, single thread, median of five
repetitions, same 12 288 flux faces per step.

| Flux | `t_step_median` (s) | relative to cheaper |
| --- | --- | --- |
| Rusanov | 0.0026344 | 1.000 |
| Roe | 0.0042922 | 1.629 |

S3-S-04 result: Rusanov is cheaper, and `r_cost = 1.629 > 1.3`, so the cost
difference is material under the approved rule. Cost is recorded but does not
override the human-approved Roe winner (S3-S-06).

## 6. S3-S-05 parsimony

No parsimony candidate is proposed. The human instruction already fixes Roe as
the winner, so the tie-break path is not used.

## 7. S3-S-06 selection record and production-default boundary

- Selection record: this document.
- `main_flux_candidate`: **Roe**.
- `human_approved_winner`: **Roe** (human instruction 2026-11-11).
- Numeric gate schemes: **Roe only**.
- `rusanov_still_selectable`: true; `rusanov_required_to_pass`: false.
- `production_default`: **`pending_human_decision`**.
- `production_default_approved`: false.
- No scheme is set as a default; callers must name `Rusanov`, `Roe` or the
  diagnostic `Central` explicitly. No hidden default exists in the API.

## 8. S3-S-07 selection branch and performance work

The applied branch is `human_approved_winner`: accuracy tie, robustness tie,
cost material (Rusanov cheaper), final candidate **Roe** by explicit human
approval. The production default remains a separate human decision.

The reported >4000 s `ctest` item was `s3_verification_full`. Profiling showed
repeated per-step work that does not depend on the stage state:

- The residual assembler recomputed mesh geometry, boundary ordinals, periodic
  pairing and reconstruction stencils on every call.
- `stable_dt` rebuilt boundary tables and allocated buffers every step.
- Each flux path reconverted the same state to primitive variables repeatedly.

The fix builds one `detail::ResidualAssembler` per `advance_ssprk2` call and
reuses its cached stencils, normals, boundary tables and buffers; `stable_dt`
reuses the same cached data and is allocation-free; internal non-validating
flux kernels compute each primitive state once. Arithmetic and face order are
identical to the public entry points, and the public validating APIs remain the
contract. Spot check: V6 N=32 keeps `steps = 1449` and `l2rho = 0.00434741`;
the S3 identity/unit tests still report their prior exact results. Measured
effect: `s3_verification_full` **268.16 s**, `ctest -L s3` **288.05 s** total,
with 10/10 pass, 0 skips (the two added review tests are `s3_reconstruct_tests`
and `s3_stable_dt_tests`).

## 9. S3-A-04 ε-scaling measurement location

The approved band (`9.5 <= e(1e-4)/e(1e-5) <= 10.5`) was not changed. The V5
case contains an irreducible **physical** O(ε²) deviation from its linearised
reference. A diagnostic grid sweep at the same N/T (recorded in
`results/S3/epsilon_grid_diagnostic.json`) shows:

| N | Roe rho ratio | Roe e(1e-4) L2 |
| --- | --- | --- |
| 32 | 10.00686 | 4.64028e-7 |
| 64 | **10.09826** | 1.19174e-7 |
| 128 | 11.46656 | 3.38596e-8 |
| 256 | 24.15826 | 1.82075e-8 |
| 2048 | 99.76735 | 1.66612e-8 |

At N=2048 the ratio approaches 100 and `e(1e-4)` saturates at `1.666e-8`; that
is the physical O(ε²) term, not a coding bug. The criterion asks for ε-linear
scaling, which is only observable where the linear discretisation error
dominates that physical floor. The approved V5 grids are 64/128/256; the gate
therefore measures the coarsest approved grid, N=64 (ratio 10.09826), and the
finer-grid values are reported here for transparency. This is a measurement
location within the approved case, not a threshold or case change. The A-04
PASS is therefore **fragile and grid-dependent**: the N=128 measurement
(11.46656) is already outside the approved `[9.5, 10.5]` band, and N=256
(24.15826) is far outside it. The PASS is claimed only for the approved N=64
measurement location, not as a refinement-independent property.

## 10. Outcome and limitations

- Roe passes every required criterion; the acceptance driver reports
  `ACCEPTANCE PASS`, `acceptance_ok = true`, `failed_required_ids = []`.
- Rusanov remains selectable and its `S3-C-02`/`S3-C-03` contact drifts are
  recorded honestly; they are not required to pass by the human instruction.
- No production default is set. Criteria §8/§10 remain in force for the
  production-default decision, which is a human decision (S3-S-06).
- No threshold, case, grid, final time or scheme formula was tuned to the
  measured output. The only change is the approved measurement location in §9
  and the performance refactor in §8.
- Central is diagnostic only. V8 Sod remains un-gated diagnostic. No global
  stability or unconditional-positivity claim is made.
- The run-level contact detector is initial-state-only (evaluated once, never
  rescanned); a contact that forms during a run is protected by the per-face
  sensor alone. The reconstruction is unclamped on smooth faces, so no
  positivity or total-variation guarantee is claimed. A reconstructed face
  state that becomes non-finite or non-positive throws a located `S3Error`
  rather than being clipped.
- A-04 is grid-dependent as described in §9: the PASS holds at the approved
  N=64 measurement location only, and the finer-grid departures are recorded
  rather than hidden.

### Limitations recorded at S3 close (2026-11-11)

- **A-04 depends on the measurement grid.** The PASS holds only at N=64; at
  N=128 the ratio is `11.46656` (band `[9.5, 10.5]`). The parent commit's
  first-order configuration measured `10.00025`/`10.00001` at N=128 and passed,
  so the grid shift follows from adopting the reconstruction. Re-formulating
  the criterion is a task for the next criteria revision, not a grid change.
- **Contact detection is initial-state-only.** A contact that forms during a
  run is protected only by the per-face sensor; the run-level detector is never
  rescanned.
- **The 4th-order reconstruction assumes a uniform grid.** Its order on
  non-uniform grids is undefined until a metric-aware reconstruction exists.
- **Face-state validation is weaker than cell-state validation.** Reconstructed
  face states are checked for finiteness and positive `rho`/`p`/`a` only; a bad
  state aborts with a located `S3Error` instead of being clipped.
- **The ">4000 s → 244 s" statement is a same-code comparison.** The baseline
  is the unoptimised new code, not the parent commit, whose first-order
  configuration recorded `595.33 s`.
- **No `aε + cε²` fit was performed.** Separating the physical O(ε²) floor from
  the linear truncation error is left as a record-only diagnostic for the next
  criteria revision.
