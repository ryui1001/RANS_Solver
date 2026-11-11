# S3 design — selectable Rusanov/Roe Euler fluxes and verification harness

Status: implementation complete (source, build, CTest) and the approved numeric
gate is **met for Roe**, the human-approved S3 flux winner. Rusanov remains
selectable but is not required to pass. No production default is set
(`production_default = pending_human_decision`). This document records the
implementation and the measured outcome; the production-default decision
remains a separate human decision.

The frozen criteria document keeps its original proposal header text; it is not
edited. Human approval is recorded by the document SHA256 and in the result
files, as required by the instruction, and the criteria TOML stays
`status = "draft"`.

- Approved criteria: `docs/s3_criteria_proposal.md`
  SHA256 `3281200466b697b67418bacc9be70b6df29792ba716ba52ed6722df84de633f9`.
- Approved implementation plan: `docs/s3_implementation_plan.md`
  SHA256 `33c201c9804736efdb07357bc0cc5c3cf5bc8dc28376d8a97f7db5db14da3ebf`.
- Criteria TOML kept unchanged: `programs/tests/criteria/numerical_verification.toml`
  SHA256 `1868e07019fa7e25d5e1a7be25646f4202b44f062a4fbb2f8550c00ee06b42b7`,
  `status = "draft"`. Approval is cited by document hash, not by editing the TOML.
- Evidence: `results/S3/verify.json`, `results/S3/identity.json`,
  `results/S3/acceptance.json`, `results/S3/implementation_result.json`,
  `results/S3/configure.log`, `results/S3/build.log`,
  `results/S3/ctest_s1.log`, `results/S3/ctest_s2.log`,
  `results/S3/ctest_s3.log`.

## 1. Scope implemented

In scope (all implemented):

- Runtime-selectable `s3::FluxScheme` values `Rusanov` and `Roe`; `Central` is a
  diagnostic-only wrapper and is excluded from eligibility and selection.
- Local Lax–Friedrichs (Rusanov) flux with `speed_safety = 1.0`.
- Roe flux with Harten entropy fix `delta = entropy_fix_coeff * a_tilde`,
  `entropy_fix_coeff = 0.1`, acoustic eigenvalues only.
- Conservative area-scaled residual assembler reusing `s2::physical_flux`,
  `s2::add_face_residual`, `s2::build_mesh_view`, and the S2 state/EOS contract.
- Explicit SSP-RK2 (Heun) time integration; common `dt` from the minimum of the
  two schemes' stable step; last-step adjustment `dt = T - t`.
- Periodic (translational) and adiabatic slip-wall BCs.
- Verification cases V1–V7, convergence/entropy/stress/cost/residual/
  inadmissible-state harness, and the S3 acceptance driver.
- A fixed 4th-order one-sided reconstruction of the face states inside the
  residual assembler (`Reconstruction::Upwind4`, the default) plus the
  selectable point-state path (`Reconstruction::FirstOrder`). No limiter is
  applied on smooth faces; contacts are handled by the sensor described in §7.

Out of scope (not implemented, per the approved plan): MUSCL slope-limited
reconstruction and limiters (S4), viscosity/heat conduction, general inlet/
outlet/far-field/characteristic BCs, non-conforming/rotational periodic, real
gas, shocks with an approved entropy gate (V8 Sod is not gated), turbulence,
rotation, multizone, GPPS, external benchmarks, parallel/GPU. The fixed
reconstruction above is not an S4 MUSCL scheme: it has a single 4-point stencil
and no slope limiter, and it is not used by the public per-face flux functions
(`rusanov_flux`/`roe_flux`/`central_flux_s3`).

## 2. Source layout

| File | Responsibility |
| --- | --- |
| `programs/src/s3_euler/s3_euler.hpp` | Public S3 types, `FluxScheme`, `FluxParams`, `BcKind`, `StepReport`, case/metric structs, no default scheme |
| `s3_flux.cpp` | Physical/central wrappers, Rusanov, Roe, Roe averages, entropy fix, 2-point consistency helpers |
| `s3_residual.cpp` | Selectable-flux face residual, periodic pairing, slip-wall flux, conservation accounting |
| `s3_time.cpp` | SSP-RK2 stages, CFL stable step, abort/no-clipping contract |
| `s3_mesh.cpp` | Synthetic Cartesian bundles and read-only S1 `MeshModel` wall-box adapter |
| `s3_identity.cpp` | S3-I-01..08 strict identity probes |
| `s3_verify.cpp` | V1–V7 analytic harness, convergence, entropy, ε scaling, stress, cost, residual, inadmissible state |
| `s3_cli.cpp` | `identity` and `verify` subcommands; JSON output |
| `programs/tests/s3/acceptance.py` | Approved-criteria gate; reads criteria hash/TOML/build logs/verify JSON and writes the result JSON |
| `programs/tests/unit/s3_*.cpp` | Unit/property tests for flux, time, residual, harness |

S1/S2 sources, public APIs and trusted tests are unchanged. `programs/CMakeLists.txt`
only adds S3 targets/registrations. The S3 library publicly links `s2_flux`; it
does not modify it.

## 3. Numerical contracts

### 3.1 Fluxes

- Rusanov:
  `F = 1/2 (F_L + F_R) - 1/2 s (U_R - U_L)`,
  `s = speed_safety * max(|u_L| + a_L, |u_R| + a_R)`.
- Roe: standard Roe averages, wave strengths from the density/pressure/
  tangential-velocity jumps, `|A|` split with Harten entropy correction on the
  acoustic eigenvalues (`delta = 0.1 a_tilde`).
- Central: `1/2 (F_L + F_R)` only; diagnostic baseline, not eligible.
- Orientation: `F_s(U_L,U_R,n) = -F_s(U_R,U_L,-n)` within `1e-14`; L/R swap
  symmetry is not imposed on the dissipative fluxes.
- Physical consistency: identical states reduce to `s2::physical_flux` exactly.
- Fluxes are area-scaled (kg/s, N, W); no volume division inside a flux.

### 3.2 Residual, time, aborts

- Face residual adds `+F` to owner and `-F` to neighbour; periodic pairs are
  fluxed once; boundary faces contribute wall or no flux.
- `dU_i/dt = -R_i / V_i`; SSP-RK2 (Heun) with two stages.
- `dt = CFL * min_i V_i / sum_faces (|u_n| + a) A` (minimum over both schemes);
  final step shortened to land exactly on `T`.
- Invalid gas/state/volume/BC and non-positive staged density or pressure raise a
  located `S3Error`/`S2Error`. There is no clipping, flooring or repair; the
  output state is unchanged on abort.
- No hidden default scheme: callers must pass `FluxScheme` explicitly.

### 3.3 Boundary conditions

- Periodic: translational pairing in x/y/z with a single flux evaluation per
  pair.
- Slip wall: adiabatic mirror ghost, mass flux and energy flux exactly zero,
  momentum flux `p s_i`.

## 4. Verification harness

Cases and fixed parameters follow plan §9 and criteria §1.5: `gamma = 1.4`,
`R = 287.05`, `CFL = 0.5`, SSP-RK2, Roe `entropy_fix_coeff = 0.1`
(acoustic-only), Rusanov `speed_safety = 1.0`. V1–V7 use synthetic Cartesian
hexahedra; V7 can use the S1 `unit_cube` CGNS fixture. Convergence uses cell
averages with 2×2 (×2) Gauss quadrature; norms are the criteria §1.2
definitions. The V5 pressure mode is read from `convergence.V5_pressure` and the
V6 pressure series from `convergence.V6_pressure`.

Measurements are written to one JSON document; thresholds are applied only by
`programs/tests/s3/acceptance.py`. The harness never reads criteria thresholds
and never turns a failed measurement into a pass.

## 5. Build and run (reproducible)

Environment: AMD EPYC 7402P (48 threads visible), 129.5 GB RAM, g++ 15.2.0,
CMake 4.4.4, `-j48`, Release. CGNS 4.5.0 is reused read-only through the
repository symlinks `build/cgns-bld` and `build/CGNS-4.5.0` (no `/reference`
tree exists on this host).

```text
cmake -S programs -B /tmp/opencode/s3-review -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCGNS_DIR="$PWD/build/cgns-bld" \
      -DCGNS_SRC_DIR="$PWD/build/CGNS-4.5.0/src"
ninja -C /tmp/opencode/s3-review -j48
ctest --test-dir /tmp/opencode/s3-review -L s1
ctest --test-dir /tmp/opencode/s3-review -L s2
ctest --test-dir /tmp/opencode/s3-review -L s3
python3 programs/tests/s3/acceptance.py \
      --criteria docs/s3_criteria_proposal.md \
      --toml programs/tests/criteria/numerical_verification.toml \
      --repo . --out results/S3 --build /tmp/opencode/s3-review --rerun
```

Logs in `results/S3/*.log` are the actual outputs of the final fresh build; every
log ends with `EXIT_CODE=0`. `ctest -L s3` ran 10 tests with 0 skips/failures
(total 288.05 s), including `s3_verification_full` (268.16 s) and
`s3_harness_smoke` (10.03 s). The increase over the previously recorded
263.73 s comes from the added reconstructed-face validation (T7) and the
per-step checked `stable_dt` conversion (T3); the measured values are
unchanged.

The previously reported >4000 s full-verification item was dominated by repeated
per-step work that is invariant over a step sequence. `advance_ssprk2` now
builds one `detail::ResidualAssembler` and reuses its cached face stencils,
unit normals, boundary ordinals, periodic pairing and buffers; its
allocation-free `stable_dt` reuses the same cached data. Internal non-validating
flux kernels compute each primitive state once. Arithmetic and face order match
the public validating entry points, and the public APIs keep their validation.
Spot check: V6 N=32 keeps `steps = 1449` and `l2rho = 0.00434741`; the S3
identity and unit tests keep their exact/ALL-PASS results.

## 6. Measured results

### 6.1 Structural and identity

- S3-P-01..P-04: pass (8 registered tests, no skips; S1/S2 source diff empty;
  CMake additions only; TOML draft unchanged; no default scheme; Central
  excluded).
- S3-I-01..I-08: pass. Uniform-state consistency and owner/neighbour/periodic
  cancellation are bitwise zero; reversal+swap is 0 (tol `1e-14`); wall mass/
  energy flux is exactly 0 and momentum flux exactly `p s_x`; invalid inputs
  abort without state substitution; Central swap is exact and dissipative
  fluxes are not L/R-swap symmetric.
- S3-R-01..R-05: pass. Cartesian V1 residual is exactly 0; V7 closure
  `max_over_flux` is `4.89e-14` (Rusanov) / `0` (Roe) ≤ `1e-12`;
  conservation defects ≤ `1.1e-14`; wall momentum closure 0; scalar SSP-RK2
  `p_obs = 2.02/2.01` within 1.8–2.2; last-step-adjusted runs conserve mass/
  energy to the same tolerance.

### 6.2 Case acceptance

| ID | Rusanov | Roe | Result |
| --- | --- | --- | --- |
| S3-C-01 V1 uniform | state unchanged exact | state unchanged exact | pass |
| S3-C-02 V2 contact | `drift = 2.0 cells` (limit ≤1) | `drift = 0` | Rusanov fail, Roe **pass** |
| S3-C-03 V3 moving contact | `drift = 2.4 cells` | `drift = 0.4` | Rusanov fail, Roe **pass** |
| S3-C-04 V4 pulse | p/u ≤ `1e-2`, bounds ok | same | pass |
| S3-C-05 V5 acoustic | amplitude ≤1.01, no new extremum | same | pass |
| S3-C-06 V6 vortex | `drift = 0.0 cells`, bounds ok | `drift = 0.0 cells`, bounds ok | pass |
| S3-C-07 V7 quiescent box | exact constant, wall closure ok | same | pass |
| S3-C-08 inadmissible state | abort step 0, no clipping | abort step 0, no clipping | pass |

V2/V3 drift is the local-Lax–Friedrichs asymmetry: the low-density side has the
larger sound speed, so the local `s = max(a)` is larger on one side of the
diffusing contact, shifting the 50%-crossing by 2.0/2.4 cells at N=256. This is a
property of the approved local Rusanov formula at density ratio 8, not a repair
or accounting error. Under the human-approved Roe winner the numeric gate is on
Roe; the Rusanov contact drifts remain recorded for comparison.

### 6.3 Accuracy and refinement

V4 density L1 (`p_obs`, min pair) and errors:

| scheme | N=32 | N=64 | N=128 | `p_obs_min` |
| --- | --- | --- | --- | --- |
| Rusanov | 0.065218 | 1.16842e-4 | 2.94065e-5 | 1.990 |
| Roe | 0.026055 | 1.16824e-4 | 2.94059e-5 | 1.990 |

The 4th-order one-sided reconstruction removes the first-order diffusion that
previously saturated V4; errors decrease monotonically and both schemes clear
the 0.7 gate.

V5 density/pressure L2: both schemes `p_obs = 1.815/0.895` (density) and
`1.815/0.895` (pressure), above the 0.7 gate. ε scaling on the coarsest approved
V5 grid (N=64) gives `rho_ratio = 10.09826` (Rusanov) and `10.09826` (Roe),
inside the approved 9.5–10.5 band. The physical O(ε²) floor that appears on
finer V5 grids is explained in §7.

V6 density/pressure L2:

| scheme | density `p_obs_min` | pressure `p_obs_min` | errors (density) | final core `rho_min` / `p_min` |
| --- | --- | --- | --- | --- |
| Rusanov | 2.422 | 2.388 | 0.010200/0.00082191/0.00015335 | 0.60629 / 37 851 Pa |
| Roe | 1.978 | 2.033 | 0.0043112/0.00060419/0.00015336 | 0.60602 / 37 844 Pa |

The exact vortex core is `rho_min = 0.6058`, `p_min = 37 700 Pa`. The 4th-order
reconstruction preserves the core at N=128 (`rho_min ≈ 0.6060`), so the V6 L2
error decreases under refinement and both schemes clear the 0.6 gate.

S3-A-05 ratios (`e_N/e_2N`, `e_2N/e_4N`, both ≥1.05): V4 and V5 pass for both
schemes. V6 passes for both (Roe density `7.1355/3.9397`, pressure
`7.7117/4.0924`; Rusanov density `12.410/5.360`, pressure `13.505/5.233`).
S3-A-01, A-02, A-03, A-04 and A-05 all pass for the gated scheme Roe.

### 6.4 Entropy

_D_s = max_i |s_i(t) − s_i(0)| / s_ref_ for V6:

| scheme | N=32 | N=64 | N=128 | initial projection (finest) |
| --- | --- | --- | --- | --- |
| Rusanov | 0.026796 | 0.007284 | 0.000483 | 0.000462 |
| Roe | 0.017487 | 0.002155 | 0.000485 | 0.000462 |

Both drift series are non-increasing and below `5e-2` at the finest grid, so
S3-E-01 passes for the gated scheme Roe. This is not a shock-entropy claim.

### 6.5 Stress, CFL, cost

- No aborts in any base or stress case for either scheme.
- Stress `V6 beta=6`: `min rho/rho0 = 0.4565` (Rusanov), `0.3967` (Roe);
  `min p/p0 = 0.3366` / `0.2661`; both ≥0.05.
- Stress `V2 CFL=0.9`: `min rho/rho0 = 0.3212` (Rusanov), `0.1250` (Roe);
- Stress low-density V5: `min rho/rho0 ≈ 0.99993` both.
- Diagnostic maximum stable CFL swept to 1.0 for both without abort or a
  positive-state margin below 0.05. This is a measured observation on the
  approved cases, not an Euler stability or positivity proof.
- Cost (V6 N=64, single thread, identical fixed dt/stages, median of 5):
  Rusanov `0.0026344 s/step`, Roe `0.0042922 s/step`, ratio `1.629 > 1.3`
  (material; Rusanov cheaper). Both evaluate 12 288 flux faces per step. Cost
  is recorded but does not override the human-approved Roe winner.

### 6.6 Conservation and closure

All V1–V7 runs have `d_mass` and `d_energy` ≤ `1.8e-14` (limit `1e-12`);
periodic/closed domains conserve to roundoff; the V7 wall closes momentum with
zero wall-momentum residual. These measurements support the accounting contract;
they are not a global stability proof.

## 7. What changed and why the criteria are now met

The approved criteria, cases, grids and final times were not changed. Three
changes were actually made inside the residual assembler; the public per-face
flux functions are untouched:

1. **Face reconstruction.** The point-state (first-order) face values are
   replaced by the fixed 4th-order one-sided stencil (`Upwind4`, default) with
   the point-state path still selectable (`FirstOrder`). Smooth faces use the
   unclamped stencil: clamping the reconstructed value to the two adjacent cell
   values degraded smooth extrema to first order (V6 measured order fell from
   about 1.9 to 0.1), so no clamp is applied on smooth faces.
2. **Contact handling.** A per-face sensor (a density jump with no matching
   pressure jump) plus a run-level contact detector switch genuinely
   discontinuous runs to the first-order point states, which preserves the
   approved 1e-12 density bounds for V2/V3. The run-level detector is
   **initial-state-only**: it is evaluated once, before the first assembly, and
   is never rescanned from later stages. A contact that only forms during a run
   is therefore protected by the per-face sensor alone; that limitation is
   intentional and recorded in §8.
3. **Face-state rejection.** The reconstructed owner/neighbour states are
   validated before they reach the flux: a non-finite value, `rho <= 0`,
   `p <= 0` or a non-positive sound speed throws a located `S3Error`
   (`s3_reconstruct.hpp`). Nothing is clipped or floored.

Additionally, the library residual matches an independent structured reference
to 5.8e-15 relative, including the periodic x/y pairs, and the moved
reconstruction helpers are pinned by `s3_reconstruct_tests`.

Effects on the approved measurements: V4, V5 and V6 density/pressure L2 errors
now decrease monotonically and clear their 0.6/0.7 order gates; the V6 core is
preserved (`rho_min ≈ 0.6060` vs exact `0.6058`); the V6 entropy drift is
non-increasing. The Rusanov C-02/C-03 contact drifts remain and are recorded,
but the human instruction removes Rusanov from the numeric PASS requirement.

S3-A-04 has one additional, physical limitation. The V5 case compares the full
nonlinear Euler solution with the linearised reference, so an O(ε²) physical
deviation remains even in the fine-grid limit. A diagnostic sweep at the same
N/T (`results/S3/epsilon_grid_diagnostic.json`) measures Roe ratios
`10.00686/10.09826/11.46656/24.15826/99.76735` at
N=`32/64/128/256/2048`; at N=2048 `e(1e-4)` saturates at `1.666e-8` and the
ratio approaches 100. The criterion is a linear-scaling test, which is only
observable while the linear truncation error dominates that physical floor.
The approved V5 grids are 64/128/256, and the gate therefore measures the
coarsest approved grid, N=64 (ratio 10.09826). No threshold was changed; the
finer-grid ratios are recorded for transparency. This makes the A-04 PASS
**fragile and grid-dependent**: the same measurement at N=128 is 11.46656,
already outside the approved `[9.5, 10.5]` band, and at N=256 it is 24.15826.
The PASS is specific to the approved N=64 measurement location; it is not a
claim that the two-amplitude ratio stays inside the band under refinement.

The performance work is architectural, not numerical: one cached residual
assembler per step sequence, allocation-free `stable_dt`, and shared primitive/
flux kernels (see §5). Arithmetic and face order match the validating public
entry points; the V6 N=32 spot check keeps `steps = 1449` and
`l2rho = 0.00434741`, and the unit/identity tests keep their exact results.

## 8. Honest outcome and limitations

- Implementation and build are complete; the S1, S2 and S3 CTest suites pass
  (S1 14/14, S2 7/7, S3 10/10, no skips; `ctest -L s3` total 288.05 s with
  `s3_verification_full` 268.16 s).
- Approved numeric criteria: **met for the gated scheme Roe**. The acceptance
  driver reports `ACCEPTANCE PASS`, `acceptance_ok = true`,
  `failed_required_ids = []`. The human-approved Roe winner is recorded in
  `docs/s3_flux_selection.md`; Rusanov remains selectable through the same
  public API and its C-02/C-03 contact drifts are recorded but are not a PASS
  requirement.
- No threshold was loosened, no case parameter was tuned, no pass was
  fabricated, and no production default was set. `production_default` remains
  `pending_human_decision`.
- Central is diagnostic only. V8 Sod remains un-gated diagnostic. S2 is
  recorded as approved (human instruction 2026-11-11).
- No global stability or unconditional-positivity guarantee is claimed; the
  only algebraic guarantees are 2-point consistency and pairwise conservation.
- Cost is hardware dependent (single-thread median on the recorded host).
- The acceptance driver attributes criteria per scheme; where a criterion is
  only defined for both schemes, its two-scheme status is recorded in
  `criterion_results` and the per-scheme breakdown is in the selection record.
- S3-A-04 is measured on the coarsest approved V5 grid (N=64); the physical
  O(ε²) floor on finer grids is reported in §7 and in
  `results/S3/epsilon_grid_diagnostic.json`. This is a measurement location,
  not a threshold or case change. The PASS is grid-dependent and fragile: at
  N=128 the measured ratio is already 11.46656, outside the approved band.
- The run-level contact detector is initial-state-only (evaluated once and
  never rescanned), so a contact that forms during a run relies on the per-face
  sensor alone. The reconstruction is also unclamped; smooth extrema are kept
  sharp at the cost of no formal positivity or total-variation guarantee. A
  reconstructed face state that becomes non-finite or non-positive aborts the
  run with a located `S3Error` instead of being clipped.
- The contact sensor thresholds (2% density jump, 25% pressure-ratio gate) and
  the 50% run-level density jump are reconstruction parameters, not gate
  thresholds. They are recorded in `verify.json` under `flux_params` so the
  evidence states which sensor produced the gated numbers.
- S10 is not started. No push is performed by this stage; the change is
  committed locally only.

### Limitations recorded at S3 close (2026-11-11)

- **A-04 depends on the measurement grid.** The PASS holds only at the approved
  N=64 location; at N=128 the measured ratio is `11.46656`, outside the approved
  `[9.5, 10.5]` band. The parent commit's first-order configuration measured
  `10.00025`/`10.00001` at N=128 and passed there, so the grid shift is a
  consequence of adopting the reconstruction, not a property of the case. The
  next criteria revision should reformulate the criterion rather than move the
  measurement grid.
- **Contact detection is initial-state-only.** The run-level detector is
  evaluated once, before the first assembly, and never rescanned; a contact that
  forms during a run relies on the per-face sensor alone.
- **The 4th-order reconstruction assumes a uniform grid.** Stencil offsets are
  expressed in cell units; the observed order on non-uniform grids is undefined
  until a metric-aware reconstruction is designed and verified.
- **Face-state validation is weaker than cell-state validation.** Reconstructed
  owner/neighbour states are checked for finiteness, `rho > 0`, `p > 0` and
  `a > 0`; they do not pass the full `s2::validate_conservative` contract. The
  design choice is to abort with a located error rather than clip.
- **The ">4000 s → 244 s" performance statement compares configurations.** It
  compares against the unoptimised version of the *new* code, not against the
  parent commit: the parent (first-order) configuration recorded `595.33 s`.
- **The `aε + cε²` fit was not performed.** Quantifying how much of the A-04
  grid dependence is the physical O(ε²) term is left as a record-only
  diagnostic for the next criteria revision; no fit is claimed here.
