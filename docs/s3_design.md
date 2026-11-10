# S3 design — selectable Rusanov/Roe Euler fluxes and verification harness

Status: implementation complete (source, build, CTest); approved numeric criteria
outcome = **blocked** (both fluxes ineligible; no production default). This
document records the implementation and the measured outcome. It does **not**
claim S3 acceptance, S2 acceptance, or a production default.

The frozen criteria document keeps its original draft/pending header text; it is
not edited. The 2026-11-10 human approval is recorded by the document SHA256 and
in the result files, as required by the instruction, and the criteria TOML stays
`status = "draft"`.

- Approved criteria: `docs/s3_criteria_proposal.md`
  SHA256 `f50328d75f731e41d1844810eadcef6e3218b7cfde0187924a5450555a4ddf57`.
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

Out of scope (not implemented, per the approved plan): MUSCL/reconstruction/
limiters (S4), viscosity/heat conduction, general inlet/outlet/far-field/
characteristic BCs, non-conforming/rotational periodic, real gas, shocks with an
approved entropy gate (V8 Sod is not gated), turbulence, rotation, multizone,
GPPS, external benchmarks, parallel/GPU.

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

Environment: AMD EPYC 7402P (24 cores/48 threads visible), 129.5 GB RAM,
g++ 15.2.0, CMake 4.4.4, `-j4`, Release. CGNS reused read-only from
`/reference/cgns-build` and `/reference/cgns-src`.

```text
cmake -S programs -B /tmp/opencode/s3-final -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCGNS_DIR=/reference/cgns-build \
      -DCGNS_SRC_DIR=/reference/cgns-src
ninja -C /tmp/opencode/s3-final -j4
ctest --test-dir /tmp/opencode/s3-final -L s1
ctest --test-dir /tmp/opencode/s3-final -L s2
ctest --test-dir /tmp/opencode/s3-final -L s3
python3 programs/tests/s3/acceptance.py \
      --criteria docs/s3_criteria_proposal.md \
      --toml programs/tests/criteria/numerical_verification.toml \
      --repo . --out results/S3 --build /tmp/opencode/s3-final
```

Logs in `results/S3/*.log` are the actual outputs of the final fresh build; every
log ends with `EXIT_CODE=0`. `ctest -L s3` ran 8 tests with 0 skips/failures,
including `s3_verification_full` (600.55 s) and `s3_harness_smoke`.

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
  `max_over_flux` is `4.89e-14` (Rusanov) / `6.11e-14` (Roe) ≤ `1e-12`;
  conservation defects ≤ `1.8e-14`; wall momentum closure 0; scalar SSP-RK2
  `p_obs = 2.02/2.01` within 1.8–2.2; last-step-adjusted runs conserve mass/
  energy to the same tolerance.

### 6.2 Case acceptance

| ID | Rusanov | Roe | Result |
| --- | --- | --- | --- |
| S3-C-01 V1 uniform | state unchanged exact | state unchanged exact | pass |
| S3-C-02 V2 contact | `drift = 2.0 cells` (limit ≤1) | `drift = 0` | **fail** |
| S3-C-03 V3 moving contact | `drift = 2.4 cells` | `drift = 0.4` | **fail** |
| S3-C-04 V4 pulse | p/u ≤ `1e-2`, bounds ok | same | pass |
| S3-C-05 V5 acoustic | amplitude ≤1.01, no new extremum | same | pass |
| S3-C-06 V6 vortex | `drift = 0.51 cells`, bounds ok | `drift = 1.0296 cells` (limit ≤1) | **fail** |
| S3-C-07 V7 quiescent box | exact constant, wall closure ok | same | pass |
| S3-C-08 inadmissible state | abort step 0, no clipping | abort step 0, no clipping | pass |

V2/V3 drift is the local-Lax–Friedrichs asymmetry: the low-density side has the
larger sound speed, so the local `s = max(a)` is larger on one side of the
diffusing contact, shifting the 50%-crossing by 2.0/2.4 cells at N=256. This is a
property of the approved local Rusanov formula at density ratio 8, not a repair
or accounting error. V6 Roe center drift is 1.03 cells at N=128; the criterion
requires ≤1 cell.

### 6.3 Accuracy and refinement

V4 density L1 (`p_obs`, min pair) and errors:

| scheme | N=32 | N=64 | N=128 | `p_obs_min` |
| --- | --- | --- | --- | --- |
| Rusanov | 0.139681 | 0.106313 | 0.068024 | **0.3938** (gate 0.7) |
| Roe | 0.026325 | 0.013766 | 0.007050 | 0.9354 |

V4 Rusanov is exactly the analytic diffusion prediction
`e ≈ (1 − exp(−ν k² T)) L1_init`, `ν = 0.5(|u|+a)dx`, `k = 2π`, `T = 0.01 s`:
predicted `0.1401/0.1062/0.0679` vs measured `0.13968/0.10631/0.06802`. At these
three grids most of the pulse amplitude is already removed, so the error
saturates near `L1_init` and the observed order drops to 0.39.

V5 density/pressure L2: both schemes `p_obs = 0.8926/0.9453`, pass (0.7 gate);
ε scaling `rho_ratio = 10.00025` (Rusanov), `10.00001` (Roe), inside 9.5–10.5.

V6 density/pressure L2:

| scheme | density `p_obs_min` | pressure `p_obs_min` | errors (density) | final core `rho_min` / `p_min` |
| --- | --- | --- | --- | --- |
| Rusanov | **0.0339** | **−0.0033** | 0.07900/0.07717/0.07261 | 1.1657 / 98 877 Pa |
| Roe | **0.0879** | **0.0565** | 0.06809/0.06407/0.05616 | 1.0600 / 90 689 Pa |

The exact vortex has core `rho_min = 0.6058`, `p_min = 37 700 Pa`. At the finest
approved grid the numerical core is already almost fully dissipated
(`rho_min ≈ 1.06–1.17`, `p_min ≈ 9.1–9.9e4 Pa`), so the error is dominated by the
lost vortex amplitude and is nearly grid independent. This fails S3-A-03 and the
V6 part of S3-A-05 for both schemes. See §7 for the cause.

S3-A-05 ratios (`e_N/e_2N`, `e_2N/e_4N`, both ≥1.05): V4 and V5 pass for both
schemes. V6 fails: Rusanov density `1.0238/1.0627` (ratio 1 below 1.05), Rusanov
pressure `0.9977/1.0212` (non-monotone), Roe pressure `1.0399/…` (ratio 1 below
1.05). S3-A-01 fails because of Rusanov (Roe passes); S3-A-03 fails for both.

### 6.4 Entropy

`D_s = max_i |s_i(t) − s_i(0)| / s_ref` for V6:

| scheme | N=32 | N=64 | N=128 | initial projection (finest) |
| --- | --- | --- | --- | --- |
| Rusanov | 0.01514 | 0.02636 | 0.04607 | 0.000462 |
| Roe | 0.07320 | 0.08733 | 0.09605 | 0.000462 |

Both drift series increase under refinement; Roe also exceeds `5e-2` at the
finest grid. S3-E-01 requires ≤`5e-2` at the finest grid **and** non-increasing
drift, so it fails for both. This is not a shock-entropy claim.

### 6.5 Stress, CFL, cost

- No aborts in any base or stress case for either scheme.
- Stress `V6 beta=6`: `min rho/rho0 = 0.9721` (Rusanov), `0.9018` (Roe);
  `min p/p0 = 0.9806` / `0.9643`; both ≥0.05.
- Stress `V2 CFL=0.9`: `min rho/rho0 = 0.3212` (Rusanov), `0.1250` (Roe);
- Stress low-density V5: `min rho/rho0 ≈ 0.99995` both.
- Diagnostic maximum stable CFL swept to 1.0 for both without abort or a
  positive-state margin below 0.05. This is a measured observation on the
  approved cases, not an Euler stability or positivity proof.
- Cost (V6 N=64, single thread, identical fixed dt/stages, median of 5):
  Rusanov `0.0082868 s/step`, Roe `0.0096218 s/step`, ratio `1.161 < 1.3`
  (not material). Both evaluate 12 288 flux faces per step.

### 6.6 Conservation and closure

All V1–V7 runs have `d_mass` and `d_energy` ≤ `1.8e-14` (limit `1e-12`);
periodic/closed domains conserve to roundoff; the V7 wall closes momentum with
zero wall-momentum residual. These measurements support the accounting contract;
they are not a global stability proof.

## 7. Why the approved criteria are not met

The approved criteria were not fitted to the measured output and were not
changed. At the frozen cases and grids the first-order fluxes are strongly
dissipative over the fixed final times:

- V4: `T = 0.01 s`, `u = 30 m/s`, `|u| + a ≈ 370 m/s`; the local Rusanov
  diffusion length `sqrt(0.5(|u|+a)dxT)` is `≈ 0.12 m` at N=128 and larger at
  coarser grids, comparable to the 1 m pulse wavelength. The pulse amplitude is
  mostly damped at all three grids, so the L1 error saturates and the observed
  order is `≈ 0.39`, below the 0.7 gate.
- V6: the β=5 vortex is a strong, compact compressible vortex (core radius
  ≈1 m on a 10 m periodic domain). Acoustic dissipation with `|u_n| + a` (and
  Roe's acoustic eigenvalues) has a diffusion length of order 1 m over
  `T = 0.1 s`; at N=32–128 the core is largely dissipated by the finest grid.
  The L2 error therefore stays near the initial vortex amplitude and cannot show
  `p_obs ≥ 0.6`.
- V2/V3: the local maximum sound speed differs across the density jump
  (`rho_L/rho_R = 8`), producing the measured 2.0/2.4-cell contact drift under
  the approved local Rusanov formula.
- V6 entropy drift grows under refinement because the resolved core retains more
  of the entropy perturbation; it does not satisfy the non-increasing drift
  requirement, and Roe's absolute drift exceeds 5%.

These are scheme/parameter consequences at the approved fixed conditions. A
correct next step is human escalation (criteria §10), not a threshold change, a
case-specific parameter change, or a second-order reconstruction (which is S4
scope).

## 8. Honest outcome and limitations

- Implementation and build are complete; the S1, S2 and S3 CTest suites pass.
- Approved numeric criteria: **not met** (`S3-C-02`, `S3-C-03`, `S3-C-06`,
  `S3-A-01`, `S3-A-03`, `S3-A-05`, `S3-E-01`). Both fluxes are ineligible under
  criteria §8/S3-S-01; S3 is blocked, no main flux is selected, and the outcome
  is escalated (`S3-S-07` branch `blocked_both_ineligible`).
- No threshold was loosened, no case parameter was tuned, no pass was
  fabricated, and no production default was set. `production_default` remains
  `pending_human_decision`.
- Central is diagnostic only. V8 Sod remains un-gated diagnostic. S2 remains
  pending and is not claimed PASS.
- No global stability or positivity guarantee is claimed; the only
  algebraic guarantees are 2-point consistency and pairwise conservation.
- Cost is hardware dependent (single-thread median on the recorded host).
- The acceptance driver attributes criteria per scheme for eligibility; where a
  criterion is only defined for both schemes, its two-scheme status is recorded
  in `criterion_results` and the per-scheme breakdown is in the selection record.
