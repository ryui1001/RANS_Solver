# S4 implementation record — MUSCL2, least-squares gradient, Venkatakrishnan limiter

Date: 2026-11-12. Scope: implementation and measurement of S4 against the
human-approved `docs/s4_criteria_proposal.md` (SHA256
`6046762344e545fbb9f1416c8af545d05f54bd2efc3071b5b3f035f778bc6ee7`).
This record does not modify the approved criteria, the cases, the grids or the
thresholds. `numerical_verification.toml` remains draft/unedited.

## 1. What was implemented

- `Reconstruction::MUSCL2` is selectable alongside S3 `Upwind4` and
  `FirstOrder`; the S3 default `FluxParams::recon = Upwind4` is unchanged.
- Least-squares cell gradient (minimum-norm 3x3 Jacobi pseudoinverse). A
  deficient stencil falls back to `FirstOrder` for that cell; missing centroid
  geometry is a located error, never a silent repair.
- MUSCL2 face extrapolation of the face-normal gradient, with the
  Venkatakrishnan limiter

  `phi(r) = (r^2 + 2r) / (r^2 + r + 2)`, `phi(r <= 0) = 0`.

  `phi(2) = 1`, so a uniform linear field keeps its exact face value. The
  limiter is applied only to the face-normal component; tangential components
  are out of S4 scope.
- Contact sensor: same initial-state-only rule as S3.
- `validate_face_state` rejects inadmissible reconstructed states. There is no
  clipping, floor or repair.
- The residual assembler is geometry-aware only when MUSCL2 is requested;
  FirstOrder/Upwind4 keep the prior three-argument path and pay no gradient
  setup cost.
- CLI/verification: `--recon MUSCL2`, `s4-identity`, `s4-scalar-advection`;
  `verify.json` records `stage = S4-IMPLEMENT` and
  `criteria_document = docs/s4_criteria_proposal.md` only for MUSCL2 runs.

Changed files: `programs/src/s3_euler/s3_euler.hpp`, `s3_reconstruct.hpp`,
`s3_residual.cpp`, `s3_assembly.hpp`, `s3_flux.cpp`, `s3_mesh.cpp`,
`s3_time.cpp`, `s3_verify.cpp`, `s3_identity.cpp`, `s3_cli.cpp`,
`programs/CMakeLists.txt`, `programs/tests/s3/acceptance.py`, plus new
`programs/tests/unit/s4_reconstruct_tests.cpp` and
`s4_limiter_boundedness_tests.cpp`.

## 2. Verification commands and results

Toolchain: `local_llm/rans_autonomy/state/toolchain` and
`.../state/toolchain/cmake/bin`. Build tree: `/tmp/opencode/s4-review`.

```text
cmake -S programs -B /tmp/opencode/s4-review -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCGNS_DIR=... -DCGNS_SRC_DIR=...
cmake --build /tmp/opencode/s4-review -j48
```

Both exit 0. CTest:

| label | result | log |
|---|---|---|
| s1 | 14/14 pass, skip 0 | `results/S4/ctest_s1.log` |
| s2 | 7/7 pass, skip 0 | `results/S4/ctest_s2.log` |
| s3 | 10/10 pass, skip 0 | `results/S4/ctest_s3.log` |
| s4 | 6/6 pass (5 S4 tests + fixture), skip 0 | `results/S4/ctest_s4.log` |

S3 acceptance was re-run against the regenerated S3 measurements in a temporary
directory: `ACCEPTANCE PASS`. The S4 `--stage` branch defaults to `s3`, so the
S3 gate and its thresholds are unchanged.

S4 acceptance (`programs/tests/s3/acceptance.py --stage s4`) reports
**ACCEPTANCE BLOCKED**. `failed_required_ids = ["S4-A-02", "S4-A-03"]`.
All other required IDs pass; `S4-E-02` and `S4-K-01` are record-only.

Measured S4 (MUSCL2, Roe):

| ID | measurement | approved threshold | result |
|---|---|---|---|
| S4-A-01 V4 density | `p_obs_min = 1.99755` | >= 1.9 | pass |
| S4-A-02 V5 density | `p_obs_min = 1.71210` | >= 1.9 | **fail** |
| S4-A-02 V5 pressure | `p_obs_min = 1.71210` | >= 1.9 | **fail** |
| S4-A-03 V6 density | `p_obs_min = 1.77519` | >= 1.8 | **fail** |
| S4-A-03 V6 pressure | `p_obs_min = 1.71194` | >= 1.8 | **fail** |
| S4-A-04 all series | ratios >= 3.27, monotone | >= 1.05 | pass |
| S4-A-05 epsilon scaling | rho/pressure ratio 10.00113 | 9.5 .. 10.5 | pass |
| S4-E-01 V6 entropy drift | finest 0.012824, nonincreasing | <= 5e-2 | pass |
| S4-C-01 scalar bump | `1-1e-12 <= min/max ratio <= 1+1e-12`, no new extremum | same | pass |
| S4-I-01..05 | all strict identities | exact/error | pass |
| S4-R-01..04 | residual/conservation/closure/RK2 | 0/1e-12/1e-12/[1.8,2.2] | pass |
| S4-C-02..04 | V2/V3 contacts, V6 vortex, inadmissible abort | approved bounds | pass |

`results/S4/identity.json`, `results/S4/scalar_advection.json`,
`results/S4/verify.json`, `results/S4/acceptance.json` and
`results/S4/implementation_result.json` are the measurement artifacts.

## 3. Root cause of A-02/A-03

The approved limiter is Venkatakrishnan with `epsilon = 0`. At a smooth local
extremum the upwind difference has the opposite sign to the face increment, so
the strict limiter returns zero slope and the reconstruction degrades to first
order there. The measured error is concentrated in a few cells around the
smooth extrema (V6 top 3/64 cells account for roughly half of the L2 error).

The accuracy-preserving Venkatakrishnan variant of Michalak & Ollivier-Gooch
(2009, Eq. 6), `epsilon^2 = (K dx)^3`, restores about second order, but for any
tried `K` it creates new scalar extrema of order 1e-6. That violates the
approved `S4-C-01` strict scalar max principle (`1e-12`). A smaller `epsilon`
returns towards the `epsilon = 0` behavior and does not restore the order.

No threshold, case, grid, final time or limiter definition was changed and no
output was fitted. Under S4 criteria section 10 this is an accuracy/robustness
tradeoff for human decision, not a fabricated pass.

## 4. Criteria-text rulings applied by the gate

- `S4-P-02` says "S1/S2/S3 tracked source change 0", but the approved
  implementation prompt section 2 places MUSCL2 inside the shared `s3_euler`
  harness. Applied reading: S1/S2 tracked source unchanged, S3 unit tests
  unchanged, the S3 gate still passes, CMake changes additive only. The literal
  wording and the implementation prompt cannot both be satisfied.
- `S4-P-04` says "no default recon", but S3 compatibility requires the S3
  `FluxParams::recon = Upwind4` default. Applied reading: MUSCL2 is never
  implicit; S4 runs request `--recon MUSCL2` and record it. Removing the S3
  default would regress S3.

Both rulings are recorded in `results/S4/acceptance.json` and
`results/S4/implementation_result.json`.

## 5. Reproduction

```text
s3_euler_cli verify --recon MUSCL2 \
  --unit-cube /tmp/opencode/s4-review/s1_work/unit_cube_s3.cgns \
  --out results/S4/verify.json
s3_euler_cli s4-identity --out results/S4/identity.json
s3_euler_cli s4-scalar-advection --out results/S4/scalar_advection.json
python3 programs/tests/s3/acceptance.py --stage s4 \
  --cli /tmp/opencode/s4-review/s3_euler_cli \
  --fixture /tmp/opencode/s4-review/s1_work/unit_cube_s3.cgns \
  --criteria docs/s4_criteria_proposal.md \
  --toml programs/tests/criteria/numerical_verification.toml \
  --repo . --out results/S4 --build /tmp/opencode/s4-review
```

Production default remains `pending_human_decision`. No push was made and S10 /
GPPS were not touched.

## 6. Attempt 2 criteria revision proposal (Phase A, 2026-11-12)

Human selected approach 2: switch the S4 limiter from strict Venkatakrishnan
(`epsilon = 0`) to the accuracy-preserving VK-ε variant, and re-derive
`S4-C-01` from limiter theory instead of relaxing it to a measured constant.
Only the criteria proposal was revised in this phase. No implementation,
measurement, TOML edit or production-default change was made.

- Revised document: `docs/s4_criteria_proposal.md` (Revision 2, §15).
- Revised SHA-256:
  `fc7b920b457ac581248a35b0fafbc5115a933a993042ce8665b2e2fb2a829f5e`.
- Superseded attempt-1 criteria SHA-256:
  `6046762344e545fbb9f1416c8af545d05f54bd2efc3071b5b3f035f778bc6ee7`.
- Status remains `draft / pending_human_approval`;
  `programs/tests/criteria/numerical_verification.toml` is unedited.

Changed:

- `S4-C-01` keeps its ID and is split into `C-01a` (smooth bump, N=64/128/256,
  exact-solution `q_max`/`q_min`, `Q = M2`, `C_obs <= 1.0`, overshoot decay
  `ov(2N) <= 0.75 ov(N) + 1e-14`) and `C-01b` (square wave, N=64/128,
  `q_max=1`, `q_min=0`, `Q=1/h`, same two gates). Both must pass.
- `S4-I-05` gains only additive properties for
  `venkatakrishnan_limiter_eps(r, eta2)` with
  `eta2 = (K h)^3 / delta_minus^2`, `K = 1.0`,
  `phi = (r^2 + 2r + eta2)/(r^2 + r + 2 + eta2)`. The existing strict
  `venkatakrishnan_limiter(r)` properties are unchanged.

Unchanged: A-01..A-05 (A-02 threshold 1.9 and A-03 threshold 1.8, their cases,
grids and norms), C-02..C-04, E-01/E-02, I-01..I-04, R-01..R-04, K-01,
P-01..P-04, and all S3 criteria.

Approval: the human approved this revision on 2026-11-12 by citing
`fc7b920b457ac581248a35b0fafbc5115a933a993042ce8665b2e2fb2a829f5e`
("SHA-256 … を持って改正を承認します。S4を完了させてください。"). The approval is
recorded in `STATUS.md` and `results/S4/criteria_hashes.json`; the approved bytes
are not edited.

## 7. Attempt 2 implementation and measurement (Phase B–D, 2026-11-12)

Implemented after the Revision-2 approval. The approved criteria bytes, cases,
grids, norms and thresholds were not edited; the TOML stays draft/unedited.

Implementation:

- Selectable `Limiter` (`strict` = Venkatakrishnan, `vk-eps` =
  VenkatakrishnanEps). `MUSCL2` requires an explicit limiter; there is no
  implicit default. `--limiter-k` defaults to the fixed gate value `1.0`;
  other values are record-only. `--upwind-bound on|off` is explicit.
- `venkatakrishnan_limiter_eps(r, eta2)` with
  `eta2 = eps^2 / delta_minus^2`, `eps^2 = (K h)^3`, `h = V^(1/3)` in 3D and
  `h = dx` in the 1D scalar test. `phi(2) = 1` for every `eta2`; the result is
  clamped to `[0,1]` and NaN throws. The strict limiter is unchanged.
- `S4-C-01` is now `C-01a` (smooth bump, N=64/128/256, `Q = max|q0''|`,
  `C_obs <= 1`, `ov(2N) <= 0.75 ov(N) + 1e-14`) and `C-01b` (square wave,
  N=64/128, `Q = 1/h`, same gates). The acceptance gate recomputes `ov` and
  `C_obs` from the recorded cell averages and strictly fails missing runs,
  wrong `n`, non-finite fields and inconsistent reports.

Measured configurations (all at the frozen cases/grids, 5 configurations):

| config | V5 rho | V5 p | V6 rho | V6 p | A-05 rho | E-01 | C-03 min_rho |
|---|---|---|---|---|---|---|---|
| strict ON (record) | 1.71210 | 1.71210 | 1.77519 | 1.71194 | 10.0011 | 0.01282 | 1.02657 |
| vk-eps ON K=1.0 (gate) | 1.84174 | 1.84172 | 1.83926 | 1.71397 | 12.5997 | 0.07970 | 0.98166 |
| vk-eps OFF K=1.0 (gate) | 1.67552 | 1.67551 | 2.13310 | 1.97425 | 9.7054 | 0.03314 | 0.99683 |
| vk-eps ON K=0.5 (record) | 1.86363 | 1.86362 | 1.83129 | 1.71409 | 12.7786 | 0.07751 | 0.98365 |
| vk-eps ON K=2.0 (record) | 1.75855 | 1.75854 | 1.84113 | 1.71520 | 11.2719 | 0.08130 | 0.97815 |

Selection rule (fixed before measurement): prefer VK-ε with `upwind_bound` ON;
use OFF only if ON fails and OFF passes every criterion; if both fail the stage
is BLOCKED and `K` is not raised. `K` was not changed after measurement.

- `S4-C-01`: PASS. Bump `ov` = 5.5844e-4 / 1.4561e-5 / 0, `C_obs` =
  0.03294 / 0.00344 / 0; square `ov` = 7.5939e-3 / 4.2669e-3, `C_obs` =
  0.48601 / 0.54617, decay 0.562.
- Both gate configurations FAIL `S4-A-02` (V5 `p_obs_min` 1.84174 ON,
  1.67552 OFF; threshold 1.9, density and pressure).
- ON additionally fails `S4-A-03` (pressure 1.71397 vs 1.8), `S4-A-05`
  (12.5997 outside [9.5,10.5]), `S4-E-01` (0.07970 > 0.05) and `S4-C-03`
  (`min_rho_ratio` 0.98166, `density_new_extremum = true`).
- OFF passes `S4-C-03`/`A-03`/`A-05`/`E-01` but still fails `S4-A-02`.
- No configuration passes all required IDs; the stage is BLOCKED.

Verification (all rerun after the final code state):

- `cmake` configure and build exit 0.
- `ctest -L s1` 14/14, `-L s2` 7/7, `-L s3` 10/10, `-L s4` 6/6 pass.
- S3 acceptance recheck: PASS (unchanged S3 gate).
- S4 acceptance: BLOCKED with `S4-C-03`, `S4-A-02`, `S4-A-03`, `S4-A-05`,
  `S4-E-01` failing. Every other required ID passes.

Evidence: `results/S4/verify_vkeps_on.json`, `verify_vkeps_off.json`,
`verify_strict_on.json`, `verify_vkeps_k0.5_on.json`,
`verify_vkeps_k2.0_on.json`, `limiter_configurations.json`,
`acceptance.json`, `acceptance.log`, `implementation_result.json`. Attempt-1
artifacts are preserved under `results/S4/attempt1_strict_vk/`.

Production default remains `pending_human_decision`. No threshold, case, grid,
norm or `K` was relaxed; no skip/pending was counted as a pass. Escalation to
the human is required.

## Attempt 3 — limiter design review (2026-11-13, criteria phase)

The human selected option 2 (re-examine the limiter design) with the hard
constraints that the approved thresholds/cases/grids/norms/final time,
`S4-A-02 = 1.9`, `S4-A-03 = 1.8`, and the fixed `K = 1.0` must not change.
No human advice was requested during this work.

### What was measured (diagnostic only, gate untouched)

`s3_euler_cli s4-diagnostic --recon MUSCL2 --limiter vk-eps --upwind-bound on`
reproduces the gate numbers bit-for-bit (`V5_rho` 1.8417356597582284 etc.) and
writes `results/S4/diagnostic_vkeps_on_2026-11-13.json`
(SHA-256 `5736c59ff4e67d690713bd7f20c59a7a654eb4051c1c3b147f0158165f124f5a`).
It never writes `results/S4/verify.json` and the acceptance gate never reads it.

New record-only fields: per-grid limiter activity (`calls`, `r<=0`, `r<=-2`,
`phi<0.999`, `mean_phi`, an `r` histogram) and an `eps` floor probe at N=256.

| grid | limiter calls | r<=0 | r<=-2 | phi<0.999 | mean phi |
|---|---|---|---|---|---|
| V5 N=256 | 3.17e6 | 0.78% | 0.39% | 26.2% | 0.99883 |
| V6 N=128 | 2.73e9 | 5.90% | 2.93% | 48.5% | 0.97536 |

V5 is essentially unlimited (the `h = V^(1/3)` length is far larger than the
acoustic increments), so its A-02 result measures the unlimited MUSCL2 scheme,
not limiter clipping. V6 has the limiter active on about half of the evaluated
component faces, which is why the ON configuration loses a smooth-extremum
order there (V6 pressure 1.714 ON vs 1.974 OFF).

### The A-02 floor is O(eps^2) and is fixed by the approved case

V5 `N=256`, `recon=MUSCL2`:

| eps | rho e_L2 | p e_L2 |
|---|---|---|
| 1e-4 | 3.050392e-8 | 3.532393e-3 |
| 1e-5 | 2.204224e-9 | 2.552492e-4 |
| ratio | 13.84 | 13.84 |

A pure scheme error is linear in the wave amplitude (ratio 10) and a pure
nonlinear reference deviation is `O(eps^2)` (ratio 100). The measured 13.84
decomposes as `e = s(eps) + f(eps^2)` with `s = 2.11e-8`, `f = 9.40e-9`:
the `O(eps^2)` floor is 31% of the N=256 error at the approved `eps=1e-4`.
That floor is the difference between the full nonlinear Euler solution and the
approved linearized-Euler reference; it does not shrink with the grid.

A-02 requires the fine pair `e_128/e_256 >= 2^1.9 = 3.732`. With
`e = s + f`, the gate config has `s_128 = 9.99e-8`, `s_256 = 2.11e-8`
(scheme ratio 4.74, order 2.24) and achieves 3.586. Reaching 3.732 needs
`s_128 >= 12.84 f = 1.21e-7`, i.e. ~21% more truncation at N=128 while keeping
the scheme order. Every approved limiter variant moves the wrong way:

- more dissipation (strict VK) lowers the scheme order to 1.81 and the rate to
  3.277 (measured 1.712);
- `K = 0.5/1/2` give 3.639/3.580/3.384 (measured 1.864/1.842/1.759);
- less dissipation / OFF gives 3.194 (measured 1.676);
- a genuinely more accurate scheme (Upwind4) drives `s -> 0`, so the rate
  collapses toward 1 (measured 1.815 then 0.895).

So A-02 at 1.9 is unreachable for MUSCL2 + VK-eps within the approved case and
grids: it would pass only if the scheme were made *less accurate* than strict
VK while keeping second order, which contradicts the criterion's stated intent
(2nd-order target) and would worsen A-03/C-03/E-01. A third-order scheme would
pass at these grids, but that is not MUSCL2 and is outside the approved scope.

### Outcome

- `S4-A-02` is structurally infeasible for the approved configuration; it is
  not fixed by any limiter design within the approved formula, `K`, grids and
  case. Thresholds, cases, grids, norms, final time and `K` were not changed.
- The best approved configuration remains OFF (`upwind_bound off`): it passes
  A-03/A-05/E-01/C-03 and fails only A-02. ON additionally fails
  A-03/A-05/E-01/C-03. Both fail A-02, so S4 stays BLOCKED per the pre-fixed
  selection rule.
- No limiter formula change was applied, because the approved section 15.2
  fixes the formula and `K=1.0`; changing either after measurement would be a
  criteria change, not an implementation improvement.
- The criteria phase is closed at this point. Work continues with
  algorithm-equivalent speed optimization of the S4 implementation, recorded in
  the section below.

## Attempt 3 — algorithm-equivalent speed optimization (2026-11-13)

After the criteria phase was closed (A-02 structurally infeasible, thresholds
untouched), the S4 implementation was optimized while keeping the discrete
algorithm bitwise identical. Equivalence is enforced by `s4-bench`, a record-only
subcommand that runs a fixed number of SSP-RK2 steps and prints an FNV-1a
checksum of the final conservative states. It is never read by the acceptance
gate and never writes `results/S4/verify.json`.

Equivalence reference (the pre-optimization build):

| case | steps | t_step median (ms) | checksum |
|---|---|---|---|
| V5_256 | 100 | 0.68470 | 2950157111968842926 |
| V6_64 | 100 | 13.56105 | 13459016950021910363 |
| V6_128 | 51 | 53.84606 | 12448917669047513782 |

After the kept changes:

| case | steps | t_step median (ms) | checksum |
|---|---|---|---|
| V5_256 | 100 | 0.34063 | 2950157111968842926 |
| V6_64 | 100 | 6.63974 | 13459016950021910363 |
| V6_128 | 51 | 27.21573 | 12448917669047513782 |

All three checksums are identical to the reference, so every kept change is
bitwise neutral. The V6_128 step went from 53.85 ms to 27.22 ms (1.98x) and the
full bench wall clock from ~12.6 s to ~6.8 s.

### Kept changes

1. `CellLimiter` precomputation (`s3_reconstruct.hpp`): `h = V^(1/3)`,
   `(K h)^3`, `eps3` and the limiter-kind validation are computed once per cell
   instead of per component per face; the ten limiter evaluations per face reuse
   them. The limiter diagnostic counters are behind `limiter_diag_enabled()`,
   which only `s4-diagnostic` turns on (RAII guard), so the gate and production
   runs compile the counters out of the hot path.
2. Face geometry caches (`s3_residual.cpp`, `s3_assembly.hpp`): unit normals
   `face_n_`, signed owner distances `d_owner_`, same-cell-image distances
   `d_same_` and periodic-image distances `d_periodic_` are built once from the
   mesh. `reconstruct_face_muscl2_pre` takes the scalar distances and the cached
   normal pointer instead of recomputing centroids and `cbrt(volume)` per face.
   The same arithmetic is applied, so the result is unchanged.
3. Fused gradient sweep (`compute_primitive_gradients`): one stencil sweep
   accumulates all five primitive gradients in the original order (stencil entry
   ascending, then the precomputed `A^T A` row product). Self-image stencil
   entries (periodic pair whose image is the cell itself) contribute `dq == 0`
   and are skipped; their geometric offsets still enter the precomputed inverse.
4. SSP-RK2 (`s3_time.cpp`): the assembler owns a residual buffer that stays valid
   until the next `assemble()` call, so both stages read it by reference instead
   of copying a per-stage vector; `u1`/`u2` are allocated once and reused, and
   the final `states.swap(u2)` replaces the copy. All components are assigned
   before use, so recycling the buffers is bitwise identical.
5. `check_finite_flux`: the message string is formatted only on failure.

### Measured and rejected (restored, not in the final tree)

Each variant reproduced all three checksums; the reason is measured cost.

| variant | result (V6_128 median) | why rejected |
|---|---|---|
| prefetch next stencil value | 30.33 ms | slower than 27.22 ms |
| cached Roe tangents (`face_t1_/t2_`) | 28.72 ms | added memory traffic outweighs saved sqrt |
| `validate_face_state` noinline split | 28.76 ms | no gain |
| `validate_face_state` always_inline | 27.22–31.0 ms | noise; no stable gain |
| `always_inline` + branch-hoisted limiter specializations | 30.98–31.35 ms | micro-bench 184→167 ns/face but full run worse (code growth / I-cache) |
| packed `prim_pack_` 5 components | 28.52 ms | extra pass over states |
| limiter bypass (diagnostic experiment) | 21.91 ms | not algorithm-equivalent; measured limiter share ~20% |
| contact-sensor bypass (experiment) | 26.84 ms | not equivalent; ~2%, within noise |
| face-validation bypass (experiment) | 25.37 ms | not equivalent; ~7% |

`gprof` on a `-pg` build put `compute_primitive_gradients` first (31–36%),
`muscl2_component_lim_pre` second (19–21%), the flux lambda third (15%),
`venkatakrishnan_limiter_eps` fourth (11–13%) and `validate_face_state` around
3–6%. The gradient sweep and the limiter are intrinsic to the approved
algorithm, so the remaining headroom without changing it is small.

No threshold, case, grid, norm, final time, limiter formula or `K` was changed;
the A-02 outcome in the section above stands.

## Attempt 3 — second optimization pass (2026-11-13, after `2bd2b22`)

Equivalence is again the `s4-bench` checksum triple
(`2950157111968842926` / `13459016950021910363` / `12448917669047513782`);
every number below was measured on this host (AMD EPYC 7402P, release build,
high background load, so treat single-run deltas under ~2% as noise).

### Kept: face-loop invariant hoisting

Baseline for this pass was the committed `2bd2b22` build (V6_128 27.27 ms).

1. The 3-argument constructor (no geometry: the S3 residual CLI) now zero-fills
   `d_owner_`, `d_same_` and `d_periodic_` instead of leaving them empty. A zero
   distance makes the MUSCL2 increment return the cell value bitwise (the same
   result as the previous explicit `0.0` argument), while the face loop loses
   three per-face emptiness tests.
2. `build_gradient_stencils` precomputes `grad_usable_` (one byte per cell), so
   the face loop tests a byte instead of two vector sizes per side.
3. The face loop and the periodic loop use local pointers
   (`face_n_`, `d_owner_`, `d_same_`, `d_periodic_`, `stencil_`) instead of
   re-reading the vector members on every iteration.

Measured: V6_128 27.27 → 26.93–27.03 ms, V6_64 6.73 → 6.60–6.69 ms, all three
checksums unchanged. Kept.

### Measured and rejected in this pass (restored, final tree differs)

| variant | V6_128 median | why rejected |
|---|---|---|
| CellLimiter cross-stage cache | 27.66–27.90 ms | slower than 27.17 ms baseline |
| unit-normal hand-off (`roe_flux_primitive_n`) | 27.83–28.06 ms | 2–3% slower despite removing 3 divisions |
| cache-line packed primitive copy (64 B) | 30.66 ms | copy pass + 1 MB working set outweigh line gain |
| component-major padded sweep `b[5][4]` | 27.32–27.41 ms | neutral-to-worse; loads dominate |
| `always_inline` on both limiter functions | 30.76 ms | code growth / I-cache |
| contiguous `GradAccEntry` stream | 28.95–28.96 ms | slower than two-vector stream |
| `-march=native -ffp-contract=off` (separate tree) | 28.73–29.15 ms | checksums identical but slower on this host |
| `-fno-math-errno -fno-trapping-math` (separate tree) | 28.93–29.28 ms | checksums identical but slower on this host |

### Considered and not done

OpenMP/thread parallelism of the gradient sweep (cells are independent, so it
would be numerically exact) was evaluated and dropped: this host already runs
unrelated work (load average ≈ 24 on 48 threads), so a threaded benchmark would
be neither comparable with the recorded series nor respectful of the other
processes; the residual face loop cannot be threaded bitwise anyway because the
per-cell accumulation order would change. The remaining hot path (least-squares
sweep and limiter) is bounded by exact-arithmetic divisions/gathers that cannot
be removed without changing rounding, i.e. without changing the algorithm.

### Attempt 3b — third optimization pass (same day)

Baseline for this pass was the committed hoist build (`e67f9b5`, V6_128 26.93 ms).
Equivalence is again the `s4-bench` checksum triple.

**Outcome: no admissible change was found in this pass; the tree is unchanged.**

The one variant that measured faster is not admissible and was reverted:

| variant | V6_128 median | ruling |
|---|---|---|
| `alignas(64)` on `s2::Primitive` (56 -> 64 B stride) | 26.81-26.91 ms (5 runs, checksums unchanged) | Reverted: it edits `programs/src/s2_flux/s2_state.hpp`, a tracked S1/S2 source, and S4-P-02 requires 0 tracked S1/S2 changes. Measured acceptance with it: S4-P-02 added to the failed list (19 pass / 6 fail). The ~0.3% gain is not worth breaking a gate. |

Measured and rejected (restored; final tree differs):

| variant | V6_128 median | why rejected |
|---|---|---|
| `fmax(0.0, phi)` removed from the VK-eps formula | checksum changed | NOT equivalent: `r` can be negative for a smooth extremum, where the numerator `r^2+2r+eta2` is negative and `phi < 0`; `fmax` clamps it to 0. Removing it changed three gate values. |
| `CellLimiter` passed by value instead of by reference | 27.13-27.21 ms | extra argument traffic/register pressure; slower |
| `alignas(64)` on `PrimitiveGradient` (120 -> 128 B) | 27.60-28.15 ms | +6.7% footprint and a wider stride beat the alignment gain |
| `-flto` (separate tree, checksums unchanged) | 39.05-39.37 ms | whole-program inlining of the large hot functions wrecked codegen |
| `__restrict__` pointer for the read-only `prim_` in the gradient sweep | 27.03-27.22 ms | the promise did not improve scheduling; slower |
| closure vectors replaced by hoisted raw pointers in the face lambda | 27.16-27.26 ms | extra live locals/register pressure beat the removed reloads |

Two further candidates were analysed in pass 3b and also left alone:

- Fusing the `stable_dt` face sweep into the residual face loop would remove one
  full face traversal, but `stable_dt` measures below the profiler sampling
  resolution (0.00 s self, and its checked conversions 0.00 s), so the saving is
  inside the noise. Not worth the API change.
- `finish_primitive` (one division for `T`, one division+sqrt for `a`) and
  `validate_face_state` cannot be trimmed without weakening the abort checks
  that S4-C-04 relies on, so they stay.

Pass 3b conclusion: the gradient sweep and the limiter are division- and
gather-bound. Every remaining equivalence-preserving candidate we could
construct either measured neutral/worse or was not admissible (it edited a
protected S1/S2 source), so no change was adopted in this pass; the committed
hoist build `e67f9b5` remains the optimized implementation.

## Current state (2026-11-13)

This is the authoritative summary of the S4 stage as it stands now. The table in
§2 is the attempt-1 record (strict VK); the numbers below supersede it, and the
per-attempt sections above keep the full history.

- Criteria: Revision 2 is approved and unchanged
  (SHA256 `fc7b920b457ac581248a35b0fafbc5115a933a993042ce8665b2e2fb2a829f5e`,
  VK-eps `K=1.0`, `h=V^(1/3)`). Thresholds, cases, grids, norms, final time and
  `K` were never edited: `S4-A-02 = 1.9`, `S4-A-03 = 1.8`.
- Implementation: the optimized MUSCL2/Roe harness is committed at `e67f9b5`
  (algorithm-equivalent, `s4-bench` checksums
  `2950157111968842926` / `13459016950021910363` / `12448917669047513782`,
  V6_128 26.94 ms/step). The later commits are documentation only.
- CTest (final tree, rebuilt): `-L s1` 14/14, `-L s2` 7/7, `-L s3` 10/10
  (220.06 s), `-L s4` 6/6 (359.52 s); every log ends with `EXIT_CODE=0`, no
  skip/pending was counted as a pass (`results/S4/ctest_s*.log`).
- Full verify: rc=0 (6m27.6 s). Gate values are identical to the pre-optimization
  run: V5 rho/pressure `p_obs_min` 1.8417356597582284 / 1.8417246394982747,
  V6 1.8392566961599788 / 1.7139734641579163, A-05 rho ratio
  12.599697917740098, E-01 0.07969515896439458, C-03 `min_rho_ratio`
  0.98166377213641776 (`results/S4/verify.json`).
- S4 acceptance: **BLOCKED**, `acceptance_ok=false`, 20 pass / 5 fail.
  Failed required IDs: `S4-C-03`, `S4-A-02`, `S4-A-03`, `S4-A-05`, `S4-E-01`
  (`results/S4/acceptance.json`, `results/S4/acceptance.log`). `S4-A-02` is
  structurally infeasible under the approved case/grids/formula/`K` (see the
  Attempt 3 limiter review above); passing it requires a criteria re-approval,
  which is a human decision and was not made.
- Status: production default stays `pending_human_decision`. S10/GPPS were not
  started. No threshold relaxation, post-measurement tuning, clipping/floor or
  silent repair was applied.
- Close (2026-11-13): the human reviewed the reported claims, including the
  structural infeasibility of `S4-A-02` under the approved case/grids/formula/
  `K`, judged them consistent, and **approved the S4 result and closed the
  stage**. The acceptance verdict remains **BLOCKED** as recorded; closing the
  stage did not convert any fail, skip or pending item into a pass, and no
  threshold, case, grid, norm, final time or `K` was edited. S5 work was **not**
  authorized by that decision. Per the stage-close push policy the local commits
  were pushed after this record; the criteria document
  `docs/s4_criteria_proposal.md` was left untouched so the frozen SHA256 still
  reproduces the gate.

Evidence artifacts live in `results/S4/` (not tracked in Git by the repository
rules): `verify.json`, `acceptance.json`, `acceptance.log`, `identity.json`,
`scalar_advection.json`, `ctest_s*.log`, `bench_after_hoist.json`,
`bench_after_alignas.json`, `diagnostic_vkeps_on_2026-11-13.json`,
`limiter_configurations.json`.
