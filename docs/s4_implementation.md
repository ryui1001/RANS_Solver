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
