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
