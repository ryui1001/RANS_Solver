# S3 main-flux selection record

Status: **blocked** — both Rusanov and Roe are ineligible under the approved
criteria. No main flux is selected; no production default is set or implied.
The production-default decision remains with the human (S3-S-06).

- Stage: S3-IMPLEMENT, run date 2026-11-10.
- Approved criteria: `docs/s3_criteria_proposal.md`,
  SHA256 `f50328d75f731e41d1844810eadcef6e3218b7cfde0187924a5450555a4ddf57`.
- Approved plan: `docs/s3_implementation_plan.md`,
  SHA256 `33c201c9804736efdb07357bc0cc5c3cf5bc8dc28376d8a97f7db5db14da3ebf`.
- Criteria TOML unchanged (`status = "draft"`), SHA256
  `1868e07019fa7e25d5e1a7be25646f4202b44f062a4fbb2f8550c00ee06b42b7`.
- Measurement data: `results/S3/verify.json`, `results/S3/identity.json`.
- Gate output: `results/S3/acceptance.json`,
  `results/S3/implementation_result.json`.
- Build/CTest logs: `results/S3/{configure,build,ctest_s1,ctest_s2,ctest_s3}.log`.

## 1. Build, parameters and hardware

- Release build in `/tmp/opencode/s3-final`, CMake 4.4.4, Ninja, g++ 15.2.0,
  `-j4`, CGNS reused from `/reference/cgns-build` and `/reference/cgns-src`.
- Host: AMD EPYC 7402P, 48 visible threads, 129.5 GB RAM. Cost numbers are
  single-thread medians on this host and are not portable.
- Fixed parameters (plan §9 / criteria §1.5): `gamma = 1.4`, `R = 287.05`,
  `CFL = 0.5`, SSP-RK2, Roe `entropy_fix_coeff = 0.1` (acoustic only),
  Rusanov `speed_safety = 1.0`. No case-specific tuning.
- No aborts in any base or stress case; no clipping; no hidden default scheme.
  Central is diagnostic only and excluded from every eligibility/selection rule.

## 2. S3-S-01 eligibility (per-flux mandatory criteria)

The gate evaluates every required ID in `/policy/s3-required.json` and attributes
per-flux results to each scheme. A flux is eligible only if **all** mandatory IDs
pass for it.

| Flux | Eligible | Failed mandatory IDs |
| --- | --- | --- |
| Rusanov | **no** | `S3-C-02`, `S3-C-03`, `S3-A-01`, `S3-A-03`, `S3-A-05`, `S3-E-01` |
| Roe | **no** | `S3-C-06`, `S3-A-03`, `S3-A-05`, `S3-E-01` |
| Central | excluded | diagnostic baseline only |

Key measurements:

- `S3-A-01` V4 density L1: Rusanov `p_obs_min = 0.3938` (<0.7); Roe `0.9354`
  (Roe passes this criterion).
- `S3-A-03` V6 density/pressure L2: Rusanov `0.0339 / −0.0033`, Roe
  `0.0879 / 0.0565` (gate 0.6; both fail).
- `S3-A-05` V6 refinement ratios: Rusanov density `1.0238` (ratio 1) and
  pressure `0.9977` (non-monotone); Roe pressure `1.0399` (ratio 1) — all below
  the 1.05 gate. V4/V5 ratios pass.
- `S3-E-01` V6 entropy drift: Rusanov `0.01514 → 0.02636 → 0.04607`
  (increasing), Roe `0.07320 → 0.08733 → 0.09605` (>5% and increasing).
- `S3-C-02` V2 contact drift: Rusanov `2.0` cells (>1), Roe `0.0`.
- `S3-C-03` V3 contact drift: Rusanov `2.4` cells (>1), Roe `0.4`.
- `S3-C-06` V6 vortex center drift: Roe `1.0296` cells (>1), Rusanov `0.5099`.

Both fluxes are ineligible. Criteria §8 and §10 then require: S3 does not pass,
no main flux is selected, stop and escalate. No criterion was relaxed.

## 3. S3-S-02 accuracy comparison (paired, finest common grid)

Errors are from the same N/T/BC/dt/norm. A ratio `e_other/e_best ≥ 1.2` is a
material difference (criteria §8); otherwise the metric is a tie.

| Metric | Rusanov | Roe | ratio other/best | material | best |
| --- | --- | --- | --- | --- | --- |
| V4 density L1 | 0.068024 | 0.007050 | 9.648 | yes | Roe |
| V5 density L2 | 4.59144e-6 | 4.59131e-6 | 1.00003 | no | tie |
| V5 pressure L2 | 0.531689 | 0.531674 | 1.00003 | no | tie |
| V6 density L2 | 0.072612 | 0.056157 | 1.2930 | yes | Roe |
| V6 pressure L2 | 8441.53 | 7128.01 | 1.1841 | no | tie |

S3-S-02 result: **Roe is the accuracy winner** on the material metrics (V4
density and V6 density; no material metric favors Rusanov). This is a measured
comparison only; it cannot promote Roe because S3-S-01 eligibility fails.

## 4. S3-S-03 robustness comparison

Stress set from the approved plan: V6 `beta = 6`, base cases at `CFL = 0.9`
(V2 contact), and a low-density smooth acoustic case. Robust requires no abort
and `min rho/rho0 ≥ 0.05`, `min p/p0 ≥ 0.05`.

| Stress case | Rusanov abort / min rho / min p | Roe abort / min rho / min p |
| --- | --- | --- |
| V6 beta=6 | no / 0.9721 / 0.9806 | no / 0.9018 / 0.9643 |
| V2 CFL=0.9 | no / 0.3212 / 1.0000 | no / 0.1250 / 1.0000 |
| V5 low density | no / 0.99995 / 0.99993 | no / 0.99995 / 0.99993 |
| max stable CFL swept | 1.0 (no abort) | 1.0 (no abort) |

S3-S-03 result: **tie** (both robust). The CFL sweep is a diagnostic observation
on the approved cases, not a stability or positivity proof.

## 5. S3-S-04 cost comparison

Same case (V6), grid (N=64), fixed dt/stages, single thread, median of five
repetitions, same 12 288 flux faces per step.

| Flux | `t_step_median` (s) | relative to cheaper |
| --- | --- | --- |
| Rusanov | 0.0082868 | 1.000 |
| Roe | 0.0096218 | 1.161 |

S3-S-04 result: Rusanov is cheaper, but `r_cost = 1.161 < 1.3`, so the cost
difference is **not material** and is a tie under the approved rule. Cost was not
used to break accuracy or robustness.

## 6. S3-S-05 parsimony

Not applicable: the accuracy/robustness/cost tie path is not reached because the
mandatory eligibility gate fails. No parsimony candidate is proposed.

## 7. S3-S-06 selection record and production-default boundary

- Selection record: this document.
- `main_flux_candidate`: **null** (blocked; both fluxes ineligible).
- `production_default`: **`pending_human_decision`**.
- `production_default_approved`: false.
- No scheme is set as a default; callers must name `Rusanov`, `Roe` or the
  diagnostic `Central` explicitly. No hidden default exists in the API.

## 8. S3-S-07 failure/tradeoff branch applied

The applied branch is `blocked_both_ineligible`:

- Rusanov ineligible: `S3-C-02`, `S3-C-03`, `S3-A-01`, `S3-A-03`, `S3-A-05`,
  `S3-E-01`.
- Roe ineligible: `S3-C-06`, `S3-A-03`, `S3-A-05`, `S3-E-01`.
- Because both fail mandatory criteria, S3 does not pass; no main flux is
  chosen; the outcome is escalated to the human. The accuracy winner (Roe)
  and cheaper flux (Rusanov) are recorded but **not** selected.

## 9. Root-cause evidence for the blocked outcome

- The approved criteria were not fitted to measurements and were not modified.
- V4 Rusanov L1 errors match the analytic first-order diffusion
  `(1 − exp(−νk²T))·L1_init` with `ν = 0.5(|u|+a)dx` at `N = 32/64/128`
  (`0.13968/0.10631/0.06802` measured vs `0.1401/0.1062/0.0679` predicted).
  Most of the pulse is already damped, so the error saturates and `p_obs → 0.39`.
- V6 is a compact strong vortex (exact core `rho_min = 0.6058`,
  `p_min = 37 700 Pa`, peak swirl ≈229 m/s) on a 10 m domain. At N=128 the
  numerical core is almost dissipated (`rho_min = 1.166` Rusanov / `1.060` Roe;
  `p_min = 98 877 / 90 689 Pa`), so the L2 error is nearly grid independent and
  cannot show order 0.6. Acoustic dissipation over `T = 0.1 s` is of the same
  order as the ≈1 m core. The approved `T = 0.1 s` is about 340× the standard
  nondimensional vortex time `0.1·L0/a0 ≈ 2.94e-4 s` (`a0 = 340.3 m/s`), which
  is why the first-order diffusion length (`1.7–4.3 m` at N=32/64/128) exceeds
  `L0 = 1 m`; this is an approved case-parameter choice, not a coding bug.
- V2/V3 contact drift follows from the local maximum sound speed across the
  density ratio 8 (`a_L = 340` vs `a_R = 963 m/s`); the low-density side sets a
  larger `s`, shifting the diffusing 50%-crossing by 2.0/2.4 cells at N=256.
  The `max|Δρ|` face alternative is corrupted by the second contact implied by
  periodicity (the field is discontinuous at the wrap), so only the 50%-crossing
  definition is meaningful. This is the approved local Rusanov formula, not an
  accounting bug.
- V6 entropy drift increases as the finer grid resolves more of the strong
  isentropic perturbation; it does not satisfy the non-increasing requirement,
  and Roe's absolute drift exceeds 5%.
- S3-C-06 for Roe is a measurement-definition borderline: at N=128 the
  density-argmin cell is exactly one cell from the exact discrete argmin
  (`1.0 cell`) but `1.0296 cells` from the analytic translated center. The 3%
  excess is discrete-argmin ambiguity in a shallow diffused core
  (`rho_min = 1.060` vs background `1.225`), not a flux failure.

Machine-readable root-cause evidence: `results/S3/root_cause.json`.

No threshold, case parameter, grid, final time or scheme formula was changed to
make these pass. A second-order reconstruction would be S4 scope and is not
authorized here.

## 10. Recommendation to the human

The measured evidence supports escalation, not automatic selection:

1. Accept the blocked outcome and keep S3 unaccepted, or
2. Re-approve the criteria/case parameters (for example, finer V4/V6 grids,
   shorter V6 final time, or V6 domain/core consistent with the diffusion
   length), then rerun the full comparison, or
3. Authorize a scope change (for example, S4 reconstruction) before claiming
   the accuracy thresholds.

Until the human decides, the production default stays pending and S3 supplies no
default flux.
