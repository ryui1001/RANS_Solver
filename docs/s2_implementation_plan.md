# S2 implementation plan — conservative state, EOS, zeroth-order interface flux, residual

Status: working plan for S2 (implementation authorized by the 2026-11-10 human
instruction). This replaces the stale pre-implementation plan. Numerical
acceptance remains **pending** and is recorded separately in
`docs/s2_criteria_proposal.md`; no value here is an approved criterion.

## 1. Scope and authority

- Authoritative scope: `docs/roadmap.md` §S2 (reconstructed from
  `openspec/changes/autonomous-loop-core/specs/stage-roadmap/spec.md` and the
  historical `stages.toml` title/dependency data).
- Dependency S1 is complete and is used read-only. S1 source, S1 tests and the
  approved `programs/tests/criteria/mesh_io.toml` are not modified.
- In scope: dimensional conservative state, calorically perfect ideal-gas EOS,
  documented units, cell-centred (zeroth-order) interface state, interface
  physical and central/symmetric numerical flux, minimum cell residual assembly,
  conservation/consistency diagnostics, and meaningful unit/property tests.
- Out of scope (stop before S3): time stepping, steady iteration, boundary
  ghost states/wall/periodic/implicit BC treatment, MUSCL/limiters/gradients,
  viscosity, turbulence, rotation, multizone coupling, shock capturing,
  entropy-production verification, parallelisation, benchmarks, GPPS.

## 2. Researched decisions

### 2.1 EOS: calorically perfect ideal gas, constant gamma and R

Decision: `p = rho R T`, `p = (gamma - 1) (rho E - 0.5 rho |u|^2)`,
`T = p / (rho R)`, `a = sqrt(gamma p / rho)` with constant `gamma = cp/cv > 1` and
constant `R = cp - cv > 0`. Defaults are dry-air engineering values
`gamma = 1.4`, `R = 287.05 J/(kg K)`, supplied explicitly by the caller; they are
defaults for tests/examples, not approved physical constants for every case.

Evidence: Blazek (026), §2.4.1 "Formulation for a Perfect Gas", PDF p. 41,
Eqs. (2.26)–(2.29), gives `p = rho R T` and the conservative-variable form
`p = (gamma-1)[rho E - rho(u^2+v^2+w^2)/2]` for a calorically perfect gas.
The roadmap asks for the EOS assumption to be fixed and its applicability
documented; this is the explicit assumption (constant specific heats, ideal
mixture, no real-gas/compressibility-factor correction, no vibrational
excitation). Validity is limited to gases where those assumptions hold, and the
implementation does not silently switch models. If a case needs another EOS,
that is a scope change, not an internal option.

### 2.2 Units and non-dimensionalisation

S2 is dimensional SI throughout: length m, density kg/m^3, velocity m/s,
pressure Pa, `rho E` J/m^3, area m^2, area-scaled flux kg/s, N, W. S1 fixture
geometries are algebraic unit-scale shapes; S2 does not claim they represent a
physical experiment. No non-dimensionalisation is performed in S2.

### 2.3 Flux family: central/symmetric two-point flux selected, with documented limits

Candidates compared:

1. **Central/symmetric average** `F_f = 0.5 (F(U_L, n) + F(U_R, n))`, same
   owner-outward normal. It is the unique parameter-free two-point symmetric
   average, is exactly consistent for a uniform state, and gives exact
   face-pair cancellation in the residual. It introduces no unapproved
   dissipation or wave-speed model.
2. **Skew-symmetric/split forms**: they can preserve discrete kinetic energy in
   special settings, but compressible Euler split forms need additional
   entropy/energy decisions, are not a single uniquely defined zeroth-order
   flux, and would expand S2 without a criterion to judge them.
3. **Rusanov / local Lax–Friedrichs**: zeroth-order and symmetric but adds a
   dissipation term scaled by the maximum characteristic speed. The roadmap
   leaves numerical dissipation undecided; adding it in S2 would silently
   change the residual and cannot be validated for stability without S3 time
   stepping.

Decision: implement and use the central/symmetric flux for the S2 residual.
The choice is justified by exact conservation/symmetry/uniform-flow consistency
and by avoiding an unapproved free parameter—not merely by the stage title.

Documented limit: Blazek (026), §3.1.5 "Central versus Upwind Schemes", PDF
pp. 64–65, states that central schemes cannot suppress odd-even decoupling and
require artificial dissipation for stabilisation. Therefore S2 makes **no**
stability, positivity or shock-capturing claim. Rusanov and upwind/Roe-type
fluxes (Roe 016) are S3+ comparison candidates; adopting one is a scope and
criteria change for S3.

### 2.4 Interface state and residual

- Interface states are cell-centre values used directly (zeroth-order); no
  reconstruction, gradient or limiter.
- Owner is the lower flat cell index; neighbour is higher (S1 census inserts the
  first two owners in flat-cell order). Boundary faces have `neighbour = -1`
  and are listed but not fluxed; no ghost state is invented in S2.
- `s` is the owner-outward area vector, `area = ||s||`. All flux components are
  area-scaled: mass `rho (u·s)`, momentum `rho u_i (u·s) + p s_i`, energy
  `(rho E + p)(u·s)`. Using `s` directly avoids dividing/re-multiplying by area.
- Residual `R_c = sum_f sign_cf F_f`: owner `+F_f`, neighbour `-F_f`. S2 does
  not divide by cell volume and does not time-integrate.

## 3. Minimal C++ layout

Add only `programs/src/s2_flux/` and S2 tests; keep S1 untouched.

- `s2_state.hpp/.cpp`: `IdealGas`, `Conservative`, `Primitive`, `S2Error`,
  `Diagnostics`, EOS conversions and diagnostics.
- `s2_flux.hpp/.cpp`: `FaceGeometry`, `Flux`, physical flux, central flux,
  residual assembly.
- `s2_mesh_view.hpp/.cpp`: read-only adapter from `s1::MeshModel` to internal
  faces. It reuses S1's internal `LightCensus` (declared in
  `s1_geom_internal.hpp`) without changing S1. Face area vectors are recomputed
  from the documented S1 loops with compensated accumulation; counts and areas
  are cross-checked against S1 geometry in tests.
- `programs/tests/unit/s2_*`: small CTest binaries linked directly to `s2_flux`.
  A Python acceptance framework is not added in S2.
- `programs/CMakeLists.txt`: `s2_flux` static library plus `-L s2` tests only.

## 4. Test plan

Order: pure state/EOS algebra (no mesh) → single synthetic face flux →
S1 fixture mesh view → residual/conservation. Each test is independently
localised and executable through CTest.

1. **EOS/state** (`s2_state_tests`): exact algebraic round-trip against
   hand-computed conservative states; `p`, `T`, `a` formulas; defaults
   `gamma=1.4`, `R=287.05`; rejection of `gamma <= 1`, `R <= 0`, non-finite gas;
   rejection of non-positive/non-finite density and pressure; acceptance of
   tiny positive values; no clipping or repair; diagnostics counters.
2. **Flux** (`s2_flux_tests`): quiescent uniform flow gives exactly zero mass and
   energy flux and momentum exactly `p s_i`; uniform moving flow central flux
   equals physical flux; L/R swap equality; normal reversal negates every
   component; power-of-two area scaling; owner/neighbour single-face residual
   is exactly `a + (-a)`; invalid geometry rejected.
3. **Mesh view** (`s2_mesh_view_tests`): load S1-generated `interior_pair_hexes`,
   `interior_pair_tets`, `unit_cube`; require exact S1 census counts
   (hex pair: 2 cells, 1 interior, 10 boundary; tet pair: 2 cells, 1 interior,
   6 boundary; cube: 1 cell, 0 interior, 6 boundary), owner < neighbour,
   positive finite areas, and closed-surface `sum s ≈ 0` for boundary faces.
4. **Residual/conservation** (`s2_residual_tests`): synthetic ring of interior
   faces, uniform state gives exactly zero residual; non-uniform state gives
   globally cancelling residual within a floating tolerance normalised by total
   absolute flux; per-face owner/neighbour cancellation is exact; invalid state
   is reported with a cell index and is never clipped.

Tolerances in tests are proposed engineering values, recorded in
`docs/s2_criteria_proposal.md`; they are not approved criteria.

## 5. Verification commands

```sh
cmake -S programs -B build/s2 -G Ninja \
  -DCGNS_DIR=/reference/cgns-build -DCGNS_SRC_DIR=/reference/cgns-src
cmake --build build/s2 -j4
ctest --test-dir build/s2 --output-on-failure --no-tests=error
```

S1 regression is exercised by the same CTest suite (S1 fixture/CLI tests are
kept). The large S1 TMR acceptance meshes are intentionally not run.

## 6. Criteria proposal (not approved)

Draft metrics and tolerances, with rationale, are in
`docs/s2_criteria_proposal.md`. They remain `pending_human_approval`; executed
tests show implementation behaviour, not formal numerical acceptance. S2 is not
PASS, and S3 is not started.
