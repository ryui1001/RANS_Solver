# S2 design — conservative state, EOS, zeroth-order interface flux and residual

Status: implementation design for S2. Numerical criteria are **not approved**;
see `docs/s2_criteria_proposal.md`. This document is the S2 implementation
contract, not a stage-pass claim.

## 1. Scope

In scope: dimensional conservative state, primitive state, calorically perfect
ideal-gas EOS, documented units, cell-centre (zeroth-order) interface state,
area-scaled physical and central/symmetric numerical flux, minimum cell residual
assembly, diagnostics, and unit/property tests.

Out of scope: S3 time stepping and analytic Euler verification, boundary ghost
states/wall/periodic treatment, MUSCL/gradients/limiters, viscosity, turbulence,
rotation, multizone coupling, shock capturing, entropy production, benchmark
comparison, GPPS.

## 2. EOS assumptions and applicability

The closed model is a **calorically perfect ideal gas** with constant specific
heats:

- `p = rho R T` (Blazek 026, §2.4.1, PDF p. 41, Eq. (2.26)).
- `p = (gamma - 1) (rho E - 0.5 rho (u^2 + v^2 + w^2))`
  (Blazek 026, §2.4.1, PDF p. 41, Eq. (2.29); rearrangement as in the source).
- `T = p / (rho R)`, `a = sqrt(gamma p / rho)`.
- `gamma = cp/cv > 1` and `R = cp - cv > 0`, both finite and caller-supplied.
- Defaults `gamma = 1.4`, `R = 287.05 J/(kg K)` are dry-air examples, not
  universal constants. Tests and callers must supply gas data explicitly.

Applicability: gases at conditions where constant `cp`/`cv`, ideal-mixture
behaviour and no real-gas correction are acceptable. Not applicable to
combustion, high-temperature vibrational excitation, dense gases or liquids.
The implementation does not switch EOS models; a different EOS is a scope
change.

`rho E` is total energy per volume (internal + kinetic), not internal energy or
total enthalpy. S2 uses dimensional SI values: m, kg/m^3, m/s, Pa, J/m^3, m^2;
area-scaled fluxes are kg/s, N, W. No non-dimensionalisation is performed.

## 3. State contract

```text
Conservative U = [rho, rho u, rho v, rho w, rho E]   (per volume)
Primitive    W = [rho, u, v, w, p]
```

`primitive_to_conservative` validates the gas, finiteness of `rho,u,v,w,p`,
`rho > 0`, `p > 0`, then sets `rho E = p/((gamma-1) rho) + 0.5 |u|^2` times
`rho`. `conservative_to_primitive` validates the gas and all five conservative
components, `rho > 0`, computes velocities, then `p`; `p <= 0` is rejected.
Both directions use the same formulas, so round-trip drift is only floating
rounding.

Very small positive density or pressure is accepted. Zero, negative, NaN and
Inf are rejected with `S2Error` and recorded in `Diagnostics`. No floor, clamp
or repair is applied. On failure the output object is not populated with a
substitute state.

## 4. Face geometry

`FaceGeometry`:

```cpp
struct FaceGeometry { long long owner, neighbour; double s[3]; double area; };
```

- Owner = lower flat cell index (S1 census insertion order), neighbour = higher.
  Boundary face: `neighbour = -1`.
- `s` is the owner-outward area vector; neighbour outward is `-s`.
- `area = ||s||`; S2 requires `area > 0` and finite.
- Face vectors are recomputed from the documented S1 volume-cell loops
  (`HEXA_8`: `[0 4 7 3] [0 1 5 4] [1 2 6 5] [2 3 7 6] [0 3 2 1] [4 5 6 7]`,
  `TETRA_4`: `[1 2 3] [0 3 2] [0 1 3] [0 2 1]`) with compensated accumulation,
  anchored at the same canonical vertex as S1. S1 source is not modified.
- S2 lists boundary faces but does not evaluate their flux. No ghost state,
  wall, periodic or far-field condition is invented in S2.

## 5. Flux

Physical flux through a face with area vector `s`, unit normal `n = s/area`:

```text
mass:      rho (u·s)
momentum:  rho u_i (u·s) + p s_i          i = x,y,z
energy:    (rho E + p) (u·s)
```

Using `s` directly makes the flux area-scaled and avoids an area round-trip.
Central/symmetric numerical flux:

```text
F_f = 0.5 (F(U_L, s) + F(U_R, s))
```

where `L = owner`, `R = neighbour`, and `s` is owner-outward for both. Residual
assembly is `R_owner += F_f`, `R_neighbour -= F_f`; no volume division and no
time integration.

Flux-choice evidence and limits:

- Central average is parameter-free, exactly consistent for a uniform state and
  gives exact pairwise cancellation. It introduces no unapproved dissipation.
- Blazek (026), §3.1.5, PDF pp. 64–65: central schemes cannot suppress
  odd-even decoupling and need artificial dissipation for stabilisation.
  Therefore S2 claims no stability, positivity or shock-capturing property.
- Skew-symmetric split forms and Rusanov/Roe (Roe 016) are S3+ candidates.
  Adding dissipation in S2 would change the residual and the criteria scope.

## 6. Conservation bookkeeping

For an interior face, owner `+F` and neighbour `-F` cancel exactly as a pair.
The global sum over all cell residuals cancels face-by-face, but floating
addition order leaves a residual bounded by rounding. S2 reports the normalised
global residual; it does not claim bitwise zero after summation and does not
compare it to a formal criterion in this phase. Closed-domain tests use only
synthetic interior faces; no boundary flux is assumed.

## 7. Diagnostics

`S2Error` codes: `InvalidGas`, `NonFiniteState`, `NonPositiveDensity`,
`NonPositivePressure`, `FaceGeometry`, `NonManifoldFace`, `IndexOutOfRange`,
`CountMismatch`. Each error carries a located detail (cell/face/component).
`Diagnostics` counts invalid gas, non-finite state, non-positive density,
non-positive pressure and bad face geometry, and stores the first location.

`assemble_residual` validates all cell states, counts all invalid states, then
throws for the first invalid state with its cell index. It never clips.

## 8. Public API

```cpp
namespace s2 {
struct IdealGas { double gamma = 1.4, R = 287.05; };
struct Conservative { double rho, rho_u, rho_v, rho_w, rho_E; };
struct Primitive { double rho, u, v, w, p, T, a; };
struct FaceGeometry { long long owner, neighbour; double s[3]; double area; };
struct Flux { double mass, mx, my, mz, energy; };
struct MeshView { long long n_cells; std::vector<FaceGeometry> faces;
                  long long interior_faces, boundary_faces; };
void primitive_to_conservative(const Primitive&, const IdealGas&,
                               Conservative&, Diagnostics&);
void conservative_to_primitive(const Conservative&, const IdealGas&,
                               Primitive&, Diagnostics&);
Flux physical_flux(const Conservative&, const double s[3], const IdealGas&,
                   Diagnostics&);
Flux central_flux(const Conservative& L, const Conservative& R,
                  const FaceGeometry&, const IdealGas&, Diagnostics&);
void build_mesh_view(const s1::MeshModel&, MeshView&, Diagnostics&);
std::vector<Flux> assemble_residual(const MeshView&,
                                    const std::vector<Conservative>&,
                                    const IdealGas&, Diagnostics&);
}
```

## 9. Known limitations

1. Central flux is non-dissipative; no stability, positivity or shock-capturing
   guarantee. S3 must select and verify a time-marching flux.
2. Constant `gamma`/`R` ideal gas only; no real-gas or variable specific heats.
3. Boundary faces are listed but unfluxed; a closed physical domain is not
   modelled until S3/S5 boundary treatment.
4. Residual is undivided by volume; this is intentional for S2 and is not a
   time-derivative.
5. S2 reuses the S1 internal `LightCensus`; an S1 internal refactor would need
   an adapter update.
6. S2 test tolerances are proposed values pending human criteria approval.

## 10. References

- Blazek, J., *Computational Fluid Dynamics: Principles and Applications*,
  item 026 in `/reference/literature` (catalogue year 2001; PDF metadata 2004):
  §2.4.1, PDF p. 41, Eqs. (2.26)–(2.29); §3.1.5, PDF pp. 64–65.
- Lee (UCSC AMS 260 lecture notes), item 008: discrete conservation form,
  PDF p. 114, Eqs. (7.11)–(7.14).
- Roe, P. L. (1981), item 016: approximate Riemann solvers, used only as a
  future S3 comparison reference; not implemented in S2.
