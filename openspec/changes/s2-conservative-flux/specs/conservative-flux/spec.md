# S2 conservative state and flux specification

## Requirements

### R-S2-1 State and EOS

The library SHALL provide dimensional conservative
`U = [rho, rho u, rho v, rho w, rho E]` and primitive `[rho, u, v, w, p]`
states with a calorically perfect ideal-gas EOS using caller-supplied constant
`gamma > 1` and `R > 0`. Conversions SHALL use the same formulas in both
directions. The EOS SHALL report pressure, temperature and sound speed.

#### Scenario: valid round-trip
- Given a finite gas and a primitive state with `rho > 0`, `p > 0`
- When converted to conservative and back
- Then density and velocity are unchanged and pressure is recovered within the
  proposed tolerance; no clipping occurs.

#### Scenario: invalid state
- Given non-finite, non-positive density or non-positive pressure
- When a conversion is requested
- Then an `S2Error` with a located code is raised and no repaired state is
  returned.

### R-S2-2 Interface flux

The library SHALL compute an area-scaled physical flux from a conservative
state and an owner-outward area vector, and a central/symmetric numerical flux
from the two adjacent cell states. The face SHALL expose owner, neighbour,
owner-outward area vector and area.

#### Scenario: quiescent uniform flow
- Given identical cell states with zero velocity
- Then mass and energy flux are exactly zero and momentum flux is exactly
  `p s_i`.

#### Scenario: symmetry and reversal
- Given swapped left/right states
- Then the central flux is unchanged.
- Given the reversed area vector
- Then every physical-flux component is negated.

### R-S2-3 Residual and conservation

The library SHALL assemble cell residuals by adding the face flux to the owner
and subtracting it from the neighbour. Boundary faces (`neighbour = -1`) SHALL
be listed but SHALL NOT be fluxed. S2 SHALL NOT divide by volume or advance time.

#### Scenario: paired cancellation
- Given one interior face
- Then the owner and neighbour residual contributions sum exactly to zero.

#### Scenario: closed domain
- Given a closed synthetic ring of interior faces and arbitrary finite states
- Then the global residual sum is zero within the proposed floating tolerance
  normalised by total absolute flux.

### R-S2-4 S1 mesh adapter

The adapter SHALL build faces from `s1::MeshModel` without modifying S1, SHALL
use the lower flat cell as owner, SHALL reject non-manifold faces and invalid
areas, and SHALL match S1 census counts on the small S1 fixtures.

### R-S2-5 Diagnostics and limitations

Failures SHALL be structured and located; diagnostics SHALL count invalid gas,
non-finite states, non-positive density/pressure and bad face geometry. S2 makes
no stability, positivity or shock-capturing claim for the non-dissipative
central flux. Numerical criteria remain draft until human approval.
