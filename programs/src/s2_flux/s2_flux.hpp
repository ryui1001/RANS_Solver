#pragma once
// S2 area-scaled physical/central flux and minimum residual assembly.
// Contract: docs/s2_design.md §4-§6.
#include <vector>

#include "s2_mesh_view.hpp"
#include "s2_state.hpp"

namespace s2 {

struct Flux {
  double mass = 0.0;    // kg/s
  double mx = 0.0;      // N
  double my = 0.0;
  double mz = 0.0;
  double energy = 0.0;  // W
};

// Area-scaled physical flux with owner-outward area vector s. Validates the
// state and s; throws S2Error instead of clipping.
Flux physical_flux(const Conservative& u, const double s[3],
                   const IdealGas& gas, Diagnostics& diag);

// Central/symmetric two-point flux 0.5*(F(L,s)+F(R,s)) for an interior face.
// Boundary faces (neighbour < 0) are rejected: S2 does not invent ghost states.
Flux central_flux(const Conservative& left, const Conservative& right,
                  const FaceGeometry& face, const IdealGas& gas,
                  Diagnostics& diag);

// Owner += F, neighbour -= F.
void add_face_residual(const FaceGeometry& face, const Flux& f,
                       std::vector<Flux>& residual);

// Validates all cell states (counting every invalid state, then throwing for
// the first), then fluxes every interior face. Boundary faces are skipped.
std::vector<Flux> assemble_residual(const MeshView& view,
                                    const std::vector<Conservative>& states,
                                    const IdealGas& gas, Diagnostics& diag);

Flux sum_flux(const std::vector<Flux>& residual);
double flux_l1(const Flux& f);

}  // namespace s2
