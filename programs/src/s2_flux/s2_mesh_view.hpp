#pragma once
// S2 read-only mesh adapter: s1::MeshModel -> owner-outward interior/boundary
// faces. S1 source is not modified; only its internal LightCensus is reused.
#include <vector>

#include "s1_mesh.hpp"
#include "s2_state.hpp"

namespace s2 {

struct FaceGeometry {
  long long owner = -1;      // lower flat cell index
  long long neighbour = -1;  // -1 for a boundary face
  double s[3] = {0.0, 0.0, 0.0};  // owner-outward area vector
  double area = 0.0;              // ||s||
};

struct MeshView {
  long long n_cells = 0;
  std::vector<FaceGeometry> faces;
  long long interior_faces = 0;
  long long boundary_faces = 0;
};

// Builds the face view with compensated owner-loop area vectors. Throws S2Error
// for non-manifold faces, non-positive/non-finite areas and invalid indices.
// Boundary faces are included with neighbour = -1; S2 never fluxes them.
void build_mesh_view(const s1::MeshModel& mesh, MeshView& out, Diagnostics& diag);

}  // namespace s2
