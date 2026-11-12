#pragma once
// Internal residual assembler with a reusable, mesh-level stencil plan.
//
// The mesh geometry, boundary tables and reconstruction stencils depend only on
// the MeshView and BcPlan, so they are built once and reused for every stage of
// an explicit time step. Cell validation and primitive states are still
// recomputed per call. Numerically identical to the public assemble_residual.
#include <array>
#include <vector>

#include "s3_euler.hpp"
#include "s3_reconstruct.hpp"

namespace s3::detail {

// PrimitiveGradient is defined in s3_reconstruct.hpp (included above); the
// assembler stores one per cell for MUSCL2.

struct FaceStencil {
  long long o1 = -1;  // first cell behind the owner face (along -normal)
  long long o2 = -1;  // second cell behind the owner face
  long long n1 = -1;  // first cell beyond the neighbour face (along +normal)
  long long n2 = -1;  // second cell beyond the neighbour face
  bool usable() const { return o1 >= 0 && o2 >= 0 && n1 >= 0 && n2 >= 0; }
};

class ResidualAssembler {
 public:
  ResidualAssembler(const s2::MeshView& view, const BcPlan& bc,
                    const s2::IdealGas& gas);
  // Geometry-aware construction for MUSCL2. FirstOrder/Upwind4 remain identical
  // to the three-argument constructor.
  ResidualAssembler(const s2::MeshView& view, const BcPlan& bc,
                    const s2::IdealGas& gas, const CellGeometry& geom);

  // Returns a reference to an internally owned buffer, valid until the next
  // call. `states_valid` means the caller already validated every state; the
  // assembler still recomputes primitive states.
  const std::vector<s2::Flux>& assemble(
      const std::vector<s2::Conservative>& states, FluxScheme scheme,
      const FluxParams& params, s2::Diagnostics& diag, bool states_valid);

  // CFL step size with the cached face normals/ordinals and reused cell
  // buffers. Same arithmetic and face order as the public stable_dt, so the
  // dt sequence is unchanged; this only removes the per-step allocations and
  // the repeated boundary-ordinal scan.
  double stable_dt(const std::vector<s2::Conservative>& states,
                   const CellGeometry& geom, double cfl,
                   s2::Diagnostics& diag);

 private:
  void validate_geometry();
  void validate_periodic();
  void build_stencils();
  void build_gradient_stencils();
  void build_face_distances();
  void compute_primitive_gradients(const FluxParams& params);
  void cache_face_normals();
  bool scan_contact(const std::vector<s2::Conservative>& states);  // initial only

  const s2::MeshView& view_;
  const BcPlan& bc_;
  const s2::IdealGas& gas_;
  const CellGeometry* geom_ = nullptr;
  std::vector<long long> ord_;
  std::vector<char> consumed_;
  std::vector<long long> periodic_partner_;  // per face, -1 unless periodic
  std::vector<FaceStencil> stencil_;
  std::vector<std::vector<StencilAdj>> adj_;
  std::vector<s2::Primitive> prim_;
  std::vector<s2::Flux> residual_;
  std::vector<GradientStencil> grad_stencil_;  // per cell, built once
  std::vector<unsigned char> grad_usable_;     // stencil.usable() as a byte
  std::vector<PrimitiveGradient> prim_grad_;   // recomputed per stage
  std::vector<double> face_n_;    // flat unit normals, 3 per face
  std::vector<double> speed_sum_;  // per-cell sum(area * spectral radius)
  // MUSCL2 caches (built once, only used when recon == MUSCL2):
  std::vector<double> h_cell_;          // cbrt(V) per cell
  std::vector<CellLimiter> cell_lim_;   // validated per-cell limiter data
  std::vector<double> d_owner_;         // (face_c - cell_c(owner)) . n
  std::vector<double> d_same_;          // (face_c - cell_c(neighbour)) . n
  std::vector<double> d_periodic_;      // periodic neighbour distance
  bool face_distances_built_ = false;
  // Evaluated once from the initial state; never re-scanned from later stages.
  bool initial_contact_mode_ = false;
  bool initial_contact_scanned_ = false;
  // Gradient stencils are built lazily on the first MUSCL2 assembly so
  // FirstOrder/Upwind4 runs (including S3) pay no extra setup cost.
  bool gradient_stencils_built_ = false;
};

}  // namespace s3::detail
