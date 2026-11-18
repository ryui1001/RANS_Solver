#pragma once
// S5 compressible Navier-Stokes verification module (additive).
//
// Contract: docs/s5_criteria_proposal.md Revision 2, approved by the human in
// chat 2026-11-13 ("S5 criteria を承認します。S5 本番実装を行ってください。").
// The approved proposal bytes are frozen; this module adds new source files and
// does not change S1-S4 source, public API or tests.
//
// Scope: constant-property (calorically perfect) Newtonian gas, Stokes
// hypothesis lambda = -2/3 mu, Fourier law q = -kappa grad T. Explicit SSP-RK2
// with acoustic and diffusion step limits. No clipping, flooring or silent
// repair: invalid property/state/BC input throws S5Error or aborts a step
// without substituting the state.
#include <array>
#include <exception>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "s2_flux.hpp"
#include "s2_mesh_view.hpp"
#include "s2_state.hpp"
#include "s3_assembly.hpp"
#include "s3_euler.hpp"
#include "s5_geometry_cache.hpp"

namespace s5 {

enum class ErrCode {
  InvalidGas,
  InvalidParameter,
  InvalidMesh,
  CountMismatch,
  UnsupportedBc,
  NonFiniteState,
  NonPositiveState,
  StepAbort,
  InvalidCase,
};

struct S5Error : std::runtime_error {
  ErrCode code;
  std::string context;
  S5Error(ErrCode c, std::string msg, std::string ctx = "")
      : std::runtime_error(std::move(msg)), code(c), context(std::move(ctx)) {}
};

const char* err_name(ErrCode c);

// Caller-supplied constant properties. No implicit default: every case states
// them explicitly and records them in JSON (S5-P-04).
struct Gas {
  double gamma;  // ratio of specific heats, > 1
  double R;      // specific gas constant, J/(kg K)
  double mu;     // dynamic viscosity, Pa s
  double Pr;     // Prandtl number
  double kappa;  // thermal conductivity, W/(m K)
  double cp() const { return gamma * R / (gamma - 1.0); }
  double cv() const { return R / (gamma - 1.0); }
  s2::IdealGas ideal() const { return s2::IdealGas{gamma, R}; }
  // Throws S5Error for non-finite or non-positive values.
  void validate(const std::string& where) const;
};

// Primitive state used by the viscous kernel.
struct Prim {
  double rho = 0.0, u = 0.0, v = 0.0, w = 0.0, p = 0.0, T = 0.0, a = 0.0;
};

enum class BcType : int {
  Interior = 0,
  Periodic,
  NoSlipWall,
  SlipWall,
  SubsonicInflow,
  SubsonicOutflow,
  Farfield,
};

const char* bc_name(BcType t);

// Wall heat condition. `adiabatic` is exact: Q_w = +0.0 is enforced by the
// boundary flux construction (never by a near-zero ghost temperature).
struct WallGroup {
  std::string name;
  bool isothermal = false;  // false: adiabatic
  double T_wall = 0.0;      // required when isothermal
  bool moving = false;
  double velocity[3] = {0.0, 0.0, 0.0};
};

struct PeriodicPair {
  long long face_a = -1;  // y-min / x-min / z-min face
  long long face_b = -1;
  long long cell_a = -1;
  long long cell_b = -1;
};

// Orthogonal structured mesh (all cells are boxes, face normals axis-aligned)
// plus per-face BC tags and periodic pairs. Faces are owner-outward.
struct Mesh {
  long long n_cells = 0;
  long long interior_faces = 0;
  long long boundary_faces = 0;
  std::vector<double> volume;      // per cell
  std::vector<double> inv_volume;  // per cell
  std::vector<double> centroid;    // 3 per cell
  std::vector<double> h;           // min cell size per cell (viscous limit)
  std::vector<s2::FaceGeometry> faces;
  std::vector<BcType> bc;          // per face
  std::vector<int> wall_index;     // per face, -1 unless NoSlipWall
  std::vector<double> face_centroid;  // 3 per face
  std::vector<PeriodicPair> periodic;
  std::vector<long long> periodic_partner;  // per face cell index or -1
  std::vector<WallGroup> walls;
};

// Box side order: 0 x-min, 1 x-max, 2 y-min, 3 y-max, 4 z-min, 5 z-max.
struct BoxSpec {
  int nx = 1, ny = 1, nz = 1;
  std::vector<double> x, y, z;  // node coordinates, size nx+1 / ny+1 / nz+1
  std::array<BcType, 6> side{};
  std::array<int, 6> wall{{-1, -1, -1, -1, -1, -1}};
};

// Builds the box mesh. Periodic sides must come in opposing pairs; they are
// paired automatically. Throws S5Error for invalid sizes/coordinates.
Mesh make_box_mesh(const BoxSpec& spec);

// Convenience: uniform nodes on [0,lx]x[0,ly]x[0,lz].
BoxSpec uniform_box(int nx, int ny, int nz, double lx, double ly, double lz,
                    const std::array<BcType, 6>& side,
                    const std::array<int, 6>& wall = {-1, -1, -1, -1, -1, -1});

// NASA GRC Blasius flat plate: x uniform on [x_min, L] with x=0 a grid line,
// y_j = eta_j*sqrt(2 nu L/U). Bottom: x<0 slip symmetry, x>=0 adiabatic
// no-slip plate. Left inflow, right outflow, top farfield, z periodic.
struct FlatPlateSpec {
  int nx = 64, ny = 48, nz = 1;
  double x_min = -0.0762;  // [m]
  double L = 0.3048;       // [m]
  double U = 39.5326;      // [m/s]
  double nu = 6.042817e-5; // [m^2/s]
  // Leading-edge clustering strength along x (wall-parallel). 0 = uniform
  // (NASA reference grid). A positive beta uses a geometric distribution
  // r = 1 + beta/n_down on [0, L], keeping x=0 a grid line and the upstream
  // uniform; r -> 1 as nx grows, so the grid family stays refinement-consistent.
  double x_cluster = 0.0;
  std::vector<double> eta; // ny+1 NASA eta nodes, eta[0]=0
};
Mesh make_flat_plate_mesh(const FlatPlateSpec& spec);

// Freestream primitive state for inflow/farfield; `p_back` for outflow.
struct Freestream {
  double p = 0.0, T = 0.0, u = 0.0, v = 0.0, w = 0.0;
};

// Cell-integrated source V*S (kg, N s, W s). The residual is returned as
// R - V*S so a steady manufactured solution has R_h = 0.
using SourceFn = std::function<s2::Flux(long long cell, const s2::Conservative&)>;

struct Options {
  Gas gas{0.0, 0.0, 0.0, 0.0, 0.0};
  s3::FluxScheme scheme = s3::FluxScheme::Rusanov;
  s3::Reconstruction recon = s3::Reconstruction::Upwind4;
  Freestream inflow{0.0, 0.0, 0.0, 0.0, 0.0};
  double p_back = 0.0;
  SourceFn source;  // optional
  // S5-I-08 additive-contract check only: mu=kappa=0 makes the viscous terms
  // vanish so the residual must equal the S3 Euler residual bitwise. Production
  // cases leave this false, which rejects non-positive mu/kappa.
  bool allow_zero_viscosity = false;
};

struct WallMeasure {
  long long face = -1;
  int wall = -1;
  bool isothermal = false;
  double T_face = 0.0;   // isothermal: T_wall; adiabatic: owner T
  double Q_w = 0.0;      // q . n, W/m^2 (positive leaves the fluid)
  double W_w = 0.0;      // -(tau.u_wall) . n, W/m^2
  double tau_n = 0.0;    // ||tau . n||, Pa
  double tau_t = 0.0;    // ||(I - n n^T)(tau . n)||, Pa
  double mass_flux = 0.0;         // exact +0.0 (no penetration)
  double velocity_wall[3] = {0.0, 0.0, 0.0};
};

// Navier-Stokes residual operator. The inviscid interior/periodic part is the
// frozen S3 assembler (public contract unchanged); S5 adds the viscous flux,
// the no-slip/adiabatic/isothermal/moving wall, subsonic inflow/outflow and
// farfield boundary fluxes, and the wall diagnostics.
class Operator {
 public:
  Operator(const Mesh& mesh, const Gas& gas, const Options& opt);

  // Residual R - V*S with dU/dt = -(R - V*S)/V. States are validated once.
  const std::vector<s2::Flux>& residual(
      const std::vector<s2::Conservative>& states, s2::Diagnostics& diag);

  // Acoustic + diffusion CFL step size (global minimum over cells).
  double stable_dt(const std::vector<s2::Conservative>& states, double cfl,
                   s2::Diagnostics& diag) const;

  // Per-cell acoustic + diffusion limits (local pseudo-time solver only).
  void stable_dt_all(const std::vector<s2::Conservative>& states, double cfl,
                     std::vector<double>& dt) const;

  // Boundary flux (mass, momentum, energy out of the fluid) of the most recent
  // residual call. Wall mass flux is exactly +0.0.
  s2::Flux boundary_flux() const { return boundary_flux_; }

  // Diagnostics of the most recent residual call (used by the verification
  // harness, never by the solver itself). `cell_gradient` returns the
  // cell-centred LS gradient the viscous flux is built from.
  void cell_gradient(long long cell, double gu[3], double gv[3], double gw[3],
                     double gT[3]) const;
  s2::Flux face_viscous_flux(long long face) const;
  const std::vector<WallMeasure>& wall_measures() const { return wall_measures_; }
  const Mesh& mesh() const { return mesh_; }
  const Gas& gas() const { return gas_; }
  const Options& options() const { return opt_; }

 private:
  struct Adj {
    long long other = -1;
    double d[3] = {0.0, 0.0, 0.0};
  };
  struct Grad {
    double g[3] = {0.0, 0.0, 0.0};
    bool usable = false;
  };
  struct FaceWork {
    s2::Flux flux{};
    WallMeasure measure{};
    std::exception_ptr error;
    bool active = false;
  };

  void build_reduced_s3();
  void build_adjacency();
  void build_face_distances();
  void build_gradient_geometry();
  void build_wall_geometry();
  void compute_primitives(const std::vector<s2::Conservative>& states,
                          s2::Diagnostics& diag);
  void compute_gradients();
  s2::Flux viscous_flux_face(long long face, long long other_cell,
                             const double n[3], const double avg_grad_u[3][3],
                             const double avg_grad_T[3]) const;
  s2::Flux wall_flux(long long face, WallMeasure& meas) const;
  s2::Flux slip_flux(long long face) const;
  s2::Flux bc_flux(long long face) const;
  void check_state(long long cell, const s2::Conservative& u) const;

  const Mesh& mesh_;
  Gas gas_;
  Options opt_;

  // Reduced S3 view (interior + one representative face per periodic pair).
  s2::IdealGas s3_gas_;  // persistent: S3 assembler stores a reference
  s2::MeshView s3_view_;
  s3::BcPlan s3_bc_;
  s3::CellGeometry s3_geom_;
  std::unique_ptr<s3::detail::ResidualAssembler> s3_assembler_;

  std::vector<Prim> prim_;
  std::vector<std::vector<Adj>> adj_;
  std::vector<detail::LeastSquaresGeometryCache> gradient_geometry_;
  std::vector<detail::WallFaceGeometryCache> wall_geometry_;
  std::vector<Grad> grad_u_, grad_v_, grad_w_, grad_T_;  // per cell
  std::vector<FaceWork> face_work_;  // retained two-pass flux workspace
  std::vector<std::exception_ptr> primitive_errors_;
  std::vector<char> interior_has_both_face_;
  std::vector<double> d_owner_;  // (face_c - cell_c(owner)).n
  std::vector<double> d_other_;  // (face_c - cell_c(other)).n

  std::vector<s2::Flux> residual_;
  s2::Flux boundary_flux_{};
  std::vector<WallMeasure> wall_measures_;
};

// Explicit SSP-RK2 with dt <= cfl * min(acoustic, diffusion). The boundary
// flux integral of the step is recorded for conservation accounting. A step
// that produces an inadmissible state is aborted with the state unchanged.
struct StepControl {
  double cfl = 0.4;
  double t_final = 0.0;  // >0: stop at the physical time
  long long max_steps = 1000000;
  double fixed_dt = 0.0;     // >0: fixed dt (still subject to stability check)
  double residual_tol = 0.0;  // >0: stop when ||R||/||R0|| <= tol
  long long report_every = 0;
  bool enforce_stability = true;  // throw if fixed_dt exceeds the limit
  // Local pseudo-time stepping (steady-state solver only). Each cell advances
  // at its own acoustic/diffusion limit. This is not a physical time integrator
  // and its boundary-flux integral is not a conservation quantity; the Blasius
  // steady solve records it as "local_time" explicitly.
  bool local_time = false;
  // Wall-normal line-implicit option (steady_solve only).  When both are > 0 the
  // mesh is assumed structured with cell id = i + nx*j (k=0), so the wall-normal
  // j-lines are the contiguous cells (i, i+nx, i+2*nx, ...).  The LU-SGS point
  // sweeps are then replaced by a scalar tridiagonal (Thomas) solve along each
  // line, which treats the stiff wall-normal diffusion implicitly instead of
  // through a Jacobi-like diagonal.  -1 disables it (default).
  int line_nx = -1;
  int line_ny = -1;
};

struct StepReport {
  long long steps = 0;
  double dt_min = 0.0, dt_max = 0.0;
  double final_time = 0.0;
  bool converged = false;
  bool aborted = false;
  long long abort_step = -1;
  std::string abort_detail;
  double residual0 = 0.0;
  double residual_final = 0.0;
  s2::Flux boundary_integral{};  // integral of the out-of-fluid boundary flux
  double heat_integral = 0.0;    // integral of wall Q_w * area (out of fluid)
  double work_integral = 0.0;    // integral of wall W_w * area (out of fluid)
  bool last_step_adjusted = false;
  double last_dt = 0.0;
  double walltime = 0.0;
};

StepReport advance(std::vector<s2::Conservative>& states, Operator& op,
                   const StepControl& control, s2::Diagnostics& diag);

// Steady-state implicit solver: LU-SGS sweeps with a spectral-radius
// approximate Jacobian and local pseudo-time. Uses the same residual operator
// as `advance`, so the discretisation is unchanged; only the update is
// preconditioned. The reported time fields are pseudo-time. Convergence is
// measured by residual_norm(states)/residual0 <= control.residual_tol.
StepReport steady_solve(std::vector<s2::Conservative>& states, Operator& op,
                        const StepControl& control, s2::Diagnostics& diag);

// Steady matrix-free Newton-Krylov solver: the exact Jacobian of the same
// residual is formed by a directional finite difference and the Newton system
// is solved inexactly by right-preconditioned GMRES, with a positivity line
// search. `levels` (finest-first) supplies a geometric-multigrid hierarchy for
// a V-cycle right preconditioner; the fine-grid discretisation is unchanged.
// Discretisation unchanged; only the update differs.
struct GridLevel {
  Mesh mesh;                  // coarse level mesh (unused for the fine level)
  int nx = 0, ny = 0;
  const Mesh* ptr = nullptr;  // set for the finest level to op.mesh()
};
StepReport steady_newton(std::vector<s2::Conservative>& states, Operator& op,
                         const std::vector<GridLevel>& levels,
                         const StepControl& control, s2::Diagnostics& diag);

// Back-compatible overload: no coarse levels (single-level Newton-Krylov).
StepReport steady_newton(std::vector<s2::Conservative>& states, Operator& op,
                         const StepControl& control, s2::Diagnostics& diag);

// Residual L2 norm (volume weighted, all five components, dU/dt units).
double residual_norm(const Mesh& mesh, const std::vector<s2::Flux>& residual);

// Volume-weighted L2 / Linf norms of a per-cell error.
struct Norms {
  double l1 = 0.0, l2 = 0.0, linf = 0.0;
};

// Helpers shared by the verification harness.
Prim primitive(const s2::Conservative& u, const Gas& gas);
s2::Conservative conservative(const Prim& w, const Gas& gas);
Norms volume_norms(const Mesh& mesh, const std::vector<double>& err);
double volume_l2(const Mesh& mesh, const std::vector<double>& err);
s2::Flux cell_integral(const s2::Conservative& u, const Mesh& mesh,
                       long long cell);
std::string run_identity_json();
struct VerifyOptions {
  bool quick = false;
  std::string dataset_dir;
};
std::string run_cases_json(const VerifyOptions& opt);
std::string run_mms_json(const VerifyOptions& opt);
std::string run_all_json(const VerifyOptions& opt);
std::string run_blasius_json(const VerifyOptions& opt);

}  // namespace s5
