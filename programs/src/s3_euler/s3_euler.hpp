#pragma once
// S3 Euler verification kernel: selectable Rusanov/Roe fluxes, conservative
// residual assembly, slip-wall / translational-periodic BCs, SSP-RK2 and the
// analytic verification harness.
//
// Contract: docs/s3_implementation_plan.md (human approved 2026-11-10) and
// docs/s3_criteria_proposal.md (corrected, human approved via TASK.md).
// S2 state/EOS/flux accounting is reused unchanged. Central is a diagnostic
// baseline only and is excluded from S3 eligibility / main-flux selection.
// There is intentionally NO default FluxScheme: every caller states a scheme.
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "s1_mesh.hpp"
#include "s2_flux.hpp"
#include "s2_mesh_view.hpp"
#include "s2_state.hpp"

namespace s3 {

enum class FluxScheme { Rusanov, Roe, Central };
const char* scheme_name(FluxScheme s);
// Strict parse, no fallback/default. Returns false on unknown text.
bool parse_scheme(const std::string& text, FluxScheme& out);

enum class S3ErrCode {
  InvalidParameter,
  UnsupportedBc,
  PeriodicPairMismatch,
  NonPositiveRoeSound,
  VolumeMismatch,
  StepAbort,
  InvalidCase,
  InvalidMesh,
  CountMismatch,
};
const char* s3_err_name(S3ErrCode c);

struct S3Error : std::runtime_error {
  S3ErrCode code;
  std::string context;  // located detail (cell/face/stage/case)
  S3Error(S3ErrCode c, std::string msg, std::string ctx = "")
      : std::runtime_error(std::move(msg)), code(c), context(std::move(ctx)) {}
};

struct RoeParams {
  double entropy_fix_coeff = 0.1;  // delta = coeff * a_tilde (fixed before comparison)
  bool fix_acoustic_only = true;   // lambda_1, lambda_5 only
};

struct RusanovParams {
  double speed_safety = 1.0;  // sigma >= 1, fixed before comparison
};

// Face reconstruction used by the residual assembler. FirstOrder reproduces
// the original point-state flux (kept selectable); Upwind4 uses the unclamped
// 4th-order one-sided stencil, so smooth extrema stay sharp. Contacts are
// handled by the per-face sensor plus the initial-state-only run detector in
// s3_reconstruct.hpp, and an inadmissible reconstructed face state throws
// instead of being clipped. The direct per-face flux functions
// (rusanov_flux/roe_flux/central_flux_s3) do not reconstruct.
enum class Reconstruction { FirstOrder, Upwind4, MUSCL2 };
const char* recon_name(Reconstruction r);
bool parse_recon(const std::string& text, Reconstruction& out);

// S4 limiter selection. MUSCL2 must state one explicitly; there is no implicit
// limiter default, matching the approved S4-C-01 revision (§15).
enum class Limiter { Unset, Venkatakrishnan, VenkatakrishnanEps };
const char* limiter_name(Limiter l);
bool parse_limiter(const std::string& text, Limiter& out);

struct FluxParams {
  RoeParams roe;
  RusanovParams rusanov;
  Reconstruction recon = Reconstruction::Upwind4;
  Limiter limiter = Limiter::Unset;
  double limiter_k = 1.0;             // VK-eps K, fixed at 1.0 for the gate
  bool muscl2_upwind_bound = false;   // optional upwind ratio bound (default OFF, see STATUS.md 2026-11-16)
};

struct CellGeometry {
  std::vector<double> volume;      // per flat cell
  std::vector<double> inv_volume;  // 1/volume
  double min_volume = 0.0;
  // Flat x|y|z centroids. They are required by MUSCL2 (least-squares gradient
  // and face-normal extrapolation) and are ignored by FirstOrder/Upwind4.
  std::vector<double> centroid;       // 3 per cell
  std::vector<double> face_centroid;  // 3 per MeshView::faces entry
};

enum class BcKind { SlipWall, Periodic };

struct PeriodicExchange {
  long long face_a = -1;  // index into MeshView::faces (x-min side)
  long long face_b = -1;  // index into MeshView::faces (x-max side)
  long long cell_a = -1;
  long long cell_b = -1;
};

struct BcPlan {
  // boundary_kind[j] describes the j-th boundary face in MeshView::faces order
  // (interior faces are skipped when counting j).
  std::vector<BcKind> boundary_kind;
  std::vector<PeriodicExchange> periodic;
};

struct StepControl {
  double cfl = 0.5;
  double t_final = 0.0;
  long long max_steps = 10000000;
  // 0 = recompute the CFL dt from the current state every step. A positive
  // value is used verbatim (clipped only for the final step) so paired
  // Rusanov/Roe comparisons use the identical dt sequence.
  double fixed_dt = 0.0;
};

struct StepReport {
  long long steps = 0;
  double dt_min = 0.0, dt_max = 0.0;
  bool aborted = false;
  long long abort_step = -1;
  long long abort_cell = -1;
  std::string abort_detail;
  bool last_step_adjusted = false;
  double last_dt = 0.0;
  double final_time = 0.0;
};

// Parameter validation (throws S3Error, no repair).
void validate_flux_params(const FluxParams& params);
void validate_step_control(const StepControl& control);

// Area-scaled numerical fluxes. `face.s` is the owner-outward area vector.
// Boundary faces are allowed here; residual assembly decides who receives the
// flux. All functions validate the states, gas and face and throw S2Error or
// S3Error rather than clipping.
s2::Flux rusanov_flux(const s2::Conservative& L, const s2::Conservative& R,
                      const s2::FaceGeometry& face, const s2::IdealGas& gas,
                      const RusanovParams& params, s2::Diagnostics& diag);
s2::Flux roe_flux(const s2::Conservative& L, const s2::Conservative& R,
                  const s2::FaceGeometry& face, const s2::IdealGas& gas,
                  const RoeParams& params, s2::Diagnostics& diag);
s2::Flux central_flux_s3(const s2::Conservative& L, const s2::Conservative& R,
                         const s2::FaceGeometry& face, const s2::IdealGas& gas,
                         s2::Diagnostics& diag);
s2::Flux numerical_flux(FluxScheme scheme, const s2::Conservative& L,
                        const s2::Conservative& R,
                        const s2::FaceGeometry& face, const s2::IdealGas& gas,
                        const FluxParams& params, s2::Diagnostics& diag);

// Residual assembly: interior (owner +F, neighbour -F), periodic pairs (one
// flux, +F/-F), slip wall (mirror ghost, owner only). Unsupported BCs throw.
std::vector<s2::Flux> assemble_residual(
    const s2::MeshView& view, const std::vector<s2::Conservative>& states,
    const s2::IdealGas& gas, FluxScheme scheme, const FluxParams& params,
    const BcPlan& bc, s2::Diagnostics& diag);

// Geometry-aware overload (additive): MUSCL2 needs cell/face centroids for the
// least-squares gradient and normal face extrapolation. The 7-argument overload
// above remains the S3 entry point and is unchanged for FirstOrder/Upwind4.
std::vector<s2::Flux> assemble_residual(
    const s2::MeshView& view, const CellGeometry& geom,
    const std::vector<s2::Conservative>& states, const s2::IdealGas& gas,
    FluxScheme scheme, const FluxParams& params, const BcPlan& bc,
    s2::Diagnostics& diag);

// Exact analytic cell volumes for the synthetic Cartesian bundle; S1 geometry
// (analyze_geometry per_cell) for a CGNS unit-cube box.
CellGeometry build_cell_geometry(const s1::MeshModel& mesh,
                                 const s2::MeshView& view,
                                 s2::Diagnostics& diag);

// CFL step size, shared by both dissipative schemes (same physical spectral
// radius estimate). Throws on non-positive/non-finite volumes or dt.
double stable_dt(const s2::MeshView& view,
                 const std::vector<s2::Conservative>& states,
                 const s2::IdealGas& gas, const CellGeometry& geom,
                 const BcPlan& bc, FluxScheme scheme, double cfl,
                 s2::Diagnostics& diag);

// Explicit SSP-RK2 (Heun). dU_i/dt = -R_i/V_i. No clipping; any inadmissible
// state or residual failure is reported as an abort (state not substituted).
StepReport advance_ssprk2(std::vector<s2::Conservative>& states,
                          const s2::MeshView& view, const s2::IdealGas& gas,
                          const CellGeometry& geom, const BcPlan& bc,
                          FluxScheme scheme, const FluxParams& params,
                          const StepControl& control, s2::Diagnostics& diag);

// Scalar linear ODE dU/dt = lambda U integrated with the same SSP-RK2 formula;
// used only for temporal-order verification (independent of Euler flux).
double ssprk2_scalar(double u0, double lambda, double t_final, long long steps);

// ---------------------------------------------------------------------------
// Synthetic Cartesian mesh bundle (hex cells, exact analytic volumes).
// ---------------------------------------------------------------------------
struct CartesianSpec {
  int nx = 1, ny = 1, nz = 1;
  double lx = 1.0, ly = 1.0, lz = 1.0;
  bool periodic_x = true, periodic_y = true, periodic_z = true;
};

struct MeshBundle {
  s1::MeshModel mesh;
  s2::MeshView view;
  CellGeometry geom;
  BcPlan bc;
};

MeshBundle make_cartesian_bundle(const CartesianSpec& spec);

// Reads the S1 unit-cube CGNS fixture and classifies all six box-plane faces
// as slip walls. Rejects meshes that are not a single hex cell of volume 1.
MeshBundle make_unit_cube_bundle(const std::string& path);

// ---------------------------------------------------------------------------
// Analytic verification harness (V1..V7, comparison, cost, selection inputs).
// ---------------------------------------------------------------------------
struct VerifyOptions {
  std::string unit_cube;  // optional S1 CGNS fixture for V7
  int max_grid = 0;       // 0 = full approved grid series
  bool quick = false;
  // S3 compatibility default is Upwind4; S4 explicitly requests MUSCL2.
  Reconstruction reconstruction = Reconstruction::Upwind4;
  // S4 limiter. MUSCL2 runs must set this explicitly; Upwind4/FirstOrder ignore
  // it. limiter_k is fixed at 1.0 for the gated VK-eps configuration.
  Limiter limiter = Limiter::Unset;
  double limiter_k = 1.0;
  bool upwind_bound = false;  // default OFF (STATUS.md 2026-11-16)
  // Diagnostic only: > 0 measures the A-04 epsilon scaling at that V5 grid and
  // returns just that record. It must never overwrite the gated verify.json.
  int eps_grid = 0;
};

// S4-A-02 nonlinear isentropic simple wave exact solution.
struct V5NonlinearResult {
  s2::Primitive state;
  double x0 = 0.0;
  double F = 0.0;
  int iterations = 0;
};

V5NonlinearResult v5_nonlinear_exact(double x, double t, double eps = 1e-4,
                                     double rho_base = 1.225,
                                     double p0 = 101325.0, double Lx = 1.0,
                                     double gamma = 1.4);

std::string run_verification_json(const VerifyOptions& opt);
// Diagnostic-only S4 convergence record (V5/V6). It never writes the gated
// verify.json and is not read by the acceptance gate.
std::string run_s4_diagnostic_json(const VerifyOptions& opt);
// Diagnostic-only, algorithm-equivalence benchmark. Runs a fixed number of
// SSP-RK2 steps for V5 N=256 and V6 N=64/128 and reports wall time plus an
// FNV-1a checksum of the final conservative state. It never writes the gated
// verify.json and is not read by the acceptance gate.
std::string run_s4_bench_json(const VerifyOptions& opt);
std::string run_identity_json();
std::string run_s4_identity_json();
std::string run_s4_scalar_advection_json();

}  // namespace s3
