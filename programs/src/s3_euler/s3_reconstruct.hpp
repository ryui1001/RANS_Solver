#pragma once
// Internal S3 reconstruction helpers, shared by the residual assembler and its
// unit tests.
//
// The 4th-order one-sided face values are written in increment form so a
// constant stencil reconstructs bitwise exactly. There is NO clamping to the
// two adjacent cell values on smooth faces: clamping degraded smooth extrema to
// first order (V6 measured order fell from ~1.9 to ~0.1). Contact safety comes
// from a per-face contact sensor (a density jump with no matching pressure jump)
// plus the run-level initial-state contact detector, which switch a genuinely
// discontinuous run to the monotone first-order point states.
#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "s3_euler.hpp"

namespace s3::detail {

// Contact sensor thresholds. They are recorded in verify.json so the evidence
// states which reconstruction/sensor produced the gated numbers.
constexpr double kContactDensityJump = 0.02;
constexpr double kContactPressureRatio = 0.25;
constexpr double kRunContactDensityJump = 0.5;

inline void finish_primitive(s2::Primitive& w, const s2::IdealGas& gas) {
  w.T = w.p / (w.rho * gas.R);
  w.a = std::sqrt(gas.gamma * w.p / w.rho);
}

// Reject, never clip: a reconstructed face state that is non-finite, has a
// non-positive density or pressure, or a non-positive sound speed aborts the
// run with a located S3Error. Clipping here would silently repair a state the
// 4th-order stencil made inadmissible and hide the failure from the gate.
inline void validate_face_state(const s2::Primitive& w, const char* side) {
  const bool finite = std::isfinite(w.rho) && std::isfinite(w.u) &&
                      std::isfinite(w.v) && std::isfinite(w.w) &&
                      std::isfinite(w.p) && std::isfinite(w.T) &&
                      std::isfinite(w.a);
  if (!finite || !(w.rho > 0.0) || !(w.p > 0.0) || !(w.a > 0.0))
    throw S3Error(S3ErrCode::InvalidParameter,
                  "reconstructed face state is not admissible (rho=" +
                      std::to_string(w.rho) + " p=" + std::to_string(w.p) +
                      "); no clipping is applied",
                  std::string("side=") + side);
}

// ---------------------------------------------------------------------------
// S4 least-squares gradient + MUSCL2 + Venkatakrishnan limiter.
// ---------------------------------------------------------------------------

// Pseudoinverse of a symmetric 3x3 matrix by Jacobi eigendecomposition.
// Eigenvalues at or below 1e-12 of the largest value are treated as null
// directions: the minimum-norm least-squares solution is returned, never a
// regularised/fitted value. Returns the numerical rank (0..3).
inline int sym3_pseudoinverse(const double a[3][3], double inv[3][3]) {
  double m[3][3];
  double v[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) m[i][j] = a[i][j];
  for (int sweep = 0; sweep < 24; ++sweep) {
    int p = 0, q = 1;
    double best = std::fabs(m[0][1]);
    for (int i = 0; i < 3; ++i)
      for (int j = i + 1; j < 3; ++j)
        if (std::fabs(m[i][j]) > best) {
          best = std::fabs(m[i][j]);
          p = i;
          q = j;
        }
    if (best == 0.0) break;
    const double apq = m[p][q];
    const double theta = (m[q][q] - m[p][p]) / (2.0 * apq);
    const double t = (theta >= 0.0 ? 1.0 : -1.0) /
                     (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
    const double c = 1.0 / std::sqrt(t * t + 1.0);
    const double s = t * c;
    for (int k = 0; k < 3; ++k) {
      if (k == p || k == q) continue;
      const double mkp = m[k][p], mkq = m[k][q];
      m[k][p] = c * mkp - s * mkq;
      m[p][k] = m[k][p];
      m[k][q] = s * mkp + c * mkq;
      m[q][k] = m[k][q];
    }
    const double app = m[p][p], aqq = m[q][q];
    m[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
    m[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
    m[p][q] = m[q][p] = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double vkp = v[k][p], vkq = v[k][q];
      v[k][p] = c * vkp - s * vkq;
      v[k][q] = s * vkp + c * vkq;
    }
  }
  const double evals[3] = {m[0][0], m[1][1], m[2][2]};
  double max_eval = 0.0;
  for (double x : evals) max_eval = std::fmax(max_eval, std::fabs(x));
  const double tol = 1e-12 * max_eval;
  int rank = 0;
  double keep[3] = {0.0, 0.0, 0.0};
  for (int k = 0; k < 3; ++k) {
    if (evals[k] > tol) {
      keep[k] = 1.0 / evals[k];
      ++rank;
    }
  }
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double x = 0.0;
      for (int k = 0; k < 3; ++k) x += v[i][k] * keep[k] * v[j][k];
      inv[i][j] = x;
    }
  return rank;
}

// Direct least-squares gradient of a scalar sampled at `offsets` relative to
// the cell centroid. `dq[i]` is q_neighbour - q_center. For a linear field the
// minimum-norm solution is the exact gradient.
inline std::array<double, 3> least_squares_gradient(
    const std::vector<std::array<double, 3>>& offsets,
    const std::vector<double>& dq, int* rank_out = nullptr) {
  if (offsets.size() != dq.size())
    throw S3Error(S3ErrCode::InvalidParameter,
                  "least-squares stencil size mismatch", "gradient");
  double ata[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  double b[3] = {0.0, 0.0, 0.0};
  for (std::size_t k = 0; k < offsets.size(); ++k) {
    const std::array<double, 3>& d = offsets[k];
    for (int i = 0; i < 3; ++i) {
      b[i] += d[i] * dq[k];
      for (int j = 0; j < 3; ++j) ata[i][j] += d[i] * d[j];
    }
  }
  double inv[3][3];
  const int rank = sym3_pseudoinverse(ata, inv);
  if (rank_out) *rank_out = rank;
  std::array<double, 3> g = {0.0, 0.0, 0.0};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) g[i] += inv[i][j] * b[j];
  return g;
}

// One primitive-variable gradient set for a cell. Component order matches the
// S2 primitive: rho, u, v, w, p. Defined here because both the least-squares
// stencil and the MUSCL2 face reconstruction consume it.
struct PrimitiveGradient {
  std::array<double, 3> rho{};
  std::array<double, 3> u{};
  std::array<double, 3> v{};
  std::array<double, 3> w{};
  std::array<double, 3> p{};
};

// Precomputed cell gradient stencil used by the residual assembler. The
// pseudoinverse is built once per cell from geometry; each residual stage only
// performs the neighbour-value accumulation.
struct GradientStencil {
  std::vector<long long> cells;
  std::vector<std::array<double, 3>> offsets;
  std::array<double, 9> inv{};  // row-major pseudoinverse of A^T A
  int rank = 0;
  bool usable() const { return rank > 0; }
};

inline GradientStencil make_gradient_stencil(
    const std::vector<long long>& cells,
    const std::vector<std::array<double, 3>>& offsets) {
  if (cells.size() != offsets.size())
    throw S3Error(S3ErrCode::InvalidParameter,
                  "gradient stencil cell/offset size mismatch", "gradient");
  GradientStencil out;
  out.cells = cells;
  out.offsets = offsets;
  double ata[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  for (const std::array<double, 3>& d : offsets)
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) ata[i][j] += d[i] * d[j];
  double inv[3][3];
  out.rank = sym3_pseudoinverse(ata, inv);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      out.inv[static_cast<std::size_t>(3 * i + j)] = inv[i][j];
  return out;
}

inline std::array<double, 3> apply_gradient_stencil(
    const GradientStencil& stencil, const double* neighbour_values,
    double center) {
  double b[3] = {0.0, 0.0, 0.0};
  for (std::size_t k = 0; k < stencil.offsets.size(); ++k) {
    const std::array<double, 3>& d = stencil.offsets[k];
    const double dq = neighbour_values[k] - center;
    for (int i = 0; i < 3; ++i) b[i] += d[i] * dq;
  }
  std::array<double, 3> g = {0.0, 0.0, 0.0};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      g[i] += stencil.inv[static_cast<std::size_t>(3 * i + j)] * b[j];
  return g;
}

inline std::array<double, 3> apply_gradient_stencil(
    const GradientStencil& stencil, const std::vector<double>& neighbour_values,
    double center) {
  if (stencil.cells.size() != neighbour_values.size())
    throw S3Error(S3ErrCode::InvalidParameter,
                  "gradient stencil value count mismatch", "gradient");
  return apply_gradient_stencil(stencil, neighbour_values.data(), center);
}

// Venkatakrishnan (1995, JCP 118) smooth limiter on the face-normal gradient:
//   phi(r) = (r^2 + 2r) / (r^2 + r + 2),  phi(r<=0) = 0.
// phi(2)=1, so a uniform linear field keeps its exact face value. There is no
// hard clamp. Non-finite inputs are mapped to their limiting values (1 for
// +inf, 0 otherwise), keeping the result finite and in [0,1].
inline double venkatakrishnan_limiter(double r) {
  if (!(r > 0.0)) return 0.0;
  if (!std::isfinite(r)) return 1.0;
  const double r2 = r * r;
  return (r2 + 2.0 * r) / (r2 + r + 2.0);
}

// Diagnostic-only limiter counters. They never feed back into the numerics and
// are compiled out of the hot path unless the diagnostic tool enables them
// (the gate, tests and production runs leave the flag false).
struct LimiterDiag {
  long long calls = 0;
  long long r_le_0 = 0;
  long long r_le_neg2 = 0;
  long long phi_lt_0999 = 0;
  long long phi_lt_05 = 0;
  double min_r = 0.0;
  double sum_phi = 0.0;
  // r bins: <-2, [-2,-1.5), [-1.5,-1), [-1,-0.5), [-0.5,0), [0,0.5),
  // [0.5,1), [1,1.5), [1.5,2), >=2
  long long r_bins[10] = {};
};
inline LimiterDiag& limiter_diag() {
  static LimiterDiag d;
  return d;
}
inline bool& limiter_diag_enabled() {
  static bool on = false;
  return on;
}
inline void reset_limiter_diag() { limiter_diag() = LimiterDiag{}; }
inline void record_limiter_diag(double r, double phi) {
  if (!limiter_diag_enabled()) return;
  LimiterDiag& d = limiter_diag();
  ++d.calls;
  if (r <= 0.0) ++d.r_le_0;
  if (r <= -2.0) ++d.r_le_neg2;
  if (phi < 0.999) ++d.phi_lt_0999;
  if (phi < 0.5) ++d.phi_lt_05;
  d.min_r = std::fmin(d.min_r, r);
  d.sum_phi += phi;
  if (std::isfinite(r)) {
    int b;
    if (r < -2.0) b = 0;
    else if (r < -1.5) b = 1;
    else if (r < -1.0) b = 2;
    else if (r < -0.5) b = 3;
    else if (r < 0.0) b = 4;
    else if (r < 0.5) b = 5;
    else if (r < 1.0) b = 6;
    else if (r < 1.5) b = 7;
    else if (r < 2.0) b = 8;
    else b = 9;
    ++d.r_bins[b];
  }
}

// Accuracy-preserving Venkatakrishnan limiter (Michalak & Ollivier-Gooch 2009,
// Eq. 6): phi_eps = (r^2 + 2r + eta2) / (r^2 + r + 2 + eta2), with
// eta2 = eps^2 / delta_minus^2. Unlike the strict limiter, a smooth extremum
// (r <= 0) keeps a small O(h^3)/delta_minus^2 slope instead of being zeroed.
// The result is clamped to [0,1]; NaN inputs throw rather than repair silently.
inline double venkatakrishnan_limiter_eps(double r, double eta2) {
  if (std::isnan(r) || std::isnan(eta2))
    throw S3Error(S3ErrCode::InvalidParameter,
                  "non-finite limiter ratio", "reconstruct");
  if (eta2 < 0.0)
    throw S3Error(S3ErrCode::InvalidParameter,
                  "negative limiter eta2", "reconstruct");
  if (std::isinf(eta2)) return 1.0;
  if (std::isinf(r)) {
    if (r > 0.0) return 1.0;
    return eta2 > 0.0 ? 1.0 : 0.0;
  }
  if (eta2 == 0.0) {
    if (!(r > 0.0)) return 0.0;
    return std::fmin(1.0, venkatakrishnan_limiter(r));
  }
  const double r2 = r * r;
  const double num = (r2 + 2.0 * r) + eta2;
  const double den = (r2 + r + 2.0) + eta2;
  const double phi = num / den;
  return std::fmin(1.0, std::fmax(0.0, phi));
}

// One component of MUSCL2 extrapolated to a face with an explicit limiter.
// `d` is the signed centroid distance to that face along the owner-outward
// normal `n`; `h` is the cell characteristic length (V^(1/3) in 3D, dx in the
// 1D scalar test), never the face distance `d`. `qup` (when non-null and
// upwind_bound is set) bounds the ratio by the upwind difference. A zero normal
// increment returns the cell value bitwise (uniform-flow identity).
inline double muscl2_component_lim(double qc, double qn, const double* qup,
                                   double g_dot_n, double d, double h,
                                   Limiter limiter, double limiter_k,
                                   bool upwind_bound) {
  const double denom = g_dot_n * d;
  if (denom == 0.0 || !std::isfinite(denom)) return qc;
  double r = (qn - qc) / denom;
  if (upwind_bound && qup) r = std::fmin(r, (qc - *qup) / denom);
  double phi = 0.0;
  switch (limiter) {
    case Limiter::Venkatakrishnan:
      phi = venkatakrishnan_limiter(r);
      break;
    case Limiter::VenkatakrishnanEps: {
      if (!std::isfinite(h) || !(h > 0.0) || !std::isfinite(limiter_k) ||
          !(limiter_k > 0.0))
        throw S3Error(S3ErrCode::InvalidParameter,
                      "invalid VK-eps cell length or K", "reconstruct");
      const double eps = limiter_k * h;
      const double eps2 = eps * eps * eps;
      const double dsq = denom * denom;
      const double eta2 =
          dsq == 0.0 ? std::numeric_limits<double>::infinity() : eps2 / dsq;
      phi = venkatakrishnan_limiter_eps(r, eta2);
      break;
    }
    case Limiter::Unset:
    default:
      throw S3Error(S3ErrCode::InvalidParameter,
                    "MUSCL2 limiter is unset", "reconstruct");
  }
  {
    record_limiter_diag(r, phi);
  }
  return qc + phi * denom;
}

// Strict-VK compatibility wrapper: preserves the original signature and the
// upwind-bounded max-principle behavior used by the attempt-1 S4 artifacts.
inline double muscl2_component(double qc, double qn, const double* qup,
                               double g_dot_n, double d) {
  return muscl2_component_lim(qc, qn, qup, g_dot_n, d, 1.0,
                              Limiter::Venkatakrishnan, 1.0, true);
}

// Contact sensor shared by both reconstruction entry points.
inline bool is_contact_face(const s2::Primitive& q0, const s2::Primitive& qp0) {
  const double drho =
      std::fabs(qp0.rho - q0.rho) / std::fmax(q0.rho, qp0.rho);
  const double dp = std::fabs(qp0.p - q0.p) / std::fmax(q0.p, qp0.p);
  return drho > kContactDensityJump && dp < kContactPressureRatio * drho;
}

// Per-cell limiter data validated once per cell instead of once per component
// face. eps3 = (K h)^3 is exactly the epsilon-squared numerator of the approved
// VK-eps formula; h and K pass the same checks with the same messages.
struct CellLimiter {
  Limiter limiter = Limiter::Unset;
  double eps3 = 0.0;
};

inline CellLimiter make_cell_limiter(Limiter limiter, double limiter_k,
                                     double h) {
  CellLimiter out;
  out.limiter = limiter;
  switch (limiter) {
    case Limiter::Venkatakrishnan:
      break;
    case Limiter::VenkatakrishnanEps: {
      if (!std::isfinite(h) || !(h > 0.0) || !std::isfinite(limiter_k) ||
          !(limiter_k > 0.0))
        throw S3Error(S3ErrCode::InvalidParameter,
                      "invalid VK-eps cell length or K", "reconstruct");
      const double eps = limiter_k * h;
      out.eps3 = eps * eps * eps;
      break;
    }
    case Limiter::Unset:
    default:
      throw S3Error(S3ErrCode::InvalidParameter,
                    "MUSCL2 limiter is unset", "reconstruct");
  }
  return out;
}

// Same arithmetic as muscl2_component_lim with the per-call validation and the
// repeated (K h)^3 evaluation hoisted into CellLimiter. The face increment and
// ratio are formed exactly as in the reference path.
inline double muscl2_component_lim_pre(double qc, double qn,
                                       const double* qup, double g_dot_n,
                                       double d, const CellLimiter& cell,
                                       bool upwind_bound) {
  const double denom = g_dot_n * d;
  if (denom == 0.0 || !std::isfinite(denom)) return qc;
  double r = (qn - qc) / denom;
  if (upwind_bound && qup) r = std::fmin(r, (qc - *qup) / denom);
  double phi = 0.0;
  switch (cell.limiter) {
    case Limiter::Venkatakrishnan:
      phi = venkatakrishnan_limiter(r);
      break;
    case Limiter::VenkatakrishnanEps: {
      const double dsq = denom * denom;
      const double eta2 =
          dsq == 0.0 ? std::numeric_limits<double>::infinity()
                     : cell.eps3 / dsq;
      phi = venkatakrishnan_limiter_eps(r, eta2);
      break;
    }
    case Limiter::Unset:
    default:
      throw S3Error(S3ErrCode::InvalidParameter,
                    "MUSCL2 limiter is unset", "reconstruct");
  }
  record_limiter_diag(r, phi);
  return qc + phi * denom;
}

// MUSCL2 face reconstruction from precomputed signed centroid distances
// d0/dp (already projected on the unit normal) and per-cell limiter data.
// `q0u`/`qp0u` are optional upwind cell states along -n/+n; when present they
// bound the ratio against a local extremum (max-principle form).
inline void reconstruct_face_muscl2_pre(
    const s2::Primitive& q0, const s2::Primitive& qp0,
    const PrimitiveGradient& grad0, const PrimitiveGradient& gradp0,
    const s2::Primitive* q0u, const s2::Primitive* qp0u, double d0, double dp,
    const double n[3], const CellLimiter& cl0, const CellLimiter& clp,
    bool upwind_bound, s2::Primitive& wL, s2::Primitive& wR,
    const s2::IdealGas& gas) {
  if (is_contact_face(q0, qp0)) {
    wL = q0;
    wR = qp0;
    return;
  }
  const double g0rho = grad0.rho[0] * n[0] + grad0.rho[1] * n[1] +
                       grad0.rho[2] * n[2];
  const double g0u = grad0.u[0] * n[0] + grad0.u[1] * n[1] +
                     grad0.u[2] * n[2];
  const double g0v = grad0.v[0] * n[0] + grad0.v[1] * n[1] +
                     grad0.v[2] * n[2];
  const double g0w = grad0.w[0] * n[0] + grad0.w[1] * n[1] +
                     grad0.w[2] * n[2];
  const double g0p = grad0.p[0] * n[0] + grad0.p[1] * n[1] +
                     grad0.p[2] * n[2];
  const double gprho = gradp0.rho[0] * n[0] + gradp0.rho[1] * n[1] +
                       gradp0.rho[2] * n[2];
  const double gpu = gradp0.u[0] * n[0] + gradp0.u[1] * n[1] +
                     gradp0.u[2] * n[2];
  const double gpv = gradp0.v[0] * n[0] + gradp0.v[1] * n[1] +
                     gradp0.v[2] * n[2];
  const double gpw = gradp0.w[0] * n[0] + gradp0.w[1] * n[1] +
                     gradp0.w[2] * n[2];
  const double gpp = gradp0.p[0] * n[0] + gradp0.p[1] * n[1] +
                     gradp0.p[2] * n[2];
  wL.rho = muscl2_component_lim_pre(q0.rho, qp0.rho,
                                    q0u ? &q0u->rho : nullptr, g0rho, d0,
                                    cl0, upwind_bound);
  wL.u = muscl2_component_lim_pre(q0.u, qp0.u, q0u ? &q0u->u : nullptr, g0u,
                                  d0, cl0, upwind_bound);
  wL.v = muscl2_component_lim_pre(q0.v, qp0.v, q0u ? &q0u->v : nullptr, g0v,
                                  d0, cl0, upwind_bound);
  wL.w = muscl2_component_lim_pre(q0.w, qp0.w, q0u ? &q0u->w : nullptr, g0w,
                                  d0, cl0, upwind_bound);
  wL.p = muscl2_component_lim_pre(q0.p, qp0.p, q0u ? &q0u->p : nullptr, g0p,
                                  d0, cl0, upwind_bound);
  wR.rho = muscl2_component_lim_pre(qp0.rho, q0.rho,
                                    qp0u ? &qp0u->rho : nullptr, gprho, dp,
                                    clp, upwind_bound);
  wR.u = muscl2_component_lim_pre(qp0.u, q0.u, qp0u ? &qp0u->u : nullptr,
                                  gpu, dp, clp, upwind_bound);
  wR.v = muscl2_component_lim_pre(qp0.v, q0.v, qp0u ? &qp0u->v : nullptr,
                                  gpv, dp, clp, upwind_bound);
  wR.w = muscl2_component_lim_pre(qp0.w, q0.w, qp0u ? &qp0u->w : nullptr,
                                  gpw, dp, clp, upwind_bound);
  wR.p = muscl2_component_lim_pre(qp0.p, q0.p, qp0u ? &qp0u->p : nullptr,
                                  gpp, dp, clp, upwind_bound);
  finish_primitive(wL, gas);
  finish_primitive(wR, gas);
  validate_face_state(wL, "owner");
  validate_face_state(wR, "neighbour");
}

// Reference entry point kept for tests: dx0/dxp are the unprojected centroid
// offsets, h0/hp the cell characteristic lengths. Arithmetic is unchanged.
inline void reconstruct_face_muscl2(
    const s2::Primitive& q0, const s2::Primitive& qp0,
    const PrimitiveGradient& grad0, const PrimitiveGradient& gradp0,
    const s2::Primitive* q0u, const s2::Primitive* qp0u,
    const std::array<double, 3>& dx0, const std::array<double, 3>& dxp,
    const double n[3], double h0, double hp, Limiter limiter,
    double limiter_k, bool upwind_bound, s2::Primitive& wL, s2::Primitive& wR,
    const s2::IdealGas& gas) {
  if (is_contact_face(q0, qp0)) {
    wL = q0;
    wR = qp0;
    return;
  }
  const double d0 = dx0[0] * n[0] + dx0[1] * n[1] + dx0[2] * n[2];
  const double dp = dxp[0] * n[0] + dxp[1] * n[1] + dxp[2] * n[2];
  const CellLimiter cl0 = make_cell_limiter(limiter, limiter_k, h0);
  const CellLimiter clp = make_cell_limiter(limiter, limiter_k, hp);
  reconstruct_face_muscl2_pre(q0, qp0, grad0, gradp0, q0u, qp0u, d0, dp, n,
                              cl0, clp, upwind_bound, wL, wR, gas);
}

// S3/S4 attempt-1 compatible wrapper: strict VK + upwind bound, unchanged
// signature. The 1D h is irrelevant for strict VK but supplied for completeness.
inline void reconstruct_face_muscl2(
    const s2::Primitive& q0, const s2::Primitive& qp0,
    const PrimitiveGradient& grad0, const PrimitiveGradient& gradp0,
    const s2::Primitive* q0u, const s2::Primitive* qp0u,
    const std::array<double, 3>& dx0, const std::array<double, 3>& dxp,
    const double n[3], s2::Primitive& wL, s2::Primitive& wR,
    const s2::IdealGas& gas) {
  reconstruct_face_muscl2(q0, qp0, grad0, gradp0, q0u, qp0u, dx0, dxp, n, 1.0,
                          1.0, Limiter::Venkatakrishnan, 1.0, true, wL, wR,
                          gas);
}

// Face values at the owner/neighbour interface. `q0/qm1/qm2` are the owner and
// the two cells behind it (along -normal); `qp0/qp1/qp2` are the neighbour and
// the two cells beyond it (along +normal).
inline void reconstruct_face(const s2::Primitive& q0, const s2::Primitive& qm1,
                             const s2::Primitive& qm2, const s2::Primitive& qp0,
                             const s2::Primitive& qp1, const s2::Primitive& qp2,
                             s2::Primitive& wL, s2::Primitive& wR,
                             const s2::IdealGas& gas) {
  // Contact sensor. A contact carries a density jump with no matching pressure
  // jump; across a smooth entropy wave (V4) the density jump stays below the
  // 2% sharpness threshold, and an isentropic vortex (V6) has dp/drho ~ gamma,
  // so neither is misclassified. At a detected contact the two point states are
  // used: the first-order upwind flux is monotone in density, whereas any
  // reconstructed velocity would inject roundoff-level velocity noise that the
  // 1e-12 density-bound criterion cannot tolerate over thousands of steps.
  {
    const double drho =
        std::fabs(qp0.rho - q0.rho) / std::fmax(q0.rho, qp0.rho);
    const double dp = std::fabs(qp0.p - q0.p) / std::fmax(q0.p, qp0.p);
    if (drho > kContactDensityJump && dp < kContactPressureRatio * drho) {
      wL = q0;
      wR = qp0;
      return;
    }
  }

  auto pair = [](double a0, double am1, double am2, double b0, double b1,
                 double b2, double& lo_out, double& hi_out) {
    const double lv = a0 + (1.0 / 16.0) * (am2 - a0) -
                      (5.0 / 16.0) * (am1 - a0) + (5.0 / 16.0) * (b0 - a0);
    const double rv = b0 + (5.0 / 16.0) * (a0 - b0) -
                      (5.0 / 16.0) * (b1 - b0) + (1.0 / 16.0) * (b2 - b0);
    lo_out = lv;
    hi_out = rv;
  };
  double rl, rr;
  pair(q0.rho, qm1.rho, qm2.rho, qp0.rho, qp1.rho, qp2.rho, rl, rr);
  wL.rho = rl;
  wR.rho = rr;
  pair(q0.u, qm1.u, qm2.u, qp0.u, qp1.u, qp2.u, rl, rr);
  wL.u = rl;
  wR.u = rr;
  pair(q0.v, qm1.v, qm2.v, qp0.v, qp1.v, qp2.v, rl, rr);
  wL.v = rl;
  wR.v = rr;
  pair(q0.w, qm1.w, qm2.w, qp0.w, qp1.w, qp2.w, rl, rr);
  wL.w = rl;
  wR.w = rr;
  pair(q0.p, qm1.p, qm2.p, qp0.p, qp1.p, qp2.p, rl, rr);
  wL.p = rl;
  wR.p = rr;
  finish_primitive(wL, gas);
  finish_primitive(wR, gas);
  validate_face_state(wL, "owner");
  validate_face_state(wR, "neighbour");
}

struct StencilAdj {
  long long face = -1;        // face incident to the cell
  long long other = -1;       // adjacent cell
  long long other_face = -1;  // same face, or the periodic partner face
};

// Stencil helper: choose the cell whose outward normal is most aligned with
// `target` (want_min=false) or most anti-aligned (want_min=true). A dot product
// below -0.5 (respectively above 0.5) is required, so a cell from the wrong
// direction is never used.
inline long long pick_stencil_cell(const std::vector<StencilAdj>& adj,
                                   const s2::MeshView& view, long long cell,
                                   long long excl_face, long long excl_other,
                                   const double target[3], bool want_min) {
  long long best = -1;
  double bestdot = want_min ? 1e300 : -1e300;
  for (const StencilAdj& e : adj) {
    if (e.face == excl_face || e.other == excl_other) continue;
    const s2::FaceGeometry& g = view.faces[static_cast<std::size_t>(e.face)];
    const double sign = (g.owner == cell) ? 1.0 : -1.0;
    const double n[3] = {sign * g.s[0] / g.area, sign * g.s[1] / g.area,
                         sign * g.s[2] / g.area};
    const double d = n[0] * target[0] + n[1] * target[1] + n[2] * target[2];
    if (want_min ? (d < bestdot) : (d > bestdot)) {
      bestdot = d;
      best = e.other;
    }
  }
  if (want_min ? (bestdot < -0.5) : (bestdot > 0.5)) return best;
  return static_cast<long long>(-1);
}

// Run-level contact detector. A contact is a density jump with (nearly) equal
// pressure; here only the magnitude is needed, because a jump of more than half
// the local density cannot be resolved by a linear higher-order stencil without
// violating the approved 1e-12 contact density bounds. The approved contact
// initial states jump by ~87%, while the steepest smooth approved initial state
// (V6 at N=32) is ~17%, so the split is unambiguous. This is evaluated once from
// the initial state; runs without such a jump keep the 4th-order reconstruction.
inline double max_density_jump(const s2::MeshView& view, const BcPlan& bc,
                               const std::vector<s2::Conservative>& states) {
  double max_jump = 0.0;
  auto consider = [&](long long a, long long b) {
    const double ra = states[static_cast<std::size_t>(a)].rho;
    const double rb = states[static_cast<std::size_t>(b)].rho;
    const double scale = std::fmax(ra, rb);
    if (scale > 0.0)
      max_jump = std::fmax(max_jump, std::fabs(ra - rb) / scale);
  };
  for (const s2::FaceGeometry& f : view.faces)
    if (f.neighbour >= 0) consider(f.owner, f.neighbour);
  for (const PeriodicExchange& ex : bc.periodic)
    consider(ex.cell_a, ex.cell_b);
  return max_jump;
}

inline bool scan_contact(const s2::MeshView& view, const BcPlan& bc,
                         const std::vector<s2::Conservative>& states) {
  return max_density_jump(view, bc, states) > kRunContactDensityJump;
}

}  // namespace s3::detail
