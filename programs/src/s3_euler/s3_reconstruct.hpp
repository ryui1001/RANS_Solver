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
#include <cmath>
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
  long long face;
  long long other;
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
