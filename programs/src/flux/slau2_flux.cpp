// ============================================================================
// ① 役割 (Role):
//    全速度域対応 SLAU2 非粘性数値流束（Kitamura & Shima 2013）を実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::Slau2Flux::compute()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3.3
// ============================================================================
#include "rans/flux/slau2_flux.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {

inline double beta_plus(double m) {
  if (m >= 1.0) return 1.0;
  if (m <= -1.0) return 0.0;
  return 0.25 * (2.0 - m) * (m + 1.0) * (m + 1.0);
}

inline double beta_minus(double m) {
  if (m >= 1.0) return 0.0;
  if (m <= -1.0) return 1.0;
  return 0.25 * (2.0 + m) * (m - 1.0) * (m - 1.0);
}

inline Flux5 slau2_kernel(const IdealGas& gas, const Primitive& wL,
                          const Primitive& wR, const double normal[3],
                          double area, const double vg[3], double* spec_rad_out) {
  validate_primitive(wL);
  validate_primitive(wR);

  const double gamma = gas.gamma();
  const double vgn = vg[0] * normal[0] + vg[1] * normal[1] + vg[2] * normal[2];
  const double wnL = (wL.u * normal[0] + wL.v * normal[1] + wL.w * normal[2]) - vgn;
  const double wnR = (wR.u * normal[0] + wR.v * normal[1] + wR.w * normal[2]) - vgn;
  const double v2L = wL.u * wL.u + wL.v * wL.v + wL.w * wL.w;
  const double v2R = wR.u * wR.u + wR.v * wR.v + wR.w * wR.w;
  const double wLx = wL.u - vg[0], wLy = wL.v - vg[1], wLz = wL.w - vg[2];
  const double wRx = wR.u - vg[0], wRy = wR.v - vg[1], wRz = wR.w - vg[2];
  const double wr2L = wLx * wLx + wLy * wLy + wLz * wLz;
  const double wr2R = wRx * wRx + wRy * wRy + wRz * wRz;
  const double HL = 0.5 * v2L + gamma / ((gamma - 1.0) * wL.rho) * wL.p;
  const double HR = 0.5 * v2R + gamma / ((gamma - 1.0) * wR.rho) * wR.p;

  const double cL = std::sqrt(gamma * wL.p / wL.rho);
  const double cR = std::sqrt(gamma * wR.p / wR.rho);
  const double aF = 0.5 * (cL + cR);
  if (!(aF > 0.0) || !std::isfinite(aF)) {
    throw SolverError(ErrCode::NonPositiveState, "SLAU2: non-positive interface sound speed");
  }
  const double mL = wnL / aF;
  const double mR = wnR / aF;
  const double qbar = std::sqrt(0.5 * (wr2L + wr2R));
  const double Mo = std::min(1.0, qbar / aF);
  const double chi = (1.0 - Mo) * (1.0 - Mo);

  const double f_rho =
      -std::max(std::min(mL, 0.0), -1.0) * std::min(std::max(mR, 0.0), 1.0);
  const double VnMag =
      (wL.rho * std::fabs(wnL) + wR.rho * std::fabs(wnR)) / (wL.rho + wR.rho);
  const double VnL_h = (1.0 - f_rho) * VnMag + f_rho * std::fabs(wnL);
  const double VnR_h = (1.0 - f_rho) * VnMag + f_rho * std::fabs(wnR);

  const double mdot = 0.5 * (wL.rho * (wnL + VnL_h) + wR.rho * (wnR - VnR_h)) -
                      0.5 * (chi / aF) * (wR.p - wL.p);

  const double betaL = beta_plus(mL);
  const double betaR = beta_minus(mR);
  const double rhobar = 0.5 * (wL.rho + wR.rho);
  // Kitamura & Shima (2013, JCP 245) SLAU2 pressure flux:
  const double p_face = 0.5 * (wL.p + wR.p) + 0.5 * (betaL - betaR) * (wL.p - wR.p) +
                        qbar * (betaL + betaR - 1.0) * rhobar * aF;

  const double mass = mdot * area;
  const double ax = normal[0] * area, ay = normal[1] * area, az = normal[2] * area;
  const double u_up = (mdot > 0.0) ? wL.u : wR.u;
  const double v_up = (mdot > 0.0) ? wL.v : wR.v;
  const double w_up = (mdot > 0.0) ? wL.w : wR.w;
  const double H_up = (mdot > 0.0) ? HL : HR;

  Flux5 f{mass, mass * u_up + p_face * ax, mass * v_up + p_face * ay,
          mass * w_up + p_face * az, mass * H_up + p_face * vgn * area};
  if (spec_rad_out) *spec_rad_out = face_convective_spec_rad_mrf(wL, wR, normal, area, vg);
  check_finite_flux(f);
  return f;
}

}  // namespace

void Slau2Flux::compute_faces(const Mesh& mesh, const IdealGas& gas,
                              std::span<const Conservative> qL,
                              std::span<const Conservative> qR,
                              std::span<const Primitive> wL,
                              std::span<const Primitive> wR,
                              ResidualWorkspace& ws) const {
  if (qL.size() != mesh.faces.size() || qR.size() != mesh.faces.size() ||
      wL.size() != mesh.faces.size() || wR.size() != mesh.faces.size() ||
      ws.face_flux.size() != mesh.faces.size() ||
      static_cast<long long>(ws.residual.size()) != mesh.n_cells ||
      ws.face_spec_rad.size() != mesh.faces.size()) {
    throw SolverError(ErrCode::CountMismatch, "Slau2Flux workspace/state span size mismatch");
  }
  (void)qL;
  (void)qR;

  const bool use_mrf = frame_.enabled();
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& face = mesh.faces[idx];
    try {
      double sr = 0.0;
      double vg[3] = {0.0, 0.0, 0.0};
      if (use_mrf) frame_.frame_velocity(face.centroid, vg);
      ws.face_flux[idx] = slau2_kernel(gas, wL[idx], wR[idx], face.normal, face.area, vg, &sr);
      ws.face_spec_rad[idx] = sr;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

  parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
    const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
    const std::size_t ia = static_cast<std::size_t>(pp.face_a);
    const std::size_t ib = static_cast<std::size_t>(pp.face_b);
    const FaceGeom& fa = mesh.faces[ia];
    try {
      double sr = 0.0;
      double vg[3] = {0.0, 0.0, 0.0};
      if (use_mrf) frame_.frame_velocity(fa.centroid, vg);
      ws.face_flux[ia] = slau2_kernel(gas, wL[ia], wR[ia], fa.normal, fa.area, vg, &sr);
      ws.face_spec_rad[ia] = sr;
      ws.face_spec_rad[ib] = sr;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

  ws.accumulate_interior_to_cells(mesh);
}

Flux5 Slau2Flux::evaluate_single(const IdealGas& gas, const Conservative& L,
                                 const Conservative& R, const double normal[3],
                                 double area, double* spec_rad_out) const {
  const double zero_vg[3] = {0.0, 0.0, 0.0};
  return slau2_kernel(gas, gas.to_primitive(L), gas.to_primitive(R), normal, area, zero_vg,
                      spec_rad_out);
}

Flux5 Slau2Flux::evaluate_single_mrf(const IdealGas& gas, const Conservative& L,
                                     const Conservative& R, const double normal[3],
                                     double area, const double vg[3],
                                     double* spec_rad_out) const {
  return slau2_kernel(gas, gas.to_primitive(L), gas.to_primitive(R), normal, area, vg,
                      spec_rad_out);
}

}  // namespace rans
