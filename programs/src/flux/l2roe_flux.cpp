// ============================================================================
// ① 役割 (Role):
//    低マッハ数補正付き L2Roe 非粘性数値流束（Osswald et al.）を実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::L2RoeFlux::compute()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3.3
// ============================================================================
#include "rans/flux/l2roe_flux.hpp"

#include <atomic>
#include <cmath>
#include <exception>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {

inline double harten_phi(double lambda, bool apply, double coeff, double a_t) {
  if (apply && coeff > 0.0) {
    const double delta = coeff * a_t;
    if (delta > 0.0 && std::fabs(lambda) < delta) {
      return (lambda * lambda + delta * delta) / (2.0 * delta);
    }
  }
  return std::fabs(lambda);
}

inline Flux5 l2roe_kernel(const IdealGas& gas, const Conservative& L,
                          const Conservative& R, const Primitive& wL,
                          const Primitive& wR, const double n[3], double area,
                          const RoeParams& params, double* spec_rad_out) {
  const double area_vec[3] = {n[0] * area, n[1] * area, n[2] * area};
  const double spec = face_convective_spec_rad(wL, wR, n, area);
  if (spec_rad_out) *spec_rad_out = spec;

  const double sl = std::sqrt(wL.rho);
  const double sr = std::sqrt(wR.rho);
  const double sum = sl + sr;
  if (!(sum > 0.0) || !std::isfinite(sum)) {
    throw SolverError(ErrCode::NonPositiveState, "L2Roe: invalid Roe density average");
  }
  const double rho_t = sl * sr;
  const double u_t = (sl * wL.u + sr * wR.u) / sum;
  const double v_t = (sl * wL.v + sr * wR.v) / sum;
  const double w_t = (sl * wL.w + sr * wR.w) / sum;
  const double HL = (L.rho_E + wL.p) / wL.rho;
  const double HR = (R.rho_E + wR.p) / wR.rho;
  const double H_t = (sl * HL + sr * HR) / sum;
  const double kinetic = 0.5 * (u_t * u_t + v_t * v_t + w_t * w_t);
  const double a2 = (gas.gamma() - 1.0) * (H_t - kinetic);
  if (!std::isfinite(a2) || !(a2 > 0.0)) {
    throw SolverError(ErrCode::NonPositiveState, "L2Roe: non-positive Roe sound speed squared");
  }
  const double a_t = std::sqrt(a2);
  const double un_t = u_t * n[0] + v_t * n[1] + w_t * n[2];

  const double dp = wR.p - wL.p;
  const double drho = wR.rho - wL.rho;
  // Oßwald et al. (2016, IJNMF 81) L2Roe all-velocity jump scaling:
  const double qL_mag = std::sqrt(wL.u * wL.u + wL.v * wL.v + wL.w * wL.w);
  const double qR_mag = std::sqrt(wR.u * wR.u + wR.v * wR.v + wR.w * wR.w);
  const double z = std::fmin(
      1.0, std::fmax(params.mach_cut, std::fmax(qL_mag / wL.a, qR_mag / wR.a)));
  const double du[3] = {z * (wR.u - wL.u), z * (wR.v - wL.v), z * (wR.w - wL.w)};
  const double dun = du[0] * n[0] + du[1] * n[1] + du[2] * n[2];

  double t1[3];
  if (std::fabs(n[2]) < 0.9) {
    t1[0] = n[1]; t1[1] = -n[0]; t1[2] = 0.0;
  } else {
    t1[0] = 0.0; t1[1] = n[2]; t1[2] = -n[1];
  }
  const double t1n = std::sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
  t1[0] /= t1n; t1[1] /= t1n; t1[2] /= t1n;
  const double t2[3] = {
      n[1] * t1[2] - n[2] * t1[1],
      n[2] * t1[0] - n[0] * t1[2],
      n[0] * t1[1] - n[1] * t1[0],
  };
  const double dut1 = du[0] * t1[0] + du[1] * t1[1] + du[2] * t1[2];
  const double dut2 = du[0] * t2[0] + du[1] * t2[1] + du[2] * t2[2];

  const double alpha[5] = {
      (dp - rho_t * a_t * dun) / (2.0 * a2),
      drho - dp / a2,
      rho_t * dut1,
      rho_t * dut2,
      (dp + rho_t * a_t * dun) / (2.0 * a2),
  };

  const bool all_eigen = !params.fix_acoustic_only;
  const double phi1 = harten_phi(un_t - a_t, true, params.entropy_fix_coeff, a_t);
  const double phi2 = harten_phi(un_t, all_eigen, params.entropy_fix_coeff, a_t);
  const double phi5 = harten_phi(un_t + a_t, true, params.entropy_fix_coeff, a_t);
  const double ph[5] = {phi1, phi2, phi2, phi2, phi5};

  const double ut1 = u_t * t1[0] + v_t * t1[1] + w_t * t1[2];
  const double ut2 = u_t * t2[0] + v_t * t2[1] + w_t * t2[2];
  const double rv[5][5] = {
      {1.0, u_t - a_t * n[0], v_t - a_t * n[1], w_t - a_t * n[2], H_t - un_t * a_t},
      {1.0, u_t, v_t, w_t, kinetic},
      {0.0, t1[0], t1[1], t1[2], ut1},
      {0.0, t2[0], t2[1], t2[2], ut2},
      {1.0, u_t + a_t * n[0], v_t + a_t * n[1], w_t + a_t * n[2], H_t + un_t * a_t},
  };

  double diss[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (int k = 0; k < 5; ++k) {
    const double c = alpha[k] * ph[k];
    for (int j = 0; j < 5; ++j) diss[j] += c * rv[k][j];
  }

  const Flux5 fL = physical_inviscid_flux(L, wL, area_vec);
  const Flux5 fR = physical_inviscid_flux(R, wR, area_vec);
  const double scale = 0.5 * area;
  Flux5 f{
      0.5 * (fL.mass + fR.mass) - scale * diss[0],
      0.5 * (fL.mx + fR.mx) - scale * diss[1],
      0.5 * (fL.my + fR.my) - scale * diss[2],
      0.5 * (fL.mz + fR.mz) - scale * diss[3],
      0.5 * (fL.energy + fR.energy) - scale * diss[4],
  };
  check_finite_flux(f);
  return f;
}

}  // namespace

L2RoeFlux::L2RoeFlux(RoeParams params) : params_(params) {
  if (!std::isfinite(params_.entropy_fix_coeff) || params_.entropy_fix_coeff < 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "L2Roe entropy_fix_coeff must be finite >= 0");
  }
  if (!std::isfinite(params_.mach_cut) || params_.mach_cut < 0.0 || params_.mach_cut > 1.0) {
    throw SolverError(ErrCode::InvalidParameter, "L2Roe mach_cut must be in [0, 1]");
  }
}

void L2RoeFlux::compute_faces(const Mesh& mesh, const IdealGas& gas,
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
    throw SolverError(ErrCode::CountMismatch, "L2RoeFlux workspace/state span size mismatch");
  }

  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& face = mesh.faces[idx];
    try {
      double sr = 0.0;
      ws.face_flux[idx] = l2roe_kernel(gas, qL[idx], qR[idx], wL[idx], wR[idx],
                                       face.normal, face.area, params_, &sr);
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
      ws.face_flux[ia] = l2roe_kernel(gas, qL[ia], qR[ia], wL[ia], wR[ia],
                                      fa.normal, fa.area, params_, &sr);
      ws.face_spec_rad[ia] = sr;
      ws.face_spec_rad[ib] = sr;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

  ws.accumulate_interior_to_cells(mesh);
}

Flux5 L2RoeFlux::evaluate_single(const IdealGas& gas, const Conservative& L,
                                 const Conservative& R, const double normal[3],
                                 double area, double* spec_rad_out) const {
  return l2roe_kernel(gas, L, R, gas.to_primitive(L), gas.to_primitive(R),
                      normal, area, params_, spec_rad_out);
}

}  // namespace rans
