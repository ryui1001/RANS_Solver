// ============================================================================
// ① 役割 (Role):
//    非粘性物理流束・対流スペクトル半径共通関数の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - physical_inviscid_flux(): F(Q)·ΔS
//    - face_convective_spec_rad(): λ_inv = max(|v_L·n|+a_L, |v_R·n|+a_R) |ΔS|
//    - SHUS/SLAU は rans/flux/shus_flux.hpp・slau_flux.hpp へ（2026-11-20 実体化）。
//      AUSM 系は ausm_flux.cpp へ移設済み
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §5, §7.1
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"

#include <atomic>
#include <cmath>
#include <exception>

#include "rans/core/parallel_for.hpp"

namespace rans {

Flux5 physical_inviscid_flux(const Conservative& u, const Primitive& w,
                             const double area_vec[3]) {
  const double vn = w.u * area_vec[0] + w.v * area_vec[1] + w.w * area_vec[2];
  return Flux5{
      w.rho * vn,
      w.rho * w.u * vn + w.p * area_vec[0],
      w.rho * w.v * vn + w.p * area_vec[1],
      w.rho * w.w * vn + w.p * area_vec[2],
      (u.rho_E + w.p) * vn,
  };
}

double face_convective_spec_rad(const Primitive& wL, const Primitive& wR,
                                const double normal[3], double area) {
  const double unL = wL.u * normal[0] + wL.v * normal[1] + wL.w * normal[2];
  const double unR = wR.u * normal[0] + wR.v * normal[1] + wR.w * normal[2];
  const double wave = std::fmax(std::fabs(unL) + wL.a, std::fabs(unR) + wR.a);
  if (!std::isfinite(wave) || !(wave >= 0.0)) {
    throw SolverError(ErrCode::NonFiniteState, "non-finite convective wave speed");
  }
  return wave * area;
}

void InviscidFlux::compute_slip_patch(const Mesh& mesh, const BoundaryPatch& patch,
                                      const IdealGas& gas,
                                      std::span<const Primitive> prim,
                                      const StateField& states,
                                      ResidualWorkspace& ws) const {
  const long long nf = static_cast<long long>(patch.face_ids.size());
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, nf, [&](long long k) {
    const std::size_t idx =
        static_cast<std::size_t>(patch.face_ids[static_cast<std::size_t>(k)]);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive& w = prim[own];
    const double un = w.u * f.normal[0] + w.v * f.normal[1] + w.w * f.normal[2];
    if (un == 0.0) {
      const double pA = w.p * f.area;
      ws.face_flux[idx] = Flux5{0.0, pA * f.normal[0], pA * f.normal[1], pA * f.normal[2], 0.0};
      ws.face_spec_rad[idx] = w.a * f.area;
      return;
    }
    Primitive wg = w;
    wg.u = w.u - 2.0 * un * f.normal[0];
    wg.v = w.v - 2.0 * un * f.normal[1];
    wg.w = w.w - 2.0 * un * f.normal[2];
    double spec = 0.0;
    try {
      const Conservative ug = gas.to_conservative(wg);
      ws.face_flux[idx] = evaluate_single(gas, states[own], ug, f.normal, f.area, &spec);
      ws.face_spec_rad[idx] = spec;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);
}

}  // namespace rans
