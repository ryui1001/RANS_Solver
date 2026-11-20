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

#include <cmath>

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

}  // namespace rans
