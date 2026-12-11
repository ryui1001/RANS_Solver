#pragma once
// ============================================================================
// ① 役割 (Role):
//    SLAU2 (Kitamura & Shima 2013, JCP 245) 数値流束の面一括評価部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::Slau2Flux : InviscidFlux
//      p_SLAU2 = 0.5*(pL+pR) + 0.5*(beta+ - beta-)*(pL-pR)
//                + qbar * (beta+ + beta- - 1) * rhobar * c_{1/2}
// ③ 対応する設計書セクション (Design Reference):
//    - docs/theory_redesign_reference.md §1.1
//    - docs/redesign_traceability.md W5-02
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"

namespace rans {

class Slau2Flux final : public InviscidFlux {
 public:
  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL,
                     std::span<const Conservative> qR,
                     std::span<const Primitive> wL,
                     std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;

  Flux5 evaluate_single(const IdealGas& gas, const Conservative& L,
                        const Conservative& R, const double normal[3],
                        double area, double* spec_rad_out = nullptr) const override;

  Flux5 evaluate_single_mrf(const IdealGas& gas, const Conservative& L,
                            const Conservative& R, const double normal[3],
                            double area, const double vg[3],
                            double* spec_rad_out = nullptr) const override;
};

}  // namespace rans
