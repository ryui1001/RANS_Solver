#pragma once
// ============================================================================
// ① 役割 (Role):
//    L2Roe (Oßwald et al. 2016, IJNMF 81) 全速度跳躍スケーリング低マッハ数 Roe 流束。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::L2RoeFlux : InviscidFlux
//      z = max(z_min, min(1, max(M_L, M_R))), Δu* = z Δu (法線・接線ともにスケーリング)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/theory_redesign_reference.md §1.2
//    - docs/redesign_traceability.md W5-02
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"
#include "rans/flux/roe_flux.hpp"

namespace rans {

class L2RoeFlux final : public InviscidFlux {
 public:
  explicit L2RoeFlux(RoeParams params = {.entropy_fix_coeff = 0.1,
                                         .fix_acoustic_only = true,
                                         .mach_cut = 1e-4});

  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL,
                     std::span<const Conservative> qR,
                     std::span<const Primitive> wL,
                     std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;

  Flux5 evaluate_single(const IdealGas& gas, const Conservative& L,
                        const Conservative& R, const double normal[3],
                        double area, double* spec_rad_out = nullptr) const override;

 private:
  RoeParams params_;
};

}  // namespace rans
