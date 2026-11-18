#pragma once
// ============================================================================
// ① 役割 (Role):
//    Rusanov (LLF) 数値流束および診断用中心差分流束の面一括評価部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::RusanovFlux : InviscidFlux
//      F_{1/2} = 1/2 (F(Q_L) + F(Q_R) - σ λ_max (Q_R - Q_L))
//    - class rans::CentralFlux : InviscidFlux (診断ベースライン)
//      F_{1/2} = 1/2 (F(Q_L) + F(Q_R))
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §5, §7.1
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"

namespace rans {

class RusanovFlux final : public InviscidFlux {
 public:
  explicit RusanovFlux(double speed_safety = 1.0);

  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL,
                     std::span<const Conservative> qR,
                     std::span<const Primitive> wL,
                     std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;

  Flux5 evaluate_single(const IdealGas& gas, const Conservative& qL,
                        const Conservative& qR, const double n[3],
                        double area, double* spec_rad_out = nullptr) const override;

 private:
  double speed_safety_;
};

class CentralFlux final : public InviscidFlux {
 public:
  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL,
                     std::span<const Conservative> qR,
                     std::span<const Primitive> wL,
                     std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;

  Flux5 evaluate_single(const IdealGas& gas, const Conservative& qL,
                        const Conservative& qR, const double n[3],
                        double area, double* spec_rad_out = nullptr) const override;
};

}  // namespace rans
