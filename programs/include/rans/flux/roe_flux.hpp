#pragma once
// ============================================================================
// ① 役割 (Role):
//    Roe の近似リーマンソルバ (FDS)、Harten エントロピー修正、および Rieper (2011)
//    L²Roe 低マッハ数補正流束の面一括評価部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::RoeParams (entropy_fix_coeff, fix_acoustic_only, mach_cut)
//    - class rans::RoeFlux, class rans::LowMachRoeFlux : InviscidFlux
//      F_{1/2} = 1/2 (F(Q_L) + F(Q_R) - |A_Roe| ΔQ),
//      L²Roe: Δu_n* = z Δu_n, z = min(1, max(M_cut, max(M_L, M_R))) (Rieper 2011 Eq. 20-21)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §7.1, §7.2
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 / Rieper (2011) JCP 230
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"

namespace rans {

struct RoeParams {
  double entropy_fix_coeff = 0.1;
  bool fix_acoustic_only = true;
  double mach_cut = 0.0;
};

class RoeFlux final : public InviscidFlux {
 public:
  explicit RoeFlux(RoeParams params = {});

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
  RoeParams params_;
};

class LowMachRoeFlux final : public InviscidFlux {
 public:
  explicit LowMachRoeFlux(RoeParams params = {});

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
  RoeParams params_;
};

}  // namespace rans
