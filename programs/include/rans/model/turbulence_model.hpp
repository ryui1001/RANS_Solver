#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流渦粘性閉包モデル（層流モデルおよび将来の SA / k-ω SST 等）の抽象 API。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::TurbulenceModel: compute_eddy_viscosity()
//    - class rans::LaminarModel: μ_t = 0, κ_t = 0
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §5, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.6
// ============================================================================
#include <span>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

class TurbulenceModel {
 public:
  virtual ~TurbulenceModel() = default;

  virtual void compute_eddy_viscosity(
      const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
      std::span<const double> grad_u, std::span<const double> mu_mol,
      std::span<double> mu_t_out, std::span<double> kappa_t_out) const = 0;
};

class LaminarModel final : public TurbulenceModel {
 public:
  void compute_eddy_viscosity(
      const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
      std::span<const double> grad_u, std::span<const double> mu_mol,
      std::span<double> mu_t_out,
      std::span<double> kappa_t_out) const override;
};

}  // namespace rans
