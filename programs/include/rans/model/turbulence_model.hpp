#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流渦粘性閉包モデル（層流モデルおよび将来の SA / k-ω SST 等）の抽象 API。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::TurbulenceModel: compute_eddy_viscosity()（Ω 計算用に ∇v を追加）
//    - class rans::LaminarModel: μ_t = 0, κ_t = 0（∇v は無視して挙動不変）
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

  // 3D 速度勾配テンソル (∇u, ∇v, ∇w) から 3D 渦度・ひずみを用いる。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 共通閉包 API
  virtual void compute_eddy_viscosity(
      const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
      std::span<const double> grad_u, std::span<const double> grad_v,
      std::span<const double> grad_w,
      std::span<const double> mu_mol,
      std::span<double> mu_t_out, std::span<double> kappa_t_out) const = 0;
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

class LaminarModel final : public TurbulenceModel {
 public:
  // 層流モデルは速度勾配を無視し、μ_t = 0, κ_t = 0 を返す。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 共通閉包 API
  void compute_eddy_viscosity(
      const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
      std::span<const double> grad_u, std::span<const double> grad_v,
      std::span<const double> grad_w,
      std::span<const double> mu_mol,
      std::span<double> mu_t_out,
      std::span<double> kappa_t_out) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

}  // namespace rans
