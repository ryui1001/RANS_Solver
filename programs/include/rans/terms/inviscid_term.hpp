#pragma once
// ============================================================================
// ① 役割 (Role):
//    基礎方程式の非粘性流束項（再構成＋リーマンソルバ＋残差・スペクトル半径蓄積）を担う部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::InviscidTerm
//    - accumulate(): R_inv(Q) = Σ_f F_inv(Q_L, Q_R) · ΔS_f および λ_inv を蓄積
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2
// ============================================================================
#include <memory>
#include <span>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/inviscid_flux.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/recon/reconstructor.hpp"

namespace rans {

class InviscidTerm {
 public:
  InviscidTerm(std::unique_ptr<Reconstructor> recon,
               std::unique_ptr<InviscidFlux> flux);

  // prim は EquationSystem が 1 残差評価につき 1 回だけ変換したセル基本状態量。
  void accumulate(const Mesh& mesh, const IdealGas& gas,
                  const StateField& states, std::span<const Primitive> prim,
                  ResidualWorkspace& ws);

  const InviscidFlux& flux() const { return *flux_; }
  const Reconstructor& reconstructor() const { return *recon_; }

 private:
  std::unique_ptr<Reconstructor> recon_;
  std::unique_ptr<InviscidFlux> flux_;
  std::vector<Conservative> qL_;
  std::vector<Conservative> qR_;
  // Reconstructor が作り終えた面の基本状態量。流束側は to_primitive をやめてこれを使う
  // （docs/s5_perf_design.md §5 A4）。境界面スロットは未使用。
  std::vector<Primitive> wL_;
  std::vector<Primitive> wR_;
};

}  // namespace rans
