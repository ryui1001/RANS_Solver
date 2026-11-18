#pragma once
// ============================================================================
// ① 役割 (Role):
//    基礎方程式の外力・生成項（MMS 源項、将来の回転座標系 MRF / 乱流生成項等）の部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SourceTerm: accumulate() -> R_i -= ΔV_i S_i
//    - class rans::AnalyticSourceTerm: 任意関数によるセル積分源項の評価
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §5, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1
// ============================================================================
#include <functional>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

class SourceTerm {
 public:
  virtual ~SourceTerm() = default;

  // Subtracts cell-integrated source (ΔV_c * S_c) from ws.residual[c].
  virtual void accumulate(const Mesh& mesh, const IdealGas& gas,
                          const StateField& states, ResidualWorkspace& ws) const = 0;
};

class AnalyticSourceTerm final : public SourceTerm {
 public:
  // Callback returns cell-integrated source V*S for cell `c` and state `u`
  using Callback = std::function<Flux5(long long cell, const Conservative& u)>;

  explicit AnalyticSourceTerm(Callback fn);

  void accumulate(const Mesh& mesh, const IdealGas& gas,
                  const StateField& states, ResidualWorkspace& ws) const override;

 private:
  Callback fn_;
};

}  // namespace rans
