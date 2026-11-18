#pragma once
// ============================================================================
// ① 役割 (Role):
//    熱量的に完全な理想気体の物性値および保存量⇔原始変数変換を提供する部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::IdealGas (γ, R, Pr, cp = γR/(γ-1), cv = R/(γ-1))
//    - to_primitive(): p = (γ-1)(ρE - 0.5ρ|v|^2), T = p/(ρR), a = sqrt(γp/ρ)
//    - to_conservative(): ρE = p/(γ-1) + 0.5ρ|v|^2
//    - to_primitive_batch(): セル配列一括変換（ループ内仮想関数ゼロ）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §7.1
//    - docs/refactoring_implementation_plan.md Review Focus #1, Task 1
// ============================================================================
#include <span>
#include <vector>

#include "rans/core/state.hpp"

namespace rans {

class IdealGas {
 public:
  IdealGas(double gamma, double R, double Pr = 0.72);

  double gamma() const { return gamma_; }
  double R() const { return R_; }
  double Pr() const { return Pr_; }
  double cp() const { return gamma_ * R_ / (gamma_ - 1.0); }
  double cv() const { return R_ / (gamma_ - 1.0); }

  Primitive to_primitive(const Conservative& u, long long cell = -1) const;
  Conservative to_conservative(const Primitive& w, long long cell = -1) const;
  void to_primitive_batch(std::span<const Conservative> states,
                          std::vector<Primitive>& out) const;

 private:
  double gamma_;
  double R_;
  double Pr_;
};

}  // namespace rans
