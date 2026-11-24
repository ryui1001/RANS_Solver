#pragma once
// ============================================================================
// ① 役割 (Role):
//    スカラー 1 成分の面値再構成（1 次風上と一般化 κ-MUSCL + 勾配制限関数）の
//    抽象 API と部品群。面ごとの両側値 phi_L / phi_R をまとめて埋める。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::ScalarReconstructor: reconstruct()（全 face 一括）
//    - class rans::FirstOrderScalarReconstructor:
//      phi_L = phi_R = q[owner]（全面・補正ゼロの退化形）
//    - class rans::MusclScalarReconstructor:
//      q_{f,L} = q_L + φ_L[(1−κ)(∇q)_L·r_L + (κ/2)(q_R − q_L)]
//      q_{f,R} = q_R + φ_R[(1−κ)(∇q)_R·r_R + (κ/2)(q_L − q_R)]
//      r_L = x_f − x_L、r_R = x_f − x_R、既定 κ = 0（MUSCL2 線形外挿）。
//      BC 境界面は phi_R = external[fi]、preserve 境界面は両側 q[owner]。
//      （van Leer / Blazek 一般化 κ-スキーム、立石敦 (2015) §4.1.2）
//    - 配列はすべて mesh.faces.size() 長・添字は mesh.faces の index に統一。
//      external[fi] は内部面で未使用、bc_flag[fi] は BC 登録 = 1 / preserve = 0。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 2
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md 6.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (van Leer / Blazek 一般化 κ-スキーム)
// ============================================================================
#include <memory>
#include <span>
#include <vector>

#include "rans/mesh/mesh.hpp"
#include "rans/turb/scalar_slope_limiter.hpp"

namespace rans {

class ScalarReconstructor {
 public:
  virtual ~ScalarReconstructor() = default;

  // q / grad3 はセル値（grad3[3c+k] = ∂q/∂x_k）。external / bc_flag は面値。
  // phi_L / phi_R は出力（面値）。長さ不一致は SolverError(ErrCode::CountMismatch)。
  // 内部面: 上式の κ-MUSCL。BC 境界面: owner 側再構成 + phi_R = external[fi]。
  // preserve 境界面: phi_L = phi_R = q[owner]（1 次のまま・補正ゼロ）。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): スパンは役割名で区別する統一 API。
  virtual void reconstruct(const Mesh& mesh, std::span<const double> q,
                           std::span<const double> grad3, std::span<const double> external,
                           std::span<const double> bc_flag, std::span<double> phi_L,
                           std::span<double> phi_R) const = 0;
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

// 全面で両側とも owner 値。1 次離散のリテラル検証と 2 次系の切り分けに使う製品部品。
class FirstOrderScalarReconstructor final : public ScalarReconstructor {
 public:
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 基底クラスと同じ統一 API。
  void reconstruct(const Mesh& mesh, std::span<const double> q,
                   std::span<const double> grad3, std::span<const double> external,
                   std::span<const double> bc_flag, std::span<double> phi_L,
                   std::span<double> phi_R) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

class MusclScalarReconstructor final : public ScalarReconstructor {
 public:
  explicit MusclScalarReconstructor(std::unique_ptr<ScalarSlopeLimiter> limiter,
                                    double kappa = 0.0);

  double kappa() const { return kappa_; }

  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 基底クラスと同じ統一 API。
  void reconstruct(const Mesh& mesh, std::span<const double> q,
                   std::span<const double> grad3, std::span<const double> external,
                   std::span<const double> bc_flag, std::span<double> phi_L,
                   std::span<double> phi_R) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)

 private:
  std::unique_ptr<ScalarSlopeLimiter> limiter_;
  double kappa_;
  // 制限関数は reconstruct() 冒頭で 1 回だけ呼ぶ（面ループ内では読むだけ）。
  mutable std::vector<double> phi_;
};

}  // namespace rans
