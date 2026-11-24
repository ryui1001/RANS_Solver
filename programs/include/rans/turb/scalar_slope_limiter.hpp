#pragma once
// ============================================================================
// ① 役割 (Role):
//    スカラー 1 成分の MUSCL 再構成用勾配制限関数（Slope Limiter）の抽象 API と
//    Venkatakrishnan 型実装。既存 5 成分版とは独立に φ を n_cells 個だけ返す。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::ScalarSlopeLimiter: compute_limiters()（セル一括処理）
//    - class rans::ScalarVenkatakrishnanLimiter:
//      φ = min_f (r² + 2r + η²)/(r² + r + 2 + η²)、r = Δ_ext/Δ_f、
//      η² = (Kh)³/Δ_f²（立石敦 (2015) 第4章 §4.1.2 式(4.25) 系）。
//      Δ_f = (∇q·n_f)·s_f、Δ_ext = q_max − q_c（Δ_f>0）または q_min − q_c（Δ_f<0）。
//      grad3[3c+k] = ∂q/∂x_k（LeastSquaresGradient::compute_scalar_gradients と同一 layout）。
//    - φ = 1 の無制限版は製品ヘッダへ置かない（設計書 6.2、Gate 内の検証部品とする）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 1
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md 6.2
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (式4.25)
// ============================================================================
#include <cstddef>
#include <span>
#include <vector>

#include "rans/mesh/mesh.hpp"
#include "rans/recon/slope_limiter.hpp"

namespace rans {

class ScalarSlopeLimiter {
 public:
  virtual ~ScalarSlopeLimiter() = default;

  // q: n_cells、grad3: 3*n_cells、phi_out: n_cells（各要素は [0,1]）。
  // 長さ不一致は SolverError(ErrCode::CountMismatch)。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): スパンは役割名で区別する統一 API。
  virtual void compute_limiters(const Mesh& mesh, std::span<const double> q,
                                std::span<const double> grad3,
                                std::span<double> phi_out) const = 0;
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

class ScalarVenkatakrishnanLimiter final : public ScalarSlopeLimiter {
 public:
  explicit ScalarVenkatakrishnanLimiter(double k = 1.0);

  double k() const { return k_; }

  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 基底クラスと同じ統一 API。
  void compute_limiters(const Mesh& mesh, std::span<const double> q,
                        std::span<const double> grad3,
                        std::span<double> phi_out) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)

 private:
  double k_;
  // 近傍 min/max と η³ の作業領域。compute_limiters() の途中で全要素を書き直すため
  // 前回の残値は結果に影響しない。セル別スロットのみを書き込む。
  mutable std::vector<double> q_min_;
  mutable std::vector<double> q_max_;
  mutable std::vector<double> eps3_;
  mutable LimiterCsrCache csr_;
};

}  // namespace rans
