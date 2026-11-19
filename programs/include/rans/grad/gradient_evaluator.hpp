#pragma once
// ============================================================================
// ① 役割 (Role):
//    粘性流束・乱流項が使用するセル中心空間勾配 (∇u, ∇v, ∇w, ∇T) 評価部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::GradientEvaluator: compute_gradients() (セル一括評価)
//    - class rans::LeastSquaresGradient: (A^T A)^+ A^T Δq (3x3 Jacobi 擬似逆行列)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.3
// ============================================================================
#include <array>
#include <span>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/grad/ls_stencil.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

class GradientEvaluator {
 public:
  virtual ~GradientEvaluator() = default;

  virtual void compute_gradients(
      const Mesh& mesh, std::span<const Primitive> prim,
      std::vector<double>& grad_u, std::vector<double>& grad_v,
      std::vector<double>& grad_w, std::vector<double>& grad_T) const = 0;
};

class LeastSquaresGradient final : public GradientEvaluator {
 public:
  explicit LeastSquaresGradient(const Mesh& mesh);

  void compute_gradients(
      const Mesh& mesh, std::span<const Primitive> prim,
      std::vector<double>& grad_u, std::vector<double>& grad_v,
      std::vector<double>& grad_w, std::vector<double>& grad_T) const override;

 private:
  long long n_cells_ = 0;
  // 幾何ステンシルは共通部品 build_ls_stencils の出力（docs/s5_perf_design.md §6 Task 5）。
  std::vector<LsStencil> stencils_;
};

}  // namespace rans
