#pragma once
// ============================================================================
// ① 役割 (Role):
//    壁法線方向 Block-Thomas 直接法 + 主流方向対称 Line Gauss-Seidel（Line-SGS）前処理部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::LineSgsPreconditioner : BlockJacobiPreconditioner
//    - (D_x + L_x) D_x^{-1} (D_x + U_x) x = rhs, D_x = 壁法線 5x5 ブロック三重対角行列
//    - 構造格子次元 (nx, ny) 時は Line-SGS 適用、非構造格子時は 5x5 Block Jacobi へフォールバック
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include <array>
#include <vector>

#include "rans/time/newton_preconditioner.hpp"

namespace rans {

class LineSgsPreconditioner final : public BlockJacobiPreconditioner {
 public:
  explicit LineSgsPreconditioner(PrecondOptions opt = {}, bool streamwise_sgs = true);

  void build(const Mesh& mesh, const IdealGas& gas,
             const StateField& states, std::span<const Primitive> prim,
             const std::vector<double>* mu_eff,
             const std::vector<double>* kappa_eff,
             double ptc_diag) override;

  void apply_raw(std::span<const double> rhs, std::vector<double>& out) const override;

  int inferred_nx() const { return nx_; }
  int inferred_ny() const { return ny_; }

 private:
  struct LineEdge {
    long long face = -1;
    long long other = -1;
    double sign = 1.0;
  };

  void ensure_line_cache(const Mesh& mesh);
  void solve_col(int i, const double* col_rhs, double* col_out) const;

  bool streamwise_sgs_ = true;
  const Mesh* line_cached_mesh_ = nullptr;
  int nx_ = 0;
  int ny_ = 0;
  bool structured_ok_ = false;

  std::vector<LineEdge> y_minus_, y_plus_, x_minus_, x_plus_;
  std::vector<M5> line_K_, line_U_, line_Bp_inv_;
  std::vector<M5> line_Lx_, line_Ux_;
  std::vector<char> line_ok_;
  std::vector<M5> b_scratch_, l_scratch_, u_scratch_;
  mutable std::vector<std::array<double, 5>> line_work_;
  mutable std::vector<double> line_rhs_scratch_, line_sol_scratch_;
};

}  // namespace rans
