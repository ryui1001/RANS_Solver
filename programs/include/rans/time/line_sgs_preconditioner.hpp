#pragma once
// ============================================================================
// ① 役割 (Role):
//    壁法線方向 Block-Thomas 直接法 + 主流方向対称 Line Gauss-Seidel（Line-SGS）前処理部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::LineSgsPreconditioner : BlockJacobiPreconditioner
//    - (D_x + L_x) D_x^{-1} (D_x + U_x) x = rhs, D_x = 壁法線 5x5 ブロック三重対角行列
//    - 構造格子次元 (nx, ny) 時は Line-SGS 適用、非構造格子時は 5x5 Block Jacobi へフォールバック
//    - set_parallel_columns(true)（既定 false・opt-in）: 列ごとの build 分解と
//      非 streamwise apply を列単位並列化。列間独立なのでスレッド数非依存・ビット一致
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

  const char* scheme_name() const override {
    return !structured_ok_ ? "block_jacobi_fallback"
                           : (streamwise_sgs_ ? "line_sgs_blockthomas_xgs" : "line_sgs_blockthomas");
  }

  // Task 9 (opt-in): true のとき build の列組立・Block-Thomas 分解と、
  // streamwise_sgs=false の apply 列求解を並列化する。列は互いに独立で
  // 列内演算順も変えないため、ON でも OFF とビット一致・スレッド数非依存。
  // streamwise の x 方向前後進 Gauss-Seidel は列が結合するので逐次のまま。
  void set_parallel_columns(bool on) { parallel_columns_ = on; }
  bool parallel_columns() const { return parallel_columns_; }

 private:
  struct LineEdge {
    long long face = -1;
    long long other = -1;
    double sign = 1.0;
  };

  void ensure_line_cache(const Mesh& mesh);
  void solve_col(int i, const double* col_rhs, double* col_out) const;

  bool streamwise_sgs_ = true;
  bool parallel_columns_ = false;
  const Mesh* line_cached_mesh_ = nullptr;
  int nx_ = 0;
  int ny_ = 0;
  bool structured_ok_ = false;

  std::vector<LineEdge> y_minus_, y_plus_, x_minus_, x_plus_;
  std::vector<M5> line_K_, line_U_, line_Bp_inv_;
  std::vector<M5> line_Lx_, line_Ux_;
  std::vector<char> line_ok_;
  // Task 9: 従来ここにあった mutable スクラッチ（line_work_/line_rhs_scratch_/
  // line_sol_scratch_/b_l_u_scratch_）はスレッド別 thread_local へ移行済み
  // （共有 mutable スクラッチは列並列時のデータ競合源。→ .cpp の LineScratch）。
};

}  // namespace rans
