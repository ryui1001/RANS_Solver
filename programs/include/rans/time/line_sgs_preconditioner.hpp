#pragma once
// ============================================================================
// ① 役割 (Role):
//    壁法線方向 Block-Thomas 直接法 + 主流方向対称 Line Gauss-Seidel（Line-SGS）前処理部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::LineSgsPreconditioner : BlockJacobiPreconditioner
//    - (D_x + L_x) D_x^{-1} (D_x + U_x) x = rhs, D_x = 壁法線 5x5 ブロック三重対角行列
//    - PrecondOptions.nsweeps > 1 で同スイープの対称 GS 反復へ一般化（既定 1＝従来動作）
//    - 構造格子および壁法線鎖を抽出できる非構造格子（曲壁・段差マルチブロック等）で
//      Line-SGS を適用、鎖検出不能時（O グリッド・任意非構造）は 5x5 Block Jacobi へフォールバック
//    - set_parallel_columns(true)（既定 false・opt-in）: 列ごとの build 分解と
//      非 streamwise apply を列単位並列化。列間独立なのでスレッド数非依存・ビット一致
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §6.2, §7.1
//    - docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §6.5, §7.5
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
    if (!structured_ok_) return "block_jacobi_fallback";
    if (!streamwise_sgs_) return "line_sgs_blockthomas";
    if (scheme_ == StreamScheme::RedBlackGS)
      return nsweeps_ > 1 ? "line_sgs_blockthomas_rbgs_ns" : "line_sgs_blockthomas_rbgs";
    return nsweeps_ > 1 ? "line_sgs_blockthomas_xgs_ns" : "line_sgs_blockthomas_xgs";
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
  // nsweeps>1 の追加 SGS スイープ：現在の x に対する完全残差
  // r = rhs − (Ay + L_x + U_x) x を作って x_i += Ay_i^{-1} r_i を列ごとに適用。
  // sweep 0（高速経路）と同じ A x = rhs に対する Gauss-Seidel 更新の続き。
  void gs_col_full(int i, const double* rhs, double* out) const;
  // RedBlackGS 1 スイープ = 赤列 phase → 黒列 phase。各列は y 三重対角（Block-Thomas）を
  // 直接解し、x 隣接列は phase 開始時の最新値で結合项を補正（同色列は互いに独立 →
  // phase 内を列並列化しても決定論的・スレッド数非依存）。
  void rbgs_sweep(const double* rhs, double* out) const;
  // s == 0 (out == 0 開始) 専用高速 Red-Black スイープ（ゼロ行列ベクトル積を省略）。
  void rbgs_sweep_first(const double* rhs, double* out) const;

  bool streamwise_sgs_ = true;
  bool parallel_columns_ = true;
  int nsweeps_ = 1;  // 主流 SGS スイープ数（既定 1・PrecondOptions.nsweeps から）
  StreamScheme scheme_ = StreamScheme::SymmetricLineGS;  // 主流方式（既定＝現行）
  const Mesh* line_cached_mesh_ = nullptr;
  int nx_ = 0;
  int ny_ = 0;
  bool structured_ok_ = false;
  bool rb_safe_ = false;         // 全 x 隣接が異なる列偶奇なら Red-Black 列並列が厳密無競合
  bool uniform_x_fast_ = false;  // 構造 x-fast 矩形格子なら既存 stride 直接経路を使用

  // 非構造 v2 壁法線鎖 CSR（列 i のセルは col_cells_[col_offsets_[i] .. col_offsets_[i+1])）
  std::vector<int> col_offsets_;
  std::vector<long long> col_cells_;
  std::vector<int> cell_col_;
  std::vector<int> cell_y_slot_;

  std::vector<LineEdge> y_minus_, y_plus_, x_minus_, x_plus_;
  std::vector<M5> line_K_, line_U_, line_Bp_inv_;
  std::vector<M5> line_Lx_, line_Ux_;
  std::vector<M5> line_Ly_;  // nsweeps>1 の残差評価用（元の y 対下ブロック・factor 不変）
  std::vector<char> line_ok_;
  // Task 9: 従来ここにあった mutable スクラッチ（line_work_/line_rhs_scratch_/
  // line_sol_scratch_/b_l_u_scratch_）はスレッド別 thread_local へ移行済み
  // （共有 mutable スクラッチは列並列時のデータ競合源。→ .cpp の LineScratch）。
};

}  // namespace rans
