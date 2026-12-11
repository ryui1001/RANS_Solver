#pragma once
// ============================================================================
// ① 役割 (Role):
//    平均流 (5 変数) と乱流輸送 (0/1/2 変数) を NV=5/6/7 の単一状態ベクトルへ統合し、
//    Matrix-Free Jacobian-Free Newton-Krylov (JFNK) で完全連成求解する陰解法部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - enum class rans::CoupledPrecondMode { Decoupled, FullBlock }
//    - struct rans::CoupledJfnkConfig / CoupledJfnkReport
//    - class rans::CoupledNewtonKrylovSolver:
//      * Chisholm & Zingg (2009) 変数スケーリング S_row (V/Δt + J) S_col x̂ = -S_row R(u)
//      * Ceze & Fidkowski (2015) Constrained PTC（正値・相対変化上限付きバックトラック + 適応 CFL）
//      * Decoupled（5x5 Line-SGS + 乱流対角） / FullBlock（NVxNV 全結合ブロック前処理）切替
// ③ 対応する設計書セクション (Design Reference):
//    - docs/theory_redesign_reference.md §4 (W6-02)
//    - docs/redesign_traceability.md W6-02
// ============================================================================
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/time/dual_time.hpp"
#include "rans/time/gmres_solver.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

enum class CoupledPrecondMode {
  Decoupled,  // 平均流 5x5 Line-SGS + 乱流スカラー対角前処理
  FullBlock,  // セル別 NVxNV 全結合ブロック前処理（平均流–乱流交差微分込み）
};

struct CoupledJfnkConfig {
  int n_vars = 5;  // 5: 層流, 6: SA / SA-neg, 7: SST k-ln(ω)
  CoupledPrecondMode precond_mode = CoupledPrecondMode::Decoupled;
  double cfl0 = 10.0;
  double cfl_max = 1.0e8;
  double cfl_min = 0.1;
  double cfl_growth = 1.5;
  double cfl_shrink = 0.5;
  double max_rel_change = 0.25;  // Constrained PTC: ρ, p の 1 step 最大相対変化
  double fd_eps = 1.0e-7;        // JFNK 方向微分刻み
  int max_steps = 40;
  double residual_tol = 1.0e-8;
  double inner_rel_tol = 0.0;    // >0 のとき initial_residual * inner_rel_tol で内部反復を終了
  int max_line_search = 10;
  bool allow_negative_turb0 = false;  // SA-neg では true, SST k では false
  bool allow_negative_turb1 = true;   // SST ln(ω) では true, 生 ω では false
  GmresConfig gmres{.restart = 40, .max_iter = 40, .tol = 1.0e-2};
};

struct CoupledJfnkReport {
  int steps = 0;
  int total_gmres_matvecs = 0;
  int total_backtracks = 0;
  double initial_residual = 0.0;
  double final_residual = 0.0;
  double final_cfl = 0.0;
  bool converged = false;
  bool aborted = false;
};

class CoupledNewtonKrylovSolver {
 public:
  explicit CoupledNewtonKrylovSolver(CoupledJfnkConfig cfg = {});

  // NV=5 (層流) または NV=6/7 (SA-neg / SST k-ln(ω)) の完全連成 JFNK 求解を実行する。
  // NV > 5 のときは transport と turb が非 null かつ turb->n_scalars() == NV - 5。
  // dual_time != nullptr かつ coeffs.active() のときは BDF1/BDF2 物理時間項を付加する。
  CoupledJfnkReport solve(const Mesh& mesh, const IdealGas& gas,
                          EquationSystem& eq, StateField& states,
                          ScalarTransport* transport = nullptr,
                          TurbField* turb = nullptr,
                          const DualTimeState* dual_time = nullptr);

  const CoupledJfnkConfig& config() const { return cfg_; }

 private:
  CoupledJfnkConfig cfg_;
  GmresSolver gmres_;
  LineSgsPreconditioner mean_precond_;
  ResidualWorkspace ws_;
  std::vector<Primitive> prim_;
  std::vector<double> mu_mol_buf_;
};

}  // namespace rans
