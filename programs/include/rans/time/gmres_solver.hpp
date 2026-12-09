#pragma once
// ============================================================================
// ① 役割 (Role):
//    右前処理付き GMRES(m) 線形ソルバ（Modified Gram-Schmidt 再直交化・Givens 回転）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::GmresConfig, struct rans::GmresResult
//    - class rans::GmresSolver: solve(b, x, matvec, precond_apply, cfg)
//    - (J P^{-1}) y = b, x = P^{-1} y
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
// ============================================================================
#include <functional>
#include <span>
#include <vector>

namespace rans {

struct GmresConfig {
  // restart/max_iter 既定 120（2026-11-21 restart スキャン採用・基準は事前宣言値のまま）:
  // 本番 Blasius 受入モード（格子連続・tol 1e-8・polish 込み・6スレッド）で
  // 360→120 は 3 格子合計収束 wall 2170→1134 s（-48%）、全格子 ratio<=1e-8 収束維持。
  // 80 は coarse 格子で 300 steps 内収束失敗（ratio 1.8e-6）で不採用。メモリは
  // GMRES 基底 =(m+1)×5cell×8B が支配的で 600 万 cells 換算 360:~118GB→120:~63GB。
  // 実測表: docs/s5_implementation.md「restart スキャン」節 / results/S5/perf/restart_sweep/。
  int restart = 120;
  int max_iter = 120;
  double tol = 1e-3;
  int reorth_passes = 2;
  // Task 8 (opt-in): dot を固定順序ブロック部分和（4096 要素/ブロック、昇順合成）で
  // 並列化する。スレッド数には依らないが丸め順序が直列 1 本ループと異なるため
  // Arnoldi の収束経路が変わりうる。既定 false = 従来とビット一致。
  bool parallel_reductions = false;
};

struct GmresResult {
  int matvecs = 0;
  double initial_norm = 0.0;
  double final_norm = 0.0;
};

class GmresSolver {
 public:
  using LinearOp = std::function<void(std::span<const double>, std::vector<double>&)>;

  static double dot(std::span<const double> a, std::span<const double> b);
  static double norm2(std::span<const double> a);
  static void axpy(double a, std::span<const double> x, std::vector<double>& y);

  // Task 8: parallel=true のとき block dot（固定順序部分和・スレッド数非依存・
  // 直列とは丸め順が違う）と axpy の parallel_for 版（要素独立なので直列とビット一致）を使う。
  static double dot(std::span<const double> a, std::span<const double> b, bool parallel);
  static double norm2(std::span<const double> a, bool parallel);
  static void axpy(double a, std::span<const double> x, std::vector<double>& y, bool parallel);

  GmresResult solve(std::span<const double> b, std::vector<double>& x,
                    const LinearOp& matvec, const LinearOp& precond_apply,
                    const GmresConfig& cfg);

 private:
  std::vector<double> ysol_;
  std::vector<double> r_;
  std::vector<double> w_;
  // Arnoldi 基底とヘッセンベルク行列は平坦 1 本バッファで使い回す。
  //   vbuf_: (m+1) * n、hbuf_: (m+1) * (m+1)  （m は restart 反復数、n は未知数数）
  // size() が不足するときだけ再確保し、各 restart で使用範囲を 0 クリアする
  // （前回 solve の残値が Arnoldi 直交化に混入するのを防ぐ — docs/s5_perf_design.md §5 A2）。
  std::vector<double> vbuf_;
  std::vector<double> hbuf_;
  std::vector<double> cs_, sn_, g_, y_;
  std::vector<double> part_all_, htmp_;  // CGS2 並列直交化用再利用バッファ
  std::size_t n_ = 0;   // vbuf_ 1 本分の長さ（solve 開始時に設定）
  std::size_t ld_ = 0;  // hbuf_ の leading dimension = v 本数

  void ensure_basis(std::size_t n_vecs, std::size_t n_unknowns);
  double* v(std::size_t i) { return vbuf_.data() + i * n_; }
  double* h(std::size_t i) { return hbuf_.data() + i * ld_; }
};

}  // namespace rans
