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
  int restart = 360;
  int max_iter = 360;
  double tol = 1e-3;
  int reorth_passes = 2;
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
  std::size_t n_ = 0;   // vbuf_ 1 本分の長さ（solve 開始時に設定）
  std::size_t ld_ = 0;  // hbuf_ の leading dimension = v 本数

  void ensure_basis(std::size_t n_vecs, std::size_t n_unknowns);
  double* v(std::size_t i) { return vbuf_.data() + i * n_; }
  double* h(std::size_t i) { return hbuf_.data() + i * ld_; }
};

}  // namespace rans
