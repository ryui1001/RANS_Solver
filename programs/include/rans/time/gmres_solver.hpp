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
  std::vector<std::vector<double>> V_;
  std::vector<std::vector<double>> H_;
  std::vector<double> cs_, sn_, g_, y_;
};

}  // namespace rans
