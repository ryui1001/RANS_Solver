// ============================================================================
// ① 役割 (Role):
//    右前処理付きリスタート GMRES(m) 法の実装（Arnoldi 直交化・Givens 最小二乗求解）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - GmresSolver::solve(): 再直交化付き Modified Gram-Schmidt + Givens 回転 + 真残差再計算
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
// ============================================================================
#include "rans/time/gmres_solver.hpp"

#include <algorithm>
#include <cmath>

namespace rans {
namespace {

inline void givens_rotation(double a, double b, double* cs, double* sn) {
  const double r = std::hypot(a, b);
  if (r == 0.0) {
    *cs = 1.0;
    *sn = 0.0;
  } else {
    *cs = a / r;
    *sn = b / r;
  }
}

}  // namespace

double GmresSolver::dot(std::span<const double> a, std::span<const double> b) {
  double s = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}

double GmresSolver::norm2(std::span<const double> a) {
  return std::sqrt(dot(a, a));
}

void GmresSolver::axpy(double a, std::span<const double> x, std::vector<double>& y) {
  for (std::size_t i = 0; i < x.size(); ++i) y[i] += a * x[i];
}

void GmresSolver::ensure_basis(std::size_t n_vecs, std::size_t n_unknowns) {
  n_ = n_unknowns;
  ld_ = n_vecs;
  // 再確保が必要なのは必要な範囲が初めて、または拡大したときだけ。
  if (vbuf_.size() < n_vecs * n_unknowns) vbuf_.assign(n_vecs * n_unknowns, 0.0);
  if (hbuf_.size() < n_vecs * n_vecs) hbuf_.assign(n_vecs * n_vecs, 0.0);
  // 使い回しでも前回 solve の残値を Arnoldi 直交化に混ぜないため、使用範囲を必ず 0 クリアする。
  std::fill(vbuf_.begin(), vbuf_.begin() + static_cast<std::ptrdiff_t>(n_vecs * n_unknowns), 0.0);
  std::fill(hbuf_.begin(), hbuf_.begin() + static_cast<std::ptrdiff_t>(n_vecs * n_vecs), 0.0);
}

GmresResult GmresSolver::solve(std::span<const double> b, std::vector<double>& x,
                               const LinearOp& matvec, const LinearOp& precond_apply,
                               const GmresConfig& cfg) {
  const std::size_t n = b.size();
  const double beta0 = norm2(b);
  x.assign(n, 0.0);
  GmresResult res_out{0, beta0, beta0};
  if (beta0 == 0.0) return res_out;

  const int restart = std::max(2, cfg.restart);
  const int max_iter = std::max(1, cfg.max_iter);
  const int reorth = std::max(1, cfg.reorth_passes);

  ysol_.assign(n, 0.0);
  r_.assign(b.begin(), b.end());
  double beta = beta0;

  while (res_out.matvecs < max_iter && beta > cfg.tol * beta0) {
    const int m = std::min(restart, max_iter - res_out.matvecs);
    ensure_basis(static_cast<std::size_t>(m) + 1, n);
    for (std::size_t i = 0; i < n; ++i) v(0)[i] = r_[i] / beta;

    cs_.assign(static_cast<std::size_t>(m) + 1, 0.0);
    sn_.assign(static_cast<std::size_t>(m) + 1, 0.0);
    g_.assign(static_cast<std::size_t>(m) + 2, 0.0);
    g_[0] = beta;

    int k = 0;
    double res = beta;
    while (k < m && res > cfg.tol * beta0) {
      matvec(std::span<const double>(v(static_cast<std::size_t>(k)), n), w_);
      ++res_out.matvecs;

      for (int pass = 0; pass < reorth; ++pass) {
        for (int i = 0; i <= k; ++i) {
          const std::size_t ui = static_cast<std::size_t>(i);
          const double hi = dot(w_, std::span<const double>(v(ui), n));
          axpy(-hi, std::span<const double>(v(ui), n), w_);
          h(ui)[static_cast<std::size_t>(k)] += hi;
        }
      }

      const double hn = norm2(w_);
      h(static_cast<std::size_t>(k) + 1)[static_cast<std::size_t>(k)] = hn;
      if (hn > 0.0) {
        const double inv_hn = 1.0 / hn;
        double* vnext = v(static_cast<std::size_t>(k) + 1);
        for (std::size_t i = 0; i < n; ++i) vnext[i] = w_[i] * inv_hn;
      }

      for (int i = 0; i < k; ++i) {
        const std::size_t ui = static_cast<std::size_t>(i);
        const std::size_t uk = static_cast<std::size_t>(k);
        const double t = cs_[ui] * h(ui)[uk] + sn_[ui] * h(ui + 1)[uk];
        h(ui + 1)[uk] = -sn_[ui] * h(ui)[uk] + cs_[ui] * h(ui + 1)[uk];
        h(ui)[uk] = t;
      }

      const std::size_t uk = static_cast<std::size_t>(k);
      double c = 0.0, s = 0.0;
      givens_rotation(h(uk)[uk], h(uk + 1)[uk], &c, &s);
      cs_[uk] = c;
      sn_[uk] = s;
      h(uk)[uk] = c * h(uk)[uk] + s * h(uk + 1)[uk];
      h(uk + 1)[uk] = 0.0;
      g_[uk + 1] = -s * g_[uk];
      g_[uk] = c * g_[uk];
      res = std::fabs(g_[uk + 1]);
      ++k;
    }

    y_.assign(static_cast<std::size_t>(k), 0.0);
    for (int i = k - 1; i >= 0; --i) {
      const std::size_t ui = static_cast<std::size_t>(i);
      double s = g_[ui];
      for (int j = i + 1; j < k; ++j) {
        s -= h(ui)[static_cast<std::size_t>(j)] * y_[static_cast<std::size_t>(j)];
      }
      y_[ui] = s / h(ui)[ui];
    }
    for (int i = 0; i < k; ++i) {
      axpy(y_[static_cast<std::size_t>(i)],
           std::span<const double>(v(static_cast<std::size_t>(i)), n), ysol_);
    }

    matvec(ysol_, r_);
    for (std::size_t i = 0; i < n; ++i) r_[i] = b[i] - r_[i];
    beta = norm2(r_);
    ++res_out.matvecs;
  }

  precond_apply(ysol_, x);
  res_out.final_norm = beta;
  return res_out;
}

}  // namespace rans
