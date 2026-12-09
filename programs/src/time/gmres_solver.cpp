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

#include "rans/core/parallel_for.hpp"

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

// Task 8: dot の固定順序ブロック部分和パラメータ（docs/s5_perf_design.md §5 A6）。
// 1 ブロック 4096 要素（32KB）で並列に部分和を作り、昇順に 1 本足し上げる。
// 合成順がブロック数で決まりスレッド数に依らないため結果は決定的だが、
// 直列 1 本ループとは丸め順序が異なる（収束経路が変わりうる → opt-in 理由）。
constexpr std::size_t kDotBlock = 4096;
constexpr std::size_t kDotMaxBlocks = 1024;  // スタック部分和バッファ上限（8KB）
// MGS 内側で dot あたり 1 回 OpenMP 領域を作るため、この長さ未満ではチーム作成が
// 計算を上回る。65536 要素（512KB）は Zen 2 の L2 キャッシュ内に収まり AVX2 単スレッドが最速。
constexpr std::size_t kDotMinParallel = 65536;

}  // namespace

double GmresSolver::dot(std::span<const double> a, std::span<const double> b) {
  double s = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}

// Task 8: 固定順序ブロック部分和の dot。チャンク数・境界は n だけで決まり（スレッド数
// に依らない）、部分和は昇順で 1 本足し上げる → 何スレッドでもビット一致。
// 丸め順序が直列 1 本ループと違うため、parallel_reductions=true のときだけ使う。
double GmresSolver::dot(std::span<const double> a, std::span<const double> b, bool parallel) {
  if (!parallel || a.size() < kDotMinParallel) return dot(a, b);
  const std::size_t n = a.size();
  std::size_t nb = (n + kDotBlock - 1) / kDotBlock;
  if (nb == 0) return 0.0;
  if (nb > kDotMaxBlocks) nb = kDotMaxBlocks;
  const std::size_t chunk = (n + nb - 1) / nb;  // 依存: n のみ
  double part[kDotMaxBlocks];
#ifdef RANS_HAVE_OPENMP
  int nt = max_threads();
  if (nt > static_cast<int>(nb)) nt = static_cast<int>(nb);
  if (nt > 1) {
#pragma omp parallel for schedule(static) num_threads(nt)
    for (long long c = 0; c < static_cast<long long>(nb); ++c) {
      const std::size_t lo = static_cast<std::size_t>(c) * chunk;
      const std::size_t hi = std::min(n, lo + chunk);
      double s = 0.0;
      for (std::size_t i = lo; i < hi; ++i) s += a[i] * b[i];
      part[c] = s;
    }
  } else
#endif
  {
    for (std::size_t c = 0; c < nb; ++c) {
      const std::size_t lo = c * chunk;
      const std::size_t hi = std::min(n, lo + chunk);
      double s = 0.0;
      for (std::size_t i = lo; i < hi; ++i) s += a[i] * b[i];
      part[c] = s;
    }
  }
  double s = 0.0;
  for (std::size_t c = 0; c < nb; ++c) s += part[c];
  return s;
}

double GmresSolver::norm2(std::span<const double> a) {
  return std::sqrt(dot(a, a));
}

double GmresSolver::norm2(std::span<const double> a, bool parallel) {
  return std::sqrt(dot(a, a, parallel));
}

void GmresSolver::axpy(double a, std::span<const double> x, std::vector<double>& y) {
  for (std::size_t i = 0; i < x.size(); ++i) y[i] += a * x[i];
}

// Task 8: 要素別書き込みのみなので並列化しても直列とビット一致（スレッド数非依存）。
// dot と同じサイズガード: n が小さいと OpenMP 領域オーバヘッドが上回る
// （48×36・n=8640 で axpy のみ並列化が 0.81× 退行を実測 → ガード対象に含める）。
void GmresSolver::axpy(double a, std::span<const double> x, std::vector<double>& y,
                       bool parallel) {
  if (!parallel || x.size() < kDotMinParallel) return axpy(a, x, y);
  parallel_for(0, static_cast<long long>(x.size()), [&](long long i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    y[ui] += a * x[ui];
  });
}

void GmresSolver::ensure_basis(std::size_t n_vecs, std::size_t n_unknowns) {
  n_ = n_unknowns;
  ld_ = n_vecs;
  // 再確保が必要なのは必要な範囲が初めて、または拡大したときだけ。
  if (vbuf_.size() < n_vecs * n_unknowns) vbuf_.assign(n_vecs * n_unknowns, 0.0);
  if (hbuf_.size() < n_vecs * n_vecs) hbuf_.assign(n_vecs * n_vecs, 0.0);
  // vbuf_ の埋め直し 0 クリアは廃止（2026-11-19、n=61440・m=120 で約 59 MB/Newton 反復の無駄）。
  // 正当性: solve() 内で v(0) は r/beta で全要素、v(k+1) は w*inv_hn で全要素を書き、
  // 読み取り（matvec 入力・Arnoldi dot・解展開）は必ず現在の呼び出しの書き込み後。
  // hn==0（Krylov 空間枯渇）では Givens 後 res=0 となり、未書き込みの v(k+1) を
  // 読む前に内側ループが抜けるため旧データの混入は起きない。
  // hbuf_ は h(i,k) の += 還元（reorth 複数 pass）が先頭 0 を要求するため 0 クリア維持。
  std::fill(hbuf_.begin(), hbuf_.begin() + static_cast<std::ptrdiff_t>(n_vecs * n_vecs), 0.0);
}

GmresResult GmresSolver::solve(std::span<const double> b, std::vector<double>& x,
                               const LinearOp& matvec, const LinearOp& precond_apply,
                               const GmresConfig& cfg) {
  const std::size_t n = b.size();
  const bool par = cfg.parallel_reductions;  // Task 8: opt-in（既定 false = 従来とビット一致）
  const double beta0 = norm2(b, par);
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
    if (par && n >= kDotMinParallel) {
      parallel_for(0, static_cast<long long>(n), [&](long long i) {
        const std::size_t ui = static_cast<std::size_t>(i);
        v(0)[ui] = r_[ui] / beta;
      });
    } else {
      for (std::size_t i = 0; i < n; ++i) v(0)[i] = r_[i] / beta;
    }

    cs_.assign(static_cast<std::size_t>(m) + 1, 0.0);
    sn_.assign(static_cast<std::size_t>(m) + 1, 0.0);
    g_.assign(static_cast<std::size_t>(m) + 2, 0.0);
    g_[0] = beta;

    int k = 0;
    double res = beta;
    while (k < m && res > cfg.tol * beta0) {
      matvec(std::span<const double>(v(static_cast<std::size_t>(k)), n), w_);
      ++res_out.matvecs;

      bool have_hn = false;
      double hn_fused = 0.0;
      if (!par) {
        for (int pass = 0; pass < reorth; ++pass) {
          for (int i = 0; i <= k; ++i) {
            const std::size_t ui = static_cast<std::size_t>(i);
            const double hi = dot(w_, std::span<const double>(v(ui), n), false);
            axpy(-hi, std::span<const double>(v(ui), n), w_, false);
            h(ui)[static_cast<std::size_t>(k)] += hi;
          }
        }
      } else {
        // Blocked 4-way unrolled CGS2 with DGKS selective reorthogonalization and
        // single OpenMP parallel region across passes. Uses fixed block partitioning
        // (independent of thread count) for bit-exact thread-count determinism.
        const std::size_t nvecs = static_cast<std::size_t>(k) + 1;
        const std::size_t work = nvecs * n;
        const bool use_omp = (work >= 65536 && n >= 2048);
        htmp_.resize(nvecs);

        auto dot4_range = [&](std::size_t lo, std::size_t hi_idx, std::size_t b_idx,
                              std::size_t nb_stride, double* w_sq_out) {
          const double* __restrict__ wp = w_.data();
          if (w_sq_out != nullptr) {
            double wsq = 0.0;
            for (std::size_t j = lo; j < hi_idx; ++j) wsq += wp[j] * wp[j];
            *w_sq_out = wsq;
          }
          std::size_t i = 0;
          for (; i + 3 < nvecs; i += 4) {
            const double* __restrict__ v0 = v(i);
            const double* __restrict__ v1 = v(i + 1);
            const double* __restrict__ v2 = v(i + 2);
            const double* __restrict__ v3 = v(i + 3);
            double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
            for (std::size_t j = lo; j < hi_idx; ++j) {
              const double wj = wp[j];
              s0 += wj * v0[j];
              s1 += wj * v1[j];
              s2 += wj * v2[j];
              s3 += wj * v3[j];
            }
            part_all_[(i + 0) * nb_stride + b_idx] = s0;
            part_all_[(i + 1) * nb_stride + b_idx] = s1;
            part_all_[(i + 2) * nb_stride + b_idx] = s2;
            part_all_[(i + 3) * nb_stride + b_idx] = s3;
          }
          for (; i < nvecs; ++i) {
            const double* __restrict__ vi = v(i);
            double s = 0.0;
            for (std::size_t j = lo; j < hi_idx; ++j) s += wp[j] * vi[j];
            part_all_[i * nb_stride + b_idx] = s;
          }
        };

        auto axpy4_range = [&](std::size_t lo, std::size_t hi_idx, double* w_sq_out) {
          double* __restrict__ wp = w_.data();
          std::size_t i = 0;
          for (; i + 3 < nvecs; i += 4) {
            const double a0 = -htmp_[i];
            const double a1 = -htmp_[i + 1];
            const double a2 = -htmp_[i + 2];
            const double a3 = -htmp_[i + 3];
            const double* __restrict__ v0 = v(i);
            const double* __restrict__ v1 = v(i + 1);
            const double* __restrict__ v2 = v(i + 2);
            const double* __restrict__ v3 = v(i + 3);
            for (std::size_t j = lo; j < hi_idx; ++j) {
              wp[j] += a0 * v0[j] + a1 * v1[j] + a2 * v2[j] + a3 * v3[j];
            }
          }
          for (; i < nvecs; ++i) {
            const double ai = -htmp_[i];
            const double* __restrict__ vi = v(i);
            for (std::size_t j = lo; j < hi_idx; ++j) wp[j] += ai * vi[j];
          }
          if (w_sq_out != nullptr) {
            double wsq = 0.0;
            for (std::size_t j = lo; j < hi_idx; ++j) wsq += wp[j] * wp[j];
            *w_sq_out = wsq;
          }
        };

        if (!use_omp) {
          part_all_.resize(nvecs);
          for (int pass = 0; pass < reorth; ++pass) {
            double w_before_sq = 0.0;
            double w_after_sq = 0.0;
            const bool check_dgks = (pass == 0 && reorth >= 2);
            dot4_range(0, n, 0, 1, check_dgks ? &w_before_sq : nullptr);
            for (std::size_t i = 0; i < nvecs; ++i) {
              htmp_[i] = part_all_[i];
              h(i)[static_cast<std::size_t>(k)] += htmp_[i];
            }
            axpy4_range(0, n, check_dgks ? &w_after_sq : nullptr);
            if (check_dgks && w_after_sq >= 0.49 * w_before_sq) {
              hn_fused = std::sqrt(w_after_sq);
              have_hn = true;
              break;
            }
          }
        } else {
          // Fixed block size (1024 doubles = 8 KB, keeps v(0..k) hot in L2 cache).
          constexpr std::size_t kCgsBlock = 1024;
          const std::size_t nb = std::min<std::size_t>(kDotMaxBlocks, (n + kCgsBlock - 1) / kCgsBlock);
          const std::size_t chunk = (n + nb - 1) / nb;
          part_all_.resize(nvecs * nb);
          double w_norm_part[kDotMaxBlocks];
          double w_before_sq = 0.0;
          double w_after_sq = 0.0;
          bool stop_reorth = false;
          int nt = max_threads();
          if (nt > static_cast<int>(nb)) nt = static_cast<int>(nb);
#ifdef RANS_HAVE_OPENMP
#pragma omp parallel num_threads(nt) if (nt > 1)
          {
            for (int pass = 0; pass < reorth; ++pass) {
              if (pass > 0 && stop_reorth) break;
              const bool need_before = (pass == 0 && reorth >= 2);
              const bool need_after = (pass == 0 && reorth >= 2) || (pass == reorth - 1);
#pragma omp for schedule(static)
              for (long long b_idx = 0; b_idx < static_cast<long long>(nb); ++b_idx) {
                const std::size_t lo = static_cast<std::size_t>(b_idx) * chunk;
                const std::size_t hi_idx = std::min(n, lo + chunk);
                dot4_range(lo, hi_idx, static_cast<std::size_t>(b_idx), nb,
                           need_before ? &w_norm_part[b_idx] : nullptr);
              }
#pragma omp single
              {
                if (need_before) {
                  double s = 0.0;
                  for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) s += w_norm_part[b_idx];
                  w_before_sq = s;
                }
                for (std::size_t i = 0; i < nvecs; ++i) {
                  double s = 0.0;
                  const double* row = part_all_.data() + i * nb;
                  for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) s += row[b_idx];
                  htmp_[i] = s;
                  h(i)[static_cast<std::size_t>(k)] += s;
                }
              }
#pragma omp for schedule(static)
              for (long long b_idx = 0; b_idx < static_cast<long long>(nb); ++b_idx) {
                const std::size_t lo = static_cast<std::size_t>(b_idx) * chunk;
                const std::size_t hi_idx = std::min(n, lo + chunk);
                axpy4_range(lo, hi_idx, need_after ? &w_norm_part[b_idx] : nullptr);
              }
#pragma omp single
              {
                if (need_after) {
                  double s = 0.0;
                  for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) s += w_norm_part[b_idx];
                  w_after_sq = s;
                  hn_fused = std::sqrt(w_after_sq);
                  have_hn = true;
                  if (pass == 0 && reorth >= 2 && w_after_sq >= 0.49 * w_before_sq) {
                    stop_reorth = true;
                  }
                }
              }
            }
          }
#else
          for (int pass = 0; pass < reorth; ++pass) {
            const bool need_before = (pass == 0 && reorth >= 2);
            const bool need_after = (pass == 0 && reorth >= 2) || (pass == reorth - 1);
            for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) {
              const std::size_t lo = b_idx * chunk;
              const std::size_t hi_idx = std::min(n, lo + chunk);
              dot4_range(lo, hi_idx, b_idx, nb, need_before ? &w_norm_part[b_idx] : nullptr);
            }
            if (need_before) {
              double s = 0.0;
              for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) s += w_norm_part[b_idx];
              w_before_sq = s;
            }
            for (std::size_t i = 0; i < nvecs; ++i) {
              double s = 0.0;
              const double* row = part_all_.data() + i * nb;
              for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) s += row[b_idx];
              htmp_[i] = s;
              h(i)[static_cast<std::size_t>(k)] += s;
            }
            for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) {
              const std::size_t lo = b_idx * chunk;
              const std::size_t hi_idx = std::min(n, lo + chunk);
              axpy4_range(lo, hi_idx, need_after ? &w_norm_part[b_idx] : nullptr);
            }
            if (need_after) {
              double s = 0.0;
              for (std::size_t b_idx = 0; b_idx < nb; ++b_idx) s += w_norm_part[b_idx];
              w_after_sq = s;
              hn_fused = std::sqrt(w_after_sq);
              have_hn = true;
              if (pass == 0 && reorth >= 2 && w_after_sq >= 0.49 * w_before_sq) break;
            }
          }
#endif
        }
      }

      const double hn = have_hn ? hn_fused : norm2(w_, par);
      h(static_cast<std::size_t>(k) + 1)[static_cast<std::size_t>(k)] = hn;
      if (hn > 0.0) {
        const double inv_hn = 1.0 / hn;
        double* vnext = v(static_cast<std::size_t>(k) + 1);
        if (par && n >= kDotMinParallel) {
          parallel_for(0, static_cast<long long>(n), [&](long long i) {
            const std::size_t ui = static_cast<std::size_t>(i);
            vnext[ui] = w_[ui] * inv_hn;
          });
        } else {
          for (std::size_t i = 0; i < n; ++i) vnext[i] = w_[i] * inv_hn;
        }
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
           std::span<const double>(v(static_cast<std::size_t>(i)), n), ysol_, par);
    }

    matvec(ysol_, r_);
    if (par && n >= kDotMinParallel) {
      parallel_for(0, static_cast<long long>(n), [&](long long i) {
        const std::size_t ui = static_cast<std::size_t>(i);
        r_[ui] = b[ui] - r_[ui];
      });
    } else {
      for (std::size_t i = 0; i < n; ++i) r_[i] = b[i] - r_[i];
    }
    beta = norm2(r_, par);
    ++res_out.matvecs;
  }

  precond_apply(ysol_, x);
  res_out.final_norm = beta;
  return res_out;
}

}  // namespace rans
