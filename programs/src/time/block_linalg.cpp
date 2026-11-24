// ============================================================================
// ① 役割 (Role):
//    5x5 密行列演算・Euler ヤコビアン行列・Weiss-Smith 予調整行列・Block Thomas 求解の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - m5_solve(), m5_inverse(): 部分ピボット付きガウス消去法
//    - euler_flux_jacobian_vec(), euler_flux_jacobian_matrix()
//    - weiss_smith_gamma(), factor_block_tridiagonal(), solve_block_tridiagonal()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.4, §4.1.5
// ============================================================================
#include "rans/time/block_linalg.hpp"

#include <algorithm>
#include <cmath>

namespace rans {

void m5_zero(M5& m) { m.fill(0.0); }

void m5_identity(M5& m) {
  m.fill(0.0);
  for (int i = 0; i < 5; ++i) {
    m[static_cast<std::size_t>(i * 5 + i)] = 1.0;
  }
}

void m5_axpy(double a, const M5& x, M5& y) {
  for (std::size_t i = 0; i < 25; ++i) {
    y[i] += a * x[i];
  }
}

void m5_mul(const M5& a, const M5& b, M5& c) {
  M5 t{};
  for (int r = 0; r < 5; ++r) {
    for (int k = 0; k < 5; ++k) {
      const double aik = a[static_cast<std::size_t>(r * 5 + k)];
      if (aik == 0.0) continue;
      for (int col = 0; col < 5; ++col) {
        t[static_cast<std::size_t>(r * 5 + col)] +=
            aik * b[static_cast<std::size_t>(k * 5 + col)];
      }
    }
  }
  c = t;
}

void m5_vec(const M5& a, const double* v, double* o) {
  for (int r = 0; r < 5; ++r) {
    double s = 0.0;
    for (int k = 0; k < 5; ++k) {
      s += a[static_cast<std::size_t>(r * 5 + k)] * v[k];
    }
    o[r] = s;
  }
}

bool m5_solve(const M5& a_in, const double* b_in, double* x) {
  M5 a = a_in;
  double rhs[5];
  for (int i = 0; i < 5; ++i) rhs[i] = b_in[i];

  for (int col = 0; col < 5; ++col) {
    int piv = col;
    double best = std::fabs(a[static_cast<std::size_t>(col * 5 + col)]);
    for (int r = col + 1; r < 5; ++r) {
      const double v = std::fabs(a[static_cast<std::size_t>(r * 5 + col)]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (!(best > 0.0)) return false;
    if (piv != col) {
      for (int k = 0; k < 5; ++k) {
        std::swap(a[static_cast<std::size_t>(col * 5 + k)],
                  a[static_cast<std::size_t>(piv * 5 + k)]);
      }
      std::swap(rhs[col], rhs[piv]);
    }
    const double d = a[static_cast<std::size_t>(col * 5 + col)];
    for (int r = col + 1; r < 5; ++r) {
      const double f = a[static_cast<std::size_t>(r * 5 + col)] / d;
      if (f == 0.0) continue;
      for (int k = col; k < 5; ++k) {
        a[static_cast<std::size_t>(r * 5 + k)] -=
            f * a[static_cast<std::size_t>(col * 5 + k)];
      }
      rhs[r] -= f * rhs[col];
    }
  }
  for (int i = 4; i >= 0; --i) {
    double s = rhs[i];
    for (int k = i + 1; k < 5; ++k) {
      s -= a[static_cast<std::size_t>(i * 5 + k)] * x[k];
    }
    x[i] = s / a[static_cast<std::size_t>(i * 5 + i)];
  }
  return true;
}

bool m5_inverse(const M5& a, M5& inv) {
  // 単一のガウス消去パスで逆行列を生成する。m5_solve と同一の演算列
  // （ピボット選択・行交換・前進消去・後退代入）を保ち、結果はビット一致である。
  // 5 本の右辺ベクトル（単位ベクトル e_k）は消去フェーズ中に同時に伝播させる。
  M5 elim = a;
  double rhs[5][5]{};
  for (int k = 0; k < 5; ++k) rhs[static_cast<std::size_t>(k)]
                                   [static_cast<std::size_t>(k)] = 1.0;

  for (int col = 0; col < 5; ++col) {
    int piv = col;
    double best = std::fabs(elim[static_cast<std::size_t>(col * 5 + col)]);
    for (int r = col + 1; r < 5; ++r) {
      const double v = std::fabs(elim[static_cast<std::size_t>(r * 5 + col)]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (!(best > 0.0)) return false;
    if (piv != col) {
      for (int k = 0; k < 5; ++k) {
        std::swap(elim[static_cast<std::size_t>(col * 5 + k)],
                  elim[static_cast<std::size_t>(piv * 5 + k)]);
      }
      for (int j = 0; j < 5; ++j) {
        std::swap(rhs[static_cast<std::size_t>(j)][static_cast<std::size_t>(col)],
                  rhs[static_cast<std::size_t>(j)][static_cast<std::size_t>(piv)]);
      }
    }
    const double d = elim[static_cast<std::size_t>(col * 5 + col)];
    for (int r = col + 1; r < 5; ++r) {
      const double f = elim[static_cast<std::size_t>(r * 5 + col)] / d;
      if (f == 0.0) continue;
      for (int k = col; k < 5; ++k) {
        elim[static_cast<std::size_t>(r * 5 + k)] -=
            f * elim[static_cast<std::size_t>(col * 5 + k)];
      }
      for (int j = 0; j < 5; ++j) {
        rhs[static_cast<std::size_t>(j)][static_cast<std::size_t>(r)] -=
            f * rhs[static_cast<std::size_t>(j)][static_cast<std::size_t>(col)];
      }
    }
  }

  for (int j = 0; j < 5; ++j) {
    double x[5];
    for (int i = 4; i >= 0; --i) {
      double s = rhs[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)];
      for (int k = i + 1; k < 5; ++k) {
        s -= elim[static_cast<std::size_t>(i * 5 + k)] * x[k];
      }
      x[i] = s / elim[static_cast<std::size_t>(i * 5 + i)];
    }
    for (int r = 0; r < 5; ++r) {
      inv[static_cast<std::size_t>(r * 5 + j)] = x[r];
    }
  }
  return true;
}

Flux5 euler_flux_jacobian_vec(const Primitive& w, const double n[3],
                              const IdealGas& gas, const Flux5& dq) {
  const double inv = 1.0 / w.rho;
  const double du = (dq.mx - w.u * dq.mass) * inv;
  const double dv = (dq.my - w.v * dq.mass) * inv;
  const double dw = (dq.mz - w.w * dq.mass) * inv;
  const double dun = du * n[0] + dv * n[1] + dw * n[2];
  const double q2 = w.u * w.u + w.v * w.v + w.w * w.w;
  const double dp = (gas.gamma() - 1.0) *
                    (dq.energy - (w.u * dq.mx + w.v * dq.my + w.w * dq.mz) +
                     0.5 * q2 * dq.mass);
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double E = w.p / (gas.gamma() - 1.0) + 0.5 * w.rho * q2;
  const double H = (E + w.p) * inv;
  return Flux5{
      w.rho * dun + un * dq.mass,
      un * dq.mx + w.rho * w.u * dun + n[0] * dp,
      un * dq.my + w.rho * w.v * dun + n[1] * dp,
      un * dq.mz + w.rho * w.w * dun + n[2] * dp,
      un * dq.energy + H * w.rho * dun + un * dp,
  };
}

void euler_flux_jacobian_matrix(const Primitive& w, const double n[3],
                                const IdealGas& gas, M5& out) {
  for (int k = 0; k < 5; ++k) {
    Flux5 e{};
    if (k == 0) e.mass = 1.0;
    else if (k == 1) e.mx = 1.0;
    else if (k == 2) e.my = 1.0;
    else if (k == 3) e.mz = 1.0;
    else e.energy = 1.0;
    const Flux5 f = euler_flux_jacobian_vec(w, n, gas, e);
    out[static_cast<std::size_t>(0 * 5 + k)] = f.mass;
    out[static_cast<std::size_t>(1 * 5 + k)] = f.mx;
    out[static_cast<std::size_t>(2 * 5 + k)] = f.my;
    out[static_cast<std::size_t>(3 * 5 + k)] = f.mz;
    out[static_cast<std::size_t>(4 * 5 + k)] = f.energy;
  }
}

void weiss_smith_gamma(double rho, double u, double v, double w, double p,
                       double gamma, double m_cut, M5& out) {
  m5_identity(out);
  if (!(rho > 0.0) || !(p > 0.0) || !(gamma > 1.0)) return;
  const double q2 = u * u + v * v + w * w;
  const double a2 = gamma * p / rho;
  const double a = std::sqrt(a2);
  const double umag = std::sqrt(q2);
  const double cut = std::fmax(0.0, m_cut);
  const double ur = std::fmin(a, std::fmax(umag, cut * a));
  if (!(ur > 0.0) || ur >= a) return;

  const double H = a2 / (gamma - 1.0) + 0.5 * q2;
  const double beta = 1.0 / (ur * ur) - 1.0 / a2;
  const double r[5] = {1.0, u, v, w, H};
  const double gp[5] = {(gamma - 1.0) * 0.5 * q2, -(gamma - 1.0) * u,
                        -(gamma - 1.0) * v, -(gamma - 1.0) * w, gamma - 1.0};
  for (int row = 0; row < 5; ++row) {
    for (int col = 0; col < 5; ++col) {
      out[static_cast<std::size_t>(row * 5 + col)] += beta * r[row] * gp[col];
    }
  }
}

bool factor_block_tridiagonal(int ny, const M5* B, const M5* L, const M5* U,
                              M5* K_out, M5* Bp_inv_out) {
  if (ny <= 0) return false;
  M5 prev_Bp_inv{};
  for (int j = 0; j < ny; ++j) {
    M5 Bp = B[j];
    if (j > 0) {
      M5 K, KU;
      m5_mul(L[j], prev_Bp_inv, K);
      K_out[j] = K;
      m5_mul(K, U[j - 1], KU);
      m5_axpy(-1.0, KU, Bp);
    } else {
      m5_zero(K_out[0]);
    }
    M5 Bp_inv;
    if (!m5_inverse(Bp, Bp_inv)) return false;
    Bp_inv_out[j] = Bp_inv;
    prev_Bp_inv = Bp_inv;
  }
  return true;
}

void solve_block_tridiagonal(int ny, const M5* K, const M5* U,
                             const M5* Bp_inv, const double* rhs,
                             std::size_t stride, double* out,
                             std::array<double, 5>* work) {
  if (ny <= 0) return;
  constexpr int NV = 5;
  for (int k = 0; k < NV; ++k) work[0][static_cast<std::size_t>(k)] = rhs[k];
  for (int j = 1; j < ny; ++j) {
    double tmp[5];
    m5_vec(K[j], work[j - 1].data(), tmp);
    const double* rj = rhs + static_cast<std::size_t>(j) * stride;
    for (int k = 0; k < NV; ++k) {
      work[j][static_cast<std::size_t>(k)] = rj[k] - tmp[k];
    }
  }
  double xnext[5];
  m5_vec(Bp_inv[ny - 1], work[ny - 1].data(), xnext);
  {
    double* o_last = out + static_cast<std::size_t>(ny - 1) * stride;
    for (int k = 0; k < NV; ++k) o_last[k] = xnext[k];
  }
  for (int j = ny - 2; j >= 0; --j) {
    double ubx[5], rhs2[5], xj[5];
    m5_vec(U[j], xnext, ubx);
    for (int k = 0; k < NV; ++k) {
      rhs2[k] = work[j][static_cast<std::size_t>(k)] - ubx[k];
    }
    m5_vec(Bp_inv[j], rhs2, xj);
    double* oj = out + static_cast<std::size_t>(j) * stride;
    for (int k = 0; k < NV; ++k) {
      oj[k] = xj[k];
      xnext[k] = xj[k];
    }
  }
}

}  // namespace rans
