#pragma once
// ============================================================================
// ① 役割 (Role):
//    5x5 密行列演算・解析的 Euler 流束ヤコビアン行列・Weiss-Smith 低マッハ予調整行列・
//    ブロック三重対角（Block Thomas）LU 分解および前進/後退代入の共通線形代数部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - using rans::M5 = std::array<double, 25>
//    - m5_zero(), m5_identity(), m5_axpy(), m5_mul(), m5_vec(), m5_solve(), m5_inverse()
//    - euler_flux_jacobian_matrix(): A(Q)·n = ∂(F·n)/∂Q
//    - weiss_smith_gamma(): Γ = I + (1/u_r^2 - 1/a^2) r ∇_Q(p)^T
//    - factor_block_tridiagonal(), solve_block_tridiagonal()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.4, §4.1.5
// ============================================================================
#include <array>
#include <cstddef>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"

namespace rans {

using M5 = std::array<double, 25>;

void m5_zero(M5& m);
void m5_identity(M5& m);
void m5_axpy(double a, const M5& x, M5& y);
void m5_mul(const M5& a, const M5& b, M5& c);
void m5_vec(const M5& a, const double* v, double* o);
bool m5_solve(const M5& a_in, const double* b_in, double* x);
bool m5_inverse(const M5& a, M5& inv);

Flux5 euler_flux_jacobian_vec(const Primitive& w, const double n[3],
                              const IdealGas& gas, const Flux5& dq);

void euler_flux_jacobian_matrix(const Primitive& w, const double n[3],
                                const IdealGas& gas, M5& out);

void weiss_smith_gamma(double rho, double u, double v, double w, double p,
                       double gamma, double m_cut, M5& out);

bool factor_block_tridiagonal(int ny, const M5* B, const M5* L, const M5* U,
                              M5* K_out, M5* Bp_inv_out);

void solve_block_tridiagonal(int ny, const M5* K, const M5* U,
                             const M5* Bp_inv, const double* rhs,
                             std::size_t stride, double* out,
                             std::array<double, 5>* work);

}  // namespace rans
