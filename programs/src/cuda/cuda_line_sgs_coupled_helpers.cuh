// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner の連成 NV=6/7（SA-neg / SST）乱流・カップリング
//    ヤコビアン計算用デバイス補助関数を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - sst_mut_j / compute_dmut_dphi_j / turb_face_flux_j / turb_source_j
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#pragma once

#include "cuda_line_sgs_common.cuh"

namespace rans::cuda::detail {

// ============================================================================
// Coupled NV=6/7 (SA-neg / SST) turbulence & coupling Jacobian helpers
// ============================================================================
__device__ inline double sst_mut_j(bool use_log_omega, double rho, double nu, double d,
                                   double k_val, double phi1, double vort) {
  const double k = fmax(k_val, 0.0);
  const double tw = use_log_omega ? fmin(50.0, fmax(-30.0, phi1)) : 0.0;
  const double w = use_log_omega ? exp(tw) : fmax(phi1, 1.0e-10);
  const double arg2 = fmax(2.0 * sqrt(k) / (0.09 * w * d), 500.0 * nu / (d * d * w));
  const double f2 = tanh(arg2 * arg2);
  const double denom = fmax(0.31 * w, vort * f2);
  return rho * 0.31 * k / fmax(denom, 1.0e-30);
}

__device__ inline void compute_dmut_dphi_j(int turb_kind, bool sst_use_log_omega,
                                           double gamma, double R, double cp_over_prt,
                                           double rho, double mu_mol, double d_wall,
                                           double vort, const double phi[2],
                                           double dmut_dphi[2], double dkap_dphi[2]) {
  dmut_dphi[0] = 0.0;
  dmut_dphi[1] = 0.0;
  dkap_dphi[0] = 0.0;
  dkap_dphi[1] = 0.0;
  const double nu = mu_mol / fmax(rho, 1.0e-15);
  if (turb_kind == 1) {
    const double nh = phi[0];
    if (nh > 0.0) {
      const double chi = nh / fmax(nu, 1.0e-30);
      const double c3 = chi * chi * chi;
      const double denom = c3 + 357.911;
      const double fv1 = c3 / denom;
      const double dmut = rho * fv1 * (1.0 + 3.0 * 357.911 / denom);
      dmut_dphi[0] = dmut;
      dkap_dphi[0] = dmut * cp_over_prt;
    }
  } else if (turb_kind == 2) {
    const double m0 = sst_mut_j(sst_use_log_omega, rho, nu, d_wall, phi[0], phi[1], vort);
    const double h0 = 1.0e-7 * fmax(fabs(phi[0]), 1.0e-6);
    const double m_k = sst_mut_j(sst_use_log_omega, rho, nu, d_wall, phi[0] + h0, phi[1], vort);
    dmut_dphi[0] = (m_k - m0) / h0;
    dkap_dphi[0] = dmut_dphi[0] * cp_over_prt;
    const double h1 = 1.0e-7 * fmax(fabs(phi[1]), 1.0);
    const double m_w = sst_mut_j(sst_use_log_omega, rho, nu, d_wall, phi[0], phi[1] + h1, vort);
    dmut_dphi[1] = (m_w - m0) / h1;
    dkap_dphi[1] = dmut_dphi[1] * cp_over_prt;
  }
}

__device__ inline void turb_face_flux_j(int turb_kind, bool sa_neg, bool sst_use_log_omega,
                                        double gamma, double R,
                                        const double UL[5], const double UR[5],
                                        const double phiL[2], const double phiR[2],
                                        double muL, double muR, double d_wall_L, double d_wall_R,
                                        double vortL, double vortR,
                                        double nx, double ny, double nz, double area, double inv_d,
                                        double f_out[2]) {
  double rL, uL, vL, wL, pL, TL, aL;
  double rR, uR, vR, wR, pR, TR, aR;
  cons_to_prim_j(UL, gamma, R, rL, uL, vL, wL, pL, TL, aL);
  cons_to_prim_j(UR, gamma, R, rR, uR, vR, wR, pR, TR, aR);
  const double uf = 0.5 * (uL + uR), vf = 0.5 * (vL + vR), wf = 0.5 * (wL + wR);
  const double vn = uf * nx + vf * ny + wf * nz;
  if (turb_kind == 1) {
    const double mdot = vn * area;
    const double nuL = muL / fmax(rL, 1.0e-15);
    const double nuR = muR / fmax(rR, 1.0e-15);
    const double nu_f = 0.5 * (nuL + nuR);
    const double nh_f = 0.5 * (phiL[0] + phiR[0]);
    double fn_f = 1.0;
    if (sa_neg && nh_f < 0.0) {
      const double chi_f = nh_f / fmax(nu_f, 1.0e-30);
      const double c3 = chi_f * chi_f * chi_f;
      fn_f = (16.0 + c3) / (16.0 - c3);
    }
    const double diff = ((nu_f + fn_f * nh_f) / (2.0 / 3.0)) * (area * inv_d);
    f_out[0] = (fmax(mdot, 0.0) + diff) * phiL[0] + (fmin(mdot, 0.0) - diff) * phiR[0];
    f_out[1] = 0.0;
  } else {
    const double mdot = 0.5 * (rL + rR) * vn * area;
    const double nuL = muL / fmax(rL, 1.0e-15);
    const double nuR = muR / fmax(rR, 1.0e-15);
    const double mtL = sst_mut_j(sst_use_log_omega, rL, nuL, d_wall_L, phiL[0], phiL[1], vortL);
    const double mtR = sst_mut_j(sst_use_log_omega, rR, nuR, d_wall_R, phiR[0], phiR[1], vortR);
    // Approximate blended sigma_k ~ 0.925, sigma_w ~ 0.678 for 1st-order face Jacobian
    const double diff0 = 0.5 * ((muL + 0.925 * mtL) + (muR + 0.925 * mtR)) * (area * inv_d);
    const double diff1 = 0.5 * ((muL + 0.678 * mtL) + (muR + 0.678 * mtR)) * (area * inv_d);
    f_out[0] = (fmax(mdot, 0.0) + diff0) * phiL[0] + (fmin(mdot, 0.0) - diff0) * phiR[0];
    f_out[1] = (fmax(mdot, 0.0) + diff1) * phiL[1] + (fmin(mdot, 0.0) - diff1) * phiR[1];
  }
}

__device__ inline void turb_cell_source_j(int turb_kind, bool sa_neg, bool sa_use_ft2,
                                          bool sst_use_log_omega, double gamma, double R,
                                          double vol, double mu_mol, double d_wall,
                                          double vort, double strain_inv, const double U[5],
                                          const double phi[2], const double g0[3],
                                          const double g1[3], double r_src[2]) {
  double rho, u, v, w, p, T, a;
  cons_to_prim_j(U, gamma, R, rho, u, v, w, p, T, a);
  const double nu = mu_mol / fmax(rho, 1.0e-15);
  const double d = fmax(d_wall, 1.0e-30);
  if (turb_kind == 1) {
    const double nh = phi[0];
    const double gsq = g0[0] * g0[0] + g0[1] * g0[1] + g0[2] * g0[2];
    const double kSaSigma = 2.0 / 3.0;
    const double kSaCb1 = 0.1355;
    const double kSaCb2 = 0.622;
    const double kSaKappa = 0.41;
    const double kSaCw1 = kSaCb1 / (kSaKappa * kSaKappa) + (1.0 + kSaCb2) / kSaSigma;
    if (sa_neg && nh < 0.0) {
      const double cb1_eff = sa_use_ft2 ? kSaCb1 * (1.0 - 1.2) : kSaCb1;
      const double src = cb1_eff * vort * nh + (kSaCb2 / kSaSigma) * gsq;
      const double lam = -kSaCw1 * nh / (d * d);
      r_src[0] = vol * (lam * nh - src);
      r_src[1] = 0.0;
      return;
    }
    const double nh_p = sa_neg ? nh : fmax(nh, 0.0);
    const double chi = nh_p / fmax(nu, 1.0e-30);
    const double c3 = chi * chi * chi;
    const double fv1 = c3 / (c3 + 357.911);
    const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
    const double ft2 = sa_use_ft2 ? 1.2 * exp(-0.5 * chi * chi) : 0.0;
    const double k2d2 = kSaKappa * kSaKappa * d * d;
    const double s_raw = vort + nh_p * fv2 / k2d2;
    const double s_hat = sa_use_ft2 ? s_raw : fmax(s_raw, 0.3 * vort);
    const double r = fmin(10.0, nh_p / (fmax(s_hat, 1.0e-30) * k2d2));
    const double r3 = r * r * r;
    const double g = r + 0.3 * (r3 * r3 - r);
    const double g3 = g * g * g;
    const double fw = g * pow(65.0 / (g3 * g3 + 64.0), 1.0 / 6.0);
    const double src = kSaCb1 * (1.0 - ft2) * s_hat * nh_p +
                       (kSaCb1 / (kSaKappa * kSaKappa)) * ft2 * (nh_p / d) * (nh_p / d) +
                       (kSaCb2 / kSaSigma) * gsq;
    const double lam = kSaCw1 * fw * nh_p / (d * d);
    r_src[0] = vol * (lam * nh_p - src);
    r_src[1] = 0.0;
  } else {
    const double k = fmax(phi[0], 0.0);
    const double tw = sst_use_log_omega ? fmin(50.0, fmax(-30.0, phi[1])) : 0.0;
    const double w = sst_use_log_omega ? exp(tw) : fmax(phi[1], 1.0e-10);
    const double g0_dot_g1 = g0[0] * g1[0] + g0[1] * g1[1] + g0[2] * g1[2];
    const double g1_sq = g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2];
    const double gk_gw = sst_use_log_omega ? (w * g0_dot_g1) : g0_dot_g1;
    const double cd_k = fmax(2.0 * rho * 0.856 * gk_gw / w, 1.0e-20);
    const double a1 = sqrt(k) / (0.09 * w * d);
    const double a2 = 500.0 * nu / (d * d * w);
    const double a3 = 4.0 * rho * 0.856 * k / (cd_k * d * d);
    const double arg1 = fmin(fmax(a1, a2), a3);
    const double f1 = tanh(arg1 * arg1 * arg1 * arg1);
    const double arg2 = fmax(2.0 * a1, a2);
    const double f2 = tanh(arg2 * arg2);
    const double mt = rho * 0.31 * k / fmax(fmax(0.31 * w, vort * f2), 1.0e-30);
    const double sig_w = f1 * 0.5 + (1.0 - f1) * 0.856;
    const double beta = f1 * 0.075 + (1.0 - f1) * 0.0828;
    const double gam_1 = 0.075 / 0.09 - 0.5 * 0.41 * 0.41 / 0.3;
    const double gam_2 = 0.0828 / 0.09 - 0.856 * 0.41 * 0.41 / 0.3;
    const double gam = f1 * gam_1 + (1.0 - f1) * gam_2;
    const double p_cap = 20.0 * 0.09 * rho * w * k;
    const double p_lim = fmin(mt * strain_inv, p_cap);
    r_src[0] = vol * (0.09 * rho * w * k - p_lim);
    const double p_om = gam * rho * fmin(strain_inv, p_cap / fmax(mt, 1.0e-30));
    if (sst_use_log_omega) {
      const double diff_w = mu_mol + sig_w * mt;
      const double cd_t = 2.0 * (1.0 - f1) * rho * 0.856 * g0_dot_g1 / w;
      const double b_rw = beta * rho * w;
      const double src1 = diff_w * g1_sq + p_om / w + cd_t + b_rw * (tw - 1.0);
      r_src[1] = vol * (b_rw * phi[1] - src1);
    } else {
      const double cd = 2.0 * (1.0 - f1) * rho * 0.856 * g0_dot_g1 / w;
      const double src1 = p_om + fmax(cd, 0.0);
      const double lam1 = beta * rho * w + (-fmin(cd, 0.0)) / w;
      r_src[1] = vol * (lam1 * phi[1] - src1);
    }
  }
}

}  // namespace rans::cuda::detail
