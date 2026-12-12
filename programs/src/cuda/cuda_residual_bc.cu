// ============================================================================
// ① 役割 (Role):
//    GPU 残差評価器の境界面流束カーネルおよび決定論的セル残差集約・MRF ソース項
//    カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - detail::launch_residual_bc_and_gather()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_residual_common.cuh"
#include "rans/bc/wall_function.hpp"

namespace rans::cuda::detail {
namespace {

__global__ void k_boundary_faces(int n_bf, int nc, int nf_tot, double gamma, double R, double cv,
                                 double Pr, int flux_kind, bool enable_visc, bool enable_wf,
                                 bool mrf_on, double ox, double oy, double oz,
                                 double r0x, double r0y, double r0z,
                                 const int* __restrict__ bf_face, const int* __restrict__ bf_kind,
                                 const int* __restrict__ bf_c2, const int* __restrict__ bf_c3,
                                 const double* __restrict__ bf_d2, const double* __restrict__ bf_d3,
                                 const double* __restrict__ bf_p, const double* __restrict__ bf_T,
                                 const double* __restrict__ bf_u, const double* __restrict__ bf_v,
                                 const double* __restrict__ bf_w,
                                 const double* __restrict__ bf_mrf_scale,
                                 const int* __restrict__ f_own,
                                 const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                 const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                 const double* __restrict__ f_fx, const double* __restrict__ f_fy,
                                 const double* __restrict__ f_fz,
                                 const double* __restrict__ f_do,
                                 const double* __restrict__ prim,
                                 const double* __restrict__ grad_visc,
                                 const double* __restrict__ mu_mol,
                                 const double* __restrict__ mu_eff,
                                 const double* __restrict__ kappa_eff,
                                 double* __restrict__ face_flux,
                                 double* __restrict__ face_sr) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_bf) return;
  const int fi = bf_face[k];
  const int kind = bf_kind[k];
  const int own = f_own[fi];
  const double nx = f_nx[fi], ny = f_ny[fi], nz = f_nz[fi], area = f_area[fi], d1 = f_do[fi];
  const double rho = prim[0 * nc + own];
  const double u = prim[1 * nc + own];
  const double v = prim[2 * nc + own];
  const double w = prim[3 * nc + own];
  const double p = prim[4 * nc + own];
  const double T = prim[5 * nc + own];
  const double a = prim[6 * nc + own];
  const double gm1 = gamma - 1.0;

  double vgx, vgy, vgz;
  mrf_vel_d(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
  const double vgn = vgx * nx + vgy * ny + vgz * nz;

  double finv[5] = {0, 0, 0, 0, 0};
  double sr = 0.0;

  if (kind == 0 || kind == 1) {
    // NoSlipWall (Adiabatic / Isothermal): inviscid pressure-only flux (+ p*vgn*A in MRF)
    finv[0] = 0.0;
    finv[1] = p * nx * area;
    finv[2] = p * ny * area;
    finv[3] = p * nz * area;
    finv[4] = p * vgn * area;
    const double wn = (u * nx + v * ny + w * nz) - vgn;
    sr = (fabs(wn) + a) * area;
    if (enable_visc) {
      const double ms = bf_mrf_scale[k];
      const double uw = bf_u[k] + ms * vgx, vw = bf_v[k] + ms * vgy, ww = bf_w[k] + ms * vgz;
      double mu_w = mu_eff[own];
      double kappa_w = kappa_eff[own];
      double dudn, dvdn, dwdn, dTdn = 0.0;
      if (enable_wf) {
        const double du = u - uw, dv = v - vw, dw = w - ww;
        const double dun = du * nx + dv * ny + dw * nz;
        const double utx = du - dun * nx, uty = dv - dun * ny, utz = dw - dun * nz;
        const double ut = sqrt(utx * utx + uty * uty + utz * utz);
        const double cp = gamma * R / gm1;
        const WallFunctionResult wf =
            evaluate_spalding_wall_function(rho, mu_mol[own], cp, Pr, ut, d1);
        mu_w = wf.mu_w_eff;
        kappa_w = wf.kappa_w_eff;
        dudn = du / d1;
        dvdn = dv / d1;
        dwdn = dw / d1;
        if (kind == 1) dTdn = (T - bf_T[k]) / d1;
        const double nueff_w = fmax((4.0 / 3.0) * mu_w / fmax(rho, 1e-30),
                                    kappa_w / fmax(rho * cv, 1e-30));
        sr += 2.0 * nueff_w * area / fmax(d1, 1e-30);
      } else {
        const int c2 = bf_c2[k], c3 = bf_c3[k];
        const double d2 = bf_d2[k], d3 = bf_d3[k];
        if (c2 >= 0 && c3 >= 0) {
          dudn = wall_deriv_g3_d(uw, u, d1, prim[1 * nc + c2], d2, prim[1 * nc + c3], d3);
          dvdn = wall_deriv_g3_d(vw, v, d1, prim[2 * nc + c2], d2, prim[2 * nc + c3], d3);
          dwdn = wall_deriv_g3_d(ww, w, d1, prim[3 * nc + c2], d2, prim[3 * nc + c3], d3);
        } else if (c2 >= 0) {
          dudn = wall_deriv_g2_d(uw, u, d1, prim[1 * nc + c2], d2, true);
          dvdn = wall_deriv_g2_d(vw, v, d1, prim[2 * nc + c2], d2, true);
          dwdn = wall_deriv_g2_d(ww, w, d1, prim[3 * nc + c2], d2, true);
        } else {
          dudn = (u - uw) / d1;
          dvdn = (v - vw) / d1;
          dwdn = (w - ww) / d1;
        }
        if (kind == 1) {
          const double Tw = bf_T[k];
          dTdn = (c2 >= 0 && c3 >= 0)
                     ? wall_deriv_g3_d(Tw, T, d1, prim[5 * nc + c2], d2, prim[5 * nc + c3], d3)
                     : (c2 >= 0 ? wall_deriv_g2_d(Tw, T, d1, prim[5 * nc + c2], d2, true)
                                : (T - Tw) / d1);
        }
      }
      // Outward normal derivative = -inward derivative; preserve tangential cell gradient
      const double gu_c[3] = {grad_visc[0 * nc + own], grad_visc[1 * nc + own], grad_visc[2 * nc + own]};
      const double gv_c[3] = {grad_visc[3 * nc + own], grad_visc[4 * nc + own], grad_visc[5 * nc + own]};
      const double gw_c[3] = {grad_visc[6 * nc + own], grad_visc[7 * nc + own], grad_visc[8 * nc + own]};
      const double gT_c[3] = {grad_visc[9 * nc + own], grad_visc[10 * nc + own], grad_visc[11 * nc + own]};
      const double gun = gu_c[0] * nx + gu_c[1] * ny + gu_c[2] * nz;
      const double gvn = gv_c[0] * nx + gv_c[1] * ny + gv_c[2] * nz;
      const double gwn = gw_c[0] * nx + gw_c[1] * ny + gw_c[2] * nz;
      const double gTn = gT_c[0] * nx + gT_c[1] * ny + gT_c[2] * nz;
      const double gu[3] = {gu_c[0] - (gun + dudn) * nx, gu_c[1] - (gun + dudn) * ny,
                            gu_c[2] - (gun + dudn) * nz};
      const double gv[3] = {gv_c[0] - (gvn + dvdn) * nx, gv_c[1] - (gvn + dvdn) * ny,
                            gv_c[2] - (gvn + dvdn) * nz};
      const double gw[3] = {gw_c[0] - (gwn + dwdn) * nx, gw_c[1] - (gwn + dwdn) * ny,
                            gw_c[2] - (gwn + dwdn) * nz};
      const double gT[3] = {gT_c[0] - (gTn + dTdn) * nx, gT_c[1] - (gTn + dTdn) * ny,
                            gT_c[2] - (gTn + dTdn) * nz};
      double fv[5];
      viscous_flux_d(nx, ny, nz, area, gu, gv, gw, gT, uw, vw, ww, mu_w, kappa_w, fv);
      for (int m = 0; m < 5; ++m) finv[m] -= fv[m];
    }
  } else if (kind == 2) {
    // SlipWall: mirror relative velocity across face normal
    const double wn = (u * nx + v * ny + w * nz) - vgn;
    const double ug = u - 2.0 * wn * nx;
    const double vg = v - 2.0 * wn * ny;
    const double wg = w - 2.0 * wn * nz;
    slau_flux_d(gamma, flux_kind, rho, u, v, w, p, rho, ug, vg, wg, p, nx, ny, nz, area,
                vgx, vgy, vgz, finv, sr);
  } else {
    // Characteristic inflow / outflow / farfield boundaries
    const double un = u * nx + v * ny + w * nz;
    const double un_fs = bf_u[k] * nx + bf_v[k] * ny + bf_w[k] * nz;
    double rf = rho, uf = u, vf = v, wf = w, pf = p;
    if (kind == 3 || (kind == 7 && un_fs < 0.0)) {
      // InflowRiemann / FarfieldRiemann inflow
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double r_in = p_in / (R * T_in);
      const double c_in = sqrt(gamma * p_in / r_in);
      const double un_in = u_in * nx + v_in * ny + w_in * nz;
      const double s_in = p_in / pow(r_in, gamma);
      const double jp = un + 2.0 * a / gm1;
      const double jm = un_in - 2.0 * c_in / gm1;
      const double un_f = 0.5 * (jp + jm);
      const double c_f = 0.25 * gm1 * (jp - jm);
      rf = pow(c_f * c_f / (gamma * s_in), 1.0 / gm1);
      pf = rf * c_f * c_f / gamma;
      uf = un_f * nx + (u_in - un_in * nx);
      vf = un_f * ny + (v_in - un_in * ny);
      wf = un_f * nz + (w_in - un_in * nz);
    } else if (kind == 7) {
      // FarfieldRiemann outflow
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double r_in = p_in / (R * T_in);
      const double c_in = sqrt(gamma * p_in / r_in);
      const double un_in = u_in * nx + v_in * ny + w_in * nz;
      const double s_i = p / pow(rho, gamma);
      const double jp = un + 2.0 * a / gm1;
      const double jm = un_in - 2.0 * c_in / gm1;
      const double un_f = 0.5 * (jp + jm);
      const double c_f = 0.25 * gm1 * (jp - jm);
      rf = pow(c_f * c_f / (gamma * s_i), 1.0 / gm1);
      pf = rf * c_f * c_f / gamma;
      uf = un_f * nx + (u - un * nx);
      vf = un_f * ny + (v - un * ny);
      wf = un_f * nz + (w - un * nz);
    } else if (kind == 6 || (kind == 8 && un >= 0.0)) {
      // OutflowPressure
      const double pb = bf_p[k];
      const double s_i = p / pow(rho, gamma);
      rf = pow(pb / s_i, 1.0 / gamma);
      const double cb = sqrt(gamma * pb / rf);
      const double un_f = un + 2.0 * (a - cb) / gm1;
      pf = pb;
      uf = un_f * nx + (u - un * nx);
      vf = un_f * ny + (v - un * ny);
      wf = un_f * nz + (w - un * nz);
    } else if (kind == 4) {
      // InflowTotal (matches CPU farfield_bc.cpp::inflow_total_face_state)
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double q_inf = sqrt(u_in * u_in + v_in * v_in + w_in * w_in);
      const double d0 = u_in / q_inf, d1v = v_in / q_inf, d2v = w_in / q_inf;
      const double cos_theta = -(d0 * nx + d1v * ny + d2v * nz);
      const double c_inf2 = gamma * R * T_in;
      const double fac = 1.0 + 0.5 * gm1 * (q_inf * q_inf / c_inf2);
      const double T0 = T_in * fac;
      const double p0 = p_in * pow(fac, gamma / gm1);
      const double c02 = gamma * R * T0;
      const double jp = un + 2.0 * a / gm1;
      const double cos2 = cos_theta * cos_theta;
      const double A = cos2 + 2.0 / gm1;
      const double C = 0.5 * gm1 * jp * jp - cos2 * c02;
      const double disc = fmax(0.0, jp * jp - A * C);
      const double c_f = (jp + sqrt(disc)) / A;
      const double q_f = (2.0 * c_f / gm1 - jp) / cos_theta;
      const double T_f = c_f * c_f / (gamma * R);
      pf = p0 * pow(T_f / T0, gamma / gm1);
      rf = pf / (R * T_f);
      uf = q_f * d0;
      vf = q_f * d1v;
      wf = q_f * d2v;
    } else if (kind == 5) {
      // InflowFixedVelTemp
      pf = p;
      rf = pf / (R * bf_T[k]);
      uf = bf_u[k];
      vf = bf_v[k];
      wf = bf_w[k];
    } else {
      // FarfieldOutflowPressure inflow -> Riemann inflow
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double r_in = p_in / (R * T_in);
      const double c_in = sqrt(gamma * p_in / r_in);
      const double un_in = u_in * nx + v_in * ny + w_in * nz;
      const double s_in = p_in / pow(r_in, gamma);
      const double jp = un + 2.0 * a / gm1;
      const double jm = un_in - 2.0 * c_in / gm1;
      const double un_f = 0.5 * (jp + jm);
      const double c_f = 0.25 * gm1 * (jp - jm);
      rf = pow(c_f * c_f / (gamma * s_in), 1.0 / gm1);
      pf = rf * c_f * c_f / gamma;
      uf = un_f * nx + (u_in - un_in * nx);
      vf = un_f * ny + (v_in - un_in * ny);
      wf = un_f * nz + (w_in - un_in * nz);
    }
    slau_flux_d(gamma, flux_kind, rho, u, v, w, p, rf, uf, vf, wf, pf, nx, ny, nz, area,
                vgx, vgy, vgz, finv, sr);
    if (enable_visc) {
      const double Tf = pf / (rf * R);
      double gu[3] = {grad_visc[0 * nc + own], grad_visc[1 * nc + own], grad_visc[2 * nc + own]};
      double gv[3] = {grad_visc[3 * nc + own], grad_visc[4 * nc + own], grad_visc[5 * nc + own]};
      double gw[3] = {grad_visc[6 * nc + own], grad_visc[7 * nc + own], grad_visc[8 * nc + own]};
      double gT[3] = {grad_visc[9 * nc + own], grad_visc[10 * nc + own], grad_visc[11 * nc + own]};
      const double gun = gu[0] * nx + gu[1] * ny + gu[2] * nz;
      const double gvn = gv[0] * nx + gv[1] * ny + gv[2] * nz;
      const double gwn = gw[0] * nx + gw[1] * ny + gw[2] * nz;
      const double gTn = gT[0] * nx + gT[1] * ny + gT[2] * nz;
      const double du_corr = (uf - u) / d1 - gun;
      const double dv_corr = (vf - v) / d1 - gvn;
      const double dw_corr = (wf - w) / d1 - gwn;
      const double dT_corr = (Tf - T) / d1 - gTn;
      gu[0] += du_corr * nx; gu[1] += du_corr * ny; gu[2] += du_corr * nz;
      gv[0] += dv_corr * nx; gv[1] += dv_corr * ny; gv[2] += dv_corr * nz;
      gw[0] += dw_corr * nx; gw[1] += dw_corr * ny; gw[2] += dw_corr * nz;
      gT[0] += dT_corr * nx; gT[1] += dT_corr * ny; gT[2] += dT_corr * nz;
      double fv[5];
      viscous_flux_d(nx, ny, nz, area, gu, gv, gw, gT, u, v, w, mu_eff[own], kappa_eff[own], fv);
      for (int m = 0; m < 5; ++m) finv[m] -= fv[m];
    }
  }

  if (enable_visc) {
    const double nueff = fmax((4.0 / 3.0) * mu_eff[own] / rho, kappa_eff[own] / (rho * cv));
    sr += nueff * area / d1;
  }
  for (int m = 0; m < 5; ++m) face_flux[m * nf_tot + fi] = finv[m];
  face_sr[fi] = sr;
}

__global__ void k_gather_cell_residual(int nc, int nf_tot, double cfl, bool compute_dt,
                                       bool mrf_on, double ox, double oy, double oz,
                                       const int* __restrict__ cf_ptr,
                                       const int* __restrict__ cf_face,
                                       const double* __restrict__ cf_sign,
                                       const double* __restrict__ cell_vol,
                                       const double* __restrict__ prim,
                                       const double* __restrict__ face_flux,
                                       const double* __restrict__ face_sr,
                                       double* __restrict__ R_soa,
                                       double* __restrict__ dt_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const int pb = cf_ptr[c];
  const int pe = cf_ptr[c + 1];
  double r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0, r4 = 0.0;
  double sr_sum = 0.0;
  for (int p = pb; p < pe; ++p) {
    const int fi = cf_face[p];
    const double s = cf_sign[p];
    r0 += s * face_flux[0 * nf_tot + fi];
    r1 += s * face_flux[1 * nf_tot + fi];
    r2 += s * face_flux[2 * nf_tot + fi];
    r3 += s * face_flux[3 * nf_tot + fi];
    r4 += s * face_flux[4 * nf_tot + fi];
    if (compute_dt) sr_sum += face_sr[fi];
  }
  if (mrf_on) {
    const double rho = prim[0 * nc + c];
    const double mx = rho * prim[1 * nc + c];
    const double my = rho * prim[2 * nc + c];
    const double mz = rho * prim[3 * nc + c];
    const double vol = cell_vol[c];
    r1 += vol * (oy * mz - oz * my);
    r2 += vol * (oz * mx - ox * mz);
    r3 += vol * (ox * my - oy * mx);
  }
  R_soa[0 * nc + c] = r0;
  R_soa[1 * nc + c] = r1;
  R_soa[2 * nc + c] = r2;
  R_soa[3 * nc + c] = r3;
  R_soa[4 * nc + c] = r4;
  if (compute_dt) {
    dt_out[c] = (sr_sum > 1e-30) ? (cfl * cell_vol[c] / sr_sum) : 1.0;
  }
}


}  // namespace

void launch_residual_bc_and_gather(const DeviceMesh& dm, const ResidualConfig& cfg,
                                   const double* d_prim, const double* d_mu_mol,
                                   const double* d_mu_eff, const double* d_kappa_eff,
                                   const double* d_grad_visc, double* d_face_flux,
                                   double* d_face_sr, double* d_R_soa, double* d_dt,
                                   bool compute_dt) {
  const int nc = dm.n_cells, nf = dm.n_faces;
  const double cv = cfg.R / (cfg.gamma - 1.0);
  const bool mrf_on = cfg.mrf.enabled();
  const double ox = cfg.mrf.omega[0], oy = cfg.mrf.omega[1], oz = cfg.mrf.omega[2];
  const double r0x = cfg.mrf.origin[0], r0y = cfg.mrf.origin[1], r0z = cfg.mrf.origin[2];

  if (dm.n_bnd_faces_desc > 0) {
    k_boundary_faces<<<res_grid(dm.n_bnd_faces_desc), kResBlock>>>(
        dm.n_bnd_faces_desc, nc, nf, cfg.gamma, cfg.R, cv, cfg.Pr, static_cast<int>(cfg.flux),
        cfg.enable_viscous, cfg.enable_wall_function, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dm.d_bf_face, dm.d_bf_kind, dm.d_bf_c2, dm.d_bf_c3, dm.d_bf_d2, dm.d_bf_d3,
        dm.d_bf_p, dm.d_bf_T, dm.d_bf_u, dm.d_bf_v, dm.d_bf_w, dm.d_bf_mrf_scale,
        dm.d_face_owner, dm.d_face_nx, dm.d_face_ny, dm.d_face_nz, dm.d_face_area,
        dm.d_face_fx, dm.d_face_fy, dm.d_face_fz, dm.d_face_d_owner,
        d_prim, d_grad_visc, d_mu_mol, d_mu_eff, d_kappa_eff, d_face_flux, d_face_sr);
  }
  k_gather_cell_residual<<<res_grid(nc), kResBlock>>>(
      nc, nf, cfg.cfl, compute_dt, mrf_on, ox, oy, oz, dm.d_cf_ptr, dm.d_cf_face, dm.d_cf_sign,
      dm.d_cell_vol, d_prim, d_face_flux, d_face_sr, d_R_soa, d_dt);
}

}  // namespace rans::cuda::detail
