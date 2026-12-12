// ============================================================================
// ① 役割 (Role):
//    GPU 残差評価器の前半ステージ（保存量→原始量・分子粘性・WLSQ 勾配・
//    境界勾配外挿・Venkatakrishnan リミッタ）カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - detail::launch_residual_prim_grad()
//    - detail::launch_residual_eff_visc()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_residual_common.cuh"

namespace rans::cuda::detail {
namespace {

__global__ void k_to_primitive_and_visc(int nc, double gamma, double R, double Pr,
                                        int visc_kind, double mu_const, double s_mu, double s_T,
                                        double s_S, const double* __restrict__ U,
                                        const double* __restrict__ mu_t,
                                        const double* __restrict__ kappa_t,
                                        double* __restrict__ prim,
                                        double* __restrict__ mu_mol,
                                        double* __restrict__ mu_eff,
                                        double* __restrict__ kappa_eff) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = U[0 * nc + c];
  const double inv_r = 1.0 / rho;
  const double u = U[1 * nc + c] * inv_r;
  const double v = U[2 * nc + c] * inv_r;
  const double w = U[3 * nc + c] * inv_r;
  const double rhoE = U[4 * nc + c];
  const double ke = 0.5 * rho * (u * u + v * v + w * w);
  const double p = (gamma - 1.0) * (rhoE - ke);
  const double T = p / (rho * R);
  const double a = sqrt(gamma * p * inv_r);
  prim[0 * nc + c] = rho;
  prim[1 * nc + c] = u;
  prim[2 * nc + c] = v;
  prim[3 * nc + c] = w;
  prim[4 * nc + c] = p;
  prim[5 * nc + c] = T;
  prim[6 * nc + c] = a;
  double mu = mu_const;
  if (visc_kind == 1) {
    const double tr = T / s_T;
    mu = s_mu * tr * sqrt(tr) * (s_T + s_S) / (T + s_S);
  }
  const double cp = gamma * R / (gamma - 1.0);
  mu_mol[c] = mu;
  mu_eff[c] = mu + mu_t[c];
  kappa_eff[c] = mu * cp / Pr + kappa_t[c];
}

__global__ void k_update_eff_visc(int nc, double cp_over_pr,
                                  const double* __restrict__ mu_mol,
                                  const double* __restrict__ mu_t,
                                  const double* __restrict__ kappa_t,
                                  double* __restrict__ mu_eff,
                                  double* __restrict__ kappa_eff) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double mu = mu_mol[c];
  mu_eff[c] = mu + mu_t[c];
  kappa_eff[c] = mu * cp_over_pr + kappa_t[c];
}

__global__ void k_compute_gradients(int nc, const int* __restrict__ ls_ptr,
                                    const int* __restrict__ ls_nb,
                                    const int* __restrict__ ls_rot_id,
                                    const double* __restrict__ ls_rot_mats,
                                    const double* __restrict__ ls_wdx,
                                    const double* __restrict__ ls_w,
                                    const double* __restrict__ ls_inv,
                                    const int* __restrict__ ls_rank,
                                    const double* __restrict__ prim,
                                    double* __restrict__ grad_muscl,
                                    double* __restrict__ grad_visc,
                                    bool need_muscl, bool need_visc) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (ls_rank[c] <= 0) {
    if (need_muscl) {
      for (int m = 0; m < 15; ++m) grad_muscl[m * nc + c] = 0.0;
    }
    if (need_visc) {
      for (int m = 0; m < 12; ++m) grad_visc[m * nc + c] = 0.0;
    }
    return;
  }
  const int pb = ls_ptr[c];
  const int pe = ls_ptr[c + 1];
  const double q0 = prim[0 * nc + c];
  const double q1 = prim[1 * nc + c];
  const double q2 = prim[2 * nc + c];
  const double q3 = prim[3 * nc + c];
  const double q4 = prim[4 * nc + c];
  const double q5 = prim[5 * nc + c];

  double b[3][5] = {{0}};
  double gv[4][3] = {{0}};
  for (int p = pb; p < pe; ++p) {
    const int nb = ls_nb[p];
    double un = prim[1 * nc + nb];
    double vn = prim[2 * nc + nb];
    double wn = prim[3 * nc + nb];
    const int rid = ls_rot_id[p];
    if (rid > 0) {
      const double* M = &ls_rot_mats[9 * rid];
      const double u0 = un, v0 = vn, w0 = wn;
      un = M[0] * u0 + M[1] * v0 + M[2] * w0;
      vn = M[3] * u0 + M[4] * v0 + M[5] * w0;
      wn = M[6] * u0 + M[7] * v0 + M[8] * w0;
    }
    const double d0 = prim[0 * nc + nb] - q0;
    const double d1 = un - q1;
    const double d2 = vn - q2;
    const double d3 = wn - q3;
    const double d4 = prim[4 * nc + nb] - q4;
    const double d5 = prim[5 * nc + nb] - q5;
    if (need_muscl) {
      const double wx = ls_wdx[3 * p + 0];
      const double wy = ls_wdx[3 * p + 1];
      const double wz = ls_wdx[3 * p + 2];
      b[0][0] += wx * d0; b[1][0] += wy * d0; b[2][0] += wz * d0;
      b[0][1] += wx * d1; b[1][1] += wy * d1; b[2][1] += wz * d1;
      b[0][2] += wx * d2; b[1][2] += wy * d2; b[2][2] += wz * d2;
      b[0][3] += wx * d3; b[1][3] += wy * d3; b[2][3] += wz * d3;
      b[0][4] += wx * d4; b[1][4] += wy * d4; b[2][4] += wz * d4;
    }
    if (need_visc) {
      const double wx = ls_w[3 * p + 0];
      const double wy = ls_w[3 * p + 1];
      const double wz = ls_w[3 * p + 2];
      gv[0][0] += wx * d1; gv[0][1] += wy * d1; gv[0][2] += wz * d1;
      gv[1][0] += wx * d2; gv[1][1] += wy * d2; gv[1][2] += wz * d2;
      gv[2][0] += wx * d3; gv[2][1] += wy * d3; gv[2][2] += wz * d3;
      gv[3][0] += wx * d5; gv[3][1] += wy * d5; gv[3][2] += wz * d5;
    }
  }
  if (need_muscl) {
    const double* inv = &ls_inv[9 * c];
    for (int m = 0; m < 5; ++m) {
      for (int i = 0; i < 3; ++i) {
        grad_muscl[(3 * m + i) * nc + c] =
            inv[3 * i + 0] * b[0][m] + inv[3 * i + 1] * b[1][m] + inv[3 * i + 2] * b[2][m];
      }
    }
  }
  if (need_visc) {
    for (int m = 0; m < 4; ++m) {
      for (int i = 0; i < 3; ++i) {
        grad_visc[(3 * m + i) * nc + c] = gv[m][i];
      }
    }
  }
}

__global__ void k_bnd_grad_extrap_read(int n_corrs, int nc, const int* __restrict__ c1,
                                       const int* __restrict__ c2,
                                       const double* __restrict__ nx,
                                       const double* __restrict__ ny,
                                       const double* __restrict__ nz,
                                       const double* __restrict__ tv,
                                       const double* __restrict__ grad_muscl,
                                       double* __restrict__ gn_buf) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_corrs) return;
  const int i1 = c1[k], i2 = c2[k];
  const double x = nx[k], y = ny[k], z = nz[k], t = tv[k];
  for (int m = 0; m < 5; ++m) {
    const double gn1 = grad_muscl[(3 * m + 0) * nc + i1] * x +
                       grad_muscl[(3 * m + 1) * nc + i1] * y +
                       grad_muscl[(3 * m + 2) * nc + i1] * z;
    const double gn2 = grad_muscl[(3 * m + 0) * nc + i2] * x +
                       grad_muscl[(3 * m + 1) * nc + i2] * y +
                       grad_muscl[(3 * m + 2) * nc + i2] * z;
    gn_buf[5 * k + m] = gn1 + t * (gn1 - gn2);
  }
}

__global__ void k_bnd_grad_extrap_apply(int n_corrs, int nc, const int* __restrict__ own,
                                        const double* __restrict__ nx,
                                        const double* __restrict__ ny,
                                        const double* __restrict__ nz,
                                        const double* __restrict__ gn_buf,
                                        double* __restrict__ grad_muscl) {
  // Note: corner cells can appear twice along orthogonal boundaries; single-thread deterministic loop
  // is < 0.02 ms for 2000 boundary faces and guarantees bit-exactness with CPU.
  if (blockIdx.x != 0 || threadIdx.x != 0) return;
  for (int k = 0; k < n_corrs; ++k) {
    const int i0 = own[k];
    const double x = nx[k], y = ny[k], z = nz[k];
    for (int m = 0; m < 5; ++m) {
      const double gn0 = grad_muscl[(3 * m + 0) * nc + i0] * x +
                         grad_muscl[(3 * m + 1) * nc + i0] * y +
                         grad_muscl[(3 * m + 2) * nc + i0] * z;
      const double dgn = gn_buf[5 * k + m] - gn0;
      grad_muscl[(3 * m + 0) * nc + i0] += dgn * x;
      grad_muscl[(3 * m + 1) * nc + i0] += dgn * y;
      grad_muscl[(3 * m + 2) * nc + i0] += dgn * z;
    }
  }
}

__global__ void k_vk_prim_scale2(int nc, const double* __restrict__ prim,
                                 double* __restrict__ q_scale2) {
  const int m = blockIdx.x;
  if (m >= 5) return;
  __shared__ double smin[256];
  __shared__ double smax[256];
  const int tid = threadIdx.x;
  double lmin = 1.0e300;
  double lmax = -1.0e300;
  const double* pm = prim + static_cast<std::size_t>(m) * nc;
  for (int c = tid; c < nc; c += blockDim.x) {
    const double v = pm[c];
    lmin = fmin(lmin, v);
    lmax = fmax(lmax, v);
  }
  smin[tid] = lmin;
  smax[tid] = lmax;
  __syncthreads();
  for (int stride = blockDim.x / 2; stride > 0; stride >>= 1) {
    if (tid < stride) {
      smin[tid] = fmin(smin[tid], smin[tid + stride]);
      smax[tid] = fmax(smax[tid], smax[tid + stride]);
    }
    __syncthreads();
  }
  if (tid == 0) {
    const double gmin = smin[0];
    const double gmax = smax[0];
    const double ref = fmax(gmax - gmin, fmax(fabs(gmax), fabs(gmin)));
    q_scale2[m] = fmax(ref * ref, 1.0e-30);
  }
}

__global__ void k_vk_limiter(int nc, int lim_kind, double vk_k, bool scale_inv,
                             double inv_total_vol,
                             const double* __restrict__ q_scale2,
                             const int* __restrict__ g_ptr, const int* __restrict__ g_nb,
                             const int* __restrict__ g_rot_id,
                             const double* __restrict__ rot_mats,
                             const int* __restrict__ l_ptr,
                             const double* __restrict__ rx, const double* __restrict__ ry,
                             const double* __restrict__ rz,
                             const double* __restrict__ cell_vol,
                             const double* __restrict__ prim,
                             const double* __restrict__ grad_muscl,
                             double* __restrict__ phi) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (lim_kind == 0) {
    for (int m = 0; m < 5; ++m) phi[m * nc + c] = 1.0;
    return;
  }
  const double kh = vk_k * cbrt(cell_vol[c]);
  const double eps3 = kh * kh * kh;
  const double eps3_dimless = eps3 * inv_total_vol;
  const int gb = g_ptr[c], ge = g_ptr[c + 1];
  const int lb = l_ptr[c], le = l_ptr[c + 1];
  double qmin[5], qmax[5], qc_v[5];
  for (int m = 0; m < 5; ++m) {
    qc_v[m] = prim[m * nc + c];
    qmin[m] = qc_v[m];
    qmax[m] = qc_v[m];
  }
  for (int e = gb; e < ge; ++e) {
    const int nb = g_nb[e];
    double vn[5] = {prim[0 * nc + nb], prim[1 * nc + nb], prim[2 * nc + nb],
                    prim[3 * nc + nb], prim[4 * nc + nb]};
    const int rid = g_rot_id[e];
    if (rid > 0) {
      const double* M = &rot_mats[9 * rid];
      const double u0 = vn[1], v0 = vn[2], w0 = vn[3];
      vn[1] = M[0] * u0 + M[1] * v0 + M[2] * w0;
      vn[2] = M[3] * u0 + M[4] * v0 + M[5] * w0;
      vn[3] = M[6] * u0 + M[7] * v0 + M[8] * w0;
    }
    for (int m = 0; m < 5; ++m) {
      qmin[m] = fmin(qmin[m], vn[m]);
      qmax[m] = fmax(qmax[m], vn[m]);
    }
  }
  for (int m = 0; m < 5; ++m) {
    const double eps3_m = scale_inv ? (eps3_dimless * q_scale2[m]) : eps3;
    const double qc = qc_v[m];
    const double gx = grad_muscl[(3 * m + 0) * nc + c];
    const double gy = grad_muscl[(3 * m + 1) * nc + c];
    const double gz = grad_muscl[(3 * m + 2) * nc + c];
    double ph = 1.0;
    for (int e = lb; e < le; ++e) {
      const double df = gx * rx[e] + gy * ry[e] + gz * rz[e];
      if (df == 0.0 || !isfinite(df)) continue;
      const double dext = (df > 0.0) ? (qmax[m] - qc) : (qmin[m] - qc);
      const double r = dext / df;
      double val = 1.0;
      if (vk_k == 0.0) {
        if (!(r > 0.0)) val = 0.0;
        else val = fmin(1.0, (r * r + 2.0 * r) / (r * r + r + 2.0));
      } else {
        if (!(r >= 0.0)) val = 0.0;
        else {
          const double eta2 = eps3_m / (df * df);
          val = isinf(eta2) ? 1.0 : fmin(1.0, fmax(0.0, (r * r + 2.0 * r + eta2) / (r * r + r + 2.0 + eta2)));
        }
      }
      ph = fmin(ph, val);
    }
    phi[m * nc + c] = ph;
  }
}

}  // namespace

void launch_residual_prim_grad(const DeviceMesh& dm, const ResidualConfig& cfg,
                               double inv_total_vol, const double* d_U_soa,
                               const double* d_mu_t, const double* d_kappa_t,
                               double* d_prim, double* d_mu_mol, double* d_mu_eff,
                               double* d_kappa_eff, double* d_grad_muscl, double* d_grad_visc,
                               double* d_gn_buf, double* d_vk_scale2, double* d_phi,
                               bool force_visc_grad) {
  const int nc = dm.n_cells;
  k_to_primitive_and_visc<<<res_grid(nc), kResBlock>>>(
      nc, cfg.gamma, cfg.R, cfg.Pr, static_cast<int>(cfg.visc_kind), cfg.mu_const,
      cfg.suth_mu_ref, cfg.suth_T_ref, cfg.suth_S, d_U_soa, d_mu_t, d_kappa_t,
      d_prim, d_mu_mol, d_mu_eff, d_kappa_eff);

  const bool need_muscl = !cfg.first_order;
  const bool need_visc = cfg.enable_viscous || force_visc_grad;
  if (need_muscl || need_visc) {
    k_compute_gradients<<<res_grid(nc), kResBlock>>>(
        nc, dm.d_ls_ptr, dm.d_ls_nb, dm.d_ls_rot_id, dm.d_ls_rot_mats,
        dm.d_ls_wdx, dm.d_ls_w, dm.d_ls_inv, dm.d_ls_rank,
        d_prim, d_grad_muscl, d_grad_visc, need_muscl, need_visc);
  }
  if (need_muscl && cfg.bnd_grad_extrap && dm.n_bnd_grad_corrs > 0) {
    k_bnd_grad_extrap_read<<<res_grid(dm.n_bnd_grad_corrs), kResBlock>>>(
        dm.n_bnd_grad_corrs, nc, dm.d_bgc_c1, dm.d_bgc_c2, dm.d_bgc_nx,
        dm.d_bgc_ny, dm.d_bgc_nz, dm.d_bgc_t, d_grad_muscl, d_gn_buf);
    k_bnd_grad_extrap_apply<<<1, 1>>>(dm.n_bnd_grad_corrs, nc, dm.d_bgc_own,
                                      dm.d_bgc_nx, dm.d_bgc_ny, dm.d_bgc_nz,
                                      d_gn_buf, d_grad_muscl);
  }
  if (need_muscl) {
    const bool use_si = cfg.vk_scale_invariant && cfg.limiter == LimiterKind::Venkatakrishnan &&
                        cfg.vk_k > 0.0 && nc > 0;
    if (use_si) k_vk_prim_scale2<<<5, 256>>>(nc, d_prim, d_vk_scale2);
    k_vk_limiter<<<res_grid(nc), kResBlock>>>(
        nc, static_cast<int>(cfg.limiter), cfg.vk_k, use_si, inv_total_vol, d_vk_scale2,
        dm.d_lim_g_ptr, dm.d_lim_g_nb, dm.d_lim_g_rot_id, dm.d_ls_rot_mats,
        dm.d_lim_l_ptr, dm.d_lim_rx, dm.d_lim_ry, dm.d_lim_rz, dm.d_cell_vol,
        d_prim, d_grad_muscl, d_phi);
  }
}

void launch_residual_eff_visc(int nc, double cp_over_pr, const double* d_mu_mol,
                              const double* d_mu_t, const double* d_kappa_t,
                              double* d_mu_eff, double* d_kappa_eff) {
  k_update_eff_visc<<<res_grid(nc), kResBlock>>>(nc, cp_over_pr, d_mu_mol, d_mu_t, d_kappa_t,
                                                 d_mu_eff, d_kappa_eff);
}

}  // namespace rans::cuda::detail
