// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner（FP32 マルチカラー Line-SGS 前処理器）の実装。
//    5x5 Euler 流束ヤコビアン＋粘性対角/オフ対角ブロックを FP32 で構築し、
//    カラー内ライン長ソート済み LineTopology 上で 1 スレッド＝1 ラインの
//    Block-Thomas LU 分解および前後進スイープを実行する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaLineSgsPreconditioner::build(): 5x5 ブロック組立＋カラー別 Block-Thomas LU 分解 (FP32)
//    - CudaLineSgsPreconditioner::apply(): FP64 SoA 入出力・内部 FP32 マルチカラー前後進スイープ
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "rans/cuda/cuda_line_sgs.hpp"

#include <cuda_runtime.h>

#include <cmath>
#include <string>

#include "rans/core/state.hpp"

namespace rans::cuda {
namespace {

constexpr int kBlock = 128;

inline int grid_for(int n) { return (n + kBlock - 1) / kBlock; }

inline void check_cuda(cudaError_t err, const char* what) {
  if (err != cudaSuccess) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("CUDA error in ") + what + ": " + cudaGetErrorString(err));
  }
}

template <typename T>
T* alloc_dev(std::size_t n) {
  if (n == 0) return nullptr;
  T* p = nullptr;
  check_cuda(cudaMalloc(&p, n * sizeof(T)), "cudaMalloc");
  check_cuda(cudaMemset(p, 0, n * sizeof(T)), "cudaMemset");
  return p;
}

template <typename T>
void free_dev(T*& p) noexcept {
  if (p) {
    cudaFree(p);
    p = nullptr;
  }
}

// 5x5 Euler flux Jacobian A(w, n) in FP32 (matches block_linalg.cpp)
__device__ inline void euler_jacobian_f32(float rho, float u, float v, float w, float p,
                                          float nx, float ny, float nz, float gamma, float A[25]) {
  const float gm1 = gamma - 1.0f;
  const float q2 = u * u + v * v + w * w;
  const float phi = 0.5f * gm1 * q2;
  const float H = 0.5f * q2 + gamma * p / (gm1 * rho);
  const float vn = u * nx + v * ny + w * nz;
  const float g1 = gm1;

  A[0] = 0.0f;
  A[1] = nx;
  A[2] = ny;
  A[3] = nz;
  A[4] = 0.0f;

  A[5] = phi * nx - u * vn;
  A[6] = vn - (gamma - 2.0f) * u * nx;
  A[7] = u * ny - g1 * v * nx;
  A[8] = u * nz - g1 * w * nx;
  A[9] = g1 * nx;

  A[10] = phi * ny - v * vn;
  A[11] = v * nx - g1 * u * ny;
  A[12] = vn - (gamma - 2.0f) * v * ny;
  A[13] = v * nz - g1 * w * ny;
  A[14] = g1 * ny;

  A[15] = phi * nz - w * vn;
  A[16] = w * nx - g1 * u * nz;
  A[17] = w * ny - g1 * v * nz;
  A[18] = vn - (gamma - 2.0f) * w * nz;
  A[19] = g1 * nz;

  A[20] = (phi - H) * vn;
  A[21] = H * nx - g1 * u * vn;
  A[22] = H * ny - g1 * v * vn;
  A[23] = H * nz - g1 * w * vn;
  A[24] = gamma * vn;
}

__device__ inline bool invert_5x5_f32(const float in[25], float out[25]) {
  float a[5][10];
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) {
      a[i][j] = in[i * 5 + j];
      a[i][5 + j] = (i == j) ? 1.0f : 0.0f;
    }
  }
  for (int col = 0; col < 5; ++col) {
    int piv = col;
    float best = fabsf(a[col][col]);
    for (int r = col + 1; r < 5; ++r) {
      const float v = fabsf(a[r][col]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (best < 1e-30f || !isfinite(best)) return false;
    if (piv != col) {
      for (int j = col; j < 10; ++j) {
        const float tmp = a[col][j];
        a[col][j] = a[piv][j];
        a[piv][j] = tmp;
      }
    }
    const float inv_p = 1.0f / a[col][col];
    for (int j = col; j < 10; ++j) a[col][j] *= inv_p;
    for (int r = 0; r < 5; ++r) {
      if (r == col) continue;
      const float f = a[r][col];
      for (int j = col; j < 10; ++j) a[r][j] -= f * a[col][j];
    }
  }
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) out[i * 5 + j] = a[i][5 + j];
  }
  return true;
}

__device__ inline void mat5_mul_f32(const float A[25], const float B[25], float C[25]) {
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) {
      float s = 0.0f;
      for (int k = 0; k < 5; ++k) s += A[i * 5 + k] * B[k * 5 + j];
      C[i * 5 + j] = s;
    }
  }
}

__device__ inline void mat5_vec_f32(const float A[25], const float x[5], float y[5]) {
  for (int i = 0; i < 5; ++i) {
    y[i] = A[i * 5 + 0] * x[0] + A[i * 5 + 1] * x[1] + A[i * 5 + 2] * x[2] +
           A[i * 5 + 3] * x[3] + A[i * 5 + 4] * x[4];
  }
}

__device__ inline void compute_off_block_f32(int nb, int nc, float nx, float ny, float nz,
                                             float area, float lc_f, float lv_f, float omega,
                                             float gamma, const double* __restrict__ prim,
                                             float T[25]) {
  const float r = static_cast<float>(prim[0 * nc + nb]);
  const float u = static_cast<float>(prim[1 * nc + nb]);
  const float v = static_cast<float>(prim[2 * nc + nb]);
  const float w = static_cast<float>(prim[3 * nc + nb]);
  const float p = static_cast<float>(prim[4 * nc + nb]);
  euler_jacobian_f32(r, u, v, w, p, nx, ny, nz, gamma, T);
  const float half_a = 0.5f * area;
  for (int q = 0; q < 25; ++q) T[q] *= half_a;
  const float shift = -(0.5f * omega * lc_f + lv_f);
  for (int i = 0; i < 5; ++i) T[i * 5 + i] += shift;
}

__global__ void k_build_blocks_f32(int nc, float gamma, float cv, float omega, float diag_mult,
                                   float ptc_diag,
                                   const int* __restrict__ cf_ptr, const int* __restrict__ cf_face,
                                   const double* __restrict__ cf_sign,
                                   const int* __restrict__ f_own, const int* __restrict__ f_nb,
                                   const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                   const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                   const double* __restrict__ f_do, const double* __restrict__ f_dn,
                                   const double* __restrict__ cell_vol,
                                   const double* __restrict__ prim,
                                   const double* __restrict__ mu_eff,
                                   const double* __restrict__ kappa_eff,
                                   const double* __restrict__ dt,
                                   const int* __restrict__ ym_f, const int* __restrict__ ym_nb,
                                   const double* __restrict__ ym_s,
                                   const int* __restrict__ yp_f, const int* __restrict__ yp_nb,
                                   const double* __restrict__ yp_s,
                                   const int* __restrict__ off_ptr, const int* __restrict__ off_f,
                                   const int* __restrict__ off_nb, const double* __restrict__ off_s,
                                   float* __restrict__ d_diag, float* __restrict__ d_Ly,
                                   float* __restrict__ d_Uy, float* __restrict__ d_off_blk) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const float rc = static_cast<float>(prim[0 * nc + c]);
  const float uc = static_cast<float>(prim[1 * nc + c]);
  const float vc = static_cast<float>(prim[2 * nc + c]);
  const float wc = static_cast<float>(prim[3 * nc + c]);
  const float ac = static_cast<float>(prim[6 * nc + c]);
  const float muc = static_cast<float>(mu_eff[c]);
  const float kac = static_cast<float>(kappa_eff[c]);

  float diag_s = ptc_diag * static_cast<float>(cell_vol[c] / fmax(dt[c], 1e-30));
  const int pb = cf_ptr[c], pe = cf_ptr[c + 1];
  for (int p = pb; p < pe; ++p) {
    const int fi = cf_face[p];
    const int a = f_own[fi], b = f_nb[fi];
    const float nx = static_cast<float>(f_nx[fi]);
    const float ny = static_cast<float>(f_ny[fi]);
    const float nz = static_cast<float>(f_nz[fi]);
    const float area = static_cast<float>(f_area[fi]);
    float lc = 0.0f, lv = 0.0f;
    if (b >= 0) {
      const int other = (a == c) ? b : a;
      const float un = 0.5f * ((uc + static_cast<float>(prim[1 * nc + other])) * nx +
                               (vc + static_cast<float>(prim[2 * nc + other])) * ny +
                               (wc + static_cast<float>(prim[3 * nc + other])) * nz);
      const float af = 0.5f * (ac + static_cast<float>(prim[6 * nc + other]));
      lc = (fabsf(un) + af) * area;
      const float rhof = 0.5f * (rc + static_cast<float>(prim[0 * nc + other]));
      const float muf = 0.5f * (muc + static_cast<float>(mu_eff[other]));
      const float kaf = 0.5f * (kac + static_cast<float>(kappa_eff[other]));
      const float nueff = fmaxf((4.0f / 3.0f) * muf / rhof, kaf / (rhof * cv));
      lv = 2.0f * nueff * area / static_cast<float>(f_do[fi] + f_dn[fi]);
    } else {
      const float un = uc * nx + vc * ny + wc * nz;
      lc = (fabsf(un) + ac) * area;
      const float nueff = fmaxf((4.0f / 3.0f) * muc / rc, kac / (rc * cv));
      lv = nueff * area / static_cast<float>(f_do[fi]);
    }
    diag_s += diag_mult * (0.5f * omega * lc + lv);
  }
  float D[25];
  for (int q = 0; q < 25; ++q) D[q] = 0.0f;
  for (int i = 0; i < 5; ++i) D[i * 5 + i] = diag_s;
  for (int q = 0; q < 25; ++q) d_diag[25 * c + q] = D[q];

  auto build_edge_blk = [&](int fi, int nb, double sgn, float out_blk[25]) {
    if (fi < 0 || nb < 0) {
      for (int q = 0; q < 25; ++q) out_blk[q] = 0.0f;
      return;
    }
    const float s = static_cast<float>(sgn);
    const float nx = s * static_cast<float>(f_nx[fi]);
    const float ny = s * static_cast<float>(f_ny[fi]);
    const float nz = s * static_cast<float>(f_nz[fi]);
    const float area = static_cast<float>(f_area[fi]);
    const float un = 0.5f * ((uc + static_cast<float>(prim[1 * nc + nb])) * nx +
                             (vc + static_cast<float>(prim[2 * nc + nb])) * ny +
                             (wc + static_cast<float>(prim[3 * nc + nb])) * nz);
    const float af = 0.5f * (ac + static_cast<float>(prim[6 * nc + nb]));
    const float lc = (fabsf(un) + af) * area;
    const float rhof = 0.5f * (rc + static_cast<float>(prim[0 * nc + nb]));
    const float muf = 0.5f * (muc + static_cast<float>(mu_eff[nb]));
    const float kaf = 0.5f * (kac + static_cast<float>(kappa_eff[nb]));
    const float nueff = fmaxf((4.0f / 3.0f) * muf / rhof, kaf / (rhof * cv));
    const float lv = 2.0f * nueff * area / static_cast<float>(f_do[fi] + f_dn[fi]);
    compute_off_block_f32(nb, nc, nx, ny, nz, area, lc, lv, omega, gamma, prim, out_blk);
  };

  float Ly[25], Uy[25];
  build_edge_blk(ym_f[c], ym_nb[c], ym_s[c], Ly);
  build_edge_blk(yp_f[c], yp_nb[c], yp_s[c], Uy);
  for (int q = 0; q < 25; ++q) {
    d_Ly[25 * c + q] = Ly[q];
    d_Uy[25 * c + q] = Uy[q];
  }

  for (int p = off_ptr[c]; p < off_ptr[c + 1]; ++p) {
    float T[25];
    build_edge_blk(off_f[p], off_nb[p], off_s[p], T);
    for (int q = 0; q < 25; ++q) d_off_blk[25 * p + q] = T[q];
  }
}

__global__ void k_factorize_lines_f32(int n_lines, const int* __restrict__ line_ptr,
                                      const int* __restrict__ line_cells,
                                      const float* __restrict__ d_diag,
                                      const float* __restrict__ d_Ly,
                                      const float* __restrict__ d_Uy,
                                      float* __restrict__ d_B_inv,
                                      float* __restrict__ d_K) {
  const int l = blockIdx.x * blockDim.x + threadIdx.x;
  if (l >= n_lines) return;
  const int beg = line_ptr[l];
  const int end = line_ptr[l + 1];
  if (beg >= end) return;

  float prev_inv[25];
  {
    const int c0 = line_cells[beg];
    float D0[25];
    for (int q = 0; q < 25; ++q) D0[q] = d_diag[25 * c0 + q];
    if (!invert_5x5_f32(D0, prev_inv)) {
      for (int q = 0; q < 25; ++q) prev_inv[q] = 0.0f;
      for (int i = 0; i < 5; ++i) prev_inv[i * 5 + i] = 1.0f / fmaxf(fabsf(D0[i * 5 + i]), 1e-12f);
    }
    for (int q = 0; q < 25; ++q) {
      d_B_inv[25 * c0 + q] = prev_inv[q];
      d_K[25 * c0 + q] = 0.0f;
    }
  }
  for (int p = beg + 1; p < end; ++p) {
    const int c = line_cells[p];
    const int c_prev = line_cells[p - 1];
    float L[25], U_prev[25], K[25], KU[25], Bp[25], cur_inv[25];
    for (int q = 0; q < 25; ++q) {
      L[q] = d_Ly[25 * c + q];
      U_prev[q] = d_Uy[25 * c_prev + q];
      Bp[q] = d_diag[25 * c + q];
    }
    mat5_mul_f32(L, prev_inv, K);
    mat5_mul_f32(K, U_prev, KU);
    for (int q = 0; q < 25; ++q) Bp[q] -= KU[q];
    if (!invert_5x5_f32(Bp, cur_inv)) {
      for (int q = 0; q < 25; ++q) cur_inv[q] = 0.0f;
      for (int i = 0; i < 5; ++i) cur_inv[i * 5 + i] = 1.0f / fmaxf(fabsf(Bp[i * 5 + i]), 1e-12f);
    }
    for (int q = 0; q < 25; ++q) {
      d_K[25 * c + q] = K[q];
      d_B_inv[25 * c + q] = cur_inv[q];
      prev_inv[q] = cur_inv[q];
    }
  }
}

__global__ void k_f64_to_f32_zero_sol(int n, const double* __restrict__ in64,
                                      float* __restrict__ rhs32, float* __restrict__ sol32) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  rhs32[i] = static_cast<float>(in64[i]);
  sol32[i] = 0.0f;
}

__global__ void k_f32_to_f64(int n, const float* __restrict__ in32, double* __restrict__ out64) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  out64[i] = static_cast<double>(in32[i]);
}

__global__ void k_solve_color_lines_f32(int nc, int col_beg, int col_count,
                                        const int* __restrict__ color_lines,
                                        const int* __restrict__ line_ptr,
                                        const int* __restrict__ line_cells,
                                        const int* __restrict__ off_ptr,
                                        const int* __restrict__ off_nb,
                                        const float* __restrict__ d_off_blk,
                                        const float* __restrict__ d_B_inv,
                                        const float* __restrict__ d_K,
                                        const float* __restrict__ d_Uy,
                                        const float* __restrict__ rhs32,
                                        float* __restrict__ sol32) {
  const int tid = blockIdx.x * blockDim.x + threadIdx.x;
  if (tid >= col_count) return;
  const int l = color_lines[col_beg + tid];
  const int beg = line_ptr[l];
  const int end = line_ptr[l + 1];
  if (beg >= end) return;

  // Forward elimination along line (writing y_j directly into sol32[c] since same-color lines are independent)
  float prev_y[5] = {0, 0, 0, 0, 0};
  for (int p = beg; p < end; ++p) {
    const int c = line_cells[p];
    float b[5];
    for (int m = 0; m < 5; ++m) b[m] = rhs32[m * nc + c];
    for (int e = off_ptr[c]; e < off_ptr[c + 1]; ++e) {
      const int nb = off_nb[e];
      float xnb[5], prod[5];
      for (int m = 0; m < 5; ++m) xnb[m] = sol32[m * nc + nb];
      mat5_vec_f32(&d_off_blk[25 * e], xnb, prod);
      for (int m = 0; m < 5; ++m) b[m] -= prod[m];
    }
    if (p > beg) {
      float Kprev[5];
      mat5_vec_f32(&d_K[25 * c], prev_y, Kprev);
      for (int m = 0; m < 5; ++m) b[m] -= Kprev[m];
    }
    for (int m = 0; m < 5; ++m) {
      prev_y[m] = b[m];
      sol32[m * nc + c] = b[m];
    }
  }

  // Backward substitution along line
  float next_x[5] = {0, 0, 0, 0, 0};
  for (int p = end - 1; p >= beg; --p) {
    const int c = line_cells[p];
    float y[5];
    for (int m = 0; m < 5; ++m) y[m] = sol32[m * nc + c];
    if (p + 1 < end) {
      float Ux[5];
      mat5_vec_f32(&d_Uy[25 * c], next_x, Ux);
      for (int m = 0; m < 5; ++m) y[m] -= Ux[m];
    }
    float x[5];
    mat5_vec_f32(&d_B_inv[25 * c], y, x);
    for (int m = 0; m < 5; ++m) {
      next_x[m] = x[m];
      sol32[m * nc + c] = x[m];
    }
  }
}

}  // namespace

CudaLineSgsPreconditioner::CudaLineSgsPreconditioner(const DeviceMesh& dmesh, double gamma,
                                                     double R, LineSgsConfig cfg)
    : dmesh_(dmesh), gamma_(gamma), R_(R), cfg_(cfg) {
  allocate();
}

CudaLineSgsPreconditioner::~CudaLineSgsPreconditioner() { release(); }

void CudaLineSgsPreconditioner::allocate() {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  d_B_inv_ = alloc_dev<float>(25 * nc);
  d_K_ = alloc_dev<float>(25 * nc);
  d_U_ = alloc_dev<float>(25 * nc);
  d_diag_ = alloc_dev<float>(25 * nc);
  d_L_y_ = alloc_dev<float>(25 * nc);
  // Read nnz_off from d_off_ptr[nc]
  int nnz_off = 0;
  if (dmesh_.d_off_ptr != nullptr && nc > 0) {
    check_cuda(cudaMemcpy(&nnz_off, dmesh_.d_off_ptr + nc, sizeof(int), cudaMemcpyDeviceToHost),
               "read nnz_off");
  }
  d_off_blk_ = alloc_dev<float>(25 * static_cast<std::size_t>(nnz_off));
  d_work_ = alloc_dev<float>(5 * nc);
  d_rhs_f32_ = alloc_dev<float>(5 * nc);
}

void CudaLineSgsPreconditioner::release() noexcept {
  free_dev(d_B_inv_);
  free_dev(d_K_);
  free_dev(d_U_);
  free_dev(d_diag_);
  free_dev(d_L_y_);
  free_dev(d_off_blk_);
  free_dev(d_work_);
  free_dev(d_rhs_f32_);
}

void CudaLineSgsPreconditioner::build(const double* d_prim, const double* d_mu_eff,
                                      const double* d_kappa_eff, const double* d_dt,
                                      double ptc_diag) {
  const int nc = dmesh_.n_cells;
  const float cv = static_cast<float>(R_ / (gamma_ - 1.0));
  k_build_blocks_f32<<<grid_for(nc), kBlock>>>(
      nc, static_cast<float>(gamma_), cv, static_cast<float>(cfg_.omega),
      static_cast<float>(cfg_.diag_mult), static_cast<float>(ptc_diag), dmesh_.d_cf_ptr,
      dmesh_.d_cf_face, dmesh_.d_cf_sign, dmesh_.d_face_owner, dmesh_.d_face_neighbour,
      dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
      dmesh_.d_face_d_owner, dmesh_.d_face_d_neighbour, dmesh_.d_cell_vol, d_prim, d_mu_eff,
      d_kappa_eff, d_dt, dmesh_.d_y_minus_face, dmesh_.d_y_minus_nb, dmesh_.d_y_minus_sign,
      dmesh_.d_y_plus_face, dmesh_.d_y_plus_nb, dmesh_.d_y_plus_sign, dmesh_.d_off_ptr,
      dmesh_.d_off_face, dmesh_.d_off_nb, dmesh_.d_off_sign, d_diag_, d_L_y_, d_U_, d_off_blk_);

  if (dmesh_.n_lines > 0) {
    k_factorize_lines_f32<<<grid_for(dmesh_.n_lines), kBlock>>>(
        dmesh_.n_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells, d_diag_, d_L_y_, d_U_, d_B_inv_,
        d_K_);
  }
}

void CudaLineSgsPreconditioner::apply(const double* d_rhs_fp64, double* d_sol_fp64) {
  const int nc = dmesh_.n_cells;
  const int n5 = 5 * nc;
  k_f64_to_f32_zero_sol<<<grid_for(n5), kBlock>>>(n5, d_rhs_fp64, d_rhs_f32_, d_work_);

  const int sweeps = cfg_.nsweeps > 0 ? cfg_.nsweeps : 1;
  for (int s = 0; s < sweeps; ++s) {
    // Forward color sweep: 0 .. n_colors - 1
    for (int c = 0; c < dmesh_.n_line_colors; ++c) {
      const int beg = dmesh_.h_color_ptr[static_cast<std::size_t>(c)];
      const int cnt = dmesh_.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
      if (cnt <= 0) continue;
      k_solve_color_lines_f32<<<grid_for(cnt), kBlock>>>(
          nc, beg, cnt, dmesh_.d_color_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells,
          dmesh_.d_off_ptr, dmesh_.d_off_nb, d_off_blk_, d_B_inv_, d_K_, d_U_, d_rhs_f32_, d_work_);
    }
    // Backward color sweep: n_colors - 1 .. 0 (symmetric SGS)
    for (int c = dmesh_.n_line_colors - 1; c >= 0; --c) {
      const int beg = dmesh_.h_color_ptr[static_cast<std::size_t>(c)];
      const int cnt = dmesh_.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
      if (cnt <= 0) continue;
      k_solve_color_lines_f32<<<grid_for(cnt), kBlock>>>(
          nc, beg, cnt, dmesh_.d_color_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells,
          dmesh_.d_off_ptr, dmesh_.d_off_nb, d_off_blk_, d_B_inv_, d_K_, d_U_, d_rhs_f32_, d_work_);
    }
  }

  k_f32_to_f64<<<grid_for(n5), kBlock>>>(n5, d_work_, d_sol_fp64);
}

}  // namespace rans::cuda
