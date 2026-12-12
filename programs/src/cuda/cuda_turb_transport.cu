// ============================================================================
// ① 役割 (Role):
//    CudaTurbTransport クラスのライフサイクル・スカラー勾配・セル残差集約および
//    SA / SST モデル別カーネルへのディスパッチを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaTurbTransport::compute_eddy_viscosity()
//    - CudaTurbTransport::evaluate_residual_on_device()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_turb_common.cuh"

#include <stdexcept>
#include <string>

#include "rans/core/state.hpp"

namespace rans::cuda {
namespace {

inline void cuda_check(cudaError_t err, const char* what) {
  if (err != cudaSuccess) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("CUDA error in CudaTurbTransport (") + what + "): " +
                          cudaGetErrorString(err));
  }
}

template <typename T>
T* dev_alloc(std::size_t n) {
  if (n == 0) return nullptr;
  T* ptr = nullptr;
  cuda_check(cudaMalloc(&ptr, n * sizeof(T)), "cudaMalloc");
  return ptr;
}

template <typename T>
void dev_free(T*& ptr) noexcept {
  if (ptr) {
    cudaFree(ptr);
    ptr = nullptr;
  }
}

__global__ void k_scalar_grad(int nc, const int* __restrict__ ls_ptr,
                              const int* __restrict__ ls_nb,
                              const double* __restrict__ ls_w,
                              const int* __restrict__ ls_rank,
                              const double* __restrict__ f,
                              double* __restrict__ grad) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (ls_rank[c] <= 0) {
    grad[0 * nc + c] = 0.0;
    grad[1 * nc + c] = 0.0;
    grad[2 * nc + c] = 0.0;
    return;
  }
  const int pb = ls_ptr[c];
  const int pe = ls_ptr[c + 1];
  const double fc = f[c];
  double gx = 0.0, gy = 0.0, gz = 0.0;
  for (int p = pb; p < pe; ++p) {
    const double df = f[ls_nb[p]] - fc;
    gx += ls_w[3 * p + 0] * df;
    gy += ls_w[3 * p + 1] * df;
    gz += ls_w[3 * p + 2] * df;
  }
  grad[0 * nc + c] = gx;
  grad[1 * nc + c] = gy;
  grad[2 * nc + c] = gz;
}

// SA cell sources (src[c], lam[c])

__global__ void k_turb_gather(int nc, int nf, int ns,
                              const int* __restrict__ cf_ptr,
                              const int* __restrict__ cf_face,
                              const double* __restrict__ cf_sign,
                              const double* __restrict__ cell_vol,
                              const double* __restrict__ phi,
                              const double* __restrict__ src,
                              const double* __restrict__ lam,
                              const double* __restrict__ face_flux,
                              double* __restrict__ R_turb) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const int pb = cf_ptr[c];
  const int pe = cf_ptr[c + 1];
  const double vol = cell_vol[c];
  for (int s = 0; s < ns; ++s) {
    double acc = 0.0;
    const double* ff = &face_flux[s * nf];
    for (int p = pb; p < pe; ++p) {
      acc += cf_sign[p] * ff[cf_face[p]];
    }
    acc += vol * (lam[s * nc + c] * phi[s * nc + c] - src[s * nc + c]);
    R_turb[s * nc + c] = acc;
  }
}

}  // namespace

namespace detail {
void launch_scalar_grad(const DeviceMesh& dmesh, const double* d_field, double* d_grad_out) {
  const int nc = dmesh.n_cells;
  const int blk = 256;
  k_scalar_grad<<<(nc + blk - 1) / blk, blk>>>(nc, dmesh.d_ls_ptr, dmesh.d_ls_nb, dmesh.d_ls_w,
                                               dmesh.d_ls_rank, d_field, d_grad_out);
}
}  // namespace detail

CudaTurbTransport::CudaTurbTransport(const DeviceMesh& dmesh, TurbTransportConfig cfg)
    : dmesh_(dmesh), cfg_(cfg) {
  ns_ = n_scalars();
  if (ns_ > 0 && dmesh_.d_wall_dist == nullptr) {
    throw SolverError(ErrCode::InvalidParameter,
                      "CudaTurbTransport requires DeviceMesh uploaded with WallDistanceField");
  }
  allocate();
}

CudaTurbTransport::~CudaTurbTransport() { release(); }

void CudaTurbTransport::allocate() {
  if (ns_ <= 0) return;
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  const std::size_t nf = static_cast<std::size_t>(dmesh_.n_faces);
  d_grad_phi_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * 3 * nc);
  d_src_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
  d_lam_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
  d_face_flux_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nf);
  if (cfg_.model == TurbModelKind::Sst) {
    d_diff_ = dev_alloc<double>(2 * nc);
    d_grad_rho_ = dev_alloc<double>(3 * nc);
    d_grad_diff_ = dev_alloc<double>(6 * nc);
  }
}

void CudaTurbTransport::release() noexcept {
  dev_free(d_grad_phi_);
  dev_free(d_src_);
  dev_free(d_lam_);
  dev_free(d_diff_);
  dev_free(d_grad_rho_);
  dev_free(d_grad_diff_);
  dev_free(d_face_flux_);
}

void CudaTurbTransport::compute_eddy_viscosity(const double* d_prim, const double* d_mu_mol,
                                               const double* d_grad_visc, const double* d_phi,
                                               double* d_mu_t, double* d_kappa_t) const {
  if (ns_ <= 0) return;
  const double cp = cfg_.gamma * cfg_.R / (cfg_.gamma - 1.0);
  const double cp_over_prt = cp / detail::kPrT;
  if (cfg_.model == TurbModelKind::Sa) {
    detail::launch_sa_eddy_visc(dmesh_, cp_over_prt, d_prim, d_mu_mol, d_phi, d_mu_t, d_kappa_t);
  } else if (cfg_.model == TurbModelKind::Sst) {
    detail::launch_sst_eddy_visc(dmesh_, cfg_, cp_over_prt, d_prim, d_mu_mol, d_grad_visc, d_phi,
                                 d_mu_t, d_kappa_t);
  }
}

void CudaTurbTransport::evaluate_residual_on_device(const double* d_prim, const double* d_mu_mol,
                                                    const double* d_grad_visc, const double* d_phi,
                                                    double* d_R_turb) {
  if (ns_ <= 0) return;
  const int nc = dmesh_.n_cells;
  const int nf = dmesh_.n_faces;
  const int blk = 256;
  const int grd_c = (nc + blk - 1) / blk;

  for (int s = 0; s < ns_; ++s) {
    detail::launch_scalar_grad(dmesh_, d_phi + static_cast<std::size_t>(s) * nc,
                               d_grad_phi_ + static_cast<std::size_t>(s) * 3 * nc);
  }

  if (cfg_.model == TurbModelKind::Sa) {
    detail::launch_sa_residual(dmesh_, cfg_, d_prim, d_mu_mol, d_grad_visc, d_phi, d_grad_phi_,
                               d_src_, d_lam_, d_face_flux_);
  } else if (cfg_.model == TurbModelKind::Sst) {
    detail::launch_sst_residual(dmesh_, cfg_, d_prim, d_mu_mol, d_grad_visc, d_phi, d_grad_phi_,
                                d_src_, d_lam_, d_diff_, d_grad_rho_, d_grad_diff_, d_face_flux_);
  }

  k_turb_gather<<<grd_c, blk>>>(nc, nf, ns_, dmesh_.d_cf_ptr, dmesh_.d_cf_face, dmesh_.d_cf_sign,
                                dmesh_.d_cell_vol, d_phi, d_src_, d_lam_, d_face_flux_, d_R_turb);
}

}  // namespace rans::cuda
