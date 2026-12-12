// ============================================================================
// ① 役割 (Role):
//    CudaResidualEvaluator クラスのライフサイクル・Host<->Device 転送および
//    勾配・流束・境界・集約ステージのディスパッチを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaResidualEvaluator::evaluate_on_device()
//    - CudaResidualEvaluator::prepare_primitives_and_gradients()
//    - CudaResidualEvaluator::update_effective_viscosity()
//    - CudaResidualEvaluator::finish_residual_on_device()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_residual_common.cuh"

#include <string>
#include <vector>

#include "rans/core/state.hpp"

namespace rans::cuda {
namespace {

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

}  // namespace

CudaResidualEvaluator::CudaResidualEvaluator(const DeviceMesh& dmesh, ResidualConfig cfg)
    : dmesh_(dmesh), cfg_(cfg) {
  allocate();
}

CudaResidualEvaluator::~CudaResidualEvaluator() { release(); }

void CudaResidualEvaluator::allocate() {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  const std::size_t nf = static_cast<std::size_t>(dmesh_.n_faces);
  d_U_internal_ = alloc_dev<double>(5 * nc);
  d_R_internal_ = alloc_dev<double>(5 * nc);
  d_prim_ = alloc_dev<double>(7 * nc);
  d_grad_muscl_ = alloc_dev<double>(15 * nc);
  d_grad_visc_ = alloc_dev<double>(12 * nc);
  d_gn_buf_ = alloc_dev<double>(5 * static_cast<std::size_t>(dmesh_.n_bnd_grad_corrs));
  d_phi_ = alloc_dev<double>(5 * nc);
  d_vk_scale2_ = alloc_dev<double>(5);
  d_mu_mol_ = alloc_dev<double>(nc);
  d_mu_eff_ = alloc_dev<double>(nc);
  d_kappa_eff_ = alloc_dev<double>(nc);
  d_mu_t_ = alloc_dev<double>(nc);
  d_kappa_t_ = alloc_dev<double>(nc);
  d_face_flux_ = alloc_dev<double>(5 * nf);
  d_face_sr_ = alloc_dev<double>(nf);
  d_dt_ = alloc_dev<double>(nc);
  if (nc > 0 && dmesh_.d_cell_vol != nullptr) {
    std::vector<double> h_vol(nc);
    check_cuda(cudaMemcpy(h_vol.data(), dmesh_.d_cell_vol, nc * sizeof(double),
                          cudaMemcpyDeviceToHost),
               "read cell_vol for total_vol");
    double vsum = 0.0;
    for (double v : h_vol) vsum += v;
    inv_total_vol_ = (vsum > 1.0e-30) ? (1.0 / vsum) : 1.0;
  }
}

void CudaResidualEvaluator::release() noexcept {
  free_dev(d_U_internal_);
  free_dev(d_R_internal_);
  free_dev(d_prim_);
  free_dev(d_grad_muscl_);
  free_dev(d_grad_visc_);
  free_dev(d_gn_buf_);
  free_dev(d_phi_);
  free_dev(d_vk_scale2_);
  free_dev(d_mu_mol_);
  free_dev(d_mu_eff_);
  free_dev(d_kappa_eff_);
  free_dev(d_mu_t_);
  free_dev(d_kappa_t_);
  free_dev(d_face_flux_);
  free_dev(d_face_sr_);
  free_dev(d_dt_);
}

void CudaResidualEvaluator::upload_state(const StateField& states, double* d_U_soa) const {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  std::vector<double> host_soa(5 * nc);
  for (std::size_t c = 0; c < nc; ++c) {
    host_soa[0 * nc + c] = states[c].rho;
    host_soa[1 * nc + c] = states[c].rho_u;
    host_soa[2 * nc + c] = states[c].rho_v;
    host_soa[3 * nc + c] = states[c].rho_w;
    host_soa[4 * nc + c] = states[c].rho_E;
  }
  check_cuda(cudaMemcpy(d_U_soa, host_soa.data(), 5 * nc * sizeof(double), cudaMemcpyHostToDevice),
             "upload_state");
}

void CudaResidualEvaluator::download_state(const double* d_U_soa, StateField& states) const {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  std::vector<double> host_soa(5 * nc);
  check_cuda(cudaMemcpy(host_soa.data(), d_U_soa, 5 * nc * sizeof(double), cudaMemcpyDeviceToHost),
             "download_state");
  states.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    states[c] = Conservative{host_soa[0 * nc + c], host_soa[1 * nc + c], host_soa[2 * nc + c],
                             host_soa[3 * nc + c], host_soa[4 * nc + c]};
  }
}

void CudaResidualEvaluator::download_residual(const double* d_R_soa,
                                              std::vector<Flux5>& residual_out) const {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  std::vector<double> host_soa(5 * nc);
  check_cuda(cudaMemcpy(host_soa.data(), d_R_soa, 5 * nc * sizeof(double), cudaMemcpyDeviceToHost),
             "download_residual");
  residual_out.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    residual_out[c] = Flux5{host_soa[0 * nc + c], host_soa[1 * nc + c], host_soa[2 * nc + c],
                            host_soa[3 * nc + c], host_soa[4 * nc + c]};
  }
}

void CudaResidualEvaluator::upload_eddy_viscosity(const std::vector<double>& mu_t,
                                                  const std::vector<double>& kappa_t) {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  check_cuda(cudaMemcpy(d_mu_t_, mu_t.data(), nc * sizeof(double), cudaMemcpyHostToDevice),
             "upload mu_t");
  check_cuda(cudaMemcpy(d_kappa_t_, kappa_t.data(), nc * sizeof(double), cudaMemcpyHostToDevice),
             "upload kappa_t");
}

void CudaResidualEvaluator::prepare_primitives_and_gradients(const double* d_U_soa,
                                                             bool force_visc_grad) {
  detail::launch_residual_prim_grad(dmesh_, cfg_, inv_total_vol_, d_U_soa, d_mu_t_, d_kappa_t_,
                                    d_prim_, d_mu_mol_, d_mu_eff_, d_kappa_eff_, d_grad_muscl_,
                                    d_grad_visc_, d_gn_buf_, d_vk_scale2_, d_phi_, force_visc_grad);
}

void CudaResidualEvaluator::update_effective_viscosity() {
  const double cp = cfg_.gamma * cfg_.R / (cfg_.gamma - 1.0);
  detail::launch_residual_eff_visc(dmesh_.n_cells, cp / cfg_.Pr, d_mu_mol_, d_mu_t_, d_kappa_t_,
                                   d_mu_eff_, d_kappa_eff_);
}

void CudaResidualEvaluator::finish_residual_on_device(double* d_R_soa, bool compute_dt) {
  detail::launch_residual_interior_periodic(dmesh_, cfg_, d_prim_, d_mu_eff_, d_kappa_eff_,
                                            d_grad_muscl_, d_grad_visc_, d_phi_,
                                            d_face_flux_, d_face_sr_);
  detail::launch_residual_bc_and_gather(dmesh_, cfg_, d_prim_, d_mu_mol_, d_mu_eff_, d_kappa_eff_,
                                        d_grad_visc_, d_face_flux_, d_face_sr_,
                                        d_R_soa, d_dt_, compute_dt);
}

void CudaResidualEvaluator::evaluate_on_device(const double* d_U_soa, double* d_R_soa,
                                               bool compute_dt) {
  prepare_primitives_and_gradients(d_U_soa, false);
  finish_residual_on_device(d_R_soa, compute_dt);
}

void CudaResidualEvaluator::evaluate(const StateField& states, std::vector<Flux5>& residual_out) {
  const int nc = dmesh_.n_cells;
  double* d_U = alloc_dev<double>(static_cast<std::size_t>(5) * nc);
  double* d_R = alloc_dev<double>(static_cast<std::size_t>(5) * nc);
  upload_state(states, d_U);
  evaluate_on_device(d_U, d_R, false);
  download_residual(d_R, residual_out);
  free_dev(d_U);
  free_dev(d_R);
}

}  // namespace rans::cuda
