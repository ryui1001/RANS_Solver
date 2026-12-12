// ============================================================================
// ① 役割 (Role):
//    CudaCoupledNewtonKrylovSolver の分割翻訳単位間で共有する CUDA/cuBLAS
//    エラーチェック・メモリ確保・計測ユーティリティを提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::cuda::detail::cuda_check / cublas_check / dev_alloc / dev_free / elapsed_ms
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#pragma once

#include "rans/cuda/cuda_coupled_nk.hpp"

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "rans/core/state.hpp"

namespace rans::cuda::detail {

using Clock = std::chrono::steady_clock;

inline double elapsed_ms(Clock::time_point t0) {
  return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

inline void cuda_check(cudaError_t err, const char* what) {
  if (err != cudaSuccess) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("CUDA error in CudaCoupledNewtonKrylovSolver (") + what + "): " +
                          cudaGetErrorString(err));
  }
}

inline void cublas_check(cublasStatus_t st, const char* what) {
  if (st != CUBLAS_STATUS_SUCCESS) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("cuBLAS error in CudaCoupledNewtonKrylovSolver (") + what +
                          "): code " + std::to_string(static_cast<int>(st)));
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

}  // namespace rans::cuda::detail
