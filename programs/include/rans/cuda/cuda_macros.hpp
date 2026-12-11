#pragma once
// ============================================================================
// ① 役割 (Role):
//    CUDA バックエンド共通のホスト/デバイス修飾マクロ（RANS_HD）および
//    GPU デバイス情報照会 API を提供する。公開ヘッダに CUDA ヘッダを露出しない。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - マクロ RANS_HD: __CUDACC__ 定義時 __host__ __device__、未定義時は空
//    - struct rans::cuda::DeviceInfo: GPU デバイス名・Compute Capability・VRAM 容量
//    - rans::cuda::query_device(int device_id)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include <cstddef>
#include <string>

#ifdef __CUDACC__
#define RANS_HD __host__ __device__
#else
#define RANS_HD
#endif

namespace rans::cuda {

struct DeviceInfo {
  int device_id = 0;
  std::string name;
  int cc_major = 0;
  int cc_minor = 0;
  std::size_t total_mem_bytes = 0;
};

DeviceInfo query_device(int device_id = 0);
void synchronize_device();

}  // namespace rans::cuda
