#pragma once
// ============================================================================
// ① 役割 (Role):
//    メッシュ幾何・CSR トポロジ・WLSQ ステンシル・リミッタ CSR・境界パッチ記述子・
//    カラー内ライン長ソート済み LineTopology を GPU デバイスメモリへ常駐格納する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::cuda::BoundaryPatchDesc: 境界条件種別（壁・滑り壁・流入・流出・遠方）とパラメータ
//    - struct rans::cuda::DeviceMesh: SoA デバイス配列（RAII 管理、コピー禁止・ムーブ可）
//    - DeviceMesh::upload(mesh, patches): 初期化時 1 回のみ Host -> Device 転送
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "rans/bc/farfield_bc.hpp"
#include "rans/mesh/line_topology.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"

namespace rans::cuda {

enum class TurbBcKind : int {
  Preserve = 0,
  WallZero = 1,
  InletRatio = 2,
  InletFixed = 3,
  WallOmega = 4,
  WallLogOmega = 5,
};

struct TurbPatchDesc {
  std::string patch_name;
  TurbBcKind kind = TurbBcKind::Preserve;
  double param = 0.0;  // ratio / fixed value / beta1
};

enum class BcKind : int {
  NoSlipAdiabatic = 0,
  NoSlipIsothermal = 1,
  SlipWall = 2,
  InflowRiemann = 3,
  InflowTotal = 4,
  InflowFixedVelTemp = 5,
  OutflowPressure = 6,
  FarfieldRiemann = 7,
  FarfieldOutflowPressure = 8,
};

struct BoundaryPatchDesc {
  std::string patch_name;
  BcKind kind = BcKind::SlipWall;
  FreestreamState freestream{};
  double p_back = 101325.0;
  double wall_T = 300.0;
  double wall_u = 0.0;
  double wall_v = 0.0;
  double wall_w = 0.0;
  // When true in a rotating MRF zone, wall velocity is fixed in the inertial frame (e.g. casing shroud).
  bool stationary_in_inertial = false;
};

struct BoundaryPatchSlice {
  int offset = 0;
  int count = 0;
};

struct DeviceMesh {
  int n_cells = 0;
  int n_interior_faces = 0;
  int n_faces = 0;
  int n_periodic_pairs = 0;
  int n_bnd_faces_desc = 0;
  int n_bnd_grad_corrs = 0;

  // Cell geometry (SoA, size = n_cells)
  double* d_cell_vol = nullptr;
  double* d_cell_inv_vol = nullptr;
  double* d_cell_cx = nullptr;
  double* d_cell_cy = nullptr;
  double* d_cell_cz = nullptr;
  double* d_cell_h = nullptr;

  // Face geometry (SoA, size = n_faces)
  int* d_face_owner = nullptr;
  int* d_face_neighbour = nullptr;
  double* d_face_nx = nullptr;
  double* d_face_ny = nullptr;
  double* d_face_nz = nullptr;
  double* d_face_area = nullptr;
  double* d_face_fx = nullptr;
  double* d_face_fy = nullptr;
  double* d_face_fz = nullptr;
  double* d_face_d_owner = nullptr;
  double* d_face_d_neighbour = nullptr;

  // Periodic pairs (size = n_periodic_pairs)
  int* d_per_face_a = nullptr;
  int* d_per_face_b = nullptr;
  int* d_per_cell_a = nullptr;
  int* d_per_cell_b = nullptr;
  double* d_per_sepx = nullptr;
  double* d_per_sepy = nullptr;
  double* d_per_sepz = nullptr;
  double* d_per_rot = nullptr;    // 9 * n_periodic_pairs (row-major rot_a_to_b)
  int* d_per_is_rot = nullptr;    // n_periodic_pairs (0=translational, 1=rotational)

  // Cell -> Face CSR for race-free deterministic residual aggregation
  int* d_cf_ptr = nullptr;     // n_cells + 1
  int* d_cf_face = nullptr;    // nnz_cf
  double* d_cf_sign = nullptr; // nnz_cf (+1 owner, -1 neighbour)

  // WLSQ CSR stencil (shared by MUSCL and Viscous gradients)
  int* d_ls_ptr = nullptr;      // n_cells + 1
  int* d_ls_nb = nullptr;       // nnz_ls
  double* d_ls_wdx = nullptr;   // 3 * nnz_ls (MUSCL weighted dx)
  double* d_ls_w = nullptr;     // 3 * nnz_ls (Householder-QR direct weights for Viscous)
  double* d_ls_inv = nullptr;   // 9 * n_cells (3x3 pseudoinverse for MUSCL)
  int* d_ls_rank = nullptr;     // n_cells
  int* d_ls_rot_id = nullptr;   // nnz_ls (rotational transform index into d_ls_rot_mats)
  double* d_ls_rot_mats = nullptr;  // 9 * n_rot (index 0 = identity)

  // Boundary normal gradient extrapolation corrections (for MUSCL)
  int* d_bgc_own = nullptr;
  int* d_bgc_c1 = nullptr;
  int* d_bgc_c2 = nullptr;
  double* d_bgc_nx = nullptr;
  double* d_bgc_ny = nullptr;
  double* d_bgc_nz = nullptr;
  double* d_bgc_t = nullptr;

  // Venkatakrishnan limiter CSR
  int* d_lim_g_ptr = nullptr;   // n_cells + 1
  int* d_lim_g_nb = nullptr;    // nnz_g
  int* d_lim_g_rot_id = nullptr; // nnz_g (rotational transform index into d_ls_rot_mats)
  int* d_lim_l_ptr = nullptr;   // n_cells + 1
  double* d_lim_rx = nullptr;   // nnz_l
  double* d_lim_ry = nullptr;   // nnz_l
  double* d_lim_rz = nullptr;   // nnz_l

  // Flattened boundary face descriptors (non-periodic physical boundaries)
  int* d_bf_face = nullptr;     // n_bnd_faces_desc
  int* d_bf_kind = nullptr;     // BcKind as int
  int* d_bf_c2 = nullptr;       // G2/G3 wall stencil cell 2 (-1 if none)
  int* d_bf_c3 = nullptr;       // G2/G3 wall stencil cell 3 (-1 if none)
  double* d_bf_d2 = nullptr;
  double* d_bf_d3 = nullptr;
  double* d_bf_p = nullptr;     // freestream p or p_back
  double* d_bf_T = nullptr;     // freestream T or wall_T
  double* d_bf_u = nullptr;     // freestream u or wall_u
  double* d_bf_v = nullptr;
  double* d_bf_w = nullptr;
  double* d_bf_mrf_scale = nullptr;  // 1.0 rotating with MRF, 0.0 stationary in inertial frame

  // Optional wall distance & turbulence scalar BCs (aligned with d_bf_face)
  double* d_wall_dist = nullptr;       // n_cells (nullptr if laminar)
  int* d_bf_turb0_kind = nullptr;      // n_bnd_faces_desc (TurbBcKind)
  double* d_bf_turb0_param = nullptr;  // n_bnd_faces_desc
  int* d_bf_turb0_has_bc = nullptr;    // n_bnd_faces_desc (0=Preserve, 1=explicit BC)
  int* d_bf_turb1_kind = nullptr;      // n_bnd_faces_desc (TurbBcKind)
  double* d_bf_turb1_param = nullptr;  // n_bnd_faces_desc
  int* d_bf_turb1_has_bc = nullptr;    // n_bnd_faces_desc

  // Color-sorted LineTopology CSR for GPU FP32 Multicolor Line-SGS
  int n_lines = 0;
  int max_line_len = 0;
  int n_line_colors = 0;
  std::vector<int> h_color_ptr;  // host copy of color_ptr for kernel launch sizing
  std::unordered_map<std::string, BoundaryPatchSlice> h_patch_slices;
  int* d_line_ptr = nullptr;     // n_lines + 1
  int* d_line_cells = nullptr;   // n_cells
  int* d_color_lines = nullptr;  // n_lines (sorted by descending line length within each color)
  int* d_y_minus_face = nullptr; // n_cells (-1 if none)
  int* d_y_minus_nb = nullptr;
  double* d_y_minus_sign = nullptr;
  int* d_y_plus_face = nullptr;
  int* d_y_plus_nb = nullptr;
  double* d_y_plus_sign = nullptr;
  // Cross-line (off-line) neighbours CSR for general unstructured multicolor SGS
  int* d_off_ptr = nullptr;      // n_cells + 1
  int* d_off_face = nullptr;     // nnz_off
  int* d_off_nb = nullptr;
  double* d_off_sign = nullptr;

  DeviceMesh() = default;
  ~DeviceMesh();
  DeviceMesh(const DeviceMesh&) = delete;
  DeviceMesh& operator=(const DeviceMesh&) = delete;
  DeviceMesh(DeviceMesh&& other) noexcept;
  DeviceMesh& operator=(DeviceMesh&& other) noexcept;

  static DeviceMesh upload(const Mesh& mesh, const std::vector<BoundaryPatchDesc>& patches,
                           bool build_bnd_grad_extrap = true,
                           const WallDistanceField* wall_dist = nullptr,
                           const std::vector<TurbPatchDesc>& turb_bc0 = {},
                           const std::vector<TurbPatchDesc>& turb_bc1 = {});
  // Update a contiguous slice [offset, offset+count) of flattened boundary face parameters
  // on the device (used by multi-zone mixing-plane coupling). Any null pointer is skipped.
  void update_boundary_face_values(int offset, int count,
                                   const double* p, const double* T,
                                   const double* u, const double* v, const double* w,
                                   const double* turb0_param = nullptr,
                                   const double* turb1_param = nullptr) const;
  void release() noexcept;
};

}  // namespace rans::cuda
