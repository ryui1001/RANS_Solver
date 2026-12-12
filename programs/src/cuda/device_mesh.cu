// ============================================================================
// ① 役割 (Role):
//    DeviceMesh の Host -> Device 一括転送・解放および CUDA デバイス照会の実装。
//    MeshTopology / LsStencilCsr / LineTopology（カラー内ライン長降順ソート済み）を
//    SoA フラット配列として GPU デバイスメモリへ常駐配置する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::cuda::query_device(), rans::cuda::synchronize_device()
//    - DeviceMesh::upload(mesh, patches, build_bnd_grad_extrap)
//    - DeviceMesh::release()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "rans/cuda/device_mesh.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>
#include <unordered_map>

#include "rans/core/state.hpp"
#include "rans/cuda/cuda_macros.hpp"
#include "rans/grad/ls_stencil.hpp"

namespace rans::cuda {
namespace {

inline void check_cuda(cudaError_t err, const char* what) {
  if (err != cudaSuccess) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("CUDA error in ") + what + ": " + cudaGetErrorString(err));
  }
}

template <typename T>
T* upload_vec(const std::vector<T>& host) {
  if (host.empty()) return nullptr;
  T* dev = nullptr;
  const std::size_t bytes = host.size() * sizeof(T);
  check_cuda(cudaMalloc(&dev, bytes), "cudaMalloc");
  check_cuda(cudaMemcpy(dev, host.data(), bytes, cudaMemcpyHostToDevice), "cudaMemcpy H2D");
  return dev;
}

template <typename T>
void free_dev(T*& ptr) noexcept {
  if (ptr != nullptr) {
    cudaFree(ptr);
    ptr = nullptr;
  }
}

long long pick_aligned_cell(const MeshTopology& topo, const Mesh& mesh, long long cell,
                            long long excl_face, long long excl_other, const double target[3],
                            double min_dot) {
  long long best = -1;
  double best_dot = min_dot;
  const std::size_t uc = static_cast<std::size_t>(cell);
  for (std::size_t p = topo.cell_face_ptr[uc]; p < topo.cell_face_ptr[uc + 1]; ++p) {
    const CellFaceEdge& e = topo.cell_face_edges[p];
    if (e.other < 0 || e.face == excl_face || e.other == excl_other || e.is_periodic) continue;
    const FaceGeom& g = mesh.faces[static_cast<std::size_t>(e.face)];
    const double d =
        e.sign * (g.normal[0] * target[0] + g.normal[1] * target[1] + g.normal[2] * target[2]);
    if (d > best_dot) {
      best_dot = d;
      best = e.other;
    }
  }
  return best;
}

}  // namespace

DeviceInfo query_device(int device_id) {
  int count = 0;
  check_cuda(cudaGetDeviceCount(&count), "cudaGetDeviceCount");
  if (device_id < 0 || device_id >= count) {
    throw SolverError(ErrCode::InvalidParameter, "requested CUDA device_id out of range");
  }
  cudaDeviceProp prop{};
  check_cuda(cudaGetDeviceProperties(&prop, device_id), "cudaGetDeviceProperties");
  DeviceInfo info;
  info.device_id = device_id;
  info.name = prop.name;
  info.cc_major = prop.major;
  info.cc_minor = prop.minor;
  info.total_mem_bytes = prop.totalGlobalMem;
  return info;
}

void synchronize_device() { check_cuda(cudaDeviceSynchronize(), "cudaDeviceSynchronize"); }

DeviceMesh::~DeviceMesh() { release(); }

DeviceMesh::DeviceMesh(DeviceMesh&& other) noexcept { *this = std::move(other); }

DeviceMesh& DeviceMesh::operator=(DeviceMesh&& other) noexcept {
  if (this == &other) return *this;
  release();
  std::memcpy(this, &other, offsetof(DeviceMesh, h_color_ptr));
  h_color_ptr = std::move(other.h_color_ptr);
  h_patch_slices = std::move(other.h_patch_slices);
  const std::size_t tail_off = offsetof(DeviceMesh, d_line_ptr);
  std::memcpy(reinterpret_cast<char*>(this) + tail_off,
              reinterpret_cast<const char*>(&other) + tail_off, sizeof(DeviceMesh) - tail_off);
  std::memset(&other, 0, offsetof(DeviceMesh, h_color_ptr));
  std::memset(reinterpret_cast<char*>(&other) + tail_off, 0, sizeof(DeviceMesh) - tail_off);
  return *this;
}

void DeviceMesh::release() noexcept {
  free_dev(d_cell_vol);
  free_dev(d_cell_inv_vol);
  free_dev(d_cell_cx);
  free_dev(d_cell_cy);
  free_dev(d_cell_cz);
  free_dev(d_cell_h);
  free_dev(d_face_owner);
  free_dev(d_face_neighbour);
  free_dev(d_face_nx);
  free_dev(d_face_ny);
  free_dev(d_face_nz);
  free_dev(d_face_area);
  free_dev(d_face_fx);
  free_dev(d_face_fy);
  free_dev(d_face_fz);
  free_dev(d_face_d_owner);
  free_dev(d_face_d_neighbour);
  free_dev(d_per_face_a);
  free_dev(d_per_face_b);
  free_dev(d_per_cell_a);
  free_dev(d_per_cell_b);
  free_dev(d_per_sepx);
  free_dev(d_per_sepy);
  free_dev(d_per_sepz);
  free_dev(d_per_rot);
  free_dev(d_per_is_rot);
  free_dev(d_cf_ptr);
  free_dev(d_cf_face);
  free_dev(d_cf_sign);
  free_dev(d_ls_ptr);
  free_dev(d_ls_nb);
  free_dev(d_ls_wdx);
  free_dev(d_ls_w);
  free_dev(d_ls_inv);
  free_dev(d_ls_rank);
  free_dev(d_ls_rot_id);
  free_dev(d_ls_rot_mats);
  free_dev(d_bgc_own);
  free_dev(d_bgc_c1);
  free_dev(d_bgc_c2);
  free_dev(d_bgc_nx);
  free_dev(d_bgc_ny);
  free_dev(d_bgc_nz);
  free_dev(d_bgc_t);
  free_dev(d_lim_g_ptr);
  free_dev(d_lim_g_nb);
  free_dev(d_lim_g_rot_id);
  free_dev(d_lim_l_ptr);
  free_dev(d_lim_rx);
  free_dev(d_lim_ry);
  free_dev(d_lim_rz);
  free_dev(d_bf_face);
  free_dev(d_bf_kind);
  free_dev(d_bf_c2);
  free_dev(d_bf_c3);
  free_dev(d_bf_d2);
  free_dev(d_bf_d3);
  free_dev(d_bf_p);
  free_dev(d_bf_T);
  free_dev(d_bf_u);
  free_dev(d_bf_v);
  free_dev(d_bf_w);
  free_dev(d_bf_mrf_scale);
  free_dev(d_wall_dist);
  free_dev(d_bf_turb0_kind);
  free_dev(d_bf_turb0_param);
  free_dev(d_bf_turb0_has_bc);
  free_dev(d_bf_turb1_kind);
  free_dev(d_bf_turb1_param);
  free_dev(d_bf_turb1_has_bc);
  free_dev(d_line_ptr);
  free_dev(d_line_cells);
  free_dev(d_color_lines);
  free_dev(d_y_minus_face);
  free_dev(d_y_minus_nb);
  free_dev(d_y_minus_sign);
  free_dev(d_y_plus_face);
  free_dev(d_y_plus_nb);
  free_dev(d_y_plus_sign);
  free_dev(d_off_ptr);
  free_dev(d_off_face);
  free_dev(d_off_nb);
  free_dev(d_off_sign);
  h_color_ptr.clear();
  n_cells = 0;
  n_interior_faces = 0;
  n_faces = 0;
}

DeviceMesh DeviceMesh::upload(const Mesh& mesh, const std::vector<BoundaryPatchDesc>& patches,
                              bool build_bnd_grad_extrap,
                              const WallDistanceField* wall_dist,
                              const std::vector<TurbPatchDesc>& turb_bc0,
                              const std::vector<TurbPatchDesc>& turb_bc1) {
  mesh.validate();
  const MeshTopology& topo = mesh.topology();
  const LsStencilCsr ls = build_ls_stencils_csr(mesh);

  DeviceMesh dm;
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t nf = mesh.faces.size();
  dm.n_cells = static_cast<int>(nc);
  dm.n_interior_faces = static_cast<int>(mesh.n_interior_faces);
  dm.n_faces = static_cast<int>(nf);
  dm.n_periodic_pairs = static_cast<int>(mesh.periodic_pairs.size());

  // 1. Cell geometry (SoA)
  std::vector<double> cx(nc), cy(nc), cz(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    cx[c] = mesh.cell_centroid[3 * c + 0];
    cy[c] = mesh.cell_centroid[3 * c + 1];
    cz[c] = mesh.cell_centroid[3 * c + 2];
  }
  dm.d_cell_vol = upload_vec(mesh.cell_volume);
  dm.d_cell_inv_vol = upload_vec(mesh.cell_inv_volume);
  dm.d_cell_cx = upload_vec(cx);
  dm.d_cell_cy = upload_vec(cy);
  dm.d_cell_cz = upload_vec(cz);
  dm.d_cell_h = upload_vec(mesh.cell_h);

  // 2. Face geometry (SoA)
  std::vector<int> f_own(nf), f_nb(nf);
  std::vector<double> f_nx(nf), f_ny(nf), f_nz(nf), f_area(nf);
  std::vector<double> f_fx(nf), f_fy(nf), f_fz(nf), f_do(nf), f_dn(nf);
  for (std::size_t i = 0; i < nf; ++i) {
    const FaceGeom& f = mesh.faces[i];
    f_own[i] = static_cast<int>(f.owner);
    f_nb[i] = static_cast<int>(f.neighbour);
    f_nx[i] = f.normal[0];
    f_ny[i] = f.normal[1];
    f_nz[i] = f.normal[2];
    f_area[i] = f.area;
    f_fx[i] = f.centroid[0];
    f_fy[i] = f.centroid[1];
    f_fz[i] = f.centroid[2];
    f_do[i] = f.d_owner;
    f_dn[i] = f.d_neighbour;
  }
  dm.d_face_owner = upload_vec(f_own);
  dm.d_face_neighbour = upload_vec(f_nb);
  dm.d_face_nx = upload_vec(f_nx);
  dm.d_face_ny = upload_vec(f_ny);
  dm.d_face_nz = upload_vec(f_nz);
  dm.d_face_area = upload_vec(f_area);
  dm.d_face_fx = upload_vec(f_fx);
  dm.d_face_fy = upload_vec(f_fy);
  dm.d_face_fz = upload_vec(f_fz);
  dm.d_face_d_owner = upload_vec(f_do);
  dm.d_face_d_neighbour = upload_vec(f_dn);

  // 3. Periodic pairs
  const std::size_t np = mesh.periodic_pairs.size();
  std::vector<int> p_fa(np), p_fb(np), p_ca(np), p_cb(np), p_is_rot(np);
  std::vector<double> p_sx(np), p_sy(np), p_sz(np), p_rot(9 * np);
  for (std::size_t i = 0; i < np; ++i) {
    const PeriodicPair& pp = mesh.periodic_pairs[i];
    p_fa[i] = static_cast<int>(pp.face_a);
    p_fb[i] = static_cast<int>(pp.face_b);
    p_ca[i] = static_cast<int>(pp.cell_a);
    p_cb[i] = static_cast<int>(pp.cell_b);
    p_sx[i] = pp.separation[0];
    p_sy[i] = pp.separation[1];
    p_sz[i] = pp.separation[2];
    p_is_rot[i] = pp.is_rotational ? 1 : 0;
    for (int k = 0; k < 9; ++k) p_rot[9 * i + static_cast<std::size_t>(k)] = pp.rot_a_to_b[k];
  }
  dm.d_per_face_a = upload_vec(p_fa);
  dm.d_per_face_b = upload_vec(p_fb);
  dm.d_per_cell_a = upload_vec(p_ca);
  dm.d_per_cell_b = upload_vec(p_cb);
  dm.d_per_sepx = upload_vec(p_sx);
  dm.d_per_sepy = upload_vec(p_sy);
  dm.d_per_sepz = upload_vec(p_sz);
  dm.d_per_rot = upload_vec(p_rot);
  dm.d_per_is_rot = upload_vec(p_is_rot);

  // 4. Cell -> Face CSR (for deterministic race-free residual gather)
  std::vector<int> cf_ptr(nc + 1, 0);
  for (std::size_t c = 0; c <= nc; ++c) cf_ptr[c] = static_cast<int>(topo.cell_face_ptr[c]);
  const std::size_t nnz_cf = topo.cell_face_edges.size();
  std::vector<int> cf_face(nnz_cf);
  std::vector<double> cf_sign(nnz_cf);
  for (std::size_t k = 0; k < nnz_cf; ++k) {
    const CellFaceEdge& e = topo.cell_face_edges[k];
    cf_face[k] = static_cast<int>(e.face);
    cf_sign[k] = e.sign;
  }
  // Periodic faces: each side stores its own outward flux at face_a and face_b
  // (allowing rotational momentum flux transform R * F_m on face_b with zero gather changes).
  std::unordered_map<long long, std::pair<long long, double>> per_face_map;
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    per_face_map[pp.face_a] = {pp.face_a, 1.0};
    per_face_map[pp.face_b] = {pp.face_b, 1.0};
  }
  for (std::size_t k = 0; k < nnz_cf; ++k) {
    const CellFaceEdge& e = topo.cell_face_edges[k];
    if (e.is_periodic) {
      auto it = per_face_map.find(e.face);
      if (it != per_face_map.end()) {
        cf_face[k] = static_cast<int>(it->second.first);
        cf_sign[k] = it->second.second;
      }
    }
  }
  dm.d_cf_ptr = upload_vec(cf_ptr);
  dm.d_cf_face = upload_vec(cf_face);
  dm.d_cf_sign = upload_vec(cf_sign);

  // 5. WLSQ CSR stencils
  std::vector<int> ls_ptr(nc + 1), ls_nb(ls.neighbours.size());
  for (std::size_t i = 0; i <= nc; ++i) ls_ptr[i] = static_cast<int>(ls.row_ptr[i]);
  for (std::size_t i = 0; i < ls.neighbours.size(); ++i) ls_nb[i] = static_cast<int>(ls.neighbours[i]);
  dm.d_ls_ptr = upload_vec(ls_ptr);
  dm.d_ls_nb = upload_vec(ls_nb);
  dm.d_ls_wdx = upload_vec(ls.wdx);
  dm.d_ls_w = upload_vec(ls.weights);
  dm.d_ls_inv = upload_vec(ls.inv);
  dm.d_ls_rank = upload_vec(ls.rank);
  dm.d_ls_rot_id = upload_vec(ls.rot_id);
  dm.d_ls_rot_mats = upload_vec(ls.rot_mats);

  // 6. Boundary normal gradient extrapolation pairs (matches MusclReconstructor::ensure_cache)
  std::vector<int> bgc_own, bgc_c1, bgc_c2;
  std::vector<double> bgc_nx, bgc_ny, bgc_nz, bgc_t;
  if (build_bnd_grad_extrap) {
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(nf); ++fi) {
      if (topo.is_periodic_face[static_cast<std::size_t>(fi)]) continue;
      const FaceGeom& bf = mesh.faces[static_cast<std::size_t>(fi)];
      const double neg_n[3] = {-bf.normal[0], -bf.normal[1], -bf.normal[2]};
      const long long c1 = pick_aligned_cell(topo, mesh, bf.owner, -1, -1, neg_n, 0.5);
      if (c1 < 0) continue;
      const long long c2 = pick_aligned_cell(topo, mesh, c1, -1, bf.owner, neg_n, 0.5);
      if (c2 < 0) continue;
      const std::size_t i0 = 3 * static_cast<std::size_t>(bf.owner);
      const std::size_t i1 = 3 * static_cast<std::size_t>(c1);
      const std::size_t i2 = 3 * static_cast<std::size_t>(c2);
      const double d01 = std::fabs((mesh.cell_centroid[i0 + 0] - mesh.cell_centroid[i1 + 0]) * bf.normal[0] +
                                   (mesh.cell_centroid[i0 + 1] - mesh.cell_centroid[i1 + 1]) * bf.normal[1] +
                                   (mesh.cell_centroid[i0 + 2] - mesh.cell_centroid[i1 + 2]) * bf.normal[2]);
      const double d12 = std::fabs((mesh.cell_centroid[i1 + 0] - mesh.cell_centroid[i2 + 0]) * bf.normal[0] +
                                   (mesh.cell_centroid[i1 + 1] - mesh.cell_centroid[i2 + 1]) * bf.normal[1] +
                                   (mesh.cell_centroid[i1 + 2] - mesh.cell_centroid[i2 + 2]) * bf.normal[2]);
      if (d12 > 1e-30) {
        bgc_own.push_back(static_cast<int>(bf.owner));
        bgc_c1.push_back(static_cast<int>(c1));
        bgc_c2.push_back(static_cast<int>(c2));
        bgc_nx.push_back(bf.normal[0]);
        bgc_ny.push_back(bf.normal[1]);
        bgc_nz.push_back(bf.normal[2]);
        bgc_t.push_back(d01 / d12);
      }
    }
  }
  dm.n_bnd_grad_corrs = static_cast<int>(bgc_own.size());
  dm.d_bgc_own = upload_vec(bgc_own);
  dm.d_bgc_c1 = upload_vec(bgc_c1);
  dm.d_bgc_c2 = upload_vec(bgc_c2);
  dm.d_bgc_nx = upload_vec(bgc_nx);
  dm.d_bgc_ny = upload_vec(bgc_ny);
  dm.d_bgc_nz = upload_vec(bgc_nz);
  dm.d_bgc_t = upload_vec(bgc_t);

  // 7. Venkatakrishnan limiter CSR (matches ensure_limiter_csr(include_boundary=true, store_disp=false))
  std::vector<int> lg_ptr(nc + 1, 0), ll_ptr(nc + 1, 0);
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    ++lg_ptr[static_cast<std::size_t>(f.owner) + 1];
    ++lg_ptr[static_cast<std::size_t>(f.neighbour) + 1];
    ++ll_ptr[static_cast<std::size_t>(f.owner) + 1];
    ++ll_ptr[static_cast<std::size_t>(f.neighbour) + 1];
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    ++lg_ptr[static_cast<std::size_t>(pp.cell_a) + 1];
    ++lg_ptr[static_cast<std::size_t>(pp.cell_b) + 1];
    ++ll_ptr[static_cast<std::size_t>(pp.cell_a) + 1];
    ++ll_ptr[static_cast<std::size_t>(pp.cell_b) + 1];
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(nf); ++fi) {
    ++ll_ptr[static_cast<std::size_t>(mesh.faces[static_cast<std::size_t>(fi)].owner) + 1];
  }
  for (std::size_t c = 0; c < nc; ++c) {
    lg_ptr[c + 1] += lg_ptr[c];
    ll_ptr[c + 1] += ll_ptr[c];
  }
  std::vector<int> lg_nb(static_cast<std::size_t>(lg_ptr[nc]));
  std::vector<int> lg_rot_id(static_cast<std::size_t>(lg_ptr[nc]), 0);
  std::vector<double> ll_rx(static_cast<std::size_t>(ll_ptr[nc]));
  std::vector<double> ll_ry(static_cast<std::size_t>(ll_ptr[nc]));
  std::vector<double> ll_rz(static_cast<std::size_t>(ll_ptr[nc]));
  std::vector<int> g_cur = lg_ptr, l_cur = ll_ptr;
  auto find_ls_rot = [&](const double M[9]) -> int {
    const std::size_t n_mats = ls.rot_mats.size() / 9;
    for (std::size_t id = 0; id < n_mats; ++id) {
      bool same = true;
      for (int k = 0; k < 9; ++k) {
        if (std::fabs(ls.rot_mats[9 * id + static_cast<std::size_t>(k)] - M[k]) > 1e-12) {
          same = false;
          break;
        }
      }
      if (same) return static_cast<int>(id);
    }
    return 0;
  };
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    lg_nb[static_cast<std::size_t>(g_cur[a]++)] = static_cast<int>(b);
    lg_nb[static_cast<std::size_t>(g_cur[b]++)] = static_cast<int>(a);
    const std::size_t la = static_cast<std::size_t>(l_cur[a]++);
    const std::size_t lb = static_cast<std::size_t>(l_cur[b]++);
    ll_rx[la] = f.normal[0] * f.d_owner;
    ll_ry[la] = f.normal[1] * f.d_owner;
    ll_rz[la] = f.normal[2] * f.d_owner;
    ll_rx[lb] = f.normal[0] * (-f.d_neighbour);
    ll_ry[lb] = f.normal[1] * (-f.d_neighbour);
    ll_rz[lb] = f.normal[2] * (-f.d_neighbour);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pp.face_b)];
    int rid_a = 0, rid_b = 0;
    if (pp.is_rotational) {
      const double rt[9] = {
          pp.rot_a_to_b[0], pp.rot_a_to_b[3], pp.rot_a_to_b[6],
          pp.rot_a_to_b[1], pp.rot_a_to_b[4], pp.rot_a_to_b[7],
          pp.rot_a_to_b[2], pp.rot_a_to_b[5], pp.rot_a_to_b[8],
      };
      rid_a = find_ls_rot(rt);
      rid_b = find_ls_rot(pp.rot_a_to_b);
    }
    const std::size_t ga = static_cast<std::size_t>(g_cur[a]++);
    const std::size_t gb = static_cast<std::size_t>(g_cur[b]++);
    lg_nb[ga] = static_cast<int>(b);
    lg_rot_id[ga] = rid_a;
    lg_nb[gb] = static_cast<int>(a);
    lg_rot_id[gb] = rid_b;
    const std::size_t la = static_cast<std::size_t>(l_cur[a]++);
    const std::size_t lb = static_cast<std::size_t>(l_cur[b]++);
    ll_rx[la] = fa.normal[0] * fa.d_owner;
    ll_ry[la] = fa.normal[1] * fa.d_owner;
    ll_rz[la] = fa.normal[2] * fa.d_owner;
    ll_rx[lb] = fb.normal[0] * fb.d_owner;
    ll_ry[lb] = fb.normal[1] * fb.d_owner;
    ll_rz[lb] = fb.normal[2] * fb.d_owner;
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(nf); ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t la = static_cast<std::size_t>(l_cur[a]++);
    ll_rx[la] = f.normal[0] * f.d_owner;
    ll_ry[la] = f.normal[1] * f.d_owner;
    ll_rz[la] = f.normal[2] * f.d_owner;
  }
  dm.d_lim_g_ptr = upload_vec(lg_ptr);
  dm.d_lim_g_nb = upload_vec(lg_nb);
  dm.d_lim_g_rot_id = upload_vec(lg_rot_id);
  dm.d_lim_l_ptr = upload_vec(ll_ptr);
  dm.d_lim_rx = upload_vec(ll_rx);
  dm.d_lim_ry = upload_vec(ll_ry);
  dm.d_lim_rz = upload_vec(ll_rz);

  // 8. Flattened boundary face descriptors (including G2/G3 wall stencils)
  std::vector<int> bf_face, bf_kind, bf_c2, bf_c3;
  std::vector<double> bf_d2, bf_d3, bf_p, bf_T, bf_u, bf_v, bf_w, bf_mrf_scale;
  for (const BoundaryPatchDesc& desc : patches) {
    const BoundaryPatch* patch = mesh.find_patch(desc.patch_name);
    if (!patch) continue;
    const int slice_off = static_cast<int>(bf_face.size());
    for (long long fi : patch->face_ids) {
      if (topo.is_periodic_face[static_cast<std::size_t>(fi)]) continue;
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      bf_face.push_back(static_cast<int>(fi));
      bf_kind.push_back(static_cast<int>(desc.kind));
      int c2 = -1, c3 = -1;
      double d2 = 0.0, d3 = 0.0;
      if (desc.kind == BcKind::NoSlipAdiabatic || desc.kind == BcKind::NoSlipIsothermal) {
        const double neg_n[3] = {-f.normal[0], -f.normal[1], -f.normal[2]};
        const long long l2 = pick_aligned_cell(topo, mesh, f.owner, -1, -1, neg_n, 0.9);
        if (l2 >= 0) {
          c2 = static_cast<int>(l2);
          const std::size_t u1 = static_cast<std::size_t>(f.owner);
          const std::size_t u2 = static_cast<std::size_t>(l2);
          d2 = f.d_owner + (cx[u2] - cx[u1]) * neg_n[0] + (cy[u2] - cy[u1]) * neg_n[1] +
               (cz[u2] - cz[u1]) * neg_n[2];
          const long long l3 = pick_aligned_cell(topo, mesh, l2, -1, f.owner, neg_n, 0.9);
          if (l3 >= 0) {
            c3 = static_cast<int>(l3);
            const std::size_t u3 = static_cast<std::size_t>(l3);
            d3 = d2 + (cx[u3] - cx[u2]) * neg_n[0] + (cy[u3] - cy[u2]) * neg_n[1] +
                 (cz[u3] - cz[u2]) * neg_n[2];
          }
        }
      }
      bf_c2.push_back(c2);
      bf_c3.push_back(c3);
      bf_d2.push_back(d2);
      bf_d3.push_back(d3);
      const bool is_wall = (desc.kind == BcKind::NoSlipAdiabatic ||
                            desc.kind == BcKind::NoSlipIsothermal || desc.kind == BcKind::SlipWall);
      bf_p.push_back(desc.kind == BcKind::OutflowPressure ||
                             desc.kind == BcKind::FarfieldOutflowPressure
                         ? desc.p_back
                         : desc.freestream.p);
      bf_T.push_back(is_wall ? desc.wall_T : desc.freestream.T);
      bf_u.push_back(is_wall ? desc.wall_u : desc.freestream.u);
      bf_v.push_back(is_wall ? desc.wall_v : desc.freestream.v);
      bf_w.push_back(is_wall ? desc.wall_w : desc.freestream.w);
      bf_mrf_scale.push_back(desc.stationary_in_inertial ? 0.0 : 1.0);
    }
    const int slice_cnt = static_cast<int>(bf_face.size()) - slice_off;
    dm.h_patch_slices[desc.patch_name] = BoundaryPatchSlice{slice_off, slice_cnt};
  }
  dm.n_bnd_faces_desc = static_cast<int>(bf_face.size());
  dm.d_bf_face = upload_vec(bf_face);
  dm.d_bf_kind = upload_vec(bf_kind);
  dm.d_bf_c2 = upload_vec(bf_c2);
  dm.d_bf_c3 = upload_vec(bf_c3);
  dm.d_bf_d2 = upload_vec(bf_d2);
  dm.d_bf_d3 = upload_vec(bf_d3);
  dm.d_bf_p = upload_vec(bf_p);
  dm.d_bf_T = upload_vec(bf_T);
  dm.d_bf_u = upload_vec(bf_u);
  dm.d_bf_v = upload_vec(bf_v);
  dm.d_bf_w = upload_vec(bf_w);
  dm.d_bf_mrf_scale = upload_vec(bf_mrf_scale);

  // 8b. Wall distance & turbulence scalar BCs (aligned with d_bf_face)
  if (wall_dist != nullptr) {
    if (wall_dist->n_cells != mesh.n_cells) {
      throw SolverError(ErrCode::CountMismatch, "DeviceMesh::upload: wall_dist cell count mismatch");
    }
    dm.d_wall_dist = upload_vec(wall_dist->distance);
  }
  auto upload_turb_bc = [&](const std::vector<TurbPatchDesc>& tdescs,
                            int*& d_kind, double*& d_param, int*& d_has_bc) {
    std::unordered_map<std::string, TurbPatchDesc> tmap;
    for (const TurbPatchDesc& td : tdescs) tmap[td.patch_name] = td;
    std::vector<int> tk;
    std::vector<double> tp;
    std::vector<int> th;
    tk.reserve(bf_face.size());
    tp.reserve(bf_face.size());
    th.reserve(bf_face.size());
    for (const BoundaryPatchDesc& desc : patches) {
      const BoundaryPatch* patch = mesh.find_patch(desc.patch_name);
      if (!patch) continue;
      auto it = tmap.find(desc.patch_name);
      const int k_val = (it != tmap.end()) ? static_cast<int>(it->second.kind) : 0;
      const double p_val = (it != tmap.end()) ? it->second.param : 0.0;
      const int has = (it != tmap.end() && it->second.kind != TurbBcKind::Preserve) ? 1 : 0;
      for (long long fi : patch->face_ids) {
        if (topo.is_periodic_face[static_cast<std::size_t>(fi)]) continue;
        tk.push_back(k_val);
        tp.push_back(p_val);
        th.push_back(has);
      }
    }
    d_kind = upload_vec(tk);
    d_param = upload_vec(tp);
    d_has_bc = upload_vec(th);
  };
  upload_turb_bc(turb_bc0, dm.d_bf_turb0_kind, dm.d_bf_turb0_param, dm.d_bf_turb0_has_bc);
  upload_turb_bc(turb_bc1, dm.d_bf_turb1_kind, dm.d_bf_turb1_param, dm.d_bf_turb1_has_bc);

  // 9. Color-sorted LineTopology CSR (descending line length within each color for warp efficiency)
  const LineTopology lt = LineTopology::build(mesh);
  dm.n_lines = lt.n_lines;
  dm.max_line_len = lt.max_line_len;
  dm.n_line_colors = lt.n_colors;
  dm.h_color_ptr = lt.color_ptr;
  std::vector<int> color_lines = lt.color_lines;
  for (int col_id = 0; col_id < lt.n_colors; ++col_id) {
    const int beg = lt.color_ptr[static_cast<std::size_t>(col_id)];
    const int end = lt.color_ptr[static_cast<std::size_t>(col_id + 1)];
    std::sort(color_lines.begin() + beg, color_lines.begin() + end, [&](int a, int b) {
      const int la = lt.line_ptr[static_cast<std::size_t>(a + 1)] - lt.line_ptr[static_cast<std::size_t>(a)];
      const int lb = lt.line_ptr[static_cast<std::size_t>(b + 1)] - lt.line_ptr[static_cast<std::size_t>(b)];
      return la > lb;
    });
  }
  std::vector<int> line_cells(lt.line_cells.size());
  for (std::size_t i = 0; i < lt.line_cells.size(); ++i) line_cells[i] = static_cast<int>(lt.line_cells[i]);
  dm.d_line_ptr = upload_vec(lt.line_ptr);
  dm.d_line_cells = upload_vec(line_cells);
  dm.d_color_lines = upload_vec(color_lines);

  std::vector<int> ym_f(nc, -1), ym_n(nc, -1), yp_f(nc, -1), yp_n(nc, -1);
  std::vector<double> ym_s(nc, 0.0), yp_s(nc, 0.0);
  std::vector<int> off_ptr(nc + 1, 0);
  std::vector<int> off_f, off_n;
  std::vector<double> off_s;
  for (int l = 0; l < lt.n_lines; ++l) {
    const int beg = lt.line_ptr[static_cast<std::size_t>(l)];
    const int end = lt.line_ptr[static_cast<std::size_t>(l + 1)];
    for (int p = beg; p < end; ++p) {
      const std::size_t c = static_cast<std::size_t>(lt.line_cells[static_cast<std::size_t>(p)]);
      const long long prev_c = (p > beg) ? lt.line_cells[static_cast<std::size_t>(p - 1)] : -1;
      const long long next_c = (p + 1 < end) ? lt.line_cells[static_cast<std::size_t>(p + 1)] : -1;
      for (std::size_t k = topo.cell_face_ptr[c]; k < topo.cell_face_ptr[c + 1]; ++k) {
        const CellFaceEdge& e = topo.cell_face_edges[k];
        if (e.other < 0 || e.face >= mesh.n_interior_faces) continue;
        if (e.other == prev_c) {
          ym_f[c] = static_cast<int>(e.face);
          ym_n[c] = static_cast<int>(e.other);
          ym_s[c] = e.sign;
        } else if (e.other == next_c) {
          yp_f[c] = static_cast<int>(e.face);
          yp_n[c] = static_cast<int>(e.other);
          yp_s[c] = e.sign;
        }
      }
    }
  }
  for (std::size_t c = 0; c < nc; ++c) {
    off_ptr[c] = static_cast<int>(off_f.size());
    for (std::size_t k = topo.cell_face_ptr[c]; k < topo.cell_face_ptr[c + 1]; ++k) {
      const CellFaceEdge& e = topo.cell_face_edges[k];
      if (e.other < 0 || e.face >= mesh.n_interior_faces) continue;
      if (static_cast<int>(e.face) == ym_f[c] || static_cast<int>(e.face) == yp_f[c]) continue;
      off_f.push_back(static_cast<int>(e.face));
      off_n.push_back(static_cast<int>(e.other));
      off_s.push_back(e.sign);
    }
  }
  off_ptr[nc] = static_cast<int>(off_f.size());
  dm.d_y_minus_face = upload_vec(ym_f);
  dm.d_y_minus_nb = upload_vec(ym_n);
  dm.d_y_minus_sign = upload_vec(ym_s);
  dm.d_y_plus_face = upload_vec(yp_f);
  dm.d_y_plus_nb = upload_vec(yp_n);
  dm.d_y_plus_sign = upload_vec(yp_s);
  dm.d_off_ptr = upload_vec(off_ptr);
  dm.d_off_face = upload_vec(off_f);
  dm.d_off_nb = upload_vec(off_n);
  dm.d_off_sign = upload_vec(off_s);

  return dm;
}

void DeviceMesh::update_boundary_face_values(int offset, int count,
                                             const double* p, const double* T,
                                             const double* u, const double* v, const double* w,
                                             const double* turb0_param,
                                             const double* turb1_param) const {
  if (count <= 0) return;
  if (offset < 0 || offset + count > n_bnd_faces_desc) {
    throw SolverError(ErrCode::CountMismatch,
                      "DeviceMesh::update_boundary_face_values: slice out of range");
  }
  const std::size_t bytes = static_cast<std::size_t>(count) * sizeof(double);
  auto copy_if = [&](double* dst, const double* src, const char* tag) {
    if (src != nullptr && dst != nullptr) {
      check_cuda(cudaMemcpy(dst + offset, src, bytes, cudaMemcpyHostToDevice), tag);
    }
  };
  copy_if(d_bf_p, p, "update_bf_p");
  copy_if(d_bf_T, T, "update_bf_T");
  copy_if(d_bf_u, u, "update_bf_u");
  copy_if(d_bf_v, v, "update_bf_v");
  copy_if(d_bf_w, w, "update_bf_w");
  copy_if(d_bf_turb0_param, turb0_param, "update_bf_turb0_param");
  copy_if(d_bf_turb1_param, turb1_param, "update_bf_turb1_param");
}

}  // namespace rans::cuda
