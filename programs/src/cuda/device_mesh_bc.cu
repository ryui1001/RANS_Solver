// ============================================================================
// ① 役割 (Role):
//    DeviceMesh の境界パッチ記述子・壁面法線ステンシル・乱流境界条件の
//    Host -> Device 転送および実行時の境界面データ動的更新を実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - detail::upload_device_mesh_bcs(): 平均流・乱流境界パッチの GPU 転送
//    - DeviceMesh::update_boundary_face_values(): Mixing-Plane 等の動的更新
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "rans/cuda/device_mesh.hpp"

#include <cuda_runtime.h>

#include <string>
#include <unordered_map>
#include <vector>

#include "rans/core/state.hpp"
#include <algorithm>
#include "rans/mesh/line_topology.hpp"
#include "rans/mesh/mesh_topology.hpp"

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

}  // namespace

namespace detail {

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

void upload_device_mesh_bcs(DeviceMesh& dm, const Mesh& mesh, const MeshTopology& topo,
                            const std::vector<double>& cx, const std::vector<double>& cy,
                            const std::vector<double>& cz,
                            const std::vector<BoundaryPatchDesc>& patches,
                            const WallDistanceField* wall_dist,
                            const std::vector<TurbPatchDesc>& turb_bc0,
                            const std::vector<TurbPatchDesc>& turb_bc1) {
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

}


void upload_device_mesh_lines(DeviceMesh& dm, const Mesh& mesh, const MeshTopology& topo) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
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

}

}  // namespace detail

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
