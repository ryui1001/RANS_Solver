// ============================================================================
// ① 役割 (Role):
//    ResidualWorkspace のメモリ管理・初期化・L2/Linf 残差ノルム計算の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ResidualWorkspace::resize(), clear()
//    - ResidualWorkspace::l2_norm(), linf_norm()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include "rans/core/workspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "rans/core/parallel_for.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

void ResidualWorkspace::resize(long long n_cells, long long n_faces) {
  if (n_cells < 0 || n_faces < 0) {
    throw SolverError(ErrCode::CountMismatch,
                      "workspace cell/face counts must be non-negative");
  }
  residual.resize(static_cast<std::size_t>(n_cells));
  face_flux.resize(static_cast<std::size_t>(n_faces));
  face_flux_visc.resize(static_cast<std::size_t>(n_faces));
  face_spec_rad.resize(static_cast<std::size_t>(n_faces));
  cell_diag_add.resize(static_cast<std::size_t>(n_cells));
  cell_dt.resize(static_cast<std::size_t>(n_cells));
  cell_scratch_a.resize(static_cast<std::size_t>(n_cells));
  cell_scratch_b.resize(static_cast<std::size_t>(n_cells));
}

void ResidualWorkspace::clear() {
  const std::size_t nc = residual.size();
  const std::size_t nf = face_spec_rad.size();
  if (nc >= 4096) {
    parallel_for(0, nc, [&](std::size_t c) {
      residual[c] = Flux5{};
      cell_diag_add[c] = 0.0;
      cell_dt[c] = 0.0;
    });
    parallel_for(0, nf, [&](std::size_t f) {
      face_spec_rad[f] = 0.0;
    });
  } else {
    std::fill(residual.begin(), residual.end(), Flux5{});
    std::fill(face_spec_rad.begin(), face_spec_rad.end(), 0.0);
    std::fill(cell_diag_add.begin(), cell_diag_add.end(), 0.0);
    std::fill(cell_dt.begin(), cell_dt.end(), 0.0);
  }
  boundary_flux = Flux5{};
  wall_heat_flux = 0.0;
  wall_work_flux = 0.0;
}

void ResidualWorkspace::ensure_agg_cache(const Mesh& mesh) {
  const long long n_per = static_cast<long long>(mesh.periodic_pairs.size());
  if (agg_.mesh == &mesh && agg_.int_faces == mesh.n_interior_faces && agg_.periodic == n_per)
    return;
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  agg_.offsets.assign(nc + 1, 0);
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    ++agg_.offsets[static_cast<std::size_t>(f.owner) + 1];
    ++agg_.offsets[static_cast<std::size_t>(f.neighbour) + 1];
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    ++agg_.offsets[static_cast<std::size_t>(pp.cell_a) + 1];
    ++agg_.offsets[static_cast<std::size_t>(pp.cell_b) + 1];
  }
  for (std::size_t c = 0; c < nc; ++c) agg_.offsets[c + 1] += agg_.offsets[c];
  agg_.faces.assign(agg_.offsets[nc], 0);
  agg_.sign.assign(agg_.offsets[nc], 0);
  agg_.rot_id.assign(agg_.offsets[nc], 0);
  agg_.rot_mats = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  std::vector<std::size_t> cursor(agg_.offsets.begin(), agg_.offsets.begin() + nc);

  auto register_rot = [&](const double M[9]) -> int {
    const std::size_t n_mats = agg_.rot_mats.size() / 9;
    for (std::size_t id = 0; id < n_mats; ++id) {
      bool same = true;
      for (int k = 0; k < 9; ++k) {
        if (std::fabs(agg_.rot_mats[9 * id + static_cast<std::size_t>(k)] - M[k]) > 1e-12) {
          same = false;
          break;
        }
      }
      if (same) return static_cast<int>(id);
    }
    const int new_id = static_cast<int>(n_mats);
    for (int k = 0; k < 9; ++k) agg_.rot_mats.push_back(M[k]);
    return new_id;
  };

  // 記入順 = 従来の面優先ループの訪問順（内面 fi 昇順 → 周期ペア出現順）。
  // したがって各セルの加算列は変更前とビット単位で同一。
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t pa = cursor[static_cast<std::size_t>(f.owner)]++;
    agg_.faces[pa] = fi;
    agg_.sign[pa] = 1;
    const std::size_t pb = cursor[static_cast<std::size_t>(f.neighbour)]++;
    agg_.faces[pb] = fi;
    agg_.sign[pb] = -1;
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t pa = cursor[static_cast<std::size_t>(pp.cell_a)]++;
    agg_.faces[pa] = pp.face_a;
    agg_.sign[pa] = 1;
    const std::size_t pb = cursor[static_cast<std::size_t>(pp.cell_b)]++;
    agg_.faces[pb] = pp.face_a;
    agg_.sign[pb] = -1;
    if (pp.is_rotational) {
      agg_.rot_id[pb] = register_rot(pp.rot_a_to_b);
    }
  }
  agg_.mesh = &mesh;
  agg_.int_faces = mesh.n_interior_faces;
  agg_.periodic = n_per;
}

void ResidualWorkspace::accumulate_interior_to_cells(const Mesh& mesh) {
  if (static_cast<long long>(residual.size()) != mesh.n_cells ||
      static_cast<long long>(face_flux.size()) != static_cast<long long>(mesh.faces.size())) {
    throw SolverError(ErrCode::CountMismatch, "face flux accumulation size mismatch");
  }
  ensure_agg_cache(mesh);
  // セルごとに独立して加算するため、どのスレッド数でも各セルの加算列は同一（ビット一致）。
  parallel_for(0, mesh.n_cells, [&](long long c) {
    const std::size_t b = agg_.offsets[static_cast<std::size_t>(c)];
    const std::size_t e = agg_.offsets[static_cast<std::size_t>(c) + 1];
    Flux5& r = residual[static_cast<std::size_t>(c)];
    for (std::size_t p = b; p < e; ++p) {
      Flux5 f = face_flux[static_cast<std::size_t>(agg_.faces[p])];
      const int rid = agg_.rot_id[p];
      if (rid > 0) {
        const double* M = &agg_.rot_mats[9 * static_cast<std::size_t>(rid)];
        const double mx = f.mx, my = f.my, mz = f.mz;
        f.mx = M[0] * mx + M[1] * my + M[2] * mz;
        f.my = M[3] * mx + M[4] * my + M[5] * mz;
        f.mz = M[6] * mx + M[7] * my + M[8] * mz;
      }
      if (agg_.sign[p] > 0) r += f;
      else r -= f;
    }
  });
}

void ResidualWorkspace::accumulate_viscous_to_cells(const Mesh& mesh) {
  if (static_cast<long long>(residual.size()) != mesh.n_cells ||
      static_cast<long long>(face_flux_visc.size()) !=
          static_cast<long long>(mesh.faces.size())) {
    throw SolverError(ErrCode::CountMismatch, "viscous flux accumulation size mismatch");
  }
  ensure_agg_cache(mesh);
  // 粘性の符号規約は非粘性と逆（owner -= fv / neighbour += fv）だけなので、
  // 集約順（内面 face id 昇順 → 周期ペア出現順）は同一 → セル別に加算列が不変で
  // どのスレッド数でもビット一致。
  parallel_for(0, mesh.n_cells, [&](long long c) {
    const std::size_t b = agg_.offsets[static_cast<std::size_t>(c)];
    const std::size_t e = agg_.offsets[static_cast<std::size_t>(c) + 1];
    Flux5& r = residual[static_cast<std::size_t>(c)];
    for (std::size_t p = b; p < e; ++p) {
      Flux5 f = face_flux_visc[static_cast<std::size_t>(agg_.faces[p])];
      const int rid = agg_.rot_id[p];
      if (rid > 0) {
        const double* M = &agg_.rot_mats[9 * static_cast<std::size_t>(rid)];
        const double mx = f.mx, my = f.my, mz = f.mz;
        f.mx = M[0] * mx + M[1] * my + M[2] * mz;
        f.my = M[3] * mx + M[4] * my + M[5] * mz;
        f.mz = M[6] * mx + M[7] * my + M[8] * mz;
      }
      if (agg_.sign[p] > 0) r -= f;
      else r += f;
    }
  });
}

double ResidualWorkspace::l2_norm(const Mesh& mesh) const {
  if (static_cast<long long>(residual.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch,
                      "residual size does not match mesh cell count", "l2_norm");
  }
  double sum = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double vol = mesh.cell_volume[idx];
    const double inv = mesh.cell_inv_volume[idx];
    const Flux5& r = residual[idx];
    const double m = r.mass * inv;
    const double x = r.mx * inv;
    const double y = r.my * inv;
    const double z = r.mz * inv;
    const double e = r.energy * inv;
    sum += vol * (m * m + x * x + y * y + z * z + e * e);
  }
  return std::sqrt(sum);
}

double ResidualWorkspace::linf_norm(const Mesh& mesh) const {
  if (static_cast<long long>(residual.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch,
                      "residual size does not match mesh cell count", "linf_norm");
  }
  double mx_val = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double inv = mesh.cell_inv_volume[idx];
    const Flux5& r = residual[idx];
    mx_val = std::fmax(mx_val, std::fabs(r.mass * inv));
    mx_val = std::fmax(mx_val, std::fabs(r.mx * inv));
    mx_val = std::fmax(mx_val, std::fabs(r.my * inv));
    mx_val = std::fmax(mx_val, std::fabs(r.mz * inv));
    mx_val = std::fmax(mx_val, std::fabs(r.energy * inv));
  }
  return mx_val;
}

}  // namespace rans
