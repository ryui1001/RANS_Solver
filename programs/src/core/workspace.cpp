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

#include "rans/mesh/mesh.hpp"

namespace rans {

void ResidualWorkspace::resize(long long n_cells, long long n_faces) {
  if (n_cells < 0 || n_faces < 0) {
    throw SolverError(ErrCode::CountMismatch,
                      "workspace cell/face counts must be non-negative");
  }
  residual.resize(static_cast<std::size_t>(n_cells));
  face_spec_rad.resize(static_cast<std::size_t>(n_faces));
  cell_diag_add.resize(static_cast<std::size_t>(n_cells));
  cell_dt.resize(static_cast<std::size_t>(n_cells));
  cell_scratch_a.resize(static_cast<std::size_t>(n_cells));
  cell_scratch_b.resize(static_cast<std::size_t>(n_cells));
}

void ResidualWorkspace::clear() {
  std::fill(residual.begin(), residual.end(), Flux5{});
  std::fill(face_spec_rad.begin(), face_spec_rad.end(), 0.0);
  std::fill(cell_diag_add.begin(), cell_diag_add.end(), 0.0);
  std::fill(cell_dt.begin(), cell_dt.end(), 0.0);
  // cell_scratch_a / cell_scratch_b は意図的に初期化しない。
  // 使用前に該当部品が必ず埋め直す（time_term.cpp が該当）。
  boundary_flux = Flux5{};
  wall_heat_flux = 0.0;
  wall_work_flux = 0.0;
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
