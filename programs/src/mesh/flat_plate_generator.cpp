// ============================================================================
// ① 役割 (Role):
//    平板境界層用ストレッチ格子生成（NASA η 分布・前縁クラスタリング・対称/平板パッチ分割）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - blasius_eta_nodes(int ny)
//    - FlatPlateGenerator::build(): patches = {"inflow", "outflow", "farfield", "symmetry", "plate"}
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include "rans/mesh/flat_plate_generator.hpp"

#include <cmath>

#include "rans/core/state.hpp"
#include "rans/mesh/box_generator.hpp"

namespace rans {

std::vector<double> blasius_eta_nodes(int ny) {
  if (ny < 2) {
    throw SolverError(ErrCode::InvalidMesh, "blasius ny must be >= 2");
  }
  int n_lo = 0;
  if (ny == 48) {
    n_lo = 32;
  } else if (ny == 64) {
    n_lo = 40;
  } else if (ny == 96) {
    n_lo = 64;
  } else {
    n_lo = static_cast<int>(std::lround(2.0 * static_cast<double>(ny) / 3.0));
  }
  if (n_lo < 2) n_lo = 2;
  if (n_lo >= ny) n_lo = ny - 1;

  const double eta_lo = 4.0;
  const double eta_hi = 50.0;
  const double h0 = eta_lo / static_cast<double>(n_lo);
  const int m = ny - n_lo;
  const double target = eta_hi - eta_lo;

  auto f = [&](double r) {
    double sum = 0.0;
    double term = 1.0;
    for (int q = 0; q < m; ++q) {
      sum += term;
      term *= r;
    }
    return h0 * sum - target;
  };
  double lo_r = 1.0 + 1e-12;
  double hi_r = 4.0;
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (lo_r + hi_r);
    if (f(mid) < 0.0) {
      lo_r = mid;
    } else {
      hi_r = mid;
    }
  }
  const double r = 0.5 * (lo_r + hi_r);
  std::vector<double> eta(static_cast<std::size_t>(ny) + 1, 0.0);
  for (int i = 0; i <= n_lo; ++i) {
    eta[static_cast<std::size_t>(i)] = h0 * static_cast<double>(i);
  }
  double height = h0;
  for (int q = 0; q < m; ++q) {
    const std::size_t j = static_cast<std::size_t>(n_lo + q);
    eta[j + 1] = eta[j] + height;
    height *= r;
  }
  eta[0] = 0.0;
  return eta;
}

FlatPlateGenerator::FlatPlateGenerator(FlatPlateSpec spec) : spec_(std::move(spec)) {}

Mesh FlatPlateGenerator::build() const {
  if (spec_.nx < 4 || spec_.ny < 2 || spec_.nz < 1) {
    throw SolverError(ErrCode::InvalidMesh, "flat plate grid too small");
  }
  if (!(spec_.L > 0.0) || !(spec_.U > 0.0) || !(spec_.nu > 0.0) ||
      !std::isfinite(spec_.L) || !std::isfinite(spec_.U) || !std::isfinite(spec_.nu) ||
      !std::isfinite(spec_.x_cluster) || spec_.x_cluster < 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "flat plate physical parameters must be valid");
  }

  const std::vector<double> eta =
      spec_.eta.empty() ? blasius_eta_nodes(spec_.ny) : spec_.eta;
  if (static_cast<int>(eta.size()) != spec_.ny + 1) {
    throw SolverError(ErrCode::CountMismatch, "eta node count does not match ny + 1");
  }
  if (std::fabs(eta[0]) > 1e-14) {
    throw SolverError(ErrCode::InvalidParameter, "eta[0] must be zero");
  }

  const double scale = std::sqrt(2.0 * spec_.nu * spec_.L / spec_.U);
  const int n_up = static_cast<int>(std::ceil(0.2 * spec_.nx));
  const int n_down = spec_.nx - n_up;
  if (n_up < 1 || n_down < 1) {
    throw SolverError(ErrCode::InvalidMesh, "flat plate nx must allow upstream and downstream cells");
  }
  const double dx = spec_.L / static_cast<double>(n_down);

  std::vector<double> x(static_cast<std::size_t>(spec_.nx + 1));
  for (int i = 0; i <= n_up; ++i) {
    x[static_cast<std::size_t>(i)] = dx * static_cast<double>(i - n_up);
  }
  if (spec_.x_cluster > 0.0) {
    const double r = 1.0 + spec_.x_cluster / static_cast<double>(n_down);
    const double denom = std::pow(r, n_down) - 1.0;
    for (int i = 0; i <= n_down; ++i) {
      const double t = (std::pow(r, i) - 1.0) / denom;
      x[static_cast<std::size_t>(n_up + i)] = spec_.L * t;
    }
  } else {
    for (int i = 0; i <= n_down; ++i) {
      x[static_cast<std::size_t>(n_up + i)] =
          spec_.L * static_cast<double>(i) / static_cast<double>(n_down);
    }
  }

  std::vector<double> y(static_cast<std::size_t>(spec_.ny + 1));
  for (int j = 0; j <= spec_.ny; ++j) {
    y[static_cast<std::size_t>(j)] = eta[static_cast<std::size_t>(j)] * scale;
  }

  std::vector<double> z(static_cast<std::size_t>(spec_.nz + 1));
  for (int k = 0; k <= spec_.nz; ++k) {
    z[static_cast<std::size_t>(k)] = static_cast<double>(k) / static_cast<double>(spec_.nz);
  }

  BoxSpec bspec;
  bspec.nx = spec_.nx;
  bspec.ny = spec_.ny;
  bspec.nz = spec_.nz;
  bspec.patch_names = {"inflow", "outflow", "bottom", "farfield", "zmin", "zmax"};
  bspec.periodic_axes = {false, false, true};
  bspec.x_nodes = std::move(x);
  bspec.y_nodes = std::move(y);
  bspec.z_nodes = std::move(z);

  Mesh m = BoxMeshGenerator(std::move(bspec)).build();

  // Split "bottom" patch into "symmetry" (x_f < 0) and "plate" (x_f >= 0)
  BoundaryPatch sym{"symmetry", {}};
  BoundaryPatch plate{"plate", {}};
  std::vector<BoundaryPatch> new_patches;
  for (BoundaryPatch& p : m.patches) {
    if (p.name != "bottom") {
      new_patches.push_back(std::move(p));
      continue;
    }
    for (long long fi : p.face_ids) {
      if (m.faces[static_cast<std::size_t>(fi)].centroid[0] < 0.0) {
        sym.face_ids.push_back(fi);
      } else {
        plate.face_ids.push_back(fi);
      }
    }
  }
  new_patches.push_back(std::move(sym));
  new_patches.push_back(std::move(plate));
  m.patches = std::move(new_patches);

  m.validate();
  return m;
}

}  // namespace rans
