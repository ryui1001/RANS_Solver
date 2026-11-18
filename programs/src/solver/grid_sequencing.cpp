// ============================================================================
// ① 役割 (Role):
//    構造格子セル中心座標の抽出、双線形補間、および粗密格子間状態量補間（Grid Sequencing）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - extract_structured_cell_centers(), bilinear_sample(), interpolate_structured_states()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
// ============================================================================
#include "rans/solver/grid_sequencing.hpp"

#include <algorithm>
#include <cmath>

namespace rans {
namespace {

void locate_interval(const std::vector<double>& nodes, double v, int& idx,
                     double& frac) {
  const std::size_t n = nodes.size();
  if (n < 2) {
    idx = 0;
    frac = 0.0;
    return;
  }
  if (v <= nodes.front()) {
    idx = 0;
    frac = 0.0;
    return;
  }
  if (v >= nodes.back()) {
    idx = static_cast<int>(n) - 2;
    frac = 1.0;
    return;
  }
  std::size_t hi = static_cast<std::size_t>(
      std::lower_bound(nodes.begin(), nodes.end(), v) - nodes.begin());
  if (hi == 0) hi = 1;
  const std::size_t lo = hi - 1;
  const double h = nodes[hi] - nodes[lo];
  idx = static_cast<int>(lo);
  frac = h > 0.0 ? std::fmin(1.0, std::fmax(0.0, (v - nodes[lo]) / h)) : 0.0;
}

}  // namespace

void extract_structured_cell_centers(const Mesh& mesh, int nx, int ny,
                                     std::vector<double>& xc,
                                     std::vector<double>& yc) {
  if (nx <= 0 || ny <= 0 ||
      mesh.n_cells != static_cast<long long>(nx) * ny ||
      mesh.cell_centroid.size() != 3 * static_cast<std::size_t>(mesh.n_cells)) {
    throw SolverError(ErrCode::CountMismatch,
                      "structured grid dimensions do not match mesh cell count",
                      "extract_structured_cell_centers");
  }
  xc.resize(static_cast<std::size_t>(nx));
  yc.resize(static_cast<std::size_t>(ny));
  for (int i = 0; i < nx; ++i) {
    xc[static_cast<std::size_t>(i)] =
        mesh.cell_centroid[3 * static_cast<std::size_t>(i)];
  }
  for (int j = 0; j < ny; ++j) {
    yc[static_cast<std::size_t>(j)] =
        mesh.cell_centroid[3 * static_cast<std::size_t>(nx) *
                               static_cast<std::size_t>(j) +
                           1];
  }
}

double bilinear_sample(const std::vector<double>& field, int nx, int ny,
                       const std::vector<double>& xc,
                       const std::vector<double>& yc, double x, double y) {
  int i = 0, j = 0;
  double tx = 0.0, ty = 0.0;
  locate_interval(xc, x, i, tx);
  locate_interval(yc, y, j, ty);
  const std::size_t nxs = static_cast<std::size_t>(nx);
  const std::size_t nys = static_cast<std::size_t>(ny);
  const std::size_t i0 = static_cast<std::size_t>(i);
  const std::size_t j0 = static_cast<std::size_t>(j);
  const std::size_t i1 = (i0 + 1 < nxs) ? i0 + 1 : i0;
  const std::size_t j1 = (j0 + 1 < nys) ? j0 + 1 : j0;
  const double v00 = field[i0 + nxs * j0];
  const double v10 = field[i1 + nxs * j0];
  const double v01 = field[i0 + nxs * j1];
  const double v11 = field[i1 + nxs * j1];
  if (v00 == v10 && v00 == v01 && v00 == v11) return v00;
  return (1.0 - tx) * (1.0 - ty) * v00 +
         tx * (1.0 - ty) * v10 +
         (1.0 - tx) * ty * v01 +
         tx * ty * v11;
}

StateField interpolate_structured_states(
    const Mesh& coarse_mesh, int coarse_nx, int coarse_ny,
    const StateField& coarse_states, const Mesh& fine_mesh, int fine_nx,
    int fine_ny, const IdealGas& gas) {
  if (coarse_nx <= 0 || coarse_ny <= 0 || fine_nx <= 0 || fine_ny <= 0) {
    throw SolverError(ErrCode::InvalidParameter,
                      "grid dimensions must be positive",
                      "interpolate_structured_states");
  }
  const std::size_t n_coarse = static_cast<std::size_t>(coarse_nx) *
                               static_cast<std::size_t>(coarse_ny);
  const std::size_t n_fine = static_cast<std::size_t>(fine_nx) *
                             static_cast<std::size_t>(fine_ny);
  if (coarse_mesh.n_cells != static_cast<long long>(n_coarse) ||
      coarse_states.size() != n_coarse ||
      fine_mesh.n_cells != static_cast<long long>(n_fine) ||
      fine_mesh.cell_centroid.size() != 3 * n_fine) {
    throw SolverError(ErrCode::CountMismatch,
                      "mesh or state count mismatch",
                      "interpolate_structured_states");
  }

  std::vector<double> xc, yc;
  extract_structured_cell_centers(coarse_mesh, coarse_nx, coarse_ny, xc, yc);

  std::vector<Primitive> coarse_prim;
  gas.to_primitive_batch(coarse_states, coarse_prim);

  const std::size_t cnxs = static_cast<std::size_t>(coarse_nx);
  const std::size_t cnys = static_cast<std::size_t>(coarse_ny);
  StateField fine_states(n_fine);

  for (std::size_t cf = 0; cf < n_fine; ++cf) {
    const double x = fine_mesh.cell_centroid[3 * cf + 0];
    const double y = fine_mesh.cell_centroid[3 * cf + 1];

    int ic = 0, jc = 0;
    double tx = 0.0, ty = 0.0;
    locate_interval(xc, x, ic, tx);
    locate_interval(yc, y, jc, ty);

    const std::size_t i0 = static_cast<std::size_t>(ic);
    const std::size_t j0 = static_cast<std::size_t>(jc);
    const std::size_t i1 = (i0 + 1 < cnxs) ? i0 + 1 : i0;
    const std::size_t j1 = (j0 + 1 < cnys) ? j0 + 1 : j0;

    const std::size_t c00 = i0 + cnxs * j0;
    const std::size_t c10 = i1 + cnxs * j0;
    const std::size_t c01 = i0 + cnxs * j1;
    const std::size_t c11 = i1 + cnxs * j1;

    const Conservative& u00 = coarse_states[c00];
    const Conservative& u10 = coarse_states[c10];
    const Conservative& u01 = coarse_states[c01];
    const Conservative& u11 = coarse_states[c11];
    if (u00.rho == u10.rho && u00.rho == u01.rho && u00.rho == u11.rho &&
        u00.rho_u == u10.rho_u && u00.rho_u == u01.rho_u && u00.rho_u == u11.rho_u &&
        u00.rho_v == u10.rho_v && u00.rho_v == u01.rho_v && u00.rho_v == u11.rho_v &&
        u00.rho_w == u10.rho_w && u00.rho_w == u01.rho_w && u00.rho_w == u11.rho_w &&
        u00.rho_E == u10.rho_E && u00.rho_E == u01.rho_E && u00.rho_E == u11.rho_E) {
      fine_states[cf] = u00;
      continue;
    }

    const double w00 = (1.0 - tx) * (1.0 - ty);
    const double w10 = tx * (1.0 - ty);
    const double w01 = (1.0 - tx) * ty;
    const double w11 = tx * ty;
    auto interp = [&](double a, double b, double c_val, double d) {
      if (a == b && a == c_val && a == d) return a;
      return w00 * a + w10 * b + w01 * c_val + w11 * d;
    };

    const Primitive& p00 = coarse_prim[c00];
    const Primitive& p10 = coarse_prim[c10];
    const Primitive& p01 = coarse_prim[c01];
    const Primitive& p11 = coarse_prim[c11];

    Primitive wf{};
    wf.rho = interp(p00.rho, p10.rho, p01.rho, p11.rho);
    wf.u = interp(p00.u, p10.u, p01.u, p11.u);
    wf.v = interp(p00.v, p10.v, p01.v, p11.v);
    wf.w = interp(p00.w, p10.w, p01.w, p11.w);
    wf.p = interp(p00.p, p10.p, p01.p, p11.p);
    wf.T = wf.p / (wf.rho * gas.R());
    wf.a = std::sqrt(gas.gamma() * wf.p / wf.rho);

    const Conservative uf = gas.to_conservative(wf);
    (void)gas.to_primitive(uf, static_cast<long long>(cf));
    fine_states[cf] = uf;
  }
  return fine_states;
}

}  // namespace rans
