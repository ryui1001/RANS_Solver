// ============================================================================
// ① 役割 (Role):
//    .rmesh / CGNS RANS ドライバ共通の表面分布 CSV・収束履歴出力ユーティリティを提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - write_surface_csv() / write_history_csv()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1
// ============================================================================
#include "rans/app/rmesh_rans_io.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>

#include "rans/core/parallel_for.hpp"
#include "rans/mesh/spatial_index.hpp"

namespace rans::app {
namespace {

constexpr char kSolMagic[8] = {'R', 'A', 'N', 'S', '_', 'S', 'O', 'L'};
constexpr std::int32_t kSolVersion = 1;

}  // namespace

ForceSummary evaluate_wall_forces(const Mesh& mesh, const IdealGas& gas,
                                  const StateField& states, std::span<const double> mu_mol,
                                  const WallDistanceField& wf,
                                  const std::vector<std::string>& wall_patches,
                                  double p_inf, double q_inf, double s_ref,
                                  int lift_axis) {
  ForceSummary out;
  if (mu_mol.size() < static_cast<std::size_t>(mesh.n_cells)) return out;
  double fx_p = 0.0, fy_p = 0.0, fz_p = 0.0;
  double fx_v = 0.0, fy_v = 0.0, fz_v = 0.0;
  double yp_sum = 0.0;
  double yp_min = std::numeric_limits<double>::infinity();
  double yp_max = 0.0;

  for (const std::string& pname : wall_patches) {
    const BoundaryPatch* patch = mesh.find_patch(pname);
    if (!patch) continue;
    for (long long fid : patch->face_ids) {
      const auto idx = static_cast<std::size_t>(fid);
      const FaceGeom& f = mesh.faces[idx];
      const auto own = static_cast<std::size_t>(f.owner);
      const Primitive w = gas.to_primitive(states[own], f.owner);
      const double dp = w.p - p_inf;
      fx_p += dp * f.normal[0] * f.area;
      fy_p += dp * f.normal[1] * f.area;
      fz_p += dp * f.normal[2] * f.area;

      const double un = w.u * f.normal[0] + w.v * f.normal[1] + w.w * f.normal[2];
      const double ut_x = w.u - un * f.normal[0];
      const double ut_y = w.v - un * f.normal[1];
      const double ut_z = w.w - un * f.normal[2];
      const double d1 = std::max(f.d_owner, 1e-30);
      const double mu = mu_mol[own];
      const double tau_x = mu * ut_x / d1;
      const double tau_y = mu * ut_y / d1;
      const double tau_z = mu * ut_z / d1;
      fx_v += tau_x * f.area;
      fy_v += tau_y * f.area;
      fz_v += tau_z * f.area;

      const double tau_mag = std::sqrt(tau_x * tau_x + tau_y * tau_y + tau_z * tau_z);
      const double u_tau = std::sqrt(tau_mag / std::max(w.rho, 1e-30));
      const double yp = wf.distance[own] * u_tau * w.rho / std::max(mu, 1e-30);
      yp_min = std::min(yp_min, yp);
      yp_max = std::max(yp_max, yp);
      yp_sum += yp;

      out.faces.push_back({f.centroid[0], f.centroid[1], f.centroid[2],
                           dp / q_inf, tau_x / q_inf, tau_y / q_inf, tau_z / q_inf,
                           tau_mag / q_inf, yp});
    }
  }
  const double denom = q_inf * s_ref;
  out.cd_p = fx_p / denom;
  out.cd_v = fx_v / denom;
  out.cd = out.cd_p + out.cd_v;
  out.cy = (fy_p + fy_v) / denom;
  out.cz = (fz_p + fz_v) / denom;
  out.cl = (lift_axis == 2) ? out.cz : out.cy;
  if (!out.faces.empty()) {
    out.yplus_min = yp_min;
    out.yplus_max = yp_max;
    out.yplus_avg = yp_sum / static_cast<double>(out.faces.size());
  }
  std::sort(out.faces.begin(), out.faces.end(),
            [](const WallFaceRecord& a, const WallFaceRecord& b) {
              if (a.x != b.x) return a.x < b.x;
              if (a.y != b.y) return a.y < b.y;
              return a.z < b.z;
            });

  const WallFaceRecord* prev = nullptr;
  for (const auto& r : out.faces) {
    if (r.x <= 0.1 || r.y > 0.05) continue;
    if (prev != nullptr && prev->cf_x < 0.0 && r.cf_x >= 0.0) {
      const double frac = -prev->cf_x / std::max(r.cf_x - prev->cf_x, 1e-30);
      out.reattach_x = prev->x + frac * (r.x - prev->x);
      break;
    }
    prev = &r;
  }
  return out;
}

ForceSummary evaluate_wall_forces(const Mesh& mesh, const IdealGas& gas,
                                  const StateField& states, const ViscousTerm* viscous,
                                  const WallDistanceField& wf,
                                  const std::vector<std::string>& wall_patches,
                                  double p_inf, double q_inf, double s_ref,
                                  int lift_axis) {
  if (!viscous) return {};
  return evaluate_wall_forces(mesh, gas, states, std::span<const double>(viscous->mu_mol()),
                              wf, wall_patches, p_inf, q_inf, s_ref, lift_axis);
}

bool save_solution_binary(const std::string& path, const Mesh& mesh,
                          const StateField& states, const TurbField& turb) {
  std::ofstream os(path, std::ios::binary);
  if (!os) return false;
  const std::int64_t nc = mesh.n_cells;
  const std::int32_t nt = static_cast<std::int32_t>(turb.n_scalars());
  os.write(kSolMagic, 8);
  os.write(reinterpret_cast<const char*>(&kSolVersion), sizeof(kSolVersion));
  os.write(reinterpret_cast<const char*>(&nc), sizeof(nc));
  os.write(reinterpret_cast<const char*>(&nt), sizeof(nt));
  for (std::int64_t c = 0; c < nc; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    os.write(reinterpret_cast<const char*>(&mesh.cell_centroid[3 * idx]), 3 * sizeof(double));
    const Conservative& u = states[idx];
    const double q[5] = {u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_E};
    os.write(reinterpret_cast<const char*>(q), sizeof(q));
    for (std::int32_t s = 0; s < nt; ++s) {
      const double val = turb.scalar(s)[idx];
      os.write(reinterpret_cast<const char*>(&val), sizeof(val));
    }
  }
  return static_cast<bool>(os);
}

bool load_solution_binary(const std::string& path, SavedSolution& out) {
  std::ifstream is(path, std::ios::binary);
  if (!is) return false;
  char magic[8]{};
  std::int32_t ver = 0;
  is.read(magic, 8);
  is.read(reinterpret_cast<char*>(&ver), sizeof(ver));
  is.read(reinterpret_cast<char*>(&out.n_cells), sizeof(out.n_cells));
  is.read(reinterpret_cast<char*>(&out.n_turb), sizeof(out.n_turb));
  if (!is || std::memcmp(magic, kSolMagic, 8) != 0 || ver != kSolVersion ||
      out.n_cells <= 0 || out.n_turb < 0 || out.n_turb > 8) {
    return false;
  }
  const std::size_t nc = static_cast<std::size_t>(out.n_cells);
  const std::size_t nt = static_cast<std::size_t>(out.n_turb);
  out.centroids.resize(3 * nc);
  out.states.resize(nc);
  out.turb.resize(nc * nt);
  for (std::size_t c = 0; c < nc; ++c) {
    is.read(reinterpret_cast<char*>(&out.centroids[3 * c]), 3 * sizeof(double));
    double q[5]{};
    is.read(reinterpret_cast<char*>(q), sizeof(q));
    out.states[c] = Conservative{q[0], q[1], q[2], q[3], q[4]};
    if (nt > 0) {
      is.read(reinterpret_cast<char*>(&out.turb[c * nt]),
              static_cast<std::streamsize>(nt * sizeof(double)));
    }
  }
  return static_cast<bool>(is);
}

bool initialize_states_from_solution(const Mesh& mesh, const SavedSolution& init_sol,
                                     StateField& states,
                                     std::vector<std::size_t>& init_nearest) {
  bool exact_match = (init_sol.n_cells == mesh.n_cells);
  if (exact_match && mesh.n_cells > 0) {
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    const std::size_t checks[3] = {0, nc / 2, nc - 1};
    for (std::size_t ci : checks) {
      const double dx = mesh.cell_centroid[3 * ci] - init_sol.centroids[3 * ci];
      const double dy = mesh.cell_centroid[3 * ci + 1] - init_sol.centroids[3 * ci + 1];
      const double dz = mesh.cell_centroid[3 * ci + 2] - init_sol.centroids[3 * ci + 2];
      if (dx * dx + dy * dy + dz * dz > 1e-24) {
        exact_match = false;
        break;
      }
    }
  }
  if (exact_match) {
    init_nearest.clear();
    for (std::size_t c = 0; c < static_cast<std::size_t>(mesh.n_cells); ++c) {
      states[c] = init_sol.states[c];
    }
    return true;
  }

  SpatialIndex3D tree;
  tree.build(init_sol.centroids, static_cast<std::size_t>(init_sol.n_cells));
  init_nearest.resize(static_cast<std::size_t>(mesh.n_cells));
  parallel_for(0, mesh.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const double q[3] = {mesh.cell_centroid[3 * c],
                         mesh.cell_centroid[3 * c + 1],
                         mesh.cell_centroid[3 * c + 2]};
    const std::size_t src = tree.nearest(q).second;
    init_nearest[c] = src;
    states[c] = init_sol.states[src];
  });
  return false;
}

}  // namespace rans::app
