// ============================================================================
// ① 役割 (Role):
//    任意の 2D 押し出し .rmesh（TMR bump2d / backstep2d 等）を読み込み、
//    層流 / SA / k-ω SST（Menter 1994 SSTm）を分離連成で解いて壁面 Cp/Cf・
//    積分力（C_L, C_D, C_Dp, C_Dv）・y+・収束履歴を CSV/JSON 出力する汎用ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - NativeMeshReader → WallDistance → InviscidTerm / ViscousTerm →
//      EquationSystem → Solver / CoupledSolver（部品選択はループ外 1 回）。
//    - 既定 BC マッピング（TMR .nmf 標準名）:
//        viscous_solid → NoSlipWallBc(Adiabatic)
//        subsonic_inflow_pt → SubsonicInflowBc(TotalConditions)
//        farfield_riem → FarfieldBc(Riemann)
//        back_pressure → SubsonicOutflowBc(p_inf)
//        symmetry_z_strong / zmin / zmax → SlipWallBc
//      --bc patch:kind で上書き可能。
//    - 壁面診断: C_p = (p_w − p_∞)/q_∞、符号付き C_f = τ_{w,x}/q_∞（はく離・再付着判定用）、
//      y+ = d u_τ ρ/μ、積分力 C_L, C_D = C_Dp + C_Dv（S_ref = L_ref · Δz）。
// ③ 対応する設計書セクション (Design Reference):
//    - openspec/changes/s6-turbulence-2d/tasks.md 8.1〜8.3
//    - docs/architecture_design.md §1, §4.3
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/ausm_flux.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/flux/shus_flux.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/native_mesh_reader.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/recon_factory.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/coupled_solver.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/integrator_factory.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/time/newton_krylov_integrator.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

std::string default_bc_kind(const std::string& patch_name) {
  if (patch_name == "viscous_solid" || patch_name == "plate" || patch_name == "wall") {
    return "wall";
  }
  if (patch_name == "subsonic_inflow_pt") return "inflow_total";
  if (patch_name == "inflow") return "inflow";
  if (patch_name == "farfield_riem" || patch_name == "farfield") return "farfield";
  if (patch_name == "back_pressure" || patch_name == "outflow") return "outflow";
  if (patch_name == "symmetry_z_strong" || patch_name == "symmetry" ||
      patch_name == "zmin" || patch_name == "zmax") {
    return "slip";
  }
  return "slip";
}

struct WallFaceRecord {
  double x = 0.0, y = 0.0, cp = 0.0, cf_x = 0.0, y_plus = 0.0;
};

struct ForceSummary {
  double cl = 0.0, cd = 0.0, cd_p = 0.0, cd_v = 0.0;
  double yplus_min = 0.0, yplus_avg = 0.0, yplus_max = 0.0;
  double reattach_x = std::numeric_limits<double>::quiet_NaN();
  std::vector<WallFaceRecord> faces;
};

ForceSummary evaluate_wall_forces(const Mesh& mesh, const IdealGas& gas,
                                  const StateField& states, const ViscousTerm* viscous,
                                  const WallDistanceField& wf,
                                  const std::vector<std::string>& wall_patches,
                                  double p_inf, double q_inf, double s_ref) {
  ForceSummary out;
  if (!viscous) return out;
  const auto& mu_mol = viscous->mu_mol();
  double fx_p = 0.0, fy_p = 0.0, fx_v = 0.0, fy_v = 0.0;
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
      // f.normal は流体→壁（外向き）なので、物体に働く圧力力は +dp * n * A。
      fx_p += dp * f.normal[0] * f.area;
      fy_p += dp * f.normal[1] * f.area;

      // 流体が壁に及ぼす接線せん断応力 τ_w = μ (u_t / d_owner)
      const double un = w.u * f.normal[0] + w.v * f.normal[1] + w.w * f.normal[2];
      const double ut_x = w.u - un * f.normal[0];
      const double ut_y = w.v - un * f.normal[1];
      const double d1 = std::max(f.d_owner, 1e-30);
      const double mu = mu_mol[own];
      const double tau_x = mu * ut_x / d1;
      const double tau_y = mu * ut_y / d1;
      fx_v += tau_x * f.area;
      fy_v += tau_y * f.area;

      const double tau_mag = std::hypot(tau_x, tau_y);
      const double u_tau = std::sqrt(tau_mag / std::max(w.rho, 1e-30));
      const double yp = wf.distance[own] * u_tau * w.rho / std::max(mu, 1e-30);
      yp_min = std::min(yp_min, yp);
      yp_max = std::max(yp_max, yp);
      yp_sum += yp;

      out.faces.push_back({f.centroid[0], f.centroid[1], dp / q_inf, tau_x / q_inf, yp});
    }
  }
  const double denom = q_inf * s_ref;
  out.cd_p = fx_p / denom;
  out.cd_v = fx_v / denom;
  out.cd = out.cd_p + out.cd_v;
  out.cl = (fy_p + fy_v) / denom;
  if (!out.faces.empty()) {
    out.yplus_min = yp_min;
    out.yplus_max = yp_max;
    out.yplus_avg = yp_sum / static_cast<double>(out.faces.size());
  }
  std::sort(out.faces.begin(), out.faces.end(),
            [](const WallFaceRecord& a, const WallFaceRecord& b) {
              if (a.x != b.x) return a.x < b.x;
              return a.y < b.y;
            });

  // 下流壁（y <= 0.05 付近の底面）で Cf が負→正へ交差する再付着点を線形内挿で検出。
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

struct SavedSolution {
  std::int64_t n_cells = 0;
  std::int32_t n_turb = 0;
  std::vector<double> centroids;  // 3 * n_cells
  std::vector<Conservative> states;
  std::vector<double> turb;  // n_cells * n_turb (row-major by cell)
};

constexpr char kSolMagic[8] = {'R', 'A', 'N', 'S', '_', 'S', 'O', 'L'};
constexpr std::int32_t kSolVersion = 1;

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

struct KdNode {
  std::size_t point_idx = 0;
  int axis = 0;
  int left = -1;
  int right = -1;
};

class CentroidKdTree {
 public:
  explicit CentroidKdTree(const std::vector<double>& coords) : coords_(coords) {
    const std::size_t n = coords_.size() / 3;
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    nodes_.reserve(n);
    root_ = build(order, 0, n);
  }

  std::size_t nearest(double x, double y, double z) const {
    const double q[3] = {x, y, z};
    std::size_t best_idx = 0;
    double best_d2 = std::numeric_limits<double>::infinity();
    search(root_, q, best_idx, best_d2);
    return best_idx;
  }

 private:
  int build(std::vector<std::size_t>& order, std::size_t lo, std::size_t hi) {
    if (lo >= hi) return -1;
    double mn[3] = {coords_[3 * order[lo]], coords_[3 * order[lo] + 1],
                    coords_[3 * order[lo] + 2]};
    double mx[3] = {mn[0], mn[1], mn[2]};
    for (std::size_t i = lo + 1; i < hi; ++i) {
      const std::size_t idx = order[i];
      for (int d = 0; d < 3; ++d) {
        mn[d] = std::min(mn[d], coords_[3 * idx + static_cast<std::size_t>(d)]);
        mx[d] = std::max(mx[d], coords_[3 * idx + static_cast<std::size_t>(d)]);
      }
    }
    int axis = 0;
    if (mx[1] - mn[1] > mx[axis] - mn[axis]) axis = 1;
    if (mx[2] - mn[2] > mx[axis] - mn[axis]) axis = 2;
    const std::size_t mid = lo + (hi - lo) / 2;
    std::nth_element(
        order.begin() + static_cast<std::ptrdiff_t>(lo),
        order.begin() + static_cast<std::ptrdiff_t>(mid),
        order.begin() + static_cast<std::ptrdiff_t>(hi), [&](std::size_t a, std::size_t b) {
          return coords_[3 * a + static_cast<std::size_t>(axis)] <
                 coords_[3 * b + static_cast<std::size_t>(axis)];
        });
    const int node_id = static_cast<int>(nodes_.size());
    nodes_.push_back(KdNode{order[mid], axis, -1, -1});
    const int left_id = build(order, lo, mid);
    const int right_id = build(order, mid + 1, hi);
    nodes_[static_cast<std::size_t>(node_id)].left = left_id;
    nodes_[static_cast<std::size_t>(node_id)].right = right_id;
    return node_id;
  }

  void search(int node_id, const double q[3], std::size_t& best_idx, double& best_d2) const {
    if (node_id < 0) return;
    const KdNode& node = nodes_[static_cast<std::size_t>(node_id)];
    const std::size_t idx = node.point_idx;
    const double dx = q[0] - coords_[3 * idx];
    const double dy = q[1] - coords_[3 * idx + 1];
    const double dz = q[2] - coords_[3 * idx + 2];
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 < best_d2) {
      best_d2 = d2;
      best_idx = idx;
    }
    const double diff = q[node.axis] - coords_[3 * idx + static_cast<std::size_t>(node.axis)];
    const int near_child = (diff < 0.0) ? node.left : node.right;
    const int far_child = (diff < 0.0) ? node.right : node.left;
    search(near_child, q, best_idx, best_d2);
    if (diff * diff < best_d2) {
      search(far_child, q, best_idx, best_d2);
    }
  }

  const std::vector<double>& coords_;
  std::vector<KdNode> nodes_;
  int root_ = -1;
};

}  // namespace

int main(int argc, char** argv) {
  std::string mesh_path;
  std::string turb_mode = "sa";
  std::string mean_solver = "newton";
  std::string flux_mode = "slau";
  std::string recon_mode;
  std::string visc_mode = "sutherland";
  std::string out_json;
  std::string wall_csv;
  std::string init_solution_path;
  std::string save_solution_path;
  double mach = 0.2;
  double reynolds = 3.0e6;
  double l_ref = 1.0;
  double s_ref = 1.0;
  double t_inf = 300.0;
  double p_inf = 101325.0;
  double cfl = 8.0;
  long long steps = 80;
  long long nk_warm = 200;
  bool nk_warm_explicit = false;
  int nk_gmres_iter = 120;
  int nk_nsweeps = 1;
  double nk_cfl0 = 15.0;
  double nk_cfl_max = 1e12;
  int nk_cd = -1;
  int max_outer = 15;
  int transport_steps = 40;
  double turb_cfl = 5.0;
  double sa_ratio = 3.0;
  bool sa_use_ft2 = true;
  long long report_every = 0;
  bool verbose = false;
  std::map<std::string, std::string> bc_overrides;

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto next = [&](const char* f) -> std::string {
      if (i + 1 >= argc) {
        std::cerr << "missing arg for " << f << "\n";
        std::exit(2);
      }
      return argv[++i];
    };
    if (arg == "--mesh") mesh_path = next("--mesh");
    else if (arg == "--turb") turb_mode = next("--turb");
    else if (arg == "--mean-solver") mean_solver = next("--mean-solver");
    else if (arg == "--flux") flux_mode = next("--flux");
    else if (arg == "--recon") recon_mode = next("--recon");
    else if (arg == "--viscosity") visc_mode = next("--viscosity");
    else if (arg == "--mach") mach = std::stod(next("--mach"));
    else if (arg == "--re") reynolds = std::stod(next("--re"));
    else if (arg == "--lref") l_ref = std::stod(next("--lref"));
    else if (arg == "--sref") s_ref = std::stod(next("--sref"));
    else if (arg == "--tinf") t_inf = std::stod(next("--tinf"));
    else if (arg == "--cfl") cfl = std::stod(next("--cfl"));
    else if (arg == "--steps") steps = std::stoll(next("--steps"));
    else if (arg == "--nk-warm") {
      nk_warm = std::stoll(next("--nk-warm"));
      nk_warm_explicit = true;
    } else if (arg == "--nk-gmres-iter") nk_gmres_iter = std::stoi(next("--nk-gmres-iter"));
    else if (arg == "--nk-nsweeps") nk_nsweeps = std::stoi(next("--nk-nsweeps"));
    else if (arg == "--nk-cfl0") nk_cfl0 = std::stod(next("--nk-cfl0"));
    else if (arg == "--nk-cfl-max") nk_cfl_max = std::stod(next("--nk-cfl-max"));
    else if (arg == "--nk-cd") nk_cd = 1;
    else if (arg == "--outer-iters") max_outer = std::stoi(next("--outer-iters"));
    else if (arg == "--transport-steps") transport_steps = std::stoi(next("--transport-steps"));
    else if (arg == "--turb-cfl") turb_cfl = std::stod(next("--turb-cfl"));
    else if (arg == "--sa-ratio") sa_ratio = std::stod(next("--sa-ratio"));
    else if (arg == "--sa-noft2") sa_use_ft2 = false;
    else if (arg == "--report-every") report_every = std::stoll(next("--report-every"));
    else if (arg == "--verbose") verbose = true;
    else if (arg == "--out") out_json = next("--out");
    else if (arg == "--wall-csv") wall_csv = next("--wall-csv");
    else if (arg == "--init-solution") init_solution_path = next("--init-solution");
    else if (arg == "--save-solution") save_solution_path = next("--save-solution");
    else if (arg == "--bc") {
      const std::string spec = next("--bc");
      const auto pos = spec.find(':');
      if (pos == std::string::npos) {
        std::cerr << "invalid --bc (expected patch:kind): " << spec << "\n";
        return 2;
      }
      bc_overrides[spec.substr(0, pos)] = spec.substr(pos + 1);
    } else {
      std::cerr << "unknown option: " << arg << "\n";
      return 2;
    }
  }
  if (mesh_path.empty()) {
    std::cerr << "usage: rmesh_rans_main --mesh file.rmesh [--turb laminar|sa|sst] "
                 "[--mach 0.2] [--re 3e6] [--lref 1.0] [--sref 1.0] "
                 "[--mean-solver newton|lusgs] [--steps 80] [--outer-iters 15] "
                 "[--init-solution coarse.rsol] [--save-solution out.rsol] "
                 "[--wall-csv out.csv] [--out out.json]\n";
    return 2;
  }

  const IdealGas gas(1.4, 287.05, 0.72);
  const Mesh mesh = NativeMeshReader(mesh_path).build();
  if (recon_mode.empty()) recon_mode = recon_auto_name(mesh);

  // 指定 M, Re, T_inf, L_ref から ρ_inf, U_inf, μ_inf を整合的に決定する。
  const double a_inf = std::sqrt(gas.gamma() * gas.R() * t_inf);
  const double u_inf = mach * a_inf;
  const double mu_suth = 1.716e-5 * std::pow(t_inf / 273.15, 1.5) *
                         (273.15 + 110.4) / (t_inf + 110.4);
  const double rho_inf = reynolds * mu_suth / (u_inf * l_ref);
  p_inf = rho_inf * gas.R() * t_inf;
  const double nu_inf = mu_suth / rho_inf;
  const double q_inf = 0.5 * rho_inf * u_inf * u_inf;
  const FreestreamState fs{p_inf, t_inf, u_inf, 0.0, 0.0};

  std::vector<std::string> wall_patches;
  auto resolve_kind = [&](const std::string& name) {
    auto it = bc_overrides.find(name);
    return (it != bc_overrides.end()) ? it->second : default_bc_kind(name);
  };
  for (const BoundaryPatch& p : mesh.patches) {
    if (resolve_kind(p.name) == "wall") wall_patches.push_back(p.name);
  }
  if (wall_patches.empty()) {
    std::cerr << "rmesh_rans_main: no wall patch found\n";
    return 2;
  }

  WallDistance wd({.wall_patch_names = wall_patches, .n_candidate_faces = 4});
  const WallDistanceField& wf = wd.compute(mesh);

  auto make_mol_visc = [&]() -> std::unique_ptr<MolecularViscosity> {
    if (visc_mode == "constant") return std::make_unique<ConstantViscosity>(mu_suth);
    return std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4);
  };
  auto make_recon = [&]() -> std::unique_ptr<Reconstructor> {
    if (recon_mode == "muscl2") {
      return std::make_unique<MusclReconstructor>(
          std::make_unique<VenkatakrishnanLimiter>(1.0));
    }
    if (recon_mode == "muscl2_nolim") {
      return std::make_unique<MusclReconstructor>(std::make_unique<NoLimiter>());
    }
    if (recon_mode == "muscl2_va") {
      return std::make_unique<MusclReconstructor>(std::make_unique<VanAlbadaLimiter>());
    }
    if (recon_mode == "first") return std::make_unique<FirstOrderReconstructor>();
    return std::make_unique<Upwind4Reconstructor>();
  };
  auto make_flux = [&]() -> std::unique_ptr<InviscidFlux> {
    if (flux_mode == "roe") return std::make_unique<RoeFlux>();
    if (flux_mode == "rusanov") return std::make_unique<RusanovFlux>();
    if (flux_mode == "ausm") return std::make_unique<AusmFlux>();
    if (flux_mode == "shus") return std::make_unique<ShusFlux>();
    return std::make_unique<SlauFlux>();
  };
  auto make_bcs = [&]() {
    BoundarySet b;
    for (const BoundaryPatch& p : mesh.patches) {
      const std::string k = resolve_kind(p.name);
      if (k == "wall") b.add(p.name, std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
      else if (k == "inflow_total") {
        b.add(p.name, std::make_unique<SubsonicInflowBc>(fs, InflowMode::TotalConditions));
      } else if (k == "inflow") {
        b.add(p.name, std::make_unique<SubsonicInflowBc>(fs));
      } else if (k == "outflow") {
        b.add(p.name, std::make_unique<SubsonicOutflowBc>(p_inf));
      } else if (k == "farfield") {
        b.add(p.name, std::make_unique<FarfieldBc>(fs));
      } else {
        b.add(p.name, std::make_unique<SlipWallBc>());
      }
    }
    return b;
  };

  StateField states = make_uniform_field(
      mesh.n_cells,
      gas.to_conservative(Primitive{rho_inf, u_inf, 0.0, 0.0, p_inf, t_inf, a_inf}));

  SavedSolution init_sol;
  std::vector<std::size_t> init_nearest;
  bool has_init_sol = false;
  if (!init_solution_path.empty()) {
    if (!load_solution_binary(init_solution_path, init_sol)) {
      std::cerr << "rmesh_rans_main: failed to load --init-solution " << init_solution_path
                << "\n";
      return 2;
    }
    has_init_sol = true;
    if (!nk_warm_explicit) nk_warm = 0;

    bool exact_match = (init_sol.n_cells == mesh.n_cells);
    if (exact_match) {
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
      for (std::size_t c = 0; c < static_cast<std::size_t>(mesh.n_cells); ++c) {
        states[c] = init_sol.states[c];
      }
    } else {
      CentroidKdTree tree(init_sol.centroids);
      init_nearest.resize(static_cast<std::size_t>(mesh.n_cells));
      parallel_for(0, mesh.n_cells, [&](long long ci) {
        const std::size_t c = static_cast<std::size_t>(ci);
        const std::size_t src = tree.nearest(mesh.cell_centroid[3 * c],
                                             mesh.cell_centroid[3 * c + 1],
                                             mesh.cell_centroid[3 * c + 2]);
        init_nearest[c] = src;
        states[c] = init_sol.states[src];
      });
    }
    std::cerr << "rmesh_rans_main: initialized from " << init_solution_path
              << " (src_cells=" << init_sol.n_cells << " -> dst_cells=" << mesh.n_cells
              << ", src_turb=" << init_sol.n_turb
              << ", mode=" << (exact_match ? "exact" : "kdtree_nearest") << ")\n";
  }

  if (mean_solver == "newton" && nk_warm > 0) {
    EquationSystem weq(
        std::make_unique<InviscidTerm>(make_recon(), make_flux()),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      make_mol_visc(), std::make_unique<LaminarModel>()),
        nullptr, make_bcs(), std::make_unique<SteadyLocalTimeTerm>(cfl));
    Solver wsolver(mesh, gas, std::move(weq), make_time_integrator("lusgs"));
    (void)wsolver.run(states, {.max_steps = nk_warm, .residual_tol = 1e-30});
  }

  TurbField turb;
  std::unique_ptr<TurbulenceModel> tmodel;
  std::unique_ptr<SaModel> sa_src;
  std::unique_ptr<SstModel> sst_src;
  TurbBcSet bc0, bc1;
  double omega_floor = SstModel::kMinOmega;

  if (turb_mode == "sa") {
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 1);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), sa_ratio * nu_inf);
    if (has_init_sol && init_sol.n_turb == 1) {
      auto dst0 = turb.scalar(0);
      for (std::size_t c = 0; c < static_cast<std::size_t>(mesh.n_cells); ++c) {
        const std::size_t src = init_nearest.empty() ? c : init_nearest[c];
        dst0[c] = std::max(0.0, init_sol.turb[src]);
      }
    }
    for (const BoundaryPatch& p : mesh.patches) {
      const std::string k = resolve_kind(p.name);
      if (k == "wall") bc0.add(p.name, std::make_unique<TurbWallZeroBc>());
      else if (k == "inflow_total" || k == "inflow" || k == "farfield") {
        bc0.add(p.name, std::make_unique<TurbInletRatioBc>(sa_ratio));
      }
      // 未登録パッチ（symmetry / outflow / zmin / zmax）は ScalarTransport 既定の
      // preserve (face_bc_=0) に任せ、境界 2 次補外による振動を防ぐ。
    }
    tmodel = std::make_unique<SaModel>(turb, wf, sa_use_ft2);
    sa_src = std::make_unique<SaModel>(turb, wf, sa_use_ft2);
  } else if (turb_mode == "sst") {
    // TMR bump2d/flatplate SST 標準自由流（turbulence_2d.toml [comparison_protocol].turb_inflow）:
    // k_inf = 9e-9 a_inf^2, omega_inf = 1e-6 rho_inf a_inf^2 / mu_inf（mu_t/mu_inf = 0.009）。
    const double k_inf = 9.0e-9 * a_inf * a_inf;
    const double omega_inf = 1.0e-6 * rho_inf * a_inf * a_inf / mu_suth;
    omega_floor = std::max(SstModel::kMinOmega, 0.01 * omega_inf);
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 2);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), k_inf);
    std::fill(turb.scalar(1).begin(), turb.scalar(1).end(), omega_inf);
    if (has_init_sol && init_sol.n_turb == 2) {
      auto dst0 = turb.scalar(0);
      auto dst1 = turb.scalar(1);
      for (std::size_t c = 0; c < static_cast<std::size_t>(mesh.n_cells); ++c) {
        const std::size_t src = init_nearest.empty() ? c : init_nearest[c];
        dst0[c] = std::max(SstModel::kMinK, init_sol.turb[2 * src]);
        dst1[c] = std::max(omega_floor, init_sol.turb[2 * src + 1]);
      }
    }
    for (const BoundaryPatch& p : mesh.patches) {
      const std::string k = resolve_kind(p.name);
      if (k == "wall") {
        bc0.add(p.name, std::make_unique<TurbWallZeroBc>());
        bc1.add(p.name, std::make_unique<TurbWallOmegaBc>(SstModel::kBeta1));
      } else if (k == "inflow_total" || k == "inflow" || k == "farfield") {
        bc0.add(p.name, std::make_unique<TurbInletFixedBc>(k_inf));
        bc1.add(p.name, std::make_unique<TurbInletFixedBc>(omega_inf));
      }
      // 未登録パッチは preserve (face_bc_=0)。
    }
    tmodel = std::make_unique<SstModel>(turb, wf, omega_floor);
    sst_src = std::make_unique<SstModel>(turb, wf, omega_floor);
  } else {
    tmodel = std::make_unique<LaminarModel>();
  }

  EquationSystem eq(
      std::make_unique<InviscidTerm>(make_recon(), make_flux()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    make_mol_visc(), std::move(tmodel)),
      nullptr, make_bcs(), std::make_unique<SteadyLocalTimeTerm>(cfl));
  auto make_mean_integrator = [&]() -> std::unique_ptr<TimeIntegrator> {
    if (mean_solver == "newton" &&
        (nk_gmres_iter != 120 || nk_nsweeps != 1 || nk_cfl0 != 15.0 ||
         nk_cfl_max != 1e12 || nk_cd != -1)) {
      NewtonKrylovConfig nk_cfg;
      nk_cfg.ptc_cfl0 = nk_cfl0;
      nk_cfg.cfl_max = nk_cfl_max;
      nk_cfg.cd_mode = nk_cd;
      nk_cfg.gmres.max_iter = nk_gmres_iter;
      PrecondOptions popt;
      popt.scheme = StreamScheme::RedBlackGS;
      popt.nsweeps = nk_nsweeps;
      return std::make_unique<NewtonKrylovIntegrator>(
          nk_cfg, std::make_unique<LineSgsPreconditioner>(popt));
    }
    return make_time_integrator(mean_solver);
  };
  Solver solver(mesh, gas, std::move(eq), make_mean_integrator());

  // スカラー Venkatakrishnan(k=0) はスケール不変（ν̂~1e-5 で (Kh)^3>>Δf^2 による
  // リミッタ無効化を防ぎ、前縁・逆圧力勾配域の負値アンダーシュートを抑制する）。
  ScalarTransport transport(
      mesh, gas, wf,
      std::make_unique<MusclScalarReconstructor>(
          std::make_unique<ScalarVenkatakrishnanLimiter>(0.0)));
  if (turb_mode == "sa") {
    transport.set_source(sa_src.get());
    transport.set_bc(&bc0);
  } else if (turb_mode == "sst") {
    transport.set_multi_source(sst_src.get());
    transport.set_bc(0, &bc0);
    transport.set_bc(1, &bc1);
  }
  CoupledSolver coupled(solver, transport);
  OuterControl outer;
  outer.max_outer = max_outer;
  outer.transport_rel_tol = 1e-3;
  outer.transport_steps_per_outer = transport_steps;
  outer.transport_spec.cfl = turb_cfl;
  outer.transport_spec.line_implicit = true;
  outer.transport_spec.line_implicit_sweeps = 2;
  outer.residual_probe = verbose;

  const double mean_res_start = solver.evaluate_residual_l2(states);
  const CoupledReport rep = coupled.run(
      states, turb,
      {.max_steps = steps, .residual_tol = 1e-8, .report_every = report_every,
       .reset_integrator = false},
      outer);
  const double mean_res_end = solver.evaluate_residual_l2(states);
  if (verbose) {
    for (const auto& pr : rep.residual_probes) {
      std::cerr << "  outer=" << pr.iteration << " before_mean=" << pr.before_mean
                << " after_mean=" << pr.after_mean
                << " after_turb=" << pr.after_transport << "\n";
    }
  }
  if (rep.mean_flow.aborted) {
    std::cerr << "rmesh_rans_main: WARNING mean flow aborted at step " << rep.mean_flow.abort_step
              << " cell=" << rep.mean_flow.abort_cell << " detail=" << rep.mean_flow.abort_detail
              << "\n";
  }

  const ViscousTerm* viscous = solver.equation().viscous();
  double mut_ratio_max = 0.0;
  if (viscous) {
    for (std::size_t c = 0; c < viscous->mu_t().size(); ++c) {
      if (viscous->mu_mol()[c] > 0.0) {
        mut_ratio_max = std::max(mut_ratio_max, viscous->mu_t()[c] / viscous->mu_mol()[c]);
      }
    }
  }
  const ForceSummary fs_out =
      evaluate_wall_forces(mesh, gas, states, viscous, wf, wall_patches, p_inf, q_inf, s_ref);

  std::cout << std::setprecision(7)
            << "rmesh_rans_main: mesh=" << mesh_path << " cells=" << mesh.n_cells
            << " turb=" << turb_mode << " mean_solver=" << mean_solver
            << " outer=" << rep.outer_iterations
            << " mean_res=" << mean_res_start << "->" << mean_res_end
            << " CL=" << fs_out.cl << " CD=" << fs_out.cd
            << " CDp=" << fs_out.cd_p << " CDv=" << fs_out.cd_v
            << " y+_avg=" << fs_out.yplus_avg
            << " reattach_x=" << fs_out.reattach_x
            << " mut/mu_max=" << mut_ratio_max
            << " clip=" << transport.clip_cells_total() << "\n";

  if (!wall_csv.empty()) {
    std::ofstream os(wall_csv);
    os << std::setprecision(17) << "x,y,cp,cf_x,y_plus\n";
    for (const auto& r : fs_out.faces) {
      os << r.x << ',' << r.y << ',' << r.cp << ',' << r.cf_x << ',' << r.y_plus << '\n';
    }
  }
  if (!out_json.empty()) {
    std::ofstream os(out_json);
    os << std::setprecision(17)
       << "{\"mesh\":\"" << mesh_path << "\",\"cells\":" << mesh.n_cells
       << ",\"turb\":\"" << turb_mode << "\",\"mean_solver\":\"" << mean_solver << "\""
       << ",\"mach\":" << mach << ",\"re\":" << reynolds << ",\"l_ref\":" << l_ref
       << ",\"s_ref\":" << s_ref
       << ",\"outer_iterations\":" << rep.outer_iterations
       << ",\"converged\":" << (rep.converged ? "true" : "false")
       << ",\"mean_initial_res\":" << mean_res_start
       << ",\"mean_final_res\":" << mean_res_end
       << ",\"CL\":" << fs_out.cl << ",\"CD\":" << fs_out.cd
       << ",\"CDp\":" << fs_out.cd_p << ",\"CDv\":" << fs_out.cd_v
       << ",\"yplus_min\":" << fs_out.yplus_min << ",\"yplus_avg\":" << fs_out.yplus_avg
       << ",\"yplus_max\":" << fs_out.yplus_max
       << ",\"reattach_x\":"
       << (std::isfinite(fs_out.reattach_x) ? std::to_string(fs_out.reattach_x) : "null")
       << ",\"mu_t_ratio_max\":" << mut_ratio_max
       << ",\"clip_total\":" << transport.clip_cells_total() << "}\n";
  }
  if (!save_solution_path.empty()) {
    if (!save_solution_binary(save_solution_path, mesh, states, turb)) {
      std::cerr << "rmesh_rans_main: failed to save --save-solution " << save_solution_path
                << "\n";
      return 1;
    }
  }
  return rep.mean_flow.aborted ? 1 : 0;
}
