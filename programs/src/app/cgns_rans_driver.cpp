// ============================================================================
// ① 役割 (Role):
//    3D CGNS / .rmesh 格子に対する GPU (CUDA 連成 JFNK) RANS 解析ドライバ。
//    FUN3D/TMR 境界パッチ自動判定、粗→細 3D 解補間、3D 空力力・壁面分布・
//    3D プローブ抽出、および 3D VTU (.vtu) 可視化出力を一貫実行する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_cgns_rans_cli(int argc, char** argv)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/cuda_backend_design.md §6
// ============================================================================
#include "rans/app/cgns_rans_driver.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "rans/app/rmesh_rans_io.hpp"
#include "rans/app/unsteady_driver.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/io/vtk_writer.hpp"
#include "rans/mesh/cgns_reader.hpp"
#include "rans/mesh/native_mesh_reader.hpp"
#include "rans/mesh/spatial_index.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::app {
namespace {

bool ends_with(const std::string& s, const std::string& suf) {
  return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

double sutherland_mu(double T) {
  return 1.716e-5 * std::pow(T / 273.15, 1.5) * (273.15 + 110.4) / (T + 110.4);
}

std::string classify_patch_3d(const std::string& n) {
  if (n.rfind("4000_", 0) == 0 || n == "viscous_solid" || n == "wall" || n == "plate") return "wall";
  if (n.rfind("7011_", 0) == 0 || n == "subsonic_inflow_pt") return "inflow_total";
  if (n == "inflow") return "inflow";
  if (n.rfind("5051_", 0) == 0 || n == "back_pressure" || n == "outflow") return "outflow";
  if (n.rfind("5000_", 0) == 0 || n == "farfield_riem" || n == "farfield") return "farfield";
  return "slip";
}

struct Opts3d {
  std::string mesh_path;
  std::string turb_mode = "sa_neg";  // laminar | sa | sa_neg | sst
  std::string flux_mode = "slau";    // slau | slau2
  std::string recon_mode = "muscl2"; // muscl2 | muscl2_nolim | first
  std::string precond_mode = "coupled";  // decoupled | coupled | fullblock
  std::string init_solution;
  std::string save_solution;
  std::string out_json;
  std::string wall_csv;
  std::string out_vtu;
  std::string slice_csv;
  double slice_y = 0.0;
  double slice_tol = 0.05;
  double mach = 0.2;
  double reynolds = 3.0e6;
  double l_ref = 1.0;
  double s_ref = 1.5;
  double t_inf = 300.0;
  double sa_ratio = 3.0;
  bool sa_use_ft2 = false;
  int lift_axis = 2;  // 2 = z (bump3d default), 1 = y
  int max_steps = 120;
  double tol = 1e-9;
  double cfl0 = 10.0;
  double cfl_max = 1e8;
  int gmres_iter = 60;
  double gmres_tol = 5e-2;
  int sweeps = 2;
  double venkat_k = 0.3;
  double muscl_kappa = 1.0 / 3.0;
  bool bnd_grad_extrap = true;
  bool trace = false;
  double aoa_deg = 0.0;
  // Unsteady URANS options
  bool unsteady = false;
  std::string scheme = "bdf2";
  double dt_phys = 1.0e-3;
  int nt = 100;
  int inner_steps = 20;
  double inner_rel_tol = 1.0e-3;
  double inner_abs_tol = 1.0e-9;
  int stats_start = 0;
  bool extrapolate_init = true;
  std::string history_csv, probe_csv, mean_vtu, vtu_prefix, load_restart, save_restart;
  int vtu_every = 0, restart_every = 0;
  std::map<std::string, std::string> bc_overrides;
  std::vector<std::array<double, 3>> probes;
};

int parse_opts_3d(int argc, char** argv, Opts3d& o) {
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&](const char* f, std::string& dst) -> bool {
      if (i + 1 >= argc) {
        std::cerr << "missing arg for " << f << "\n";
        return false;
      }
      dst = argv[++i];
      return true;
    };
    std::string v;
    if (a == "--mesh") { if (!next("--mesh", o.mesh_path)) return 2; }
    else if (a == "--turb") { if (!next("--turb", o.turb_mode)) return 2; }
    else if (a == "--flux") { if (!next("--flux", o.flux_mode)) return 2; }
    else if (a == "--recon") { if (!next("--recon", o.recon_mode)) return 2; }
    else if (a == "--precond") { if (!next("--precond", o.precond_mode)) return 2; }
    else if (a == "--init-solution") { if (!next("--init-solution", o.init_solution)) return 2; }
    else if (a == "--save-solution") { if (!next("--save-solution", o.save_solution)) return 2; }
    else if (a == "--out") { if (!next("--out", o.out_json)) return 2; }
    else if (a == "--wall-csv") { if (!next("--wall-csv", o.wall_csv)) return 2; }
    else if (a == "--vtu") { if (!next("--vtu", o.out_vtu)) return 2; }
    else if (a == "--slice-csv") { if (!next("--slice-csv", o.slice_csv)) return 2; }
    else if (a == "--slice-y") { if (!next("--slice-y", v)) return 2; o.slice_y = std::stod(v); }
    else if (a == "--slice-tol") { if (!next("--slice-tol", v)) return 2; o.slice_tol = std::stod(v); }
    else if (a == "--mach") { if (!next("--mach", v)) return 2; o.mach = std::stod(v); }
    else if (a == "--re") { if (!next("--re", v)) return 2; o.reynolds = std::stod(v); }
    else if (a == "--lref") { if (!next("--lref", v)) return 2; o.l_ref = std::stod(v); }
    else if (a == "--sref") { if (!next("--sref", v)) return 2; o.s_ref = std::stod(v); }
    else if (a == "--tinf") { if (!next("--tinf", v)) return 2; o.t_inf = std::stod(v); }
    else if (a == "--sa-ratio") { if (!next("--sa-ratio", v)) return 2; o.sa_ratio = std::stod(v); }
    else if (a == "--sa-ft2") { o.sa_use_ft2 = true; }
    else if (a == "--sa-noft2") { o.sa_use_ft2 = false; }
    else if (a == "--lift-axis") {
      if (!next("--lift-axis", v)) return 2;
      o.lift_axis = (v == "y" || v == "1") ? 1 : 2;
    } else if (a == "--steps") { if (!next("--steps", v)) return 2; o.max_steps = std::stoi(v); }
    else if (a == "--tol") { if (!next("--tol", v)) return 2; o.tol = std::stod(v); }
    else if (a == "--cfl0") { if (!next("--cfl0", v)) return 2; o.cfl0 = std::stod(v); }
    else if (a == "--cfl-max") { if (!next("--cfl-max", v)) return 2; o.cfl_max = std::stod(v); }
    else if (a == "--gmres-iter") { if (!next("--gmres-iter", v)) return 2; o.gmres_iter = std::stoi(v); }
    else if (a == "--gmres-tol") { if (!next("--gmres-tol", v)) return 2; o.gmres_tol = std::stod(v); }
    else if (a == "--sweeps") { if (!next("--sweeps", v)) return 2; o.sweeps = std::stoi(v); }
    else if (a == "--venkat-k") { if (!next("--venkat-k", v)) return 2; o.venkat_k = std::stod(v); }
    else if (a == "--kappa") { if (!next("--kappa", v)) return 2; o.muscl_kappa = std::stod(v); }
    else if (a == "--no-bnd-grad-extrap") { o.bnd_grad_extrap = false; }
    else if (a == "--trace") { o.trace = true; }
    else if (a == "--aoa") { if (!next("--aoa", v)) return 2; o.aoa_deg = std::stod(v); }
    else if (a == "--unsteady") { o.unsteady = true; }
    else if (a == "--scheme") { if (!next("--scheme", o.scheme)) return 2; }
    else if (a == "--dt") { if (!next("--dt", v)) return 2; o.dt_phys = std::stod(v); }
    else if (a == "--nt") { if (!next("--nt", v)) return 2; o.nt = std::stoi(v); }
    else if (a == "--inner-steps") { if (!next("--inner-steps", v)) return 2; o.inner_steps = std::stoi(v); }
    else if (a == "--inner-rel-tol") { if (!next("--inner-rel-tol", v)) return 2; o.inner_rel_tol = std::stod(v); }
    else if (a == "--inner-abs-tol") { if (!next("--inner-abs-tol", v)) return 2; o.inner_abs_tol = std::stod(v); }
    else if (a == "--stats-start") { if (!next("--stats-start", v)) return 2; o.stats_start = std::stoi(v); }
    else if (a == "--no-extrap") { o.extrapolate_init = false; }
    else if (a == "--history-csv") { if (!next("--history-csv", o.history_csv)) return 2; }
    else if (a == "--probe-csv") { if (!next("--probe-csv", o.probe_csv)) return 2; }
    else if (a == "--mean-vtu") { if (!next("--mean-vtu", o.mean_vtu)) return 2; }
    else if (a == "--vtu-prefix") { if (!next("--vtu-prefix", o.vtu_prefix)) return 2; }
    else if (a == "--vtu-every") { if (!next("--vtu-every", v)) return 2; o.vtu_every = std::stoi(v); }
    else if (a == "--load-restart") { if (!next("--load-restart", o.load_restart)) return 2; }
    else if (a == "--save-restart") { if (!next("--save-restart", o.save_restart)) return 2; }
    else if (a == "--restart-every") { if (!next("--restart-every", v)) return 2; o.restart_every = std::stoi(v); }
    else if (a == "--bc") {
      if (!next("--bc", v)) return 2;
      const auto pos = v.find(':');
      if (pos == std::string::npos) return 2;
      o.bc_overrides[v.substr(0, pos)] = v.substr(pos + 1);
    } else if (a == "--probe") {
      if (!next("--probe", v)) return 2;
      std::array<double, 3> pt{};
      char c1 = 0, c2 = 0;
      std::istringstream is(v);
      if (!(is >> pt[0] >> c1 >> pt[1] >> c2 >> pt[2])) return 2;
      o.probes.push_back(pt);
    } else {
      std::cerr << "unknown option: " << a << "\n";
      return 2;
    }
  }
  return 0;
}

}  // namespace

int run_cgns_rans_cli(int argc, char** argv) {
  Opts3d o;
  if (const int rc = parse_opts_3d(argc, argv, o); rc != 0) return rc;
  if (o.mesh_path.empty()) {
    std::cerr << "usage: cgns_rans_main --mesh file.cgns|.rmesh [--turb sa_neg|sa|sst|laminar]\n"
              << "  [--mach 0.2] [--re 3e6] [--lref 1.0] [--sref 1.5] [--lift-axis z|y]\n"
              << "  [--steps 120] [--tol 1e-9] [--cfl0 10] [--gmres-iter 60]\n"
              << "  [--init-solution in.rsol] [--save-solution out.rsol]\n"
              << "  [--wall-csv wall.csv] [--slice-csv slice.csv] [--vtu out.vtu] [--out out.json]\n";
    return 2;
  }

  const auto t_start = std::chrono::steady_clock::now();
  const IdealGas gas(1.4, 287.05, 0.72);
  const bool is_cgns = ends_with(o.mesh_path, ".cgns");
  const Mesh mesh = is_cgns ? CgnsMeshReader(o.mesh_path).build()
                            : NativeMeshReader(o.mesh_path).build();
  mesh.validate();

  const double a_inf = std::sqrt(gas.gamma() * gas.R() * o.t_inf);
  const double u_inf = o.mach * a_inf;
  const double mu_inf = sutherland_mu(o.t_inf);
  const double rho_inf = o.reynolds * mu_inf / (u_inf * o.l_ref);
  const double p_inf = rho_inf * gas.R() * o.t_inf;
  const double nu_inf = mu_inf / rho_inf;
  const double q_inf = 0.5 * rho_inf * u_inf * u_inf;
  const double aoa_rad = o.aoa_deg * (3.14159265358979323846 / 180.0);
  const double u_fs = u_inf * std::cos(aoa_rad);
  const double v_fs = u_inf * std::sin(aoa_rad);
  const FreestreamState fs{p_inf, o.t_inf, u_fs, v_fs, 0.0};

  auto resolve_kind = [&](const std::string& name) {
    auto it = o.bc_overrides.find(name);
    return (it != o.bc_overrides.end()) ? it->second : classify_patch_3d(name);
  };

  std::vector<std::string> wall_patches;
  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  std::vector<cuda::TurbPatchDesc> gpu_tbc0, gpu_tbc1;
  const bool is_sa = (o.turb_mode == "sa" || o.turb_mode == "sa_neg");
  const bool is_sst = (o.turb_mode == "sst");
  const double k_inf = 9.0e-9 * a_inf * a_inf;
  const double w_inf = 1.0e-6 * rho_inf * a_inf * a_inf / mu_inf;

  for (const BoundaryPatch& p : mesh.patches) {
    const std::string k = resolve_kind(p.name);
    cuda::BcKind bk = cuda::BcKind::SlipWall;
    if (k == "wall") {
      wall_patches.push_back(p.name);
      bk = cuda::BcKind::NoSlipAdiabatic;
      if (is_sa || is_sst) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::WallZero, 0.0});
      if (is_sst) gpu_tbc1.push_back({p.name, cuda::TurbBcKind::WallLogOmega, SstModel::kBeta1});
    } else if (k == "inflow_total") {
      bk = cuda::BcKind::InflowTotal;
      if (is_sa) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletRatio, o.sa_ratio});
      if (is_sst) {
        gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletFixed, k_inf});
        gpu_tbc1.push_back({p.name, cuda::TurbBcKind::InletFixed, std::log(w_inf)});
      }
    } else if (k == "inflow") {
      bk = cuda::BcKind::InflowRiemann;
      if (is_sa) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletRatio, o.sa_ratio});
      if (is_sst) {
        gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletFixed, k_inf});
        gpu_tbc1.push_back({p.name, cuda::TurbBcKind::InletFixed, std::log(w_inf)});
      }
    } else if (k == "outflow") {
      bk = cuda::BcKind::OutflowPressure;
    } else if (k == "farfield") {
      bk = cuda::BcKind::FarfieldRiemann;
      if (is_sa) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletRatio, o.sa_ratio});
      if (is_sst) {
        gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletFixed, k_inf});
        gpu_tbc1.push_back({p.name, cuda::TurbBcKind::InletFixed, std::log(w_inf)});
      }
    }
    gpu_bcs.push_back({p.name, bk, fs, p_inf, o.t_inf, 0.0, 0.0, 0.0});
  }

  WallDistance wd({.wall_patch_names = wall_patches, .n_candidate_faces = 12});
  const WallDistanceField& wf = wd.compute(mesh);
  if (!wall_patches.empty()) wf.check_all_defined("cgns_rans_main");

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  StateField states = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho_inf, u_fs, v_fs, 0.0, p_inf, o.t_inf, a_inf}));
  TurbField turb;
  if (is_sa) {
    turb.resize(nc, 1);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), o.sa_ratio * nu_inf);
  } else if (is_sst) {
    turb.resize(nc, 2);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), k_inf);
    std::fill(turb.scalar(1).begin(), turb.scalar(1).end(), std::log(w_inf));
  }

  if (!o.init_solution.empty()) {
    SavedSolution init_sol;
    std::vector<std::size_t> nearest;
    if (!load_solution_binary(o.init_solution, init_sol)) {
      std::cerr << "failed to load --init-solution: " << o.init_solution << "\n";
      return 2;
    }
    const bool exact = initialize_states_from_solution(mesh, init_sol, states, nearest);
    if (is_sa && init_sol.n_turb == 1) {
      auto dst0 = turb.scalar(0);
      for (std::size_t c = 0; c < nc; ++c) {
        const std::size_t src = nearest.empty() ? c : nearest[c];
        dst0[c] = init_sol.turb[src];
      }
    } else if (is_sst && init_sol.n_turb == 2) {
      auto dst0 = turb.scalar(0), dst1 = turb.scalar(1);
      for (std::size_t c = 0; c < nc; ++c) {
        const std::size_t src = nearest.empty() ? c : nearest[c];
        dst0[c] = std::max(SstModel::kMinK, init_sol.turb[2 * src]);
        dst1[c] = init_sol.turb[2 * src + 1];
      }
    }
    std::cerr << "cgns_rans_main: initialized from " << o.init_solution
              << " (" << init_sol.n_cells << " -> " << mesh.n_cells
              << ", mode=" << (exact ? "exact" : "kdtree") << ")\n";
  }

  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true,
                                                 wall_patches.empty() ? nullptr : &wf,
                                                 gpu_tbc0, gpu_tbc1);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.first_order = (o.recon_mode == "first");
  rcfg.limiter = (o.recon_mode == "muscl2_nolim") ? cuda::LimiterKind::None
                                                  : cuda::LimiterKind::Venkatakrishnan;
  rcfg.vk_k = o.venkat_k;
  rcfg.muscl_kappa = o.muscl_kappa;
  rcfg.vk_scale_invariant = true;
  rcfg.bnd_grad_extrap = o.bnd_grad_extrap;
  rcfg.flux = (o.flux_mode == "slau2") ? cuda::FluxKind::Slau2 : cuda::FluxKind::Slau;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
  cuda::CudaResidualEvaluator eval(dm, rcfg);

  std::unique_ptr<cuda::CudaTurbTransport> gturb;
  if (is_sa || is_sst) {
    cuda::TurbTransportConfig tcfg;
    tcfg.model = is_sa ? cuda::TurbModelKind::Sa : cuda::TurbModelKind::Sst;
    tcfg.sa_use_ft2 = o.sa_use_ft2;
    tcfg.sa_neg = (o.turb_mode == "sa_neg");
    tcfg.sst_use_log_omega = true;
    tcfg.gamma = gas.gamma();
    tcfg.R = gas.R();
    gturb = std::make_unique<cuda::CudaTurbTransport>(dm, tcfg);
  }

  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = o.sweeps;
  cuda::CudaLineSgsPreconditioner precond(dm, gas.gamma(), gas.R(), lcfg);
  cuda::CoupledNkConfig nk_cfg;
  nk_cfg.max_steps = o.max_steps;
  nk_cfg.residual_tol = o.tol;
  nk_cfg.cfl0 = o.cfl0;
  nk_cfg.cfl_max = o.cfl_max;
  nk_cfg.gmres_restart = o.gmres_iter;
  nk_cfg.gmres_max_iter = o.gmres_iter;
  nk_cfg.gmres_tol = o.gmres_tol;
  nk_cfg.precond_mode = (o.precond_mode == "fullblock")
                            ? cuda::CoupledPrecondKind::FullBlock
                            : (o.precond_mode == "coupled")
                                  ? cuda::CoupledPrecondKind::CoupledLineSgs
                                  : cuda::CoupledPrecondKind::Decoupled;
  nk_cfg.allow_negative_turb0 = (o.turb_mode == "sa_neg");
  nk_cfg.trace = o.trace;
  if (o.unsteady) {
    nk_cfg.max_steps = o.inner_steps;
    nk_cfg.residual_tol = o.inner_abs_tol;
    nk_cfg.inner_rel_tol = o.inner_rel_tol;
  }

  cuda::CudaCoupledNewtonKrylovSolver solver(eval, precond, gturb.get(), nk_cfg);
  if (o.unsteady) {
    UnsteadyDriverOpts uo;
    uo.scheme = (o.scheme == "bdf1") ? UnsteadyScheme::Bdf1 : UnsteadyScheme::Bdf2;
    uo.dt_phys = o.dt_phys;
    uo.nt = o.nt;
    uo.stats_start = o.stats_start;
    uo.extrapolate_init = o.extrapolate_init;
    uo.aoa_deg = o.aoa_deg;
    uo.lift_axis = o.lift_axis;
    uo.p_inf = p_inf;
    uo.q_inf = q_inf;
    uo.s_ref = o.s_ref;
    uo.mesh_path = o.mesh_path;
    uo.is_cgns = is_cgns;
    uo.turb_mode = o.turb_mode;
    uo.history_csv = o.history_csv;
    uo.probe_csv = o.probe_csv;
    uo.mean_vtu = o.mean_vtu;
    uo.vtu_prefix = o.vtu_prefix;
    uo.vtu_every = o.vtu_every;
    uo.load_restart = o.load_restart;
    uo.save_restart = o.save_restart;
    uo.restart_every = o.restart_every;
    uo.out_json = o.out_json;
    uo.save_solution = o.save_solution;
    uo.probes = o.probes;
    return run_gpu_unsteady(mesh, gas, wf, wall_patches, solver, states, turb, uo);
  }
  const cuda::CoupledNkReport rep =
      solver.solve(states, (is_sa || is_sst) ? &turb : nullptr);

  // Compute molecular & eddy viscosity on host for forces, probes, VTU
  std::vector<double> mu_mol(nc, 0.0), mu_t(nc, 0.0);
  double mut_ratio_max = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const Primitive q = gas.to_primitive(states[c], static_cast<long long>(c));
    mu_mol[c] = sutherland_mu(q.T);
    if (is_sa) {
      const double nu = mu_mol[c] / q.rho;
      const double nh = turb.scalar(0)[c];
      if (nh > 0.0) {
        const double chi = nh / std::max(nu, 1e-30);
        const double chi3 = chi * chi * chi;
        const double fv1 = chi3 / (chi3 + 7.1 * 7.1 * 7.1);
        mu_t[c] = q.rho * nh * fv1;
      }
    }
    if (mu_mol[c] > 0.0) mut_ratio_max = std::max(mut_ratio_max, mu_t[c] / mu_mol[c]);
  }

  const ForceSummary fs_out = evaluate_wall_forces(
      mesh, gas, states, std::span<const double>(mu_mol), wf, wall_patches,
      p_inf, q_inf, o.s_ref, o.lift_axis);

  const double wall_s =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();

  std::cout << std::setprecision(7)
            << "cgns_rans_main: mesh=" << o.mesh_path << " cells=" << mesh.n_cells
            << " turb=" << o.turb_mode << " steps=" << rep.steps
            << " gmres_mv=" << rep.total_matvecs
            << " res=" << rep.initial_residual << "->" << rep.final_residual
            << " ratio=" << (rep.final_residual / std::max(rep.initial_residual, 1e-30))
            << " conv=" << (rep.converged ? 1 : 0)
            << " CL=" << fs_out.cl << " CD=" << fs_out.cd
            << " CDp=" << fs_out.cd_p << " CDv=" << fs_out.cd_v
            << " y+_avg=" << fs_out.yplus_avg << " mut/mu_max=" << mut_ratio_max
            << " gpu_ms=" << rep.total_ms << " wall_s=" << wall_s << "\n";

  if (!o.probes.empty()) {
    SpatialIndex3D tree;
    tree.build(mesh.cell_centroid, nc);
    for (const auto& pt : o.probes) {
      const auto nn = tree.nearest(pt.data());
      const std::size_t ci = nn.second;
      const Primitive q = gas.to_primitive(states[ci], static_cast<long long>(ci));
      const double ratio = (mu_mol[ci] > 0.0) ? (mu_t[ci] / mu_mol[ci]) : 0.0;
      const double mach_c = std::sqrt(q.u * q.u + q.v * q.v + q.w * q.w) / q.a;
      std::cout << "  probe(" << pt[0] << "," << pt[1] << "," << pt[2] << ") -> cell=" << ci
                << " dist=" << std::sqrt(nn.first)
                << " cell_xyz=(" << mesh.cell_centroid[3 * ci] << ","
                << mesh.cell_centroid[3 * ci + 1] << "," << mesh.cell_centroid[3 * ci + 2] << ")"
                << " mut/mu=" << ratio << " Mach=" << mach_c
                << " Cp=" << (q.p - p_inf) / q_inf << "\n";
    }
  }

  if (!o.wall_csv.empty()) {
    std::ofstream os(o.wall_csv);
    os << std::setprecision(10) << "x,y,z,cp,cf_x,cf_y,cf_z,cf_mag,y_plus\n";
    for (const auto& r : fs_out.faces) {
      os << r.x << ',' << r.y << ',' << r.z << ',' << r.cp << ','
         << r.cf_x << ',' << r.cf_y << ',' << r.cf_z << ',' << r.cf_mag << ',' << r.y_plus << '\n';
    }
  }

  if (!o.slice_csv.empty()) {
    std::ofstream os(o.slice_csv);
    os << std::setprecision(10) << "x,y,z,rho,u,v,w,p,T,mach,cp,mu_t_ratio,wall_dist\n";
    for (std::size_t c = 0; c < nc; ++c) {
      const double cy = mesh.cell_centroid[3 * c + 1];
      if (std::fabs(cy - o.slice_y) > o.slice_tol) continue;
      const Primitive q = gas.to_primitive(states[c], static_cast<long long>(c));
      const double mach_c = std::sqrt(q.u * q.u + q.v * q.v + q.w * q.w) / q.a;
      const double ratio = (mu_mol[c] > 0.0) ? (mu_t[c] / mu_mol[c]) : 0.0;
      os << mesh.cell_centroid[3 * c] << ',' << cy << ',' << mesh.cell_centroid[3 * c + 2] << ','
         << q.rho << ',' << q.u << ',' << q.v << ',' << q.w << ',' << q.p << ',' << q.T << ','
         << mach_c << ',' << (q.p - p_inf) / q_inf << ',' << ratio << ','
         << (wf.distance.size() == nc ? wf.distance[c] : 0.0) << '\n';
    }
  }

  if (!o.out_vtu.empty()) {
    const VtuFieldInputs vin{.mesh = &mesh,
                             .gas = &gas,
                             .states = &states,
                             .turb = turb.n_scalars() > 0 ? &turb : nullptr,
                             .wall = wall_patches.empty() ? nullptr : &wf,
                             .mu_mol = mu_mol,
                             .mu_t = mu_t,
                             .p_inf = p_inf,
                             .q_inf = q_inf};
    if (is_cgns) write_cgns_vtu(o.mesh_path, o.out_vtu, vin);
    else write_centroid_vtu(o.out_vtu, vin);
  }

  if (!o.out_json.empty()) {
    std::ofstream os(o.out_json);
    os << std::setprecision(12)
       << "{\"mesh\":\"" << o.mesh_path << "\",\"cells\":" << mesh.n_cells
       << ",\"turb\":\"" << o.turb_mode << "\",\"steps\":" << rep.steps
       << ",\"gmres_matvecs\":" << rep.total_matvecs
       << ",\"converged\":" << (rep.converged ? "true" : "false")
       << ",\"aborted\":" << (rep.aborted ? "true" : "false")
       << ",\"initial_res\":" << rep.initial_residual << ",\"final_res\":" << rep.final_residual
       << ",\"CL\":" << fs_out.cl << ",\"CD\":" << fs_out.cd
       << ",\"CDp\":" << fs_out.cd_p << ",\"CDv\":" << fs_out.cd_v
       << ",\"CY\":" << fs_out.cy << ",\"CZ\":" << fs_out.cz
       << ",\"yplus_min\":" << fs_out.yplus_min << ",\"yplus_avg\":" << fs_out.yplus_avg
       << ",\"yplus_max\":" << fs_out.yplus_max
       << ",\"mut_ratio_max\":" << mut_ratio_max
       << ",\"gpu_ms\":" << rep.total_ms << ",\"wall_s\":" << wall_s << "}\n";
  }

  if (!o.save_solution.empty()) {
    if (!save_solution_binary(o.save_solution, mesh, states, turb)) {
      std::cerr << "failed to save --save-solution: " << o.save_solution << "\n";
      return 1;
    }
  }
  return rep.aborted ? 1 : 0;
}

}  // namespace rans::app
