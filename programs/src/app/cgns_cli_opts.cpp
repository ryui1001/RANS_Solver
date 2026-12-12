// ============================================================================
// ① 役割 (Role):
//    cgns_rans_main 用のコマンドライン引数パーサ実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::parse_opts_3d(int argc, char** argv, Opts3d& o)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/roadmap.md §S7
// ============================================================================
#include "rans/app/cgns_cli_opts.hpp"

#include <iostream>
#include <sstream>

namespace rans::app {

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
    else if (a == "--wall-function") { o.wall_function = true; }
    else if (a == "--aoa" || a == "--inlet-angle") {
      if (!next(a.c_str(), v)) return 2;
      o.aoa_deg = std::stod(v);
    } else if (a == "--pt-in") { if (!next("--pt-in", v)) return 2; o.pt_in = std::stod(v); }
    else if (a == "--tt-in") { if (!next("--tt-in", v)) return 2; o.tt_in = std::stod(v); }
    else if (a == "--p-out") { if (!next("--p-out", v)) return 2; o.p_out = std::stod(v); }
    else if (a == "--tu") { if (!next("--tu", v)) return 2; o.tu_in = std::stod(v); }
    else if (a == "--mut-ratio") { if (!next("--mut-ratio", v)) return 2; o.mut_ratio = std::stod(v); }
    else if (a == "--twall") { if (!next("--twall", v)) return 2; o.wall_temp = std::stod(v); }
    else if (a == "--periodic") {
      if (!next("--periodic", v)) return 2;
      const auto c1 = v.find(':');
      const auto c2 = (c1 == std::string::npos) ? std::string::npos : v.find(':', c1 + 1);
      if (c1 == std::string::npos || c2 == std::string::npos) {
        std::cerr << "bad --periodic (want patchA:patchB:dx,dy,dz): " << v << "\n";
        return 2;
      }
      PeriodicSpec ps;
      ps.patch_a = v.substr(0, c1);
      ps.patch_b = v.substr(c1 + 1, c2 - c1 - 1);
      std::istringstream ss(v.substr(c2 + 1));
      char comma = 0;
      if (!(ss >> ps.translation[0] >> comma >> ps.translation[1] >> comma >> ps.translation[2])) {
        std::cerr << "bad --periodic translation vector: " << v << "\n";
        return 2;
      }
      o.periodics.push_back(ps);
    } else if (a == "--periodic-rot") {
      // Format: patchA:patchB:ox,oy,oz:ax,ay,az:angle_deg
      if (!next("--periodic-rot", v)) return 2;
      const auto c1 = v.find(':');
      const auto c2 = (c1 == std::string::npos) ? std::string::npos : v.find(':', c1 + 1);
      const auto c3 = (c2 == std::string::npos) ? std::string::npos : v.find(':', c2 + 1);
      const auto c4 = (c3 == std::string::npos) ? std::string::npos : v.find(':', c3 + 1);
      if (c1 == std::string::npos || c2 == std::string::npos || c3 == std::string::npos ||
          c4 == std::string::npos) {
        std::cerr << "bad --periodic-rot (want patchA:patchB:ox,oy,oz:ax,ay,az:deg): " << v
                  << "\n";
        return 2;
      }
      PeriodicRotSpec pr;
      pr.patch_a = v.substr(0, c1);
      pr.patch_b = v.substr(c1 + 1, c2 - c1 - 1);
      char cm = 0;
      std::istringstream so(v.substr(c2 + 1, c3 - c2 - 1));
      std::istringstream sa(v.substr(c3 + 1, c4 - c3 - 1));
      if (!(so >> pr.origin[0] >> cm >> pr.origin[1] >> cm >> pr.origin[2]) ||
          !(sa >> pr.axis[0] >> cm >> pr.axis[1] >> cm >> pr.axis[2])) {
        std::cerr << "bad --periodic-rot vectors: " << v << "\n";
        return 2;
      }
      pr.angle_deg = std::stod(v.substr(c4 + 1));
      o.periodic_rots.push_back(pr);
    } else if (a == "--stationary-wall") {
      if (!next("--stationary-wall", v)) return 2;
      o.stationary_walls.push_back(v);
    } else if (a == "--mrf-omega" || a == "--mrf-origin") {
      if (!next(a.c_str(), v)) return 2;
      std::array<double, 3> vec{0.0, 0.0, 0.0};
      std::istringstream ss(v);
      char c1 = 0, c2 = 0;
      if (!(ss >> vec[0] >> c1 >> vec[1] >> c2 >> vec[2])) {
        std::cerr << "bad " << a << " (want x,y,z): " << v << "\n";
        return 2;
      }
      if (a == "--mrf-omega") o.mrf_omega = vec;
      else o.mrf_origin = vec;
    } else if (a == "--unsteady") { o.unsteady = true; }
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
      const auto pos = v.find('=');
      if (pos == std::string::npos) {
        std::cerr << "bad --bc (want patch=kind): " << v << "\n";
        return 2;
      }
      o.bc_overrides[v.substr(0, pos)] = v.substr(pos + 1);
    } else if (a == "--probe") {
      if (!next("--probe", v)) return 2;
      std::array<double, 3> pt{0.0, 0.0, 0.0};
      std::istringstream ss(v);
      char c1 = 0, c2 = 0;
      if (!(ss >> pt[0] >> c1 >> pt[1] >> c2 >> pt[2])) {
        std::cerr << "bad --probe (want x,y,z): " << v << "\n";
        return 2;
      }
      o.probes.push_back(pt);
    } else {
      std::cerr << "unknown option: " << a << "\n";
      return 2;
    }
  }
  if (o.mesh_path.empty()) {
    std::cerr << "usage: cgns_rans_main --mesh <file.cgns|.rmesh> [options]\n";
    return 2;
  }
  return 0;
}

}  // namespace rans::app
