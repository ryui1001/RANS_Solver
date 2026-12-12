// ============================================================================
// ① 役割 (Role):
//    3D CGNS / .rmesh 格子に対する GPU (CUDA 連成 JFNK) RANS / URANS 解析ドライバ。
//    外部空力（FUN3D/TMR パッチ判定）およびターボ機械翼列（全圧・全温入口、静圧出口、
//    並進周期境界 --periodic、質量・全エンタルピ収支検証）を一貫実行する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_cgns_rans_cli(int argc, char** argv)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/cuda_backend_design.md §6, docs/roadmap.md §S7
// ============================================================================
#include "rans/app/cgns_rans_driver.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/app/cgns_cli_opts.hpp"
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
#include "rans/mesh/periodic_pairing.hpp"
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
  if (n.rfind("4000_", 0) == 0 || n == "viscous_solid" || n == "wall" || n == "plate" ||
      n == "blade" || n == "blade_wall" || n == "hub" || n == "shroud") {
    return "wall";
  }
  if (n.rfind("7011_", 0) == 0 || n == "subsonic_inflow_pt" || n == "inlet" ||
      n == "inflow_total") {
    return "inflow_total";
  }
  if (n == "inflow") return "inflow";
  if (n.rfind("5051_", 0) == 0 || n == "back_pressure" || n == "outflow" || n == "outlet") {
    return "outflow";
  }
  if (n.rfind("5000_", 0) == 0 || n == "farfield_riem" || n == "farfield") return "farfield";
  if (n.rfind("periodic", 0) == 0) return "periodic";
  return "slip";
}

struct CascadeBalance {
  bool valid = false;
  double mdot_in = 0.0;
  double mdot_out = 0.0;
  double mdot_rel_err = 0.0;
  double ht_in = 0.0;
  double ht_out = 0.0;
  double ht_rel_err = 0.0;
  double pt_in_avg = 0.0;
  double pt_out_avg = 0.0;
  double p_out_avg = 0.0;
  double alpha_out_deg = 0.0;
  double omega_loss = 0.0;
};

CascadeBalance evaluate_cascade_balance(const Mesh& mesh, const IdealGas& gas,
                                        const StateField& states,
                                        const std::vector<std::string>& inlet_patches,
                                        const std::vector<std::string>& outlet_patches) {
  CascadeBalance cb;
  if (inlet_patches.empty() || outlet_patches.empty()) return cb;
  const double gam = gas.gamma();
  const double cp = gas.cp();
  auto integrate_patch_group = [&](const std::vector<std::string>& names, double& mdot,
                                   double& ht_flux, double& pt_flux, double& p_area,
                                   double& area_sum, double& ux_flux, double& uy_flux) {
    for (const std::string& pname : names) {
      const BoundaryPatch* p = mesh.find_patch(pname);
      if (!p) continue;
      for (long long fi : p->face_ids) {
        const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
        const Primitive q = gas.to_primitive(states[static_cast<std::size_t>(f.owner)], f.owner);
        const double un = q.u * f.normal[0] + q.v * f.normal[1] + q.w * f.normal[2];
        const double dm = q.rho * un * f.area;
        const double q2 = q.u * q.u + q.v * q.v + q.w * q.w;
        const double M2 = q2 / (q.a * q.a);
        const double fac = 1.0 + 0.5 * (gam - 1.0) * M2;
        const double pt = q.p * std::pow(fac, gam / (gam - 1.0));
        const double ht = cp * q.T + 0.5 * q2;
        mdot += dm;
        ht_flux += dm * ht;
        pt_flux += dm * pt;
        p_area += q.p * f.area;
        area_sum += f.area;
        ux_flux += dm * q.u;
        uy_flux += dm * q.v;
      }
    }
  };
  double m_in = 0.0, ht_in_f = 0.0, pt_in_f = 0.0, p_in_a = 0.0, a_in = 0.0, uxi = 0.0, uyi = 0.0;
  double m_out = 0.0, ht_out_f = 0.0, pt_out_f = 0.0, p_out_a = 0.0, a_out = 0.0, uxo = 0.0, uyo = 0.0;
  integrate_patch_group(inlet_patches, m_in, ht_in_f, pt_in_f, p_in_a, a_in, uxi, uyi);
  integrate_patch_group(outlet_patches, m_out, ht_out_f, pt_out_f, p_out_a, a_out, uxo, uyo);
  // Outward normal at inlet gives m_in < 0, at outlet gives m_out > 0
  cb.mdot_in = -m_in;
  cb.mdot_out = m_out;
  if (std::fabs(cb.mdot_in) > 1e-30 && std::fabs(cb.mdot_out) > 1e-30 && a_out > 0.0) {
    cb.valid = true;
    cb.mdot_rel_err = std::fabs(cb.mdot_out - cb.mdot_in) / std::fabs(cb.mdot_in);
    cb.ht_in = ht_in_f / m_in;
    cb.ht_out = ht_out_f / m_out;
    cb.ht_rel_err = std::fabs(cb.ht_out - cb.ht_in) / std::max(std::fabs(cb.ht_in), 1e-30);
    cb.pt_in_avg = pt_in_f / m_in;
    cb.pt_out_avg = pt_out_f / m_out;
    cb.p_out_avg = p_out_a / a_out;
    cb.alpha_out_deg = std::atan2(uyo / m_out, uxo / m_out) * (180.0 / 3.14159265358979323846);
    const double denom = std::max(cb.pt_in_avg - cb.p_out_avg, 1e-30);
    cb.omega_loss = (cb.pt_in_avg - cb.pt_out_avg) / denom;
  }
  return cb;
}

}  // namespace

int run_cgns_rans_cli(int argc, char** argv) {
  Opts3d o;
  if (const int rc = parse_opts_3d(argc, argv, o); rc != 0) return rc;
  if (o.mesh_path.empty()) {
    std::cerr << "usage: cgns_rans_main --mesh file.cgns|.rmesh [--turb sa_neg|sa|sst|laminar]\n"
              << "  [--mach 0.2] [--re 3e6] [--pt-in Pa --tt-in K --p-out Pa --inlet-angle deg]\n"
              << "  [--tu 0.01 --mut-ratio 10 --twall K --periodic pA:pB:dx,dy,dz]\n"
              << "  [--steps 120] [--tol 1e-9] [--cfl0 10] [--gmres-iter 60]\n"
              << "  [--init-solution in.rsol] [--save-solution out.rsol]\n"
              << "  [--wall-csv wall.csv] [--slice-csv slice.csv] [--vtu out.vtu] [--out out.json]\n";
    return 2;
  }

  const auto t_start = std::chrono::steady_clock::now();
  const IdealGas gas(1.4, 287.05, 0.72);
  const bool is_cgns = ends_with(o.mesh_path, ".cgns");
  Mesh mesh = is_cgns ? CgnsMeshReader(o.mesh_path).build()
                      : NativeMeshReader(o.mesh_path).build();
  for (const PeriodicSpec& ps : o.periodics) {
    const PeriodicPairingStats st = attach_periodic_translation(
        mesh, ps.patch_a, ps.patch_b, ps.translation);
    std::cerr << "cgns_rans_main: periodic " << ps.patch_a << " <-> " << ps.patch_b
              << " pairs=" << st.n_pairs << " max_centroid_err=" << st.max_centroid_err
              << " max_area_err=" << st.max_rel_area_err << " min_ndot=" << st.min_normal_dot << "\n";
  }
  for (const PeriodicRotSpec& pr : o.periodic_rots) {
    const double rad = pr.angle_deg * (3.14159265358979323846 / 180.0);
    const PeriodicPairingStats st = attach_periodic_rotation(
        mesh, pr.patch_a, pr.patch_b, pr.origin, pr.axis, rad);
    std::cerr << "cgns_rans_main: periodic-rot " << pr.patch_a << " <-> " << pr.patch_b
              << " deg=" << pr.angle_deg << " pairs=" << st.n_pairs
              << " max_centroid_err=" << st.max_centroid_err
              << " max_area_err=" << st.max_rel_area_err << " min_ndot=" << st.min_normal_dot
              << "\n";
  }
  mesh.validate();

  double t_inf = o.t_inf;
  double p_inf = 0.0;
  double a_inf = 0.0;
  double u_inf = 0.0;
  double rho_inf = 0.0;
  double mu_inf = 0.0;
  if (o.pt_in > 0.0 && o.tt_in > 0.0) {
    // Direct turbomachinery total-pressure / total-temperature inlet specification
    const double gam = gas.gamma();
    const double fac = 1.0 + 0.5 * (gam - 1.0) * o.mach * o.mach;
    t_inf = o.tt_in / fac;
    p_inf = o.pt_in / std::pow(fac, gam / (gam - 1.0));
    a_inf = std::sqrt(gam * gas.R() * t_inf);
    u_inf = o.mach * a_inf;
    rho_inf = p_inf / (gas.R() * t_inf);
    mu_inf = sutherland_mu(t_inf);
  } else {
    a_inf = std::sqrt(gas.gamma() * gas.R() * t_inf);
    u_inf = o.mach * a_inf;
    mu_inf = sutherland_mu(t_inf);
    rho_inf = o.reynolds * mu_inf / (u_inf * o.l_ref);
    p_inf = rho_inf * gas.R() * t_inf;
  }
  const double p_back = (o.p_out > 0.0) ? o.p_out : p_inf;
  const double nu_inf = mu_inf / rho_inf;
  const double q_inf = 0.5 * rho_inf * u_inf * u_inf;
  const double aoa_rad = o.aoa_deg * (3.14159265358979323846 / 180.0);
  const double u_fs = u_inf * std::cos(aoa_rad);
  const double v_fs = u_inf * std::sin(aoa_rad);
  const FreestreamState fs{p_inf, t_inf, u_fs, v_fs, 0.0};

  auto resolve_kind = [&](const std::string& name) {
    auto it = o.bc_overrides.find(name);
    return (it != o.bc_overrides.end()) ? it->second : classify_patch_3d(name);
  };

  std::vector<std::string> wall_patches, inlet_patches, outlet_patches;
  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  std::vector<cuda::TurbPatchDesc> gpu_tbc0, gpu_tbc1;
  const bool is_sa = (o.turb_mode == "sa" || o.turb_mode == "sa_neg");
  const bool is_sst = (o.turb_mode == "sst");
  double k_inf = 9.0e-9 * a_inf * a_inf;
  double w_inf = 1.0e-6 * rho_inf * a_inf * a_inf / mu_inf;
  if (o.tu_in > 0.0) {
    k_inf = std::max(SstModel::kMinK, 1.5 * (o.tu_in * u_inf) * (o.tu_in * u_inf));
    w_inf = rho_inf * k_inf / std::max(o.mut_ratio * mu_inf, 1e-30);
  }

  for (const BoundaryPatch& p : mesh.patches) {
    const std::string k = resolve_kind(p.name);
    if (k == "periodic") continue;
    cuda::BcKind bk = cuda::BcKind::SlipWall;
    double wall_T = t_inf;
    if (k == "wall") {
      wall_patches.push_back(p.name);
      if (o.wall_temp > 0.0) {
        bk = cuda::BcKind::NoSlipIsothermal;
        wall_T = o.wall_temp;
      } else {
        bk = cuda::BcKind::NoSlipAdiabatic;
      }
      if (is_sa || is_sst) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::WallZero, 0.0});
      if (is_sst) gpu_tbc1.push_back({p.name, cuda::TurbBcKind::WallLogOmega, SstModel::kBeta1});
    } else if (k == "inflow_total") {
      inlet_patches.push_back(p.name);
      bk = cuda::BcKind::InflowTotal;
      if (is_sa) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletRatio, o.sa_ratio});
      if (is_sst) {
        gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletFixed, k_inf});
        gpu_tbc1.push_back({p.name, cuda::TurbBcKind::InletFixed, std::log(w_inf)});
      }
    } else if (k == "inflow") {
      inlet_patches.push_back(p.name);
      bk = cuda::BcKind::InflowRiemann;
      if (is_sa) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletRatio, o.sa_ratio});
      if (is_sst) {
        gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletFixed, k_inf});
        gpu_tbc1.push_back({p.name, cuda::TurbBcKind::InletFixed, std::log(w_inf)});
      }
    } else if (k == "outflow") {
      outlet_patches.push_back(p.name);
      bk = cuda::BcKind::OutflowPressure;
    } else if (k == "farfield") {
      bk = cuda::BcKind::FarfieldRiemann;
      if (is_sa) gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletRatio, o.sa_ratio});
      if (is_sst) {
        gpu_tbc0.push_back({p.name, cuda::TurbBcKind::InletFixed, k_inf});
        gpu_tbc1.push_back({p.name, cuda::TurbBcKind::InletFixed, std::log(w_inf)});
      }
    }
    cuda::BoundaryPatchDesc bdesc{p.name, bk, fs, p_back, wall_T, 0.0, 0.0, 0.0};
    if (std::find(o.stationary_walls.begin(), o.stationary_walls.end(), p.name) !=
        o.stationary_walls.end()) {
      bdesc.stationary_in_inertial = true;
    }
    gpu_bcs.push_back(bdesc);
  }

  WallDistance wd({.wall_patch_names = wall_patches, .n_candidate_faces = 12});
  const WallDistanceField& wf = wd.compute(mesh);
  if (!wall_patches.empty()) wf.check_all_defined("cgns_rans_main");

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  StateField states = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho_inf, u_fs, v_fs, 0.0, p_inf, t_inf, a_inf}));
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
  rcfg.mrf = RotatingFrame{o.mrf_omega, o.mrf_origin};
  rcfg.mrf.validate();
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
    tcfg.mrf = rcfg.mrf;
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
        mu_t[c] = q.rho * nh * (chi3 / (chi3 + 7.1 * 7.1 * 7.1));
      }
    } else if (is_sst) {
      const double k_val = std::max(SstModel::kMinK, turb.scalar(0)[c]);
      const double om_val = std::exp(std::clamp(turb.scalar(1)[c], -30.0, 40.0));
      mu_t[c] = q.rho * k_val / std::max(om_val, 1e-30);
    }
    if (mu_mol[c] > 0.0) mut_ratio_max = std::max(mut_ratio_max, mu_t[c] / mu_mol[c]);
  }

  const ForceSummary fs_out = evaluate_wall_forces(
      mesh, gas, states, std::span<const double>(mu_mol), wf, wall_patches,
      p_inf, q_inf, o.s_ref, o.lift_axis);
  const CascadeBalance cb = evaluate_cascade_balance(mesh, gas, states, inlet_patches, outlet_patches);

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
            << " y+_avg=" << fs_out.yplus_avg << " mut/mu_max=" << mut_ratio_max
            << " gpu_ms=" << rep.total_ms << " wall_s=" << wall_s << "\n";
  if (cb.valid) {
    std::cout << std::setprecision(7)
              << "  cascade_balance: mdot_in=" << cb.mdot_in << " mdot_out=" << cb.mdot_out
              << " mdot_rel_err=" << cb.mdot_rel_err << " ht_rel_err=" << cb.ht_rel_err
              << " pt_in=" << cb.pt_in_avg << " pt_out=" << cb.pt_out_avg
              << " omega=" << cb.omega_loss << " alpha_out_deg=" << cb.alpha_out_deg << "\n";
  }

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
    const VtuFieldInputs vin{.mesh = &mesh, .gas = &gas, .states = &states,
                             .turb = turb.n_scalars() > 0 ? &turb : nullptr,
                             .wall = wall_patches.empty() ? nullptr : &wf,
                             .mu_mol = mu_mol, .mu_t = mu_t, .p_inf = p_inf, .q_inf = q_inf};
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
       << ",\"p_inf\":" << p_inf << ",\"q_inf\":" << q_inf;
    if (cb.valid) {
      os << ",\"mdot_in\":" << cb.mdot_in << ",\"mdot_out\":" << cb.mdot_out
         << ",\"mdot_rel_err\":" << cb.mdot_rel_err << ",\"ht_rel_err\":" << cb.ht_rel_err
         << ",\"pt_in_avg\":" << cb.pt_in_avg << ",\"pt_out_avg\":" << cb.pt_out_avg
         << ",\"p_out_avg\":" << cb.p_out_avg << ",\"omega_loss\":" << cb.omega_loss
         << ",\"alpha_out_deg\":" << cb.alpha_out_deg;
    }
    os << ",\"gpu_ms\":" << rep.total_ms << ",\"wall_s\":" << wall_s << "}\n";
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
