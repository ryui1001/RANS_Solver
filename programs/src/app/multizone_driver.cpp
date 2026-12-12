// ============================================================================
// ① 役割 (Role):
//    汎用 N 領域ターボ機械連成 GPU ソルバドライバ実装。
//    1次精度ウォームアップ -> 2次精度 MUSCL 切替、Mixing-Plane 界面更新、
//    収束診断 JSON・スパンバンド CSV・壁面表面 CSV・3D VTU を出力する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - run_multizone_gpu(cfg) -> int
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9C)
// ============================================================================
#include "rans/app/multizone_driver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/rotating_frame.hpp"
#include "rans/core/state.hpp"
#include "rans/coupling/mixing_plane.hpp"
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/io/vtk_writer.hpp"
#include "rans/mesh/native_mesh_reader.hpp"
#include "rans/mesh/periodic_pairing.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::app {
namespace {

constexpr double kPi = 3.14159265358979323846;

double sutherland_mu(double T) {
  return 1.716e-5 * std::pow(T / 273.15, 1.5) * (273.15 + 110.4) / (T + 110.4);
}

FreestreamState make_inflow_total_fs(const InflowTotalSpec& sp, const IdealGas& gas) {
  const double Mref = 0.25;
  const double gam = gas.gamma();
  const double fac = 1.0 + 0.5 * (gam - 1.0) * Mref * Mref;
  const double T_s = sp.Tt / fac;
  const double p_s = sp.pt / std::pow(fac, gam / (gam - 1.0));
  const double q_s = Mref * std::sqrt(gam * gas.R() * T_s);
  const double dnorm =
      std::sqrt(sp.dir[0] * sp.dir[0] + sp.dir[1] * sp.dir[1] + sp.dir[2] * sp.dir[2]);
  const double inv = (dnorm > 1e-12) ? (1.0 / dnorm) : 1.0;
  return FreestreamState{p_s, T_s, q_s * sp.dir[0] * inv, q_s * sp.dir[1] * inv,
                         q_s * sp.dir[2] * inv};
}

cuda::FluxKind parse_flux(const std::string& name) {
  if (name == "slau2") return cuda::FluxKind::Slau2;
  if (name == "slau") return cuda::FluxKind::Slau;
  throw std::runtime_error("Unknown GPU flux: " + name);
}

cuda::LimiterKind parse_limiter(const std::string& name) {
  if (name == "none") return cuda::LimiterKind::None;
  if (name == "venkatakrishnan" || name == "vk") return cuda::LimiterKind::Venkatakrishnan;
  throw std::runtime_error("Unknown GPU limiter: " + name);
}

struct ZoneRuntime {
  ZoneConfig cfg;
  Mesh mesh;
  WallDistanceField wall_dist;
  StateField states;
  TurbField turb;
  bool has_turb = false;
  cuda::DeviceMesh dmesh;
  cuda::ResidualConfig rcfg;
  cuda::TurbTransportConfig tcfg;
  std::unique_ptr<cuda::CudaResidualEvaluator> eval;
  std::unique_ptr<cuda::CudaTurbTransport> gturb;
  std::unique_ptr<cuda::CudaLineSgsPreconditioner> precond;
  std::unique_ptr<cuda::CudaCoupledNewtonKrylovSolver> solver;
  double last_res = 0.0;
  double last_cfl = 0.0;
  int total_steps = 0;
};

struct InterfaceRuntime {
  InterfaceConfig cfg;
  int up_idx = -1;
  int dn_idx = -1;
  cuda::BoundaryPatchSlice up_slice{};
  cuda::BoundaryPatchSlice dn_slice{};
  std::vector<double> p_dn, T_dn, u_dn, v_dn, w_dn, t0_dn, t1_dn;
  std::vector<double> p_back_up;
  std::vector<MixedOutBand> last_up_bands;
  std::vector<MixedOutBand> last_dn_bands;
  MixingPlaneMetrics last_metrics{};
};

void build_zone_solvers(ZoneRuntime& zr, const MultiZoneConfig& gcfg, const IdealGas& gas,
                        bool first_order, double cfl0) {
  zr.rcfg.first_order = first_order;
  zr.eval = std::make_unique<cuda::CudaResidualEvaluator>(zr.dmesh, zr.rcfg);
  if (zr.has_turb) {
    zr.gturb = std::make_unique<cuda::CudaTurbTransport>(zr.dmesh, zr.tcfg);
  }
  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = 2;
  zr.precond = std::make_unique<cuda::CudaLineSgsPreconditioner>(
      zr.dmesh, gas.gamma(), gas.R(), lcfg);

  cuda::CoupledNkConfig nk;
  nk.precond_mode = cuda::CoupledPrecondKind::CoupledLineSgs;
  nk.max_steps = gcfg.steps_per_outer;
  nk.residual_tol = gcfg.residual_tol;
  nk.cfl0 = cfl0;
  nk.cfl_max = gcfg.cfl_max;
  nk.cfl_min = 0.1;
  nk.cfl_growth = 1.5;
  nk.cfl_shrink = 0.5;
  nk.gmres_restart = gcfg.gmres_restart;
  nk.gmres_max_iter = gcfg.gmres_max_iter;
  nk.gmres_tol = gcfg.gmres_tol;
  nk.allow_negative_turb0 = (gcfg.turb_model == "sa-neg");
  nk.allow_negative_turb1 = true;
  zr.solver = std::make_unique<cuda::CudaCoupledNewtonKrylovSolver>(
      *zr.eval, *zr.precond, zr.gturb.get(), nk);
}

void write_bands_csv(const std::string& path, const std::vector<MixedOutBand>& bands) {
  std::ofstream ofs(path);
  ofs << std::setprecision(10);
  ofs << "r,area,mdot,rho,p,T,u_axial,u_radial,u_theta,pt,Tt,turb0,turb1,used_mixed_out\n";
  for (const auto& b : bands) {
    ofs << b.r << "," << b.area << "," << b.mdot << "," << b.rho << "," << b.p << "," << b.T
        << "," << b.u_axial << "," << b.u_radial << "," << b.u_theta << "," << b.pt << ","
        << b.Tt << "," << b.turb0 << "," << b.turb1 << "," << (b.used_mixed_out ? 1 : 0) << "\n";
  }
}

void write_surface_csv(const std::string& path, const Mesh& mesh, const IdealGas& gas,
                       const StateField& states, const std::vector<std::string>& patches) {
  std::ofstream ofs(path);
  ofs << std::setprecision(10);
  ofs << "patch,x,y,z,area,p,T,rho,u,v,w\n";
  for (const std::string& pname : patches) {
    const BoundaryPatch* p = mesh.find_patch(pname);
    if (!p) continue;
    for (long long fi : p->face_ids) {
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      const Primitive q = gas.to_primitive(states[static_cast<std::size_t>(f.owner)], f.owner);
      ofs << pname << "," << f.centroid[0] << "," << f.centroid[1] << "," << f.centroid[2] << ","
          << f.area << "," << q.p << "," << q.T << "," << q.rho << "," << q.u << "," << q.v << ","
          << q.w << "\n";
    }
  }
}

}  // namespace

int run_multizone_gpu(const MultiZoneConfig& cfg) {
  const auto t_start = std::chrono::steady_clock::now();
  std::filesystem::create_directories(cfg.out_dir);

  const IdealGas gas(cfg.gamma, cfg.R, cfg.Pr);
  const bool is_sa = (cfg.turb_model == "sa" || cfg.turb_model == "sa-neg");
  const bool is_sst = (cfg.turb_model == "sst");
  const bool has_turb = is_sa || is_sst;

  std::vector<std::unique_ptr<ZoneRuntime>> zones;
  std::unordered_map<std::string, int> zone_index;

  for (std::size_t zi = 0; zi < cfg.zones.size(); ++zi) {
    auto zr = std::make_unique<ZoneRuntime>();
    zr->cfg = cfg.zones[zi];
    zr->has_turb = has_turb;

    std::cout << "[Zone " << zi << ": " << zr->cfg.name << "] loading " << zr->cfg.mesh_path
              << "...\n";
    NativeMeshReader reader(zr->cfg.mesh_path);
    zr->mesh = reader.build();

    for (const auto& pr : zr->cfg.periodic_rot) {
      attach_periodic_rotation(zr->mesh, pr.patch_a, pr.patch_b, cfg.origin, cfg.axis,
                               pr.angle_deg * (kPi / 180.0));
    }
    zr->mesh.validate();

    if (!zr->cfg.wall_patches.empty()) {
      WallDistance wd({.wall_patch_names = zr->cfg.wall_patches, .n_candidate_faces = 12});
      zr->wall_dist = wd.compute(zr->mesh);
    }

    const double rho0 = zr->cfg.init_p / (gas.R() * zr->cfg.init_T);
    const double a0 = std::sqrt(gas.gamma() * gas.R() * zr->cfg.init_T);
    const double nu0 = sutherland_mu(zr->cfg.init_T) / rho0;
    zr->states = make_uniform_field(
        zr->mesh.n_cells,
        gas.to_conservative(Primitive{rho0, zr->cfg.init_u[0], zr->cfg.init_u[1],
                                      zr->cfg.init_u[2], zr->cfg.init_p, zr->cfg.init_T, a0}));
    if (is_sa) {
      zr->turb.resize(static_cast<std::size_t>(zr->mesh.n_cells), 1);
      std::fill(zr->turb.scalar(0).begin(), zr->turb.scalar(0).end(),
                zr->cfg.init_nu_tilde_ratio * nu0);
    } else if (is_sst) {
      zr->turb.resize(static_cast<std::size_t>(zr->mesh.n_cells), 2);
      const double q0 = std::max(
          1.0, std::sqrt(zr->cfg.init_u[0] * zr->cfg.init_u[0] +
                         zr->cfg.init_u[1] * zr->cfg.init_u[1] +
                         zr->cfg.init_u[2] * zr->cfg.init_u[2]));
      const double k0 = 1.5 * (0.025 * q0) * (0.025 * q0);
      const double mu_t0 = zr->cfg.init_nu_tilde_ratio * sutherland_mu(zr->cfg.init_T);
      const double w0 = std::max(1.0, rho0 * k0 / std::max(mu_t0, 1e-12));
      std::fill(zr->turb.scalar(0).begin(), zr->turb.scalar(0).end(), k0);
      std::fill(zr->turb.scalar(1).begin(), zr->turb.scalar(1).end(), std::log(w0));
    }

    std::unordered_set<std::string> stat_walls(zr->cfg.stationary_wall_patches.begin(),
                                               zr->cfg.stationary_wall_patches.end());
    std::vector<cuda::BoundaryPatchDesc> bcs;
    std::vector<cuda::TurbPatchDesc> tbc0, tbc1;
    const FreestreamState dummy_fs{zr->cfg.init_p, zr->cfg.init_T, zr->cfg.init_u[0],
                                   zr->cfg.init_u[1], zr->cfg.init_u[2]};

    for (const std::string& wp : zr->cfg.wall_patches) {
      cuda::BoundaryPatchDesc d{wp, cuda::BcKind::NoSlipAdiabatic, dummy_fs,
                                zr->cfg.init_p, zr->cfg.init_T, 0.0, 0.0, 0.0};
      d.stationary_in_inertial = (stat_walls.count(wp) > 0);
      bcs.push_back(d);
      if (is_sa) tbc0.push_back({wp, cuda::TurbBcKind::WallZero, 0.0});
      if (is_sst) {
        tbc0.push_back({wp, cuda::TurbBcKind::WallZero, 0.0});
        tbc1.push_back({wp, cuda::TurbBcKind::WallLogOmega, 0.075});
      }
    }
    auto add_inflow_bc = [&](const InflowTotalSpec& sp, bool is_mp) {
      const FreestreamState fs = make_inflow_total_fs(sp, gas);
      bcs.push_back({sp.patch, cuda::BcKind::InflowTotal, fs, zr->cfg.init_p, zr->cfg.init_T,
                     0.0, 0.0, 0.0});
      if (is_sa) {
        tbc0.push_back({sp.patch,
                        is_mp ? cuda::TurbBcKind::InletFixed : cuda::TurbBcKind::InletRatio,
                        is_mp ? (zr->cfg.init_nu_tilde_ratio * nu0) : zr->cfg.init_nu_tilde_ratio});
      } else if (is_sst) {
        tbc0.push_back({sp.patch, cuda::TurbBcKind::InletFixed, zr->turb.scalar(0)[0]});
        tbc1.push_back({sp.patch, cuda::TurbBcKind::InletFixed, zr->turb.scalar(1)[0]});
      }
    };
    for (const auto& sp : zr->cfg.inflow_total) add_inflow_bc(sp, false);
    for (const auto& sp : zr->cfg.mp_inlet) add_inflow_bc(sp, true);
    for (const auto& sp : zr->cfg.outflow) {
      bcs.push_back({sp.patch, cuda::BcKind::OutflowPressure, dummy_fs, sp.p_back,
                     zr->cfg.init_T, 0.0, 0.0, 0.0});
    }
    for (const auto& sp : zr->cfg.mp_outlet) {
      bcs.push_back({sp.patch, cuda::BcKind::OutflowPressure, dummy_fs, sp.p_back,
                     zr->cfg.init_T, 0.0, 0.0, 0.0});
    }

    const WallDistanceField* wptr = zr->cfg.wall_patches.empty() ? nullptr : &zr->wall_dist;
    zr->dmesh = cuda::DeviceMesh::upload(zr->mesh, bcs, true, wptr, tbc0, tbc1);

    const RotatingFrame mrf{zr->cfg.omega, zr->cfg.origin};
    zr->rcfg.gamma = gas.gamma();
    zr->rcfg.R = gas.R();
    zr->rcfg.Pr = gas.Pr();
    zr->rcfg.flux = parse_flux(cfg.flux);
    zr->rcfg.limiter = parse_limiter(cfg.limiter);
    zr->rcfg.vk_k = cfg.vk_k;
    zr->rcfg.enable_viscous = true;
    zr->rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
    zr->rcfg.mrf = mrf;

    zr->tcfg.model = is_sst ? cuda::TurbModelKind::Sst : cuda::TurbModelKind::Sa;
    zr->tcfg.sa_neg = (cfg.turb_model == "sa-neg");
    zr->tcfg.gamma = gas.gamma();
    zr->tcfg.R = gas.R();
    zr->tcfg.mrf = mrf;

    const bool start_1st = (cfg.warmup_outer > 0);
    build_zone_solvers(*zr, cfg, gas, start_1st, start_1st ? cfg.cfl0_warmup : cfg.cfl0);

    std::cout << "  cells=" << zr->mesh.n_cells << " per_pairs=" << zr->mesh.periodic_pairs.size()
              << " omega=(" << zr->cfg.omega[0] << "," << zr->cfg.omega[1] << ","
              << zr->cfg.omega[2] << ")\n";
    zone_index[zr->cfg.name] = static_cast<int>(zi);
    zones.push_back(std::move(zr));
  }

  std::vector<InterfaceRuntime> ifaces;
  for (const auto& ic : cfg.interfaces) {
    InterfaceRuntime ir;
    ir.cfg = ic;
    ir.up_idx = zone_index.at(ic.up_zone);
    ir.dn_idx = zone_index.at(ic.dn_zone);
    ir.up_slice = zones[static_cast<std::size_t>(ir.up_idx)]->dmesh.h_patch_slices.at(ic.up_patch);
    ir.dn_slice = zones[static_cast<std::size_t>(ir.dn_idx)]->dmesh.h_patch_slices.at(ic.dn_patch);
    ifaces.push_back(std::move(ir));
  }

  MixingPlaneConfig mpcfg;
  mpcfg.origin = cfg.origin;
  mpcfg.axis = cfg.axis;
  mpcfg.n_bands = cfg.mp_bands;
  mpcfg.mach_limit = cfg.mp_mach_limit;
  mpcfg.relax = cfg.mp_relax;

  bool switched_to_2nd = (cfg.warmup_outer <= 0);
  int completed_outer = 0;
  double max_mdot_err = 1.0;

  for (int outer = 0; outer < cfg.outer_iters; ++outer) {
    if (!switched_to_2nd && outer == cfg.warmup_outer) {
      std::cout << "=== Switching all zones from 1st-order warmup to 2nd-order MUSCL ===\n";
      for (auto& zr : zones) {
        build_zone_solvers(*zr, cfg, gas, false, cfg.cfl0);
      }
      switched_to_2nd = true;
    }

    for (auto& zr : zones) {
      TurbField* tptr = zr->has_turb ? &zr->turb : nullptr;
      const auto rep = zr->solver->solve(zr->states, tptr);
      zr->last_res = rep.final_residual;
      zr->last_cfl = rep.final_cfl;
      zr->total_steps += rep.steps;
    }

    max_mdot_err = 0.0;
    for (auto& ir : ifaces) {
      ZoneRuntime& zu = *zones[static_cast<std::size_t>(ir.up_idx)];
      ZoneRuntime& zd = *zones[static_cast<std::size_t>(ir.dn_idx)];
      ir.last_up_bands = MixingPlaneCoupler::compute_bands(
          zu.mesh, ir.cfg.up_patch, gas, zu.states, zu.has_turb ? &zu.turb : nullptr, true, mpcfg);
      ir.last_dn_bands = MixingPlaneCoupler::compute_bands(
          zd.mesh, ir.cfg.dn_patch, gas, zd.states, zd.has_turb ? &zd.turb : nullptr, false, mpcfg);
      ir.last_metrics = MixingPlaneCoupler::compute_metrics(ir.last_up_bands, ir.last_dn_bands, gas);
      max_mdot_err = std::max(max_mdot_err, ir.last_metrics.mdot_rel_diff);

      MixingPlaneCoupler::evaluate_downstream_inlet_bc(
          zd.mesh, ir.cfg.dn_patch, ir.last_up_bands, mpcfg,
          ir.p_dn, ir.T_dn, ir.u_dn, ir.v_dn, ir.w_dn, ir.t0_dn, ir.t1_dn);
      MixingPlaneCoupler::evaluate_upstream_outlet_bc(
          zu.mesh, ir.cfg.up_patch, ir.last_dn_bands, mpcfg, ir.p_back_up);

      zd.dmesh.update_boundary_face_values(
          ir.dn_slice.offset, ir.dn_slice.count,
          ir.p_dn.data(), ir.T_dn.data(), ir.u_dn.data(), ir.v_dn.data(), ir.w_dn.data(),
          is_sa || is_sst ? ir.t0_dn.data() : nullptr,
          is_sst ? ir.t1_dn.data() : nullptr);
      zu.dmesh.update_boundary_face_values(
          ir.up_slice.offset, ir.up_slice.count,
          ir.p_back_up.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    }

    completed_outer = outer + 1;
    std::cout << "[Outer " << completed_outer << "/" << cfg.outer_iters
              << (switched_to_2nd ? " 2nd" : " 1st") << "] max_mp_mdot_err=" << std::scientific
              << std::setprecision(3) << max_mdot_err;
    for (std::size_t zi = 0; zi < zones.size(); ++zi) {
      std::cout << " | " << zones[zi]->cfg.name << ":R=" << zones[zi]->last_res;
    }
    for (const auto& ir : ifaces) {
      std::cout << " | " << ir.cfg.name << ":m=" << std::fixed << std::setprecision(4)
                << ir.last_metrics.mdot_up << "/" << ir.last_metrics.mdot_dn;
    }
    std::cout << std::defaultfloat << "\n" << std::flush;

    double max_zone_res = 0.0;
    for (const auto& zr : zones) max_zone_res = std::max(max_zone_res, zr->last_res);
    if (switched_to_2nd && outer >= cfg.warmup_outer + 3 && max_mdot_err < cfg.mp_tol &&
        max_zone_res < 1e-6) {
      std::cout << "Converged at outer iteration " << completed_outer << "\n";
      break;
    }
  }

  // Write outputs: interface bands, domain inlet/outlet bands, surface CSVs, VTUs, summary JSON
  for (const auto& ir : ifaces) {
    write_bands_csv(cfg.out_dir + "/iface_" + ir.cfg.name + "_up.csv", ir.last_up_bands);
    write_bands_csv(cfg.out_dir + "/iface_" + ir.cfg.name + "_dn.csv", ir.last_dn_bands);
  }
  for (const auto& zr : zones) {
    for (const auto& sp : zr->cfg.inflow_total) {
      const auto bands = MixingPlaneCoupler::compute_bands(
          zr->mesh, sp.patch, gas, zr->states, zr->has_turb ? &zr->turb : nullptr, false, mpcfg);
      write_bands_csv(cfg.out_dir + "/band_" + zr->cfg.name + "_" + sp.patch + ".csv", bands);
    }
    for (const auto& sp : zr->cfg.outflow) {
      const auto bands = MixingPlaneCoupler::compute_bands(
          zr->mesh, sp.patch, gas, zr->states, zr->has_turb ? &zr->turb : nullptr, true, mpcfg);
      write_bands_csv(cfg.out_dir + "/band_" + zr->cfg.name + "_" + sp.patch + ".csv", bands);
    }
    if (!zr->cfg.surface_csv_patches.empty()) {
      write_surface_csv(cfg.out_dir + "/surface_" + zr->cfg.name + ".csv",
                        zr->mesh, gas, zr->states, zr->cfg.surface_csv_patches);
    }
    if (cfg.write_vtu) {
      VtuFieldInputs vin;
      vin.mesh = &zr->mesh;
      vin.gas = &gas;
      vin.states = &zr->states;
      vin.turb = zr->has_turb ? &zr->turb : nullptr;
      vin.wall = zr->cfg.wall_patches.empty() ? nullptr : &zr->wall_dist;
      write_centroid_vtu(cfg.out_dir + "/" + zr->cfg.name + ".vtu", vin);
    }
  }

  const double elapsed_s =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
  std::ofstream js(cfg.out_dir + "/summary.json");
  js << std::setprecision(10);
  js << "{\n";
  js << "  \"outer_iters\": " << completed_outer << ",\n";
  js << "  \"elapsed_s\": " << elapsed_s << ",\n";
  js << "  \"max_mp_mdot_rel_diff\": " << max_mdot_err << ",\n";
  js << "  \"zones\": [\n";
  for (std::size_t zi = 0; zi < zones.size(); ++zi) {
    const auto& zr = *zones[zi];
    js << "    {\"name\": \"" << zr.cfg.name << "\", \"n_cells\": " << zr.mesh.n_cells
       << ", \"total_steps\": " << zr.total_steps << ", \"final_residual\": " << zr.last_res
       << ", \"final_cfl\": " << zr.last_cfl << "}" << (zi + 1 < zones.size() ? "," : "") << "\n";
  }
  js << "  ],\n";
  js << "  \"interfaces\": [\n";
  for (std::size_t ii = 0; ii < ifaces.size(); ++ii) {
    const auto& m = ifaces[ii].last_metrics;
    js << "    {\"name\": \"" << ifaces[ii].cfg.name << "\", \"mdot_up\": " << m.mdot_up
       << ", \"mdot_dn\": " << m.mdot_dn << ", \"mdot_rel_diff\": " << m.mdot_rel_diff
       << ", \"pt_up\": " << m.pt_up << ", \"pt_dn\": " << m.pt_dn
       << ", \"Tt_up\": " << m.Tt_up << ", \"Tt_dn\": " << m.Tt_dn
       << ", \"p_up\": " << m.p_up << ", \"p_dn\": " << m.p_dn << "}"
       << (ii + 1 < ifaces.size() ? "," : "") << "\n";
  }
  js << "  ]\n}\n";
  std::cout << "Multi-zone solve complete in " << elapsed_s << " s. Outputs in " << cfg.out_dir
            << "\n";
  return 0;
}

}  // namespace rans::app
