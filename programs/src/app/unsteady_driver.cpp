// ============================================================================
// ① 役割 (Role):
//    cgns_rans_main 用の非定常 URANS (Dual-Time Stepping BDF1/BDF2) ループ実装。
//    線形外挿予測子・風軸投影空力力 (CL/CD)・時刻歴/プローブ CSV・時間平均/RMS・
//    定期 VTU 出力・BDF2 厳密リスタートを提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_gpu_unsteady(...)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §5, §6.2
// ============================================================================
#include "rans/app/unsteady_driver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>

#include "rans/app/rmesh_rans_io.hpp"
#include "rans/io/vtk_writer.hpp"
#include "rans/mesh/spatial_index.hpp"
#include "rans/time/unsteady_stats.hpp"

namespace rans::app {
namespace {

double sutherland_mu_u(double T) {
  return 1.716e-5 * std::pow(T / 273.15, 1.5) * (273.15 + 110.4) / (T + 110.4);
}

void compute_visc_fields(const IdealGas& gas, const StateField& states, const TurbField& turb,
                         const std::string& turb_mode, std::vector<double>& mu_mol,
                         std::vector<double>& mu_t) {
  const std::size_t nc = states.size();
  const bool is_sa = (turb_mode == "sa" || turb_mode == "sa_neg");
  const bool is_sst = (turb_mode == "sst");
  mu_mol.resize(nc);
  mu_t.assign(nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) {
    const Primitive q = gas.to_primitive(states[c], static_cast<long long>(c));
    mu_mol[c] = sutherland_mu_u(q.T);
    if (is_sa && turb.n_scalars() >= 1) {
      const double nu = mu_mol[c] / std::max(q.rho, 1.0e-30);
      const double nh = turb.scalar(0)[c];
      if (nh > 0.0) {
        const double chi = nh / std::max(nu, 1.0e-30);
        const double chi3 = chi * chi * chi;
        mu_t[c] = q.rho * nh * (chi3 / (chi3 + 7.1 * 7.1 * 7.1));
      }
    } else if (is_sst && turb.n_scalars() >= 2) {
      const double k = std::max(turb.scalar(0)[c], 0.0);
      const double w = std::exp(std::clamp(turb.scalar(1)[c], -30.0, 40.0));
      mu_t[c] = q.rho * k / std::max(w, 1.0e-30);
    }
  }
}

std::string format_step_vtu(const std::string& prefix, std::int64_t step) {
  std::ostringstream os;
  os << prefix << "_" << std::setw(6) << std::setfill('0') << step << ".vtu";
  return os.str();
}

}  // namespace

int run_gpu_unsteady(const Mesh& mesh, const IdealGas& gas, const WallDistanceField& wf,
                     const std::vector<std::string>& wall_patches,
                     cuda::CudaCoupledNewtonKrylovSolver& solver, StateField& states,
                     TurbField& turb, const UnsteadyDriverOpts& uo) {
  const auto t_wall0 = std::chrono::steady_clock::now();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const bool has_turb = (turb.n_scalars() > 0);
  const bool is_sst = (uo.turb_mode == "sst");
  const bool allow_neg0 = (uo.turb_mode == "sa_neg");
  const double aoa_rad = uo.aoa_deg * (3.14159265358979323846 / 180.0);
  const double cos_a = std::cos(aoa_rad);
  const double sin_a = std::sin(aoa_rad);

  std::int64_t step0 = 0;
  double t_phys = 0.0;
  double dt_prev = 0.0;
  StateField u_nm1 = states;
  TurbField turb_nm1 = turb;

  if (!uo.load_restart.empty()) {
    Bdf2RestartData rd;
    if (!load_bdf2_restart_binary(uo.load_restart, rd) || rd.n_cells != mesh.n_cells ||
        rd.n_turb != turb.n_scalars()) {
      std::cerr << "failed to load BDF2 restart: " << uo.load_restart << "\n";
      return 2;
    }
    step0 = rd.step;
    t_phys = rd.t_phys;
    dt_prev = rd.dt_prev;
    states = std::move(rd.states_n);
    u_nm1 = std::move(rd.states_nm1);
    if (has_turb) {
      turb = std::move(rd.turb_n);
      turb_nm1 = std::move(rd.turb_nm1);
    }
    std::cerr << "urans: resumed BDF2 restart from " << uo.load_restart
              << " (step=" << step0 << ", t=" << t_phys << ", dt_prev=" << dt_prev << ")\n";
  }

  // Probe nearest cells
  std::vector<std::size_t> probe_cells;
  if (!uo.probes.empty()) {
    SpatialIndex3D tree;
    tree.build(mesh.cell_centroid, nc);
    for (const auto& pt : uo.probes) {
      probe_cells.push_back(tree.nearest(pt.data()).second);
    }
  }

  std::ofstream hist_os;
  if (!uo.history_csv.empty()) {
    hist_os.open(uo.history_csv, step0 > 0 ? std::ios::app : std::ios::trunc);
    if (hist_os.tellp() == 0) {
      hist_os << "step,t,inner_steps,gmres_mv,res0,res_end,CL,CD,CDp,CDv,yplus_avg,gpu_ms\n";
    }
  }
  std::ofstream probe_os;
  if (!uo.probe_csv.empty() && !probe_cells.empty()) {
    probe_os.open(uo.probe_csv, step0 > 0 ? std::ios::app : std::ios::trunc);
    if (probe_os.tellp() == 0) {
      probe_os << "step,t";
      for (std::size_t i = 0; i < probe_cells.size(); ++i) {
        probe_os << ",p" << i << "_u,p" << i << "_v,p" << i << "_p,p" << i << "_cp";
      }
      probe_os << "\n";
    }
  }

  UnsteadyStatsAccumulator stats(nc);
  std::vector<double> mu_mol(nc, 0.0), mu_t(nc, 0.0);
  double total_gpu_ms = 0.0;
  int total_inner = 0;
  int total_mv = 0;
  bool any_aborted = false;

  for (int it = 0; it < uo.nt; ++it) {
    const std::int64_t step = step0 + it + 1;
    const bool use_bdf2 = (uo.scheme == UnsteadyScheme::Bdf2) && (dt_prev > 0.0);
    const UnsteadyScheme sch = use_bdf2 ? UnsteadyScheme::Bdf2 : UnsteadyScheme::Bdf1;

    StateField u_n = states;
    TurbField turb_n = turb;

    if (uo.extrapolate_init && dt_prev > 0.0) {
      extrapolate_initial_guess(gas, uo.dt_phys, dt_prev, u_n, u_nm1, states,
                                has_turb ? &turb_n : nullptr, has_turb ? &turb_nm1 : nullptr,
                                has_turb ? &turb : nullptr, allow_neg0, true);
    }

    DualTimeState dts{};
    dts.coeffs = compute_bdf_coeffs(sch, uo.dt_phys, dt_prev);
    dts.turb_density_weighted = is_sst;
    dts.u_n = &u_n;
    dts.turb_n = has_turb ? &turb_n : nullptr;
    dts.u_nm1 = use_bdf2 ? &u_nm1 : nullptr;
    dts.turb_nm1 = (use_bdf2 && has_turb) ? &turb_nm1 : nullptr;

    const cuda::CoupledNkReport rep = solver.solve(states, has_turb ? &turb : nullptr, &dts);
    t_phys += uo.dt_phys;
    total_gpu_ms += rep.total_ms;
    total_inner += rep.steps;
    total_mv += rep.total_matvecs;
    if (rep.aborted) any_aborted = true;

    compute_visc_fields(gas, states, turb, uo.turb_mode, mu_mol, mu_t);
    const ForceSummary fs_body = evaluate_wall_forces(
        mesh, gas, states, std::span<const double>(mu_mol), wf, wall_patches,
        uo.p_inf, uo.q_inf, uo.s_ref, uo.lift_axis);

    // Project body-axis forces onto wind axes (drag along freestream, lift perpendicular)
    const double cd = fs_body.cd * cos_a + fs_body.cl * sin_a;
    const double cl = -fs_body.cd * sin_a + fs_body.cl * cos_a;
    const double cd_p = fs_body.cd_p * cos_a;
    const double cd_v = cd - cd_p;

    if (step >= uo.stats_start && uo.stats_start > 0) {
      stats.accumulate(gas, states, uo.dt_phys, t_phys, cl, cd, cd_p, cd_v);
    }

    if (hist_os.is_open()) {
      hist_os << std::setprecision(10) << step << ',' << t_phys << ',' << rep.steps << ','
              << rep.total_matvecs << ',' << rep.initial_residual << ',' << rep.final_residual
              << ',' << cl << ',' << cd << ',' << cd_p << ',' << cd_v << ',' << fs_body.yplus_avg
              << ',' << rep.total_ms << '\n';
      hist_os.flush();
    }
    if (probe_os.is_open()) {
      probe_os << std::setprecision(10) << step << ',' << t_phys;
      for (std::size_t ci : probe_cells) {
        const Primitive q = gas.to_primitive(states[ci], static_cast<long long>(ci));
        const double cp = (q.p - uo.p_inf) / std::max(uo.q_inf, 1.0e-30);
        probe_os << ',' << q.u << ',' << q.v << ',' << q.p << ',' << cp;
      }
      probe_os << '\n';
      probe_os.flush();
    }

    if (it == 0 || ((it + 1) % std::max(1, uo.nt / 20) == 0) || (it + 1 == uo.nt)) {
      std::cout << std::setprecision(6) << "  [URANS] step=" << step << " t=" << t_phys
                << " (" << (use_bdf2 ? "BDF2" : "BDF1") << ") inner=" << rep.steps
                << " mv=" << rep.total_matvecs << " res=" << rep.initial_residual << "->"
                << rep.final_residual << " CL=" << cl << " CD=" << cd
                << " gpu_ms=" << rep.total_ms << "\n";
    }

    if (!uo.vtu_prefix.empty() && uo.vtu_every > 0 && (step % uo.vtu_every == 0)) {
      const VtuFieldInputs vin{.mesh = &mesh,
                               .gas = &gas,
                               .states = &states,
                               .turb = has_turb ? &turb : nullptr,
                               .wall = wall_patches.empty() ? nullptr : &wf,
                               .mu_mol = mu_mol,
                               .mu_t = mu_t,
                               .p_inf = uo.p_inf,
                               .q_inf = uo.q_inf};
      const std::string vpath = format_step_vtu(uo.vtu_prefix, step);
      if (uo.is_cgns) write_cgns_vtu(uo.mesh_path, vpath, vin);
      else write_centroid_vtu(vpath, vin);
    }

    u_nm1 = std::move(u_n);
    if (has_turb) turb_nm1 = std::move(turb_n);
    dt_prev = uo.dt_phys;

    if (!uo.save_restart.empty() && uo.restart_every > 0 && (step % uo.restart_every == 0)) {
      save_bdf2_restart_binary(uo.save_restart, step, t_phys, dt_prev, states,
                               has_turb ? &turb : nullptr, u_nm1, has_turb ? &turb_nm1 : nullptr);
    }
    if (rep.aborted) break;
  }

  const std::int64_t final_step = step0 + uo.nt;
  if (!uo.save_restart.empty()) {
    save_bdf2_restart_binary(uo.save_restart, final_step, t_phys, dt_prev, states,
                             has_turb ? &turb : nullptr, u_nm1, has_turb ? &turb_nm1 : nullptr);
  }
  if (!uo.save_solution.empty()) {
    save_solution_binary(uo.save_solution, mesh, states, turb);
  }
  if (!uo.mean_vtu.empty() && stats.n_samples() > 0) {
    const StateField mean_u = stats.mean_states(gas);
    compute_visc_fields(gas, mean_u, turb, uo.turb_mode, mu_mol, mu_t);
    const VtuFieldInputs vin{.mesh = &mesh,
                             .gas = &gas,
                             .states = &mean_u,
                             .turb = has_turb ? &turb : nullptr,
                             .wall = wall_patches.empty() ? nullptr : &wf,
                             .mu_mol = mu_mol,
                             .mu_t = mu_t,
                             .p_inf = uo.p_inf,
                             .q_inf = uo.q_inf};
    if (uo.is_cgns) write_cgns_vtu(uo.mesh_path, uo.mean_vtu, vin);
    else write_centroid_vtu(uo.mean_vtu, vin);
  }

  const double wall_s =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
  std::cout << std::setprecision(7) << "cgns_rans_main (URANS): mesh=" << uo.mesh_path
            << " cells=" << mesh.n_cells << " turb=" << uo.turb_mode << " nt=" << uo.nt
            << " t_end=" << t_phys << " inner_tot=" << total_inner << " mv_tot=" << total_mv
            << " stats_n=" << stats.n_samples() << " CL_mean=" << stats.mean_cl()
            << " CL_rms=" << stats.rms_cl() << " CD_mean=" << stats.mean_cd()
            << " CD_rms=" << stats.rms_cd() << " gpu_ms=" << total_gpu_ms
            << " wall_s=" << wall_s << "\n";

  if (!uo.out_json.empty()) {
    std::ofstream os(uo.out_json);
    os << std::setprecision(12)
       << "{\"mode\":\"unsteady\",\"mesh\":\"" << uo.mesh_path << "\",\"cells\":" << mesh.n_cells
       << ",\"turb\":\"" << uo.turb_mode << "\",\"nt\":" << uo.nt << ",\"dt\":" << uo.dt_phys
       << ",\"t_end\":" << t_phys << ",\"aoa_deg\":" << uo.aoa_deg
       << ",\"inner_total\":" << total_inner << ",\"gmres_matvecs\":" << total_mv
       << ",\"aborted\":" << (any_aborted ? "true" : "false")
       << ",\"stats_samples\":" << stats.n_samples()
       << ",\"CL_mean\":" << stats.mean_cl() << ",\"CL_rms\":" << stats.rms_cl()
       << ",\"CD_mean\":" << stats.mean_cd() << ",\"CD_rms\":" << stats.rms_cd()
       << ",\"CDp_mean\":" << stats.mean_cdp() << ",\"CDv_mean\":" << stats.mean_cdv()
       << ",\"gpu_ms\":" << total_gpu_ms << ",\"wall_s\":" << wall_s << "}\n";
  }
  return any_aborted ? 1 : 0;
}

}  // namespace rans::app
