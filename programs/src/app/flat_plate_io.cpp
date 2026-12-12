// ============================================================================
// ① 役割 (Role):
//    平板境界層ドライバ用の壁面摩擦係数 Cf・プロファイル CSV 出力および CLI 補助機能を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - write_flat_plate_cf_csv() / write_flat_plate_profile_csv()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1
// ============================================================================
#include "rans/app/flat_plate_io.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

#include "rans/grad/gradient_evaluator.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/sst_model.hpp"

namespace rans::app {
namespace {

std::vector<std::pair<double, double>> collect_plate_utau(
    const Mesh& mesh, const IdealGas& gas, const StateField& states,
    const ViscousTerm* viscous) {
  const BoundaryPatch* plate_patch = mesh.find_patch("plate");
  std::vector<char> is_plate(mesh.faces.size(), 0);
  if (plate_patch) {
    for (long long face_id : plate_patch->face_ids) {
      if (face_id >= 0 && static_cast<std::size_t>(face_id) < is_plate.size()) {
        is_plate[static_cast<std::size_t>(face_id)] = 1;
      }
    }
  }
  std::vector<std::pair<double, double>> wall_x_utau;
  if (viscous) {
    for (const WallMeasure& measure : viscous->wall_measures()) {
      const auto fi = static_cast<std::size_t>(measure.face);
      if (fi >= is_plate.size() || is_plate[fi] == 0) continue;
      const long long owner = mesh.faces[fi].owner;
      if (owner < 0 || owner >= mesh.n_cells) continue;
      const Primitive q = gas.to_primitive(states[static_cast<std::size_t>(owner)], owner);
      if (q.rho > 0.0 && measure.tau_t >= 0.0) {
        wall_x_utau.emplace_back(mesh.faces[fi].centroid[0],
                                 std::sqrt(measure.tau_t / q.rho));
      }
    }
  }
  std::sort(wall_x_utau.begin(), wall_x_utau.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; });
  return wall_x_utau;
}

double nearest_utau(const std::vector<std::pair<double, double>>& wall_x_utau, double x) {
  auto it = std::lower_bound(
      wall_x_utau.begin(), wall_x_utau.end(), x,
      [](const auto& entry, double value) { return entry.first < value; });
  if (it == wall_x_utau.end()) --it;
  if (it != wall_x_utau.begin() &&
      std::fabs((it - 1)->first - x) < std::fabs(it->first - x)) {
    --it;
  }
  return it->second;
}

}  // namespace

void write_flat_plate_field_dump(const std::string& field_out, const FlatPlateFlowRef& ref,
                                 const Mesh& mesh, const IdealGas& gas,
                                 const StateField& states, const Solver& solver,
                                 const WallDistanceField* wall_override,
                                 const FieldDumpRun& run) {
  if (field_out.empty()) return;
  const ViscousTerm* viscous = solver.equation().viscous();
  if (!viscous) {
    std::cerr << "flat_plate_main: 粘性項がないため解場を出力できません\n";
    return;
  }
  try {
    std::unique_ptr<WallDistance> lazy_wd;
    const WallDistanceField* wf = wall_override;
    if (wf == nullptr) {
      lazy_wd = std::make_unique<WallDistance>(
          WallDistanceSpec{.wall_patch_names = {"plate"}, .n_candidate_faces = 4});
      wf = &lazy_wd->compute(mesh);
    }
    const FieldDumpSpec spec{
        .case_name = "flat_plate",
        .mesh_name = "flat_plate_" + std::to_string(ref.nx) + "x" + std::to_string(ref.ny),
        .wall_patch_names = {"plate"},
        .fs = {.p_inf = ref.p_inf, .T_inf = ref.T_inf, .rho_inf = ref.rho_inf,
               .q_inf = 0.5 * ref.rho_inf * ref.U_inf * ref.U_inf,
               .gamma = gas.gamma(), .R = gas.R(), .mu_inf = ref.mu0, .nu_inf = ref.nu_inf,
               .U_inf = {ref.fs.u, ref.fs.v, ref.fs.w}},
        .run = run};
    write_field_dump(field_out, spec,
                     {.mesh = &mesh, .gas = &gas, .states = &states, .wall = wf,
                      .mu_mol = viscous->mu_mol(), .mu_t = viscous->mu_t(),
                      .residual = solver.workspace().residual,
                      .wall_measures = viscous->wall_measures()});
  } catch (const SolverError& e) {
    std::cerr << "flat_plate_main: 解場出力に失敗しました: " << e.what() << "\n";
  }
}

void write_sa_wall_law_csv(const std::string& wall_law_out, const FlatPlateFlowRef& ref,
                           const Mesh& mesh, const IdealGas& gas, const StateField& states,
                           const ViscousTerm* viscous, const TurbField& turb,
                           const WallDistanceField& wf) {
  try {
    const auto wall_x_utau = collect_plate_utau(mesh, gas, states, viscous);
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    std::vector<double> mu_t_sync(nc, 0.0), kappa_t_sync(nc, 0.0), grad_zero(3 * nc, 0.0);
    std::vector<Primitive> prim_sync(nc);
    if (viscous) {
      gas.to_primitive_batch(states, prim_sync);
      const SaModel probe(turb, wf);
      probe.compute_eddy_viscosity(mesh, gas, prim_sync, grad_zero, grad_zero,
                                   grad_zero, viscous->mu_mol(), mu_t_sync, kappa_t_sync);
    }
    std::ofstream os(wall_law_out);
    os << std::setprecision(17)
       << "cell_id,x,y,d,u,v,rho,mu_mol,mu_t,nu_hat,u_tau,y_plus,u_plus,cf,chi,mu_t_sync\n";
    if (!wall_x_utau.empty() && viscous && viscous->mu_mol().size() == nc) {
      const auto& mu_mol = viscous->mu_mol();
      const auto& mu_t = viscous->mu_t();
      for (long long c = 0; c < mesh.n_cells; ++c) {
        const auto idx = static_cast<std::size_t>(c);
        const double x = mesh.cell_centroid[3 * idx];
        const double u_tau = nearest_utau(wall_x_utau, x);
        if (!(u_tau > 0.0)) continue;
        const Primitive q = gas.to_primitive(states[idx], c);
        const double d = wf.distance[idx];
        const double nu_hat_c = turb.scalar(0)[idx];
        os << c << ',' << x << ',' << mesh.cell_centroid[3 * idx + 1] << ',' << d << ','
           << q.u << ',' << q.v << ',' << q.rho << ',' << mu_mol[idx] << ','
           << mu_t[idx] << ',' << nu_hat_c << ',' << u_tau << ','
           << d * u_tau * q.rho / mu_mol[idx] << ',' << q.u / u_tau << ','
           << (u_tau * u_tau * q.rho / (0.5 * ref.rho_inf * ref.U_inf * ref.U_inf)) << ','
           << q.rho * nu_hat_c / mu_mol[idx] << ',' << mu_t_sync[idx] << '\n';
      }
    }
  } catch (const SolverError& e) {
    std::cerr << "flat_plate_main: 壁則CSV出力に失敗しました: " << e.what() << "\n";
  }
}

void write_sst_wall_law_csv(const std::string& wall_law_out, const FlatPlateFlowRef& ref,
                            const Mesh& mesh, const IdealGas& gas, const StateField& states,
                            const ViscousTerm* viscous, const TurbField& turb,
                            const WallDistanceField& wf, double omega_floor) {
  try {
    const auto wall_x_utau = collect_plate_utau(mesh, gas, states, viscous);
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    std::vector<double> mu_t_sync(nc, 0.0), kappa_t_sync(nc, 0.0);
    std::vector<Primitive> prim_sync(nc);
    if (viscous) {
      gas.to_primitive_batch(states, prim_sync);
      LeastSquaresGradient grad(mesh);
      std::vector<double> gu, gv, gw, gT;
      grad.compute_gradients(mesh, prim_sync, gu, gv, gw, gT);
      const SstModel probe(turb, wf, omega_floor);
      probe.compute_eddy_viscosity(mesh, gas, prim_sync, gu, gv, gw, viscous->mu_mol(),
                                   mu_t_sync, kappa_t_sync);
    }
    std::ofstream os(wall_law_out);
    os << std::setprecision(17)
       << "cell_id,x,y,d,u,v,rho,mu_mol,mu_t,k,omega,u_tau,y_plus,u_plus,cf,mu_t_sync\n";
    if (!wall_x_utau.empty() && viscous && viscous->mu_mol().size() == nc) {
      const auto& mu_mol = viscous->mu_mol();
      const auto& mu_t = viscous->mu_t();
      for (long long c = 0; c < mesh.n_cells; ++c) {
        const auto idx = static_cast<std::size_t>(c);
        const double x = mesh.cell_centroid[3 * idx];
        const double u_tau = nearest_utau(wall_x_utau, x);
        if (!(u_tau > 0.0)) continue;
        const Primitive q = gas.to_primitive(states[idx], c);
        const double d = wf.distance[idx];
        os << c << ',' << x << ',' << mesh.cell_centroid[3 * idx + 1] << ',' << d << ','
           << q.u << ',' << q.v << ',' << q.rho << ',' << mu_mol[idx] << ','
           << mu_t[idx] << ',' << turb.scalar(0)[idx] << ',' << turb.scalar(1)[idx] << ','
           << u_tau << ',' << d * u_tau * q.rho / mu_mol[idx] << ',' << q.u / u_tau << ','
           << (u_tau * u_tau * q.rho / (0.5 * ref.rho_inf * ref.U_inf * ref.U_inf)) << ','
           << mu_t_sync[idx] << '\n';
      }
    }
  } catch (const SolverError& e) {
    std::cerr << "flat_plate_main: SST壁則CSV出力に失敗しました: " << e.what() << "\n";
  }
}

void write_sa_balance_csv(const std::string& sa_balance_out, int sa_balance_steps,
                          const Mesh& mesh, const IdealGas& gas, const StateField& states,
                          const ViscousTerm* viscous, TurbField& turb,
                          const WallDistanceField& wf, ScalarTransport& transport) {
  try {
    if (viscous == nullptr) {
      throw SolverError(ErrCode::InvalidParameter, "SA 収支出力には粘性項が必要");
    }
    std::vector<Primitive> prim(static_cast<std::size_t>(mesh.n_cells));
    gas.to_primitive_batch(states, prim);
    const std::vector<double>& mu_mol = viscous->mu_mol();
    const ScalarTransportSpec balance_spec;
    for (int k = 0; k < sa_balance_steps; ++k) {
      transport.step(turb, prim, mu_mol, balance_spec);
    }
    const ScalarTransport::CellBalance bal = transport.cell_balance(turb, prim, mu_mol);
    std::ofstream os(sa_balance_out);
    os << std::setprecision(17)
       << "cell_id,x,y,d,d_over_y,u,v,rho,nu_hat,chi,omega,s_tilde,r,f_v1,f_v2,f_t2,f_w,"
          "production,ft2_source,grad_source,destruction,lambda,source_explicit,"
          "source_implicit,convection,diffusion,residual,mu_t_ratio\n";
    for (long long c = 0; c < mesh.n_cells; ++c) {
      const auto idx = static_cast<std::size_t>(c);
      const TransportSourceTerms& t = bal.terms[idx];
      const double y = mesh.cell_centroid[3 * idx + 1];
      const double d = wf.distance[idx];
      os << c << ',' << mesh.cell_centroid[3 * idx] << ',' << y << ',' << d << ','
         << d / y << ',' << prim[idx].u << ',' << prim[idx].v << ',' << prim[idx].rho
         << ',' << turb.scalar(0)[idx] << ',' << t.chi << ',' << bal.omega[idx] << ','
         << t.s_tilde << ',' << t.r << ',' << t.f_v1 << ',' << t.f_v2 << ',' << t.f_t2
         << ',' << t.f_w << ',' << t.production << ',' << t.ft2 << ',' << t.grad << ','
         << t.destruction << ',' << t.lambda << ',' << bal.source_explicit[idx] << ','
         << bal.source_implicit[idx] << ',' << bal.convection[idx] << ','
         << bal.diffusion[idx] << ',' << bal.residual[idx] << ','
         << t.chi * t.f_v1 << '\n';
    }
  } catch (const SolverError& e) {
    std::cerr << "flat_plate_main: SA収支出力に失敗しました: " << e.what() << "\n";
  }
}

}  // namespace rans::app
