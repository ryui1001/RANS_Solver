// ============================================================================
// ① 役割 (Role):
//    NV=5/6/7 完全連成 Matrix-Free JFNK ソルバ（CoupledNewtonKrylovSolver）の統合 Gate。
//    - NV=5 層流（Decoupled / FullBlock 前処理切替 + 残差低減）
//    - NV=6 SA-neg 完全連成（Decoupled / FullBlock + Constrained PTC 正値性）
//    - NV=7 SST k-ln(ω) 完全連成（FullBlock + k>=0・ω=exp(ω̃)>0 + 残差低減）
//    - 入力ガード検査
// ② 主な公開 API・数式 (Public API & Equations):
//    - rans::CoupledNewtonKrylovSolver, CoupledJfnkConfig, CoupledPrecondMode
// ③ 対応する設計書セクション (Design Reference):
//    - docs/theory_redesign_reference.md §4 (W6-02)
//    - docs/redesign_traceability.md W6-02
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/coupled_newton_krylov.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

void check(bool cond, const char* expr, int line) {
  if (!cond) {
    std::cerr << "FAIL at " << __FILE__ << ':' << line << ": " << expr << '\n';
    std::exit(1);
  }
}
#define GATE_CHECK(cond) check((cond), #cond, __LINE__)

Mesh make_channel_mesh() {
  BoxSpec spec{.nx = 6, .ny = 4, .nz = 1, .lx = 0.3, .ly = 0.1, .lz = 0.1};
  spec.periodic_axes = {false, false, true};
  return BoxMeshGenerator(spec).build();
}

BoundarySet make_channel_bcs(const FreestreamState& fs) {
  BoundarySet bcs;
  bcs.add("xmin", std::make_unique<SubsonicInflowBc>(fs));
  bcs.add("xmax", std::make_unique<SubsonicOutflowBc>(fs.p));
  bcs.add("ymax", std::make_unique<FarfieldBc>(fs));
  bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  return bcs;
}

void test_nv5_laminar() {
  const Mesh mesh = make_channel_mesh();
  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0, T_inf = 300.0, U_inf = 30.0, mu0 = 1.8e-3;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};

  for (CoupledPrecondMode mode : {CoupledPrecondMode::Decoupled, CoupledPrecondMode::FullBlock}) {
    EquationSystem eq(
        std::make_unique<InviscidTerm>(std::make_unique<FirstOrderReconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      std::make_unique<ConstantViscosity>(mu0),
                                      std::make_unique<LaminarModel>()),
        nullptr, make_channel_bcs(fs), std::make_unique<SteadyLocalTimeTerm>(1.0));
    StateField states = make_uniform_field(
        mesh.n_cells, gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));

    CoupledJfnkConfig cfg;
    cfg.n_vars = 5;
    cfg.precond_mode = mode;
    cfg.cfl0 = 5.0;
    cfg.max_steps = 8;
    cfg.gmres = {.restart = 25, .max_iter = 25, .tol = 1.0e-2};

    CoupledNewtonKrylovSolver solver(cfg);
    const CoupledJfnkReport rep = solver.solve(mesh, gas, eq, states);
    std::cout << "  nv5 mode=" << (mode == CoupledPrecondMode::Decoupled ? "Decoupled" : "FullBlock")
              << " steps=" << rep.steps << " r0=" << rep.initial_residual
              << " rf=" << rep.final_residual << " matvecs=" << rep.total_gmres_matvecs << '\n';
    GATE_CHECK(!rep.aborted);
    GATE_CHECK(rep.steps >= 1);
    GATE_CHECK(std::isfinite(rep.final_residual));
    GATE_CHECK(rep.final_residual < 0.2 * rep.initial_residual);
    for (const Conservative& q : states) {
      const Primitive w = gas.to_primitive(q);
      GATE_CHECK(w.rho > 0.0 && w.p > 0.0);
    }
  }
  std::cout << "  coupled_jfnk_nv5_laminar: PASS\n";
}

void test_nv6_sa_neg() {
  const Mesh mesh = make_channel_mesh();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0, T_inf = 300.0, U_inf = 30.0, mu0 = 1.8e-4;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const double nu_inf = mu0 / rho_inf;
  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};

  WallDistance wd({.wall_patch_names = {"ymin"}, .n_candidate_faces = 4});
  const WallDistanceField& wf = wd.compute(mesh);

  for (CoupledPrecondMode mode : {CoupledPrecondMode::Decoupled, CoupledPrecondMode::FullBlock}) {
    TurbField tf;
    tf.resize(nc, 1);
    std::fill(tf.scalar(0).begin(), tf.scalar(0).end(), 3.0 * nu_inf);

    EquationSystem eq(
        std::make_unique<InviscidTerm>(std::make_unique<FirstOrderReconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      std::make_unique<ConstantViscosity>(mu0),
                                      std::make_unique<SaModel>(tf, wf, true, true)),
        nullptr, make_channel_bcs(fs), std::make_unique<SteadyLocalTimeTerm>(1.0));

    SaModel sa_src(tf, wf, /*use_ft2=*/true, /*sa_neg=*/true);
    TurbBcSet tbc;
    tbc.add("ymin", std::make_unique<TurbWallZeroBc>());
    tbc.add("xmin", std::make_unique<TurbInletRatioBc>(3.0));
    tbc.add("xmax", std::make_unique<TurbPreserveBc>());
    tbc.add("ymax", std::make_unique<TurbPreserveBc>());

    ScalarTransport tr(mesh, gas, wf, std::make_unique<FirstOrderScalarReconstructor>());
    tr.set_source(&sa_src);
    tr.set_bc(&tbc);

    StateField states = make_uniform_field(
        mesh.n_cells, gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));

    CoupledJfnkConfig cfg;
    cfg.n_vars = 6;
    cfg.precond_mode = mode;
    cfg.cfl0 = 5.0;
    cfg.max_steps = 8;
    cfg.allow_negative_turb0 = true;  // SA-neg allows smooth negative excursions
    cfg.gmres = {.restart = 30, .max_iter = 30, .tol = 1.0e-2};

    CoupledNewtonKrylovSolver solver(cfg);
    const CoupledJfnkReport rep = solver.solve(mesh, gas, eq, states, &tr, &tf);
    std::cout << "  nv6(SA-neg) mode="
              << (mode == CoupledPrecondMode::Decoupled ? "Decoupled" : "FullBlock")
              << " steps=" << rep.steps << " r0=" << rep.initial_residual
              << " rf=" << rep.final_residual << " matvecs=" << rep.total_gmres_matvecs << '\n';
    GATE_CHECK(!rep.aborted);
    GATE_CHECK(rep.steps >= 1);
    GATE_CHECK(std::isfinite(rep.final_residual));
    GATE_CHECK(rep.final_residual < 0.2 * rep.initial_residual);
    for (std::size_t c = 0; c < nc; ++c) {
      const Primitive w = gas.to_primitive(states[c]);
      GATE_CHECK(w.rho > 0.0 && w.p > 0.0);
      GATE_CHECK(std::isfinite(tf.scalar(0)[c]));
    }
  }
  std::cout << "  coupled_jfnk_nv6_sa_neg: PASS\n";
}

void test_nv7_sst_log_omega() {
  const Mesh mesh = make_channel_mesh();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0, T_inf = 300.0, U_inf = 30.0, mu0 = 1.8e-4;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};

  WallDistance wd({.wall_patch_names = {"ymin"}, .n_candidate_faces = 4});
  const WallDistanceField& wf = wd.compute(mesh);

  const double k_inf = 1.0e-4 * U_inf * U_inf;
  const double w_inf = 5.0 * U_inf / 0.3;
  const double lw_inf = std::log(w_inf);

  TurbField tf;
  tf.resize(nc, 2);
  std::fill(tf.scalar(0).begin(), tf.scalar(0).end(), k_inf);
  std::fill(tf.scalar(1).begin(), tf.scalar(1).end(), lw_inf);

  EquationSystem eq(
      std::make_unique<InviscidTerm>(std::make_unique<FirstOrderReconstructor>(),
                                     std::make_unique<RoeFlux>()),
      std::make_unique<ViscousTerm>(
          std::make_unique<LeastSquaresGradient>(mesh),
          std::make_unique<ConstantViscosity>(mu0),
          std::make_unique<SstModel>(tf, wf, SstModel::kMinOmega, true)),
      nullptr, make_channel_bcs(fs), std::make_unique<SteadyLocalTimeTerm>(1.0));

  SstModel sst_src(tf, wf, SstModel::kMinOmega, /*use_log_omega=*/true);
  TurbBcSet bc_k, bc_lw;
  bc_k.add("ymin", std::make_unique<TurbWallZeroBc>());
  bc_k.add("xmin", std::make_unique<TurbInletFixedBc>(k_inf));
  bc_k.add("xmax", std::make_unique<TurbPreserveBc>());
  bc_k.add("ymax", std::make_unique<TurbPreserveBc>());

  bc_lw.add("ymin", std::make_unique<TurbWallLogOmegaBc>(SstModel::kBeta1));
  bc_lw.add("xmin", std::make_unique<TurbInletFixedBc>(lw_inf, /*allow_negative=*/true));
  bc_lw.add("xmax", std::make_unique<TurbPreserveBc>());
  bc_lw.add("ymax", std::make_unique<TurbPreserveBc>());

  ScalarTransport tr(mesh, gas, wf, std::make_unique<FirstOrderScalarReconstructor>());
  tr.set_multi_source(&sst_src);
  tr.set_bc(0, &bc_k);
  tr.set_bc(1, &bc_lw);

  StateField states = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));

  CoupledJfnkConfig cfg;
  cfg.n_vars = 7;
  cfg.precond_mode = CoupledPrecondMode::FullBlock;
  cfg.cfl0 = 5.0;
  cfg.max_steps = 8;
  cfg.allow_negative_turb0 = false;
  cfg.allow_negative_turb1 = true;
  cfg.gmres = {.restart = 35, .max_iter = 35, .tol = 1.0e-2};

  CoupledNewtonKrylovSolver solver(cfg);
  const CoupledJfnkReport rep = solver.solve(mesh, gas, eq, states, &tr, &tf);
  std::cout << "  nv7(SST-lnw) FullBlock steps=" << rep.steps
            << " r0=" << rep.initial_residual << " rf=" << rep.final_residual
            << " matvecs=" << rep.total_gmres_matvecs << '\n';
  GATE_CHECK(!rep.aborted);
  GATE_CHECK(rep.steps >= 1);
  GATE_CHECK(std::isfinite(rep.final_residual));
  GATE_CHECK(rep.final_residual < 0.2 * rep.initial_residual);
  for (std::size_t c = 0; c < nc; ++c) {
    const Primitive w = gas.to_primitive(states[c]);
    GATE_CHECK(w.rho > 0.0 && w.p > 0.0);
    GATE_CHECK(std::isfinite(tf.scalar(0)[c]) && tf.scalar(0)[c] >= 0.0);
    GATE_CHECK(std::isfinite(tf.scalar(1)[c]));
    GATE_CHECK(SstModel::omega_from_log(tf.scalar(1)[c]) > 0.0);
  }
  std::cout << "  coupled_jfnk_nv7_sst_log_omega: PASS\n";
}

void test_input_guards() {
  bool threw_nv4 = false;
  try {
    CoupledJfnkConfig cfg;
    cfg.n_vars = 4;
    (void)CoupledNewtonKrylovSolver(cfg);
  } catch (const SolverError& e) {
    threw_nv4 = (e.code == ErrCode::InvalidParameter);
  }
  GATE_CHECK(threw_nv4);

  bool threw_cfl = false;
  try {
    CoupledJfnkConfig cfg;
    cfg.cfl0 = 0.0;
    (void)CoupledNewtonKrylovSolver(cfg);
  } catch (const SolverError& e) {
    threw_cfl = (e.code == ErrCode::InvalidParameter);
  }
  GATE_CHECK(threw_cfl);
  std::cout << "  coupled_jfnk_input_guards: PASS\n";
}

}  // namespace

int main() {
  std::cout << "s6_coupled_jfnk_gate:\n";
  test_input_guards();
  test_nv5_laminar();
  test_nv6_sa_neg();
  test_nv7_sst_log_omega();
  std::cout << "s6_coupled_jfnk_gate: ALL PASS\n";
  return 0;
}
