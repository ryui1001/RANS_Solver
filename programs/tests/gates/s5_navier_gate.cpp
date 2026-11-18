// ============================================================================
// ① 役割 (Role):
//    S5 圧縮性ナビエ・ストークス部品（固定/Sutherland 粘性、最小二乗勾配、粘性流束、
//    断熱/等温移動壁、LU-SGS 陰解法 + 局所時間刻み、保存則）の統合 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ConstantViscosity, SutherlandViscosity, LaminarModel, LeastSquaresGradient
//    - ViscousTerm, NoSlipWallBc, LusgsIntegrator, SteadyLocalTimeTerm, Solver
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/refactoring_implementation_plan.md Task 3, Review Focus #1-#5
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/time/ssprk2_integrator.hpp"

#define GATE_CHECK(cond)                                                     \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond   \
                << "\n";                                                     \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

int main() {
  using namespace rans;
  IdealGas gas(1.4, 287.05, 0.72);

  // 1. ConstantViscosity vs SutherlandViscosity batch evaluation & invalid parameter check
  {
    bool bad_ctor = false;
    try {
      (void)SutherlandViscosity(1.716e-5, -273.15, 110.4);
    } catch (const SolverError& e) {
      bad_ctor = (e.code == ErrCode::InvalidParameter);
    }
    GATE_CHECK(bad_ctor);

    bool bad_s = false;
    try {
      (void)SutherlandViscosity(1.716e-5, 273.15, 0.0);
    } catch (const SolverError& e) {
      bad_s = (e.code == ErrCode::InvalidParameter);
    }
    GATE_CHECK(bad_s);

    const double mu_ref = 1.716e-5, T_ref = 273.15, S = 110.4;
    SutherlandViscosity suth(mu_ref, T_ref, S);
    std::vector<Primitive> pvec{Primitive{1.2, 0.0, 0.0, 0.0, 101325.0, 2.0 * T_ref, 300.0}};
    std::vector<double> mu_out(1), kappa_out(1);
    suth.compute_cells(gas, pvec, mu_out, kappa_out);
    const double expected = mu_ref * std::pow(2.0, 1.5) * (T_ref + S) / (2.0 * T_ref + S);
    GATE_CHECK(std::fabs(mu_out[0] - expected) / expected < 1e-15);

    bool bad_temp = false;
    try {
      std::vector<Primitive> pbad{Primitive{1.2, 0.0, 0.0, 0.0, 101325.0, 0.0, 300.0}};
      suth.compute_cells(gas, pbad, mu_out, kappa_out);
    } catch (const SolverError& e) {
      bad_temp = (e.code == ErrCode::InvalidParameter);
    }
    GATE_CHECK(bad_temp);
  }

  // 2 & 3. Planar Couette flow: adiabatic stationary bottom wall + isothermal moving top wall
  {
    const double H = 0.01, U_top = 40.0, T_top = 300.0, p0 = 101325.0;
    const double mu0 = 1.8e-5;
    const double kappa0 = mu0 * gas.cp() / gas.Pr();
    BoxSpec cspec;
    cspec.nx = 4;
    cspec.ny = 16;
    cspec.nz = 1;
    cspec.lx = 0.01;
    cspec.ly = H;
    cspec.lz = 0.01;
    cspec.periodic_axes = {true, false, true};
    Mesh cmesh = BoxMeshGenerator(cspec).build();

    // Verify BoundarySet rejects missing patch
    {
      BoundarySet incomplete;
      incomplete.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
      bool caught_bc = false;
      try {
        incomplete.validate_against_mesh(cmesh);
      } catch (const SolverError& e) {
        caught_bc = (e.code == ErrCode::InvalidBc);
      }
      GATE_CHECK(caught_bc);
    }

    BoundarySet bcs;
    bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    bcs.add("ymax", std::make_unique<NoSlipWallBc>(
                        WallThermal::Isothermal(T_top), std::array<double, 3>{U_top, 0.0, 0.0}));

    auto visc = std::make_unique<ViscousTerm>(
        std::make_unique<LeastSquaresGradient>(cmesh),
        std::make_unique<ConstantViscosity>(mu0, kappa0),
        std::make_unique<LaminarModel>());
    const ViscousTerm* visc_ptr = visc.get();

    EquationSystem eq(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::move(visc), nullptr, std::move(bcs),
        std::make_unique<SteadyLocalTimeTerm>(8.0));

    StateField states(static_cast<std::size_t>(cmesh.n_cells));
    for (long long c = 0; c < cmesh.n_cells; ++c) {
      const double y = cmesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
      const double u = U_top * (y / H);
      const double T = T_top + (mu0 * U_top * U_top / (2.0 * kappa0)) * (1.0 - (y * y) / (H * H));
      const double rho = p0 / (gas.R() * T);
      states[static_cast<std::size_t>(c)] = gas.to_conservative(Primitive{rho, u, 0.0, 0.0, p0, T, 0.0});
    }

    ResidualWorkspace ws;
    ws.resize(cmesh.n_cells, static_cast<long long>(cmesh.faces.size()));
    eq.evaluate(cmesh, gas, states, ws);

    // Check exact adiabatic Q_w == +0.0, mass_flux == +0.0, and wall shear stress tau_w == mu * U / H
    const double tau_exact = mu0 * U_top / H;
    int adiabatic_count = 0;
    for (const WallMeasure& wm : visc_ptr->wall_measures()) {
      GATE_CHECK(wm.mass_flux == 0.0 && !std::signbit(wm.mass_flux));
      GATE_CHECK(std::fabs(wm.tau_t - tau_exact) / tau_exact < 1e-11);
      if (!wm.isothermal) {
        GATE_CHECK(wm.Q_w == 0.0 && !std::signbit(wm.Q_w));
        ++adiabatic_count;
      }
    }
    GATE_CHECK(adiabatic_count == cspec.nx * cspec.nz);

    // 4. Disturbed Couette solved by Solver + LusgsIntegrator + SteadyLocalTimeTerm reduces residual
    for (long long c = 0; c < cmesh.n_cells; ++c) {
      const double y = cmesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
      states[static_cast<std::size_t>(c)].rho_u *= (1.0 + 0.05 * std::sin(M_PI * y / H));
    }
    Solver solver(cmesh, gas, std::move(eq), std::make_unique<LusgsIntegrator>(1.0));
    StepReport rep = solver.run(states, {.max_steps = 150, .residual_tol = 1e-12});
    std::cout << "Couette LUSGS: init=" << rep.initial_residual_l2
              << " final=" << rep.final_residual_l2
              << " steps=" << rep.steps << " dt_min=" << rep.dt_min << "\n";
    GATE_CHECK(rep.local_time);
    GATE_CHECK(!rep.aborted);
    GATE_CHECK(rep.final_residual_l2 < rep.initial_residual_l2 * 0.1);
  }

  // 4b. Mini flat-plate with SutherlandViscosity + NoSlipWallBc + Characteristic BCs + LU-SGS
  {
    const double U_inf = 39.5326, T_inf = 300.0, p_inf = 101325.0;
    const double rho_inf = p_inf / (gas.R() * T_inf);
    const double nu_inf = 1.716e-5 * std::pow(T_inf / 273.15, 1.5) * (273.15 + 110.4) /
                          ((T_inf + 110.4) * rho_inf);
    Mesh plate = FlatPlateGenerator({.nx = 16, .ny = 12, .nz = 1, .L = 0.3048, .U = U_inf, .nu = nu_inf}).build();
    FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
    BoundarySet pbcs;
    pbcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
    pbcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
    pbcs.add("farfield", std::make_unique<FarfieldBc>(fs));
    pbcs.add("symmetry", std::make_unique<SlipWallBc>());
    pbcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));

    EquationSystem peq(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::make_unique<ViscousTerm>(
            std::make_unique<LeastSquaresGradient>(plate),
            std::make_unique<SutherlandViscosity>(),
            std::make_unique<LaminarModel>()),
        nullptr, std::move(pbcs), std::make_unique<SteadyLocalTimeTerm>(8.0));
    StateField pstates = make_uniform_field(
        plate.n_cells, gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
    Solver psolver(plate, gas, std::move(peq), std::make_unique<LusgsIntegrator>(1.0));
    StepReport prep = psolver.run(pstates, {.max_steps = 50, .residual_tol = 1e-10});
    GATE_CHECK(prep.local_time);
    GATE_CHECK(!prep.aborted);
    GATE_CHECK(std::isfinite(prep.final_residual_l2));
  }

  // 5. UniformTimeTerm + SspRk2Integrator satisfies closed-box viscous energy & momentum conservation
  {
    BoxSpec pspec;
    pspec.nx = 8;
    pspec.ny = 8;
    pspec.nz = 1;
    pspec.lx = 1.0;
    pspec.ly = 1.0;
    pspec.lz = 0.1;
    pspec.periodic_axes = {true, true, true};
    Mesh pbox = BoxMeshGenerator(pspec).build();

    StateField states(static_cast<std::size_t>(pbox.n_cells));
    for (long long c = 0; c < pbox.n_cells; ++c) {
      const double x = pbox.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
      const double y = pbox.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
      const double u = 10.0 + 2.0 * std::sin(2.0 * M_PI * y);
      const double v = 1.5 * std::cos(2.0 * M_PI * x);
      states[static_cast<std::size_t>(c)] =
          gas.to_conservative(Primitive{1.2, u, v, 0.0, 101325.0, 0.0, 0.0});
    }

    auto sum_conserved = [&](const StateField& sf) {
      Flux5 tot{};
      for (long long c = 0; c < pbox.n_cells; ++c) {
        const double vol = pbox.cell_volume[static_cast<std::size_t>(c)];
        const Conservative& u = sf[static_cast<std::size_t>(c)];
        tot.mass += vol * u.rho;
        tot.mx += vol * u.rho_u;
        tot.my += vol * u.rho_v;
        tot.mz += vol * u.rho_w;
        tot.energy += vol * u.rho_E;
      }
      return tot;
    };

    const Flux5 before = sum_conserved(states);
    BoundarySet bcs;
    EquationSystem eq(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::make_unique<ViscousTerm>(
            std::make_unique<LeastSquaresGradient>(pbox),
            std::make_unique<ConstantViscosity>(1.0e-2),
            std::make_unique<LaminarModel>()),
        nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));

    Solver solver(pbox, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    StepReport rep = solver.run(states, {.max_steps = 15, .residual_tol = 0.0});
    GATE_CHECK(!rep.local_time);
    GATE_CHECK(!rep.aborted);

    const Flux5 after = sum_conserved(states);
    GATE_CHECK(std::fabs(after.mass - before.mass) / before.mass < 1e-12);
    GATE_CHECK(std::fabs(after.mx - before.mx) / std::fmax(1.0, std::fabs(before.mx)) < 1e-12);
    GATE_CHECK(std::fabs(after.my - before.my) / std::fmax(1.0, std::fabs(before.my)) < 1e-12);
    GATE_CHECK(std::fabs(after.energy - before.energy) / before.energy < 1e-12);
  }

  std::cout << "s5_navier_gate: ALL PASS\n";
  return 0;
}
