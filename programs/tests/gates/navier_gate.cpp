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
#include "rans/core/parallel_for.hpp"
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
#include "rans/solver/grid_sequencing.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/block_linalg.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/time/newton_krylov_integrator.hpp"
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

    // 4c. Freestream preservation for Blazek FarfieldMode::OutflowPressure and InflowMode variants
    BoxSpec fspec{.nx = 6, .ny = 4, .nz = 1, .lx = 1.0, .ly = 0.5, .lz = 0.1};
    fspec.patch_names = {"inflow", "outflow", "symmetry", "farfield", "zmin", "zmax"};
    fspec.periodic_axes = {false, false, true};
    Mesh fbox = BoxMeshGenerator(fspec).build();
    const StateField fst = make_uniform_field(
        fbox.n_cells, gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
    for (const InflowMode im : {InflowMode::Riemann, InflowMode::TotalConditions, InflowMode::FixedVelocityTemp}) {
      BoundarySet fbcs;
      fbcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs, im));
      fbcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
      fbcs.add("farfield", std::make_unique<FarfieldBc>(fs, FarfieldMode::OutflowPressure));
      fbcs.add("symmetry", std::make_unique<SlipWallBc>());
      EquationSystem feq(
          std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                         std::make_unique<LowMachRoeFlux>()),
          std::make_unique<ViscousTerm>(
              std::make_unique<LeastSquaresGradient>(fbox),
              std::make_unique<ConstantViscosity>(nu_inf * rho_inf),
              std::make_unique<LaminarModel>()),
          nullptr, std::move(fbcs), std::make_unique<SteadyLocalTimeTerm>(8.0));
      ResidualWorkspace fws;
      feq.evaluate(fbox, gas, fst, fws);
      const double scale = std::fmax(1.0, p_inf * U_inf * 10.0);
      GATE_CHECK(fws.linf_norm(fbox) / scale < 1e-12);
    }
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
    GATE_CHECK(std::fabs((after.energy - before.energy) + rep.boundary_integral.energy) / before.energy < 1e-12);
  }

  // 6. NewtonKrylovIntegrator + LineSgsPreconditioner + Grid Sequencing (SER/PTC/Block-Thomas)
  {
    // 6a. Block-tridiagonal solver exactness check
    const int ny = 4;
    std::vector<M5> B(ny), L(ny), U(ny), K(ny), Bp_inv(ny);
    for (int j = 0; j < ny; ++j) {
      m5_identity(B[j]);
      for (int r = 0; r < 5; ++r) B[j][static_cast<std::size_t>(r * 5 + r)] = 4.0;
      m5_identity(L[j]);
      m5_identity(U[j]);
      for (int r = 0; r < 5; ++r) {
        L[j][static_cast<std::size_t>(r * 5 + r)] = -1.0;
        U[j][static_cast<std::size_t>(r * 5 + r)] = -0.5;
      }
    }
    GATE_CHECK(factor_block_tridiagonal(ny, B.data(), L.data(), U.data(), K.data(), Bp_inv.data()));
    std::vector<double> x_true(static_cast<std::size_t>(ny) * 5), rhs(static_cast<std::size_t>(ny) * 5, 0.0);
    for (std::size_t i = 0; i < x_true.size(); ++i) x_true[i] = 0.2 * static_cast<double>(i + 1);
    for (int j = 0; j < ny; ++j) {
      for (int r = 0; r < 5; ++r) {
        rhs[static_cast<std::size_t>(j * 5 + r)] += 4.0 * x_true[static_cast<std::size_t>(j * 5 + r)];
        if (j > 0) rhs[static_cast<std::size_t>(j * 5 + r)] -= x_true[static_cast<std::size_t>((j - 1) * 5 + r)];
        if (j + 1 < ny) rhs[static_cast<std::size_t>(j * 5 + r)] -= 0.5 * x_true[static_cast<std::size_t>((j + 1) * 5 + r)];
      }
    }
    std::vector<double> x_sol(x_true.size(), 0.0);
    std::vector<std::array<double, 5>> work(ny);
    solve_block_tridiagonal(ny, K.data(), U.data(), Bp_inv.data(), rhs.data(), 5, x_sol.data(), work.data());
    for (std::size_t i = 0; i < x_true.size(); ++i) {
      GATE_CHECK(std::fabs(x_sol[i] - x_true[i]) < 1e-13);
    }

    // 6b. Mini flat plate with NewtonKrylovIntegrator (Line-SGS/SER) + Grid Sequencing 16x12 -> 32x24
    const double U_inf = 39.5326, T_inf = 388.889, p_inf = 41368.54, nu_inf = 6.042817e-5;
    const double rho_inf = p_inf / (gas.R() * T_inf);
    const double mu0 = rho_inf * nu_inf;
    Mesh coarse = FlatPlateGenerator({.nx = 16, .ny = 12, .nz = 1, .L = 0.3048, .U = U_inf, .nu = nu_inf}).build();
    FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
    auto make_plate_eq = [&](const Mesh& m) {
      BoundarySet bcs;
      bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
      bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
      bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
      bcs.add("symmetry", std::make_unique<SlipWallBc>());
      bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
      return EquationSystem(
          std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                         std::make_unique<RoeFlux>()),
          std::make_unique<ViscousTerm>(
              std::make_unique<LeastSquaresGradient>(m),
              std::make_unique<ConstantViscosity>(mu0),
              std::make_unique<LaminarModel>()),
          nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(8.0));
    };

    StateField cstates = make_uniform_field(
        coarse.n_cells, gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
    Solver warm_solver(coarse, gas, make_plate_eq(coarse), std::make_unique<LusgsIntegrator>(1.0));
    StepReport wrep = warm_solver.run(cstates, {.max_steps = 50, .residual_tol = 1e-12});
    GATE_CHECK(!wrep.aborted);

    auto line_pre = std::make_unique<LineSgsPreconditioner>();
    const LineSgsPreconditioner* line_ptr = line_pre.get();
    NewtonKrylovConfig nk_cfg;
    nk_cfg.gmres.restart = 120;
    nk_cfg.gmres.max_iter = 120;
    Solver nk_solver(coarse, gas, make_plate_eq(coarse),
                     std::make_unique<NewtonKrylovIntegrator>(nk_cfg, std::move(line_pre)));
    StepReport nrep = nk_solver.run(cstates, {.max_steps = 10, .residual_tol = 1e-8});
    std::cout << "Mini-plate Newton-Krylov: init=" << nrep.initial_residual_l2
              << " final=" << nrep.final_residual_l2
              << " steps=" << nrep.steps << " grid=" << line_ptr->inferred_nx() << "x"
              << line_ptr->inferred_ny() << "\n";
    GATE_CHECK(!nrep.aborted);
    GATE_CHECK(line_ptr->inferred_nx() == 16 && line_ptr->inferred_ny() == 12);
    GATE_CHECK(nrep.final_residual_l2 < nrep.initial_residual_l2 * 0.5);

    Mesh fine = FlatPlateGenerator({.nx = 32, .ny = 24, .nz = 1, .L = 0.3048, .U = U_inf, .nu = nu_inf}).build();
    StateField fstates = interpolate_structured_states(coarse, 16, 12, cstates, fine, 32, 24, gas);
    GATE_CHECK(static_cast<long long>(fstates.size()) == fine.n_cells);
    for (long long c = 0; c < fine.n_cells; ++c) {
      const Primitive pw = gas.to_primitive(fstates[static_cast<std::size_t>(c)], c);
      GATE_CHECK(pw.rho > 0.0 && pw.p > 0.0 && pw.T > 0.0);
    }
  }

  // 7. 2-pass 流束集約のピン（docs/superpowers/plans/2026-11-19-s5-performance.md Task 6 Step 5）:
  //    (a) 全面周期メッシュ + 一様状態で、非粘性流束残差の総和が(telescoping で)0。
  //        周期ペアの寄与が重複/欠損すると総和は O(ρuA) で外れる。
  //    (b) 並列流束ループ内の非物理面状態が exception_ptr 経由で呼び出し元に届く
  //        （OpenMP 領域から例外は直接送出できないため、退避→再送出の実装を検証）。
  {
    BoxSpec tspec;
    tspec.nx = 128;
    tspec.ny = 64;
    tspec.nz = 1;
    tspec.lx = 1.28;
    tspec.ly = 0.64;
    tspec.lz = 0.01;
    tspec.periodic_axes = {true, true, true};
    Mesh tbox = BoxMeshGenerator(tspec).build();
    GATE_CHECK(!tbox.periodic_pairs.empty());
    const std::size_t nf = tbox.faces.size();
    const std::size_t nc = static_cast<std::size_t>(tbox.n_cells);
    GATE_CHECK(tbox.n_interior_faces >= 4 * 2048);  // 実効スレッド数が 2 以上になる規模

    StateField tstates(nc, gas.to_conservative(Primitive{1.2, 60.0, 0.0, 0.0, 101325.0, 300.0, 0.0}));
    std::vector<Primitive> tprim(nc);
    gas.to_primitive_batch(tstates, tprim);
    std::vector<Conservative> qL(nf), qR(nf);
    std::vector<Primitive> wL(nf), wR(nf);
    FirstOrderReconstructor trecon;
    trecon.reconstruct_faces(tbox, gas, tstates, tprim, qL, qR, wL, wR);

    set_thread_env(6);
    ResidualWorkspace tws;
    tws.resize(tbox.n_cells, static_cast<long long>(nf));
    tws.clear();
    RoeFlux tflux;
    tflux.compute_faces(tbox, gas, qL, qR, wL, wR, tws);

    double scale = 0.0, total_mass = 0.0, total_mx = 0.0;
    for (long long f = 0; f < tbox.n_interior_faces; ++f) {
      const Flux5& ff = tws.face_flux[static_cast<std::size_t>(f)];
      scale += std::fmax(std::fabs(ff.mass), std::fabs(ff.mx));
    }
    for (const PeriodicPair& pp : tbox.periodic_pairs) {
      const Flux5& ff = tws.face_flux[static_cast<std::size_t>(pp.face_a)];
      scale += std::fmax(std::fabs(ff.mass), std::fabs(ff.mx));
    }
    for (long long c = 0; c < tbox.n_cells; ++c) {
      const Flux5& r = tws.residual[static_cast<std::size_t>(c)];
      total_mass += r.mass;
      total_mx += r.mx;
    }
    GATE_CHECK(scale > 0.0);
    GATE_CHECK(std::fabs(total_mass) <= 1e-10 * scale);
    GATE_CHECK(std::fabs(total_mx) <= 1e-10 * scale);

    // (b) LowMachRoeFlux 6 スレッド vs 1 スレッド ビット一致確認
    LowMachRoeFlux lmflux;
    ResidualWorkspace tws_lm1, tws_lm6;
    tws_lm1.resize(tbox.n_cells, static_cast<long long>(nf));
    tws_lm6.resize(tbox.n_cells, static_cast<long long>(nf));
    tws_lm1.clear();
    tws_lm6.clear();
    set_thread_env(1);
    lmflux.compute_faces(tbox, gas, qL, qR, wL, wR, tws_lm1);
    set_thread_env(6);
    lmflux.compute_faces(tbox, gas, qL, qR, wL, wR, tws_lm6);
    for (long long c = 0; c < tbox.n_cells; ++c) {
      const std::size_t ic = static_cast<std::size_t>(c);
      const Flux5 &a = tws_lm1.residual[ic], &b = tws_lm6.residual[ic];
      GATE_CHECK(a.mass == b.mass && a.mx == b.mx && a.my == b.my &&
                 a.mz == b.mz && a.energy == b.energy);
    }

    // (c) VanAlbadaLimiter 6 スレッド vs 1 スレッド ビット一致確認（非一様状態）
    StateField va_states(nc);
    for (long long c = 0; c < tbox.n_cells; ++c) {
      const std::size_t ic = static_cast<std::size_t>(c);
      const double xc = tbox.cell_centroid[3 * ic + 0];
      const double yc = tbox.cell_centroid[3 * ic + 1];
      va_states[ic] = gas.to_conservative(Primitive{
          1.2 + 0.05 * std::sin(5.0 * xc) * std::cos(7.0 * yc),
          60.0 + 3.0 * std::cos(4.0 * xc), 0.5, 0.0,
          101325.0 + 200.0 * std::sin(3.0 * yc), 300.0, 0.0});
    }
    std::vector<Primitive> va_prim(nc), va_wL1(nf), va_wR1(nf), va_wL6(nf), va_wR6(nf);
    gas.to_primitive_batch(va_states, va_prim);
    std::vector<Conservative> va_qL1(nf), va_qR1(nf), va_qL6(nf), va_qR6(nf);
    MusclReconstructor va_recon1(std::make_unique<VanAlbadaLimiter>(1.0), 1.0 / 3.0);
    MusclReconstructor va_recon6(std::make_unique<VanAlbadaLimiter>(1.0), 1.0 / 3.0);
    set_thread_env(1);
    va_recon1.reconstruct_faces(tbox, gas, va_states, va_prim, va_qL1, va_qR1, va_wL1, va_wR1);
    set_thread_env(6);
    va_recon6.reconstruct_faces(tbox, gas, va_states, va_prim, va_qL6, va_qR6, va_wL6, va_wR6);
    for (std::size_t f = 0; f < nf; ++f) {
      GATE_CHECK(va_wL1[f].rho == va_wL6[f].rho && va_wR1[f].rho == va_wR6[f].rho);
      GATE_CHECK(va_wL1[f].u == va_wL6[f].u && va_wR1[f].u == va_wR6[f].u);
      GATE_CHECK(va_wL1[f].p == va_wL6[f].p && va_wR1[f].p == va_wR6[f].p);
    }

    // (d) 内面 1 枚の wR を非物理化して 6 スレッド領域で評価 → NonPositiveState が届く。
    wR[static_cast<std::size_t>(tbox.n_interior_faces) - 1].rho = -1.0;
    tws_lm6.clear();
    bool caught = false, right_code = false;
    try {
      lmflux.compute_faces(tbox, gas, qL, qR, wL, wR, tws_lm6);
    } catch (const SolverError& e) {
      caught = true;
      right_code = (e.code == ErrCode::NonPositiveState);
    }
    set_thread_env(1);
    GATE_CHECK(caught && right_code);
  }

  std::cout << "s5_navier_gate: ALL PASS\n";
  return 0;
}
