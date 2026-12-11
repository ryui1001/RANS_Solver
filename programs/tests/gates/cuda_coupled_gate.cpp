// ============================================================================
// ① 役割 (Role):
//    CUDA 強連成バックエンド（CudaTurbTransport / CudaCoupledNewtonKrylovSolver）の
//    統合 Gate テスト。
//    - SA (NV=6, SA-neg 負値セル含む) CPU vs GPU 残差相対 L2 誤差 < 1e-12
//    - SST (NV=7, ln(ω) および生 ω 両モード) CPU vs GPU 残差相対 L2 誤差 < 1e-12
//    - GPU 常駐 強連成 JFNK (NV=6 SA-neg / NV=7 SST k-ln(ω), Decoupled & FullBlock)
//      の残差低下・物理正値性検証
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - test_sa_parity()
//    - test_sst_parity(bool use_log_omega)
//    - test_coupled_jfnk_convergence()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §5
// ============================================================================
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;
using namespace rans::cuda;

inline double flux_comp(const Flux5& f, int m) {
  switch (m) {
    case 0: return f.mass;
    case 1: return f.mx;
    case 2: return f.my;
    case 3: return f.mz;
    case 4: return f.energy;
  }
  return 0.0;
}

struct CoupledTestCase {
  Mesh mesh;
  WallDistanceField wall_dist;
  IdealGas gas{1.4, 287.05, 0.72};
  FreestreamState fs{};
  double mu = 1.7894e-5;
  double nu_inf = 1.5e-5;
  StateField states;
  std::vector<BoundaryPatchDesc> patch_descs;
};

CoupledTestCase make_flat_plate(int nx, int ny, bool stretched = true) {
  CoupledTestCase s;
  FlatPlateSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = 1;
  if (stretched) {
    spec.eta = blasius_eta_nodes(ny);
  } else {
    spec.eta.resize(static_cast<std::size_t>(ny + 1));
    for (int j = 0; j <= ny; ++j) {
      spec.eta[static_cast<std::size_t>(j)] =
          static_cast<double>(j) / static_cast<double>(ny);
    }
  }
  s.mesh = FlatPlateGenerator(spec).build();
  WallDistance wd_calc(WallDistanceSpec{{"plate"}});
  s.wall_dist = wd_calc.compute(s.mesh);
  s.fs.p = 101325.0;
  s.fs.T = 300.0;
  s.fs.u = spec.U;
  s.fs.v = 0.0;
  s.fs.w = 0.0;

  const double rho_inf = s.fs.p / (s.gas.R() * s.fs.T);
  s.mu = rho_inf * spec.nu;
  s.nu_inf = spec.nu;

  s.states.resize(static_cast<std::size_t>(s.mesh.n_cells));
  for (long long c = 0; c < s.mesh.n_cells; ++c) {
    const double x = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    Primitive w{};
    w.rho = rho_inf * (1.0 + 0.02 * std::sin(8.0 * x) * std::cos(15.0 * y));
    w.u = s.fs.u * (0.25 + 0.75 * std::tanh(80.0 * y));
    w.v = 0.02 * s.fs.u * std::sin(5.0 * x) * std::sin(10.0 * y);
    w.w = 0.0;
    w.p = s.fs.p * (1.0 + 0.01 * std::cos(5.0 * x));
    w.T = w.p / (w.rho * s.gas.R());
    w.a = std::sqrt(s.gas.gamma() * w.p / w.rho);
    s.states[static_cast<std::size_t>(c)] = s.gas.to_conservative(w);
  }

  s.patch_descs = {
      {"plate", BcKind::NoSlipAdiabatic, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"inflow", BcKind::InflowRiemann, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"outflow", BcKind::OutflowPressure, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"farfield", BcKind::FarfieldRiemann, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"symmetry", BcKind::SlipWall, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
  };
  return s;
}

ResidualConfig make_res_cfg(const CoupledTestCase& s) {
  ResidualConfig rc;
  rc.gamma = s.gas.gamma();
  rc.R = s.gas.R();
  rc.Pr = s.gas.Pr();
  rc.flux = FluxKind::Slau;
  rc.first_order = false;
  rc.muscl_kappa = 1.0 / 3.0;
  rc.limiter = LimiterKind::Venkatakrishnan;
  rc.vk_k = 5.0;
  rc.bnd_grad_extrap = true;
  rc.enable_viscous = true;
  rc.visc_kind = ViscosityKind::Constant;
  rc.mu_const = s.mu;
  rc.cfl = 1.0;
  return rc;
}

EquationSystem make_cpu_eq_with_turb(const CoupledTestCase& s,
                                     std::unique_ptr<TurbulenceModel> turb_model) {
  auto lim = std::make_unique<VenkatakrishnanLimiter>(5.0);
  auto recon = std::make_unique<MusclReconstructor>(std::move(lim), 1.0 / 3.0, false, true);
  auto flux = std::make_unique<SlauFlux>();
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
  auto grad = std::make_unique<LeastSquaresGradient>(s.mesh);
  auto visc_model = std::make_unique<ConstantViscosity>(s.mu);
  auto visc = std::make_unique<ViscousTerm>(std::move(grad), std::move(visc_model),
                                            std::move(turb_model));
  BoundarySet bcs;
  bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  bcs.add("inflow", std::make_unique<SubsonicInflowBc>(s.fs, InflowMode::Riemann));
  bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(s.fs.p));
  bcs.add("farfield", std::make_unique<FarfieldBc>(s.fs, FarfieldMode::Riemann));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  auto time_term = std::make_unique<SteadyLocalTimeTerm>(1.0);
  return EquationSystem(std::move(inv), std::move(visc), nullptr, std::move(bcs),
                        std::move(time_term));
}

bool test_sa_parity(bool use_ft2, bool sa_neg) {
  auto s = make_flat_plate(28, 20);
  const std::size_t nc = static_cast<std::size_t>(s.mesh.n_cells);

  TurbField turb;
  turb.resize(nc, 1);
  auto nh = turb.scalar(0);
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = s.mesh.cell_centroid[3 * c + 0];
    const double y = s.mesh.cell_centroid[3 * c + 1];
    double val = 3.0 * s.nu_inf * (0.3 + 1.2 * std::tanh(40.0 * y)) *
                 (1.0 + 0.15 * std::sin(7.0 * x));
    if (sa_neg && (c % 23 == 0)) val = -0.5 * s.nu_inf;  // exercise SA-neg branch
    nh[c] = val;
  }

  // CPU SA model + EquationSystem + ScalarTransport
  auto sa_for_visc = std::make_unique<SaModel>(turb, s.wall_dist, use_ft2, sa_neg);
  SaModel sa_for_src(turb, s.wall_dist, use_ft2, sa_neg);
  auto eq = make_cpu_eq_with_turb(s, std::move(sa_for_visc));
  ResidualWorkspace ws;
  ws.resize(s.mesh.n_cells, static_cast<long long>(s.mesh.faces.size()));
  eq.evaluate_residual_only(s.mesh, s.gas, s.states, ws);

  TurbBcSet bc_set;
  bc_set.add("plate", std::make_unique<TurbWallZeroBc>());
  bc_set.add("inflow", std::make_unique<TurbInletRatioBc>(3.0));
  bc_set.add("farfield", std::make_unique<TurbInletRatioBc>(3.0));

  ScalarTransport transport(s.mesh, s.gas, s.wall_dist,
                            std::make_unique<FirstOrderScalarReconstructor>());
  transport.set_source(&sa_for_src);
  transport.set_bc(&bc_set);

  std::vector<Primitive> prim(nc);
  for (std::size_t c = 0; c < nc; ++c) prim[c] = s.gas.to_primitive(s.states[c]);
  const std::vector<double> r_turb_cpu =
      transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 0);

  // GPU
  std::vector<TurbPatchDesc> turb_bc0 = {
      {"plate", TurbBcKind::WallZero, 0.0},
      {"inflow", TurbBcKind::InletRatio, 3.0},
      {"farfield", TurbBcKind::InletRatio, 3.0},
  };
  DeviceMesh dmesh = DeviceMesh::upload(s.mesh, s.patch_descs, true, &s.wall_dist, turb_bc0);
  CudaResidualEvaluator res_gpu(dmesh, make_res_cfg(s));
  CudaLineSgsPreconditioner pre_gpu(dmesh, s.gas.gamma(), s.gas.R());
  TurbTransportConfig tcfg;
  tcfg.model = TurbModelKind::Sa;
  tcfg.sa_use_ft2 = use_ft2;
  tcfg.sa_neg = sa_neg;
  tcfg.gamma = s.gas.gamma();
  tcfg.R = s.gas.R();
  CudaTurbTransport turb_gpu(dmesh, tcfg);
  CudaCoupledNewtonKrylovSolver nk_gpu(res_gpu, pre_gpu, &turb_gpu);

  std::vector<Flux5> r_mean_gpu;
  std::vector<double> r_turb_gpu;
  nk_gpu.evaluate_coupled(s.states, &turb, r_mean_gpu, &r_turb_gpu);

  double mean_err2 = 0.0, mean_ref2 = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    for (int m = 0; m < 5; ++m) {
      const double a = flux_comp(ws.residual[c], m);
      const double b = flux_comp(r_mean_gpu[c], m);
      mean_err2 += (a - b) * (a - b);
      mean_ref2 += a * a;
    }
  }
  const double mean_rel = std::sqrt(mean_err2 / std::max(mean_ref2, 1e-30));

  double turb_err2 = 0.0, turb_ref2 = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double a = r_turb_cpu[c];
    const double b = r_turb_gpu[c];
    turb_err2 += (a - b) * (a - b);
    turb_ref2 += a * a;
  }
  const double turb_rel = std::sqrt(turb_err2 / std::max(turb_ref2, 1e-30));

  std::cout << "[cuda_coupled_gate] SA (ft2=" << use_ft2 << ", sa_neg=" << sa_neg
            << ") parity: mean_rel_L2=" << mean_rel << ", turb_rel_L2=" << turb_rel << "\n";
  return (mean_rel < 1e-12) && (turb_rel < 1e-12);
}

bool test_sst_parity(bool use_log_omega) {
  auto s = make_flat_plate(28, 20);
  const std::size_t nc = static_cast<std::size_t>(s.mesh.n_cells);

  const double k_inf = 1.0e-3 * s.fs.u * s.fs.u;
  const double w_inf = 5.0 * s.fs.u;
  const double lw_inf = std::log(w_inf);

  TurbField turb;
  turb.resize(nc, 2);
  auto k_arr = turb.scalar(0);
  auto w_arr = turb.scalar(1);
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = s.mesh.cell_centroid[3 * c + 0];
    const double y = s.mesh.cell_centroid[3 * c + 1];
    k_arr[c] = k_inf * (0.2 + 1.5 * std::tanh(50.0 * y)) * (1.0 + 0.1 * std::sin(6.0 * x));
    const double w_val = w_inf * (1.0 + 10.0 * std::exp(-60.0 * y)) * (1.0 + 0.08 * std::cos(5.0 * x));
    w_arr[c] = use_log_omega ? std::log(w_val) : w_val;
  }

  auto sst_for_visc = std::make_unique<SstModel>(turb, s.wall_dist, SstModel::kMinOmega, use_log_omega);
  SstModel sst_for_src(turb, s.wall_dist, SstModel::kMinOmega, use_log_omega);
  auto eq = make_cpu_eq_with_turb(s, std::move(sst_for_visc));
  ResidualWorkspace ws;
  ws.resize(s.mesh.n_cells, static_cast<long long>(s.mesh.faces.size()));
  eq.evaluate_residual_only(s.mesh, s.gas, s.states, ws);

  TurbBcSet bc_k, bc_w;
  bc_k.add("plate", std::make_unique<TurbWallZeroBc>());
  bc_k.add("inflow", std::make_unique<TurbInletFixedBc>(k_inf));
  bc_k.add("farfield", std::make_unique<TurbInletFixedBc>(k_inf));

  if (use_log_omega) {
    bc_w.add("plate", std::make_unique<TurbWallLogOmegaBc>(0.075));
    bc_w.add("inflow", std::make_unique<TurbInletFixedBc>(lw_inf, true));
    bc_w.add("farfield", std::make_unique<TurbInletFixedBc>(lw_inf, true));
  } else {
    bc_w.add("plate", std::make_unique<TurbWallOmegaBc>(0.075));
    bc_w.add("inflow", std::make_unique<TurbInletFixedBc>(w_inf));
    bc_w.add("farfield", std::make_unique<TurbInletFixedBc>(w_inf));
  }

  ScalarTransport transport(s.mesh, s.gas, s.wall_dist,
                            std::make_unique<FirstOrderScalarReconstructor>());
  transport.set_multi_source(&sst_for_src);
  transport.set_bc(0, &bc_k);
  transport.set_bc(1, &bc_w);

  std::vector<Primitive> prim(nc);
  for (std::size_t c = 0; c < nc; ++c) prim[c] = s.gas.to_primitive(s.states[c]);
  const std::vector<double> r_k_cpu =
      transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 0);
  const std::vector<double> r_w_cpu =
      transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 1);

  // GPU
  std::vector<TurbPatchDesc> turb_bc0 = {
      {"plate", TurbBcKind::WallZero, 0.0},
      {"inflow", TurbBcKind::InletFixed, k_inf},
      {"farfield", TurbBcKind::InletFixed, k_inf},
  };
  std::vector<TurbPatchDesc> turb_bc1 = {
      {"plate", use_log_omega ? TurbBcKind::WallLogOmega : TurbBcKind::WallOmega, 0.075},
      {"inflow", TurbBcKind::InletFixed, use_log_omega ? lw_inf : w_inf},
      {"farfield", TurbBcKind::InletFixed, use_log_omega ? lw_inf : w_inf},
  };
  DeviceMesh dmesh =
      DeviceMesh::upload(s.mesh, s.patch_descs, true, &s.wall_dist, turb_bc0, turb_bc1);
  CudaResidualEvaluator res_gpu(dmesh, make_res_cfg(s));
  CudaLineSgsPreconditioner pre_gpu(dmesh, s.gas.gamma(), s.gas.R());
  TurbTransportConfig tcfg;
  tcfg.model = TurbModelKind::Sst;
  tcfg.sst_use_log_omega = use_log_omega;
  tcfg.gamma = s.gas.gamma();
  tcfg.R = s.gas.R();
  CudaTurbTransport turb_gpu(dmesh, tcfg);
  CudaCoupledNewtonKrylovSolver nk_gpu(res_gpu, pre_gpu, &turb_gpu);

  std::vector<Flux5> r_mean_gpu;
  std::vector<double> r_turb_gpu;
  nk_gpu.evaluate_coupled(s.states, &turb, r_mean_gpu, &r_turb_gpu);

  double mean_err2 = 0.0, mean_ref2 = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    for (int m = 0; m < 5; ++m) {
      const double a = flux_comp(ws.residual[c], m);
      const double b = flux_comp(r_mean_gpu[c], m);
      mean_err2 += (a - b) * (a - b);
      mean_ref2 += a * a;
    }
  }
  const double mean_rel = std::sqrt(mean_err2 / std::max(mean_ref2, 1e-30));

  double k_err2 = 0.0, k_ref2 = 0.0, w_err2 = 0.0, w_ref2 = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double dk = r_k_cpu[c] - r_turb_gpu[0 * nc + c];
    k_err2 += dk * dk;
    k_ref2 += r_k_cpu[c] * r_k_cpu[c];
    const double dw = r_w_cpu[c] - r_turb_gpu[1 * nc + c];
    w_err2 += dw * dw;
    w_ref2 += r_w_cpu[c] * r_w_cpu[c];
  }
  const double k_rel = std::sqrt(k_err2 / std::max(k_ref2, 1e-30));
  const double w_rel = std::sqrt(w_err2 / std::max(w_ref2, 1e-30));

  std::cout << "[cuda_coupled_gate] SST (log_omega=" << use_log_omega
            << ") parity: mean_rel_L2=" << mean_rel << ", k_rel_L2=" << k_rel
            << ", w_rel_L2=" << w_rel << "\n";
  return (mean_rel < 1e-12) && (k_rel < 1e-12) && (w_rel < 1e-12);
}

bool test_coupled_jfnk_sa(CoupledPrecondKind mode) {
  const bool is_decoupled = (mode == CoupledPrecondKind::Decoupled);
  auto s = make_flat_plate(is_decoupled ? 24 : 16, is_decoupled ? 16 : 12, is_decoupled);
  const std::size_t nc = static_cast<std::size_t>(s.mesh.n_cells);
  TurbField turb;
  turb.resize(nc, 1);
  for (std::size_t c = 0; c < nc; ++c) {
    const double y = s.mesh.cell_centroid[3 * c + 1];
    turb.scalar(0)[c] = is_decoupled ? (3.0 * s.nu_inf * std::tanh(50.0 * y)) : (3.0 * s.nu_inf);
  }

  std::vector<TurbPatchDesc> turb_bc0 = {
      {"plate", TurbBcKind::WallZero, 0.0},
      {"inflow", TurbBcKind::InletRatio, 3.0},
      {"farfield", TurbBcKind::InletRatio, 3.0},
  };
  DeviceMesh dmesh = DeviceMesh::upload(s.mesh, s.patch_descs, true, &s.wall_dist, turb_bc0);
  auto rcfg = make_res_cfg(s);
  rcfg.first_order = !is_decoupled;
  CudaResidualEvaluator res_gpu(dmesh, rcfg);
  CudaLineSgsPreconditioner pre_gpu(dmesh, s.gas.gamma(), s.gas.R());
  TurbTransportConfig tcfg;
  tcfg.model = TurbModelKind::Sa;
  tcfg.sa_use_ft2 = false;
  tcfg.sa_neg = true;
  tcfg.gamma = s.gas.gamma();
  tcfg.R = s.gas.R();
  CudaTurbTransport turb_gpu(dmesh, tcfg);

  CoupledNkConfig nk_cfg;
  nk_cfg.precond_mode = mode;
  nk_cfg.cfl0 = (mode == CoupledPrecondKind::Decoupled) ? 10.0 : 5.0;
  nk_cfg.cfl_growth = 2.0;
  nk_cfg.max_steps = 50;
  nk_cfg.gmres_restart = 60;
  nk_cfg.gmres_max_iter = 60;
  nk_cfg.gmres_tol = 1e-2;
  nk_cfg.allow_negative_turb0 = true;

  CudaCoupledNewtonKrylovSolver nk_gpu(res_gpu, pre_gpu, &turb_gpu, nk_cfg);
  const auto rep = nk_gpu.solve(s.states, &turb);
  const double ratio = rep.final_residual / std::max(rep.initial_residual, 1e-30);
  std::cout << "[cuda_coupled_gate] GPU SA-neg JFNK ("
            << (is_decoupled ? "Decoupled" : "FullBlock")
            << "): steps=" << rep.steps << ", init=" << rep.initial_residual
            << ", final=" << rep.final_residual << ", ratio=" << ratio
            << ", mv=" << rep.total_matvecs << ", ms=" << rep.total_ms << "\n";
  return !rep.aborted && std::isfinite(rep.final_residual) && (ratio < 0.2);
}

bool test_coupled_jfnk_sst(CoupledPrecondKind mode) {
  auto s = make_flat_plate(16, 12, /*stretched=*/false);
  const std::size_t nc = static_cast<std::size_t>(s.mesh.n_cells);

  const double k_inf = 1.0e-4 * s.fs.u * s.fs.u;
  const double w_inf = 5.0 * s.fs.u;
  const double lw_inf = std::log(w_inf);
  TurbField turb;
  turb.resize(nc, 2);
  for (std::size_t c = 0; c < nc; ++c) {
    const double y = s.mesh.cell_centroid[3 * c + 1];
    turb.scalar(0)[c] = k_inf * (0.2 + 0.8 * std::tanh(30.0 * y));
    turb.scalar(1)[c] = std::log(w_inf * (1.0 + 5.0 * std::exp(-30.0 * y)));
  }

  std::vector<TurbPatchDesc> turb_bc0 = {
      {"plate", TurbBcKind::WallZero, 0.0},
      {"inflow", TurbBcKind::InletFixed, k_inf},
      {"farfield", TurbBcKind::InletFixed, k_inf},
  };
  std::vector<TurbPatchDesc> turb_bc1 = {
      {"plate", TurbBcKind::WallLogOmega, 0.075},
      {"inflow", TurbBcKind::InletFixed, lw_inf},
      {"farfield", TurbBcKind::InletFixed, lw_inf},
  };
  DeviceMesh dmesh =
      DeviceMesh::upload(s.mesh, s.patch_descs, true, &s.wall_dist, turb_bc0, turb_bc1);
  auto rcfg = make_res_cfg(s);
  rcfg.first_order = true;
  CudaResidualEvaluator res_gpu(dmesh, rcfg);
  CudaLineSgsPreconditioner pre_gpu(dmesh, s.gas.gamma(), s.gas.R());
  TurbTransportConfig tcfg;
  tcfg.model = TurbModelKind::Sst;
  tcfg.sst_use_log_omega = true;
  tcfg.gamma = s.gas.gamma();
  tcfg.R = s.gas.R();
  CudaTurbTransport turb_gpu(dmesh, tcfg);

  CoupledNkConfig nk_cfg;
  nk_cfg.precond_mode = mode;
  nk_cfg.cfl0 = (mode == CoupledPrecondKind::Decoupled) ? 10.0 : 5.0;
  nk_cfg.cfl_growth = 2.0;
  nk_cfg.max_steps = 25;
  nk_cfg.gmres_restart = 60;
  nk_cfg.gmres_max_iter = 60;
  nk_cfg.gmres_tol = 1e-2;
  nk_cfg.allow_negative_turb0 = false;
  nk_cfg.allow_negative_turb1 = true;

  CudaCoupledNewtonKrylovSolver nk_gpu(res_gpu, pre_gpu, &turb_gpu, nk_cfg);
  const auto rep = nk_gpu.solve(s.states, &turb);
  const double ratio = rep.final_residual / std::max(rep.initial_residual, 1e-30);
  std::cout << "[cuda_coupled_gate] GPU SST k-ln(w) JFNK ("
            << (mode == CoupledPrecondKind::Decoupled ? "Decoupled" : "FullBlock")
            << "): steps=" << rep.steps << ", init=" << rep.initial_residual
            << ", final=" << rep.final_residual << ", ratio=" << ratio
            << ", mv=" << rep.total_matvecs << ", ms=" << rep.total_ms << "\n";
  return !rep.aborted && std::isfinite(rep.final_residual) && (ratio < 0.2);
}

}  // namespace

int main() {
  bool ok = true;
  ok = test_sa_parity(/*use_ft2=*/false, /*sa_neg=*/true) && ok;
  ok = test_sa_parity(/*use_ft2=*/true, /*sa_neg=*/false) && ok;
  ok = test_sst_parity(/*use_log_omega=*/true) && ok;
  ok = test_sst_parity(/*use_log_omega=*/false) && ok;
  ok = test_coupled_jfnk_sa(CoupledPrecondKind::Decoupled) && ok;
  ok = test_coupled_jfnk_sa(CoupledPrecondKind::FullBlock) && ok;
  ok = test_coupled_jfnk_sst(CoupledPrecondKind::Decoupled) && ok;
  ok = test_coupled_jfnk_sst(CoupledPrecondKind::FullBlock) && ok;
  if (!ok) {
    std::cerr << "[cuda_coupled_gate] FAILED\n";
    return 1;
  }
  std::cout << "[cuda_coupled_gate] ALL PASSED\n";
  return 0;
}
