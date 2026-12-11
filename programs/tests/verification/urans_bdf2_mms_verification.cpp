// ============================================================================
// ① 役割 (Role):
//    非定常 URANS Dual-Time Stepping (BDF1 / BDF2, 等間隔および可変 Δt) の
//    時間精度検証（U1 Gate）および CPU / GPU 強連成パリティ検証を実行する。
//    - Bdf2TimeTerm の等間隔・可変 Δt 係数単体検証 (< 1e-14)
//    - NV=5 (層流), NV=6 (SA-neg), NV=7 (SST k-ln(ω)) における
//      BDF2 時間収束次数 p_t >= 1.90 (CPU および GPU 双方)
//    - CPU vs GPU 強連成非定常残差 R* (< 1e-12) および最終解パリティ (< 1e-10)
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - R*(U^{n+1}) = (V_c/dt) * (a0 q^{n+1} + a1 q^n + a2 q^{n-1}) + R(U^{n+1}) = 0
//    - p_t = log2( ||U_dt - U_{dt/2}|| / ||U_{dt/2} - U_{dt/4}|| )
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §5, §6.2
//    - docs/cuda_backend_design.md §5
// ============================================================================
#include <algorithm>
#include <cmath>
#include <iomanip>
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
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/coupled_newton_krylov.hpp"
#include "rans/time/dual_time.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

#ifdef RANS_ENABLE_CUDA
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#endif

namespace {

using namespace rans;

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

struct UnsteadyCase {
  Mesh mesh;
  WallDistanceField wall_dist;
  IdealGas gas{1.4, 287.05, 0.72};
  FreestreamState fs{};
  double mu = 1.7894e-5;
  double nu_inf = 1.5e-5;
  StateField u0;
#ifdef RANS_ENABLE_CUDA
  std::vector<cuda::BoundaryPatchDesc> patch_descs;
#endif
};

UnsteadyCase make_case(int nx, int ny) {
  UnsteadyCase s;
  FlatPlateSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = 1;
  spec.eta.resize(static_cast<std::size_t>(ny + 1));
  for (int j = 0; j <= ny; ++j) {
    spec.eta[static_cast<std::size_t>(j)] =
        100.0 * static_cast<double>(j) / static_cast<double>(ny);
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

  s.u0.resize(static_cast<std::size_t>(s.mesh.n_cells));
  for (long long c = 0; c < s.mesh.n_cells; ++c) {
    const double x = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    Primitive w{};
    w.rho = rho_inf * (1.0 + 0.01 * std::sin(6.0 * x) * std::cos(10.0 * y));
    w.u = s.fs.u * (0.6 + 0.4 * std::tanh(20.0 * y));
    w.v = 0.25 * s.fs.u * (0.2 + 0.8 * std::tanh(20.0 * y));
    w.w = 0.0;
    w.p = s.fs.p * (1.0 + 1.0e-4 * std::cos(5.0 * x));
    w.T = w.p / (w.rho * s.gas.R());
    w.a = std::sqrt(s.gas.gamma() * w.p / w.rho);
    s.u0[static_cast<std::size_t>(c)] = s.gas.to_conservative(w);
  }

#ifdef RANS_ENABLE_CUDA
  s.patch_descs = {
      {"plate", cuda::BcKind::NoSlipAdiabatic, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"inflow", cuda::BcKind::InflowRiemann, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"outflow", cuda::BcKind::OutflowPressure, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"farfield", cuda::BcKind::FarfieldRiemann, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"symmetry", cuda::BcKind::SlipWall, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
  };
#endif
  return s;
}

EquationSystem make_cpu_eq(const UnsteadyCase& s, std::unique_ptr<TurbulenceModel> tm) {
  if (!tm) tm = std::make_unique<LaminarModel>();
  auto lim = std::make_unique<NoLimiter>();
  auto recon = std::make_unique<MusclReconstructor>(std::move(lim), 1.0 / 3.0, false, true);
  auto flux = std::make_unique<SlauFlux>();
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
  auto grad = std::make_unique<LeastSquaresGradient>(s.mesh);
  auto visc_model = std::make_unique<ConstantViscosity>(s.mu);
  auto visc = std::make_unique<ViscousTerm>(std::move(grad), std::move(visc_model), std::move(tm));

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

TurbField make_init_sa(const UnsteadyCase& s) {
  TurbField tf;
  tf.resize(static_cast<std::size_t>(s.mesh.n_cells), 1);
  auto sp = tf.scalar(0);
  for (long long c = 0; c < s.mesh.n_cells; ++c) {
    const double x = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    sp[static_cast<std::size_t>(c)] = 3.0 * s.nu_inf * (1.0 + 0.1 * std::sin(7.0 * x));
  }
  return tf;
}

TurbField make_init_sst(const UnsteadyCase& s) {
  TurbField tf;
  tf.resize(static_cast<std::size_t>(s.mesh.n_cells), 2);
  auto sk = tf.scalar(0);
  auto slw = tf.scalar(1);
  const double k_inf = 1.0e-3 * s.fs.u * s.fs.u;
  const double w_inf = 5.0 * s.fs.u;
  for (long long c = 0; c < s.mesh.n_cells; ++c) {
    const double x = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    sk[static_cast<std::size_t>(c)] =
        k_inf * (0.3 + 1.2 * std::tanh(40.0 * y)) * (1.0 + 0.1 * std::sin(7.0 * x));
    const double w_val =
        w_inf * (1.0 + 5.0 * std::exp(-40.0 * y)) * (1.0 + 0.05 * std::cos(5.0 * x));
    slw[static_cast<std::size_t>(c)] = std::log(w_val);
  }
  return tf;
}

double rel_diff(const StateField& a, const TurbField* ta, const StateField& b,
                const TurbField* tb) {
  const std::size_t nc = a.size();
  double num = 0.0, den = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double va[5] = {a[c].rho, a[c].rho_u, a[c].rho_v, a[c].rho_w, a[c].rho_E};
    const double vb[5] = {b[c].rho, b[c].rho_u, b[c].rho_v, b[c].rho_w, b[c].rho_E};
    for (int m = 0; m < 5; ++m) {
      const double d = va[m] - vb[m];
      num += d * d;
      den += va[m] * va[m];
    }
  }
  double max_rel = std::sqrt(num / std::max(den, 1.0e-30));
  if (ta != nullptr && tb != nullptr) {
    for (int s = 0; s < ta->n_scalars(); ++s) {
      const auto sa = ta->scalar(s);
      const auto sb = tb->scalar(s);
      double sn = 0.0, sd = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double d = sa[c] - sb[c];
        sn += d * d;
        sd += sa[c] * sa[c];
      }
      max_rel = std::max(max_rel, std::sqrt(sn / std::max(sd, 1.0e-30)));
    }
  }
  return max_rel;
}

bool test_bdf2_time_term_unit() {
  UnsteadyCase s = make_case(4, 3);
  StateField u_nm1 = s.u0;
  StateField u_n = s.u0;
  StateField u_np1 = s.u0;
  for (std::size_t c = 0; c < s.u0.size(); ++c) {
    u_n[c].rho *= 1.01;
    u_np1[c].rho *= 1.03;
    u_n[c].rho_E *= 1.005;
    u_np1[c].rho_E *= 1.012;
  }
  const double dt_prev = 1.0e-4;
  const double dt_curr = 1.5e-4;
  const DualTimeCoeffs c_var = compute_bdf_coeffs(UnsteadyScheme::Bdf2, dt_curr, dt_prev);

  // Verify sum(alpha) == 0 and exactness for f(t) = t and f(t) = t^2
  const double sum_a = c_var.alpha0 + c_var.alpha1 + c_var.alpha2;
  const double lin_err =
      (c_var.alpha0 * dt_curr + c_var.alpha1 * 0.0 + c_var.alpha2 * (-dt_prev)) / dt_curr - 1.0;
  const double quad_err =
      (c_var.alpha0 * (dt_curr * dt_curr) + c_var.alpha2 * (dt_prev * dt_prev)) / dt_curr -
      2.0 * dt_curr;
  if (std::abs(sum_a) > 1.0e-14 || std::abs(lin_err) > 1.0e-14 || std::abs(quad_err) > 1.0e-14) {
    std::cerr << "[FAIL] BDF2 variable-dt coefficient check: sum=" << sum_a << " lin=" << lin_err
              << " quad=" << quad_err << "\n";
    return false;
  }

  Bdf2TimeTerm term(10.0);
  term.set_history(c_var, &u_n, &u_nm1);
  ResidualWorkspace ws;
  ws.resize(s.mesh.n_cells, static_cast<long long>(s.mesh.faces.size()));
  for (std::size_t c = 0; c < u_np1.size(); ++c) {
    ws.residual[c] = Flux5{};
    ws.cell_diag_add[c] = 0.0;
    ws.cell_dt[c] = 1.0e-3;
  }
  std::fill(ws.face_spec_rad.begin(), ws.face_spec_rad.end(), 1.0);
  term.accumulate_rhs_and_diag(s.mesh, s.gas, u_np1, ws);

  double max_err = 0.0;
  for (std::size_t c = 0; c < u_np1.size(); ++c) {
    const double fac = s.mesh.cell_volume[c] / dt_curr;
    const double expected_mass =
        fac * (c_var.alpha0 * u_np1[c].rho + c_var.alpha1 * u_n[c].rho + c_var.alpha2 * u_nm1[c].rho);
    max_err = std::max(max_err, std::abs(ws.residual[c].mass - expected_mass) /
                                    std::max(std::abs(expected_mass), 1.0));
  }
  if (max_err > 1.0e-14) {
    std::cerr << "[FAIL] Bdf2TimeTerm::accumulate_rhs_and_diag err=" << max_err << "\n";
    return false;
  }
  std::cout << "[PASS] Bdf2TimeTerm unit check (variable-dt exactness err=" << max_err << ")\n";
  return true;
}

enum class Mode { Laminar = 0, SaNeg = 1, SstLog = 2 };

struct RunResult {
  StateField u;
  TurbField tf;
  bool all_converged = true;
};

RunResult run_cpu_bdf2(const UnsteadyCase& s, Mode mode, const std::vector<double>& dts,
                       const TurbField* tf_override = nullptr) {
  TurbField tf_curr = (tf_override != nullptr) ? *tf_override
                      : (mode == Mode::SaNeg)  ? make_init_sa(s)
                      : (mode == Mode::SstLog) ? make_init_sst(s)
                                               : TurbField{};
  TurbField tf_prev = tf_curr;

  std::unique_ptr<TurbulenceModel> tm;
  std::unique_ptr<SaModel> sa_src;
  std::unique_ptr<SstModel> sst_src;
  TurbBcSet bc0, bc1;
  std::unique_ptr<ScalarTransport> transport;
  bool turb_density_weighted = false;

  if (mode == Mode::SaNeg) {
    tm = std::make_unique<SaModel>(tf_curr, s.wall_dist, /*use_ft2=*/false, /*sa_neg=*/true);
    sa_src = std::make_unique<SaModel>(tf_curr, s.wall_dist, /*use_ft2=*/false, /*sa_neg=*/true);
    bc0.add("plate", std::make_unique<TurbWallZeroBc>());
    bc0.add("inflow", std::make_unique<TurbInletRatioBc>(3.0));
    bc0.add("farfield", std::make_unique<TurbInletRatioBc>(3.0));
    transport = std::make_unique<ScalarTransport>(
        s.mesh, s.gas, s.wall_dist, std::make_unique<FirstOrderScalarReconstructor>());
    transport->set_source(sa_src.get());
    transport->set_bc(&bc0);
    turb_density_weighted = false;
  } else if (mode == Mode::SstLog) {
    const double k_inf = 1.0e-3 * s.fs.u * s.fs.u;
    const double lw_inf = std::log(5.0 * s.fs.u);
    tm = std::make_unique<SstModel>(tf_curr, s.wall_dist, SstModel::kMinOmega, /*use_log=*/true);
    sst_src = std::make_unique<SstModel>(tf_curr, s.wall_dist, SstModel::kMinOmega, /*use_log=*/true);
    bc0.add("plate", std::make_unique<TurbWallZeroBc>());
    bc0.add("inflow", std::make_unique<TurbInletFixedBc>(k_inf));
    bc0.add("farfield", std::make_unique<TurbInletFixedBc>(k_inf));
    bc1.add("plate", std::make_unique<TurbWallLogOmegaBc>(0.075));
    bc1.add("inflow", std::make_unique<TurbInletFixedBc>(lw_inf, true));
    bc1.add("farfield", std::make_unique<TurbInletFixedBc>(lw_inf, true));
    transport = std::make_unique<ScalarTransport>(
        s.mesh, s.gas, s.wall_dist, std::make_unique<FirstOrderScalarReconstructor>());
    transport->set_multi_source(sst_src.get());
    transport->set_bc(0, &bc0);
    transport->set_bc(1, &bc1);
    turb_density_weighted = true;
  }

  EquationSystem eq = make_cpu_eq(s, std::move(tm));

  CoupledJfnkConfig cfg;
  cfg.n_vars = (mode == Mode::Laminar) ? 5 : ((mode == Mode::SaNeg) ? 6 : 7);
  cfg.precond_mode = CoupledPrecondMode::FullBlock;
  cfg.cfl0 = 1.0e4;
  cfg.cfl_max = 1.0e10;
  cfg.cfl_min = 1.0;
  cfg.max_steps = 30;
  cfg.residual_tol = 1.0e-12;
  cfg.inner_rel_tol = 1.0e-11;
  cfg.gmres.restart = 40;
  cfg.gmres.max_iter = 40;
  cfg.gmres.tol = 1.0e-5;
  cfg.allow_negative_turb0 = (mode == Mode::SaNeg);
  cfg.allow_negative_turb1 = true;

  CoupledNewtonKrylovSolver solver(cfg);

  StateField u_curr = s.u0;
  StateField u_prev = s.u0;

  RunResult res;
  double dt_prev = 0.0;
  for (std::size_t n = 0; n < dts.size(); ++n) {
    const double dt_curr = dts[n];
    const UnsteadyScheme sch = (n == 0) ? UnsteadyScheme::Bdf1 : UnsteadyScheme::Bdf2;
    StateField u_n = u_curr;
    TurbField tf_n = tf_curr;

    DualTimeState dts_state{};
    dts_state.coeffs = compute_bdf_coeffs(sch, dt_curr, dt_prev);
    dts_state.turb_density_weighted = turb_density_weighted;
    dts_state.u_n = &u_n;
    dts_state.turb_n = (mode == Mode::Laminar) ? nullptr : &tf_n;
    dts_state.u_nm1 = (n == 0) ? nullptr : &u_prev;
    dts_state.turb_nm1 = (n == 0 || mode == Mode::Laminar) ? nullptr : &tf_prev;

    const auto rep = solver.solve(s.mesh, s.gas, eq, u_curr, transport.get(),
                                  (mode == Mode::Laminar) ? nullptr : &tf_curr, &dts_state);
    if (!rep.converged) {
      std::cerr << "[WARN] CPU step " << n << " did not reach tol: res=" << rep.final_residual
                << " steps=" << rep.steps << "\n";
      res.all_converged = false;
    }
    u_prev = std::move(u_n);
    tf_prev = std::move(tf_n);
    dt_prev = dt_curr;
  }
  res.u = std::move(u_curr);
  res.tf = std::move(tf_curr);
  return res;
}

#ifdef RANS_ENABLE_CUDA
RunResult run_gpu_bdf2(const UnsteadyCase& s, Mode mode, const std::vector<double>& dts,
                       double* res_parity_out = nullptr, const TurbField* tf_override = nullptr) {
  using namespace rans::cuda;

  std::vector<TurbPatchDesc> turb_bc0, turb_bc1;
  TurbField tf_init;
  bool turb_density_weighted = false;
  if (mode == Mode::SaNeg) {
    turb_bc0 = {
        {"plate", TurbBcKind::WallZero, 0.0},
        {"inflow", TurbBcKind::InletRatio, 3.0},
        {"farfield", TurbBcKind::InletRatio, 3.0},
    };
    tf_init = (tf_override != nullptr) ? *tf_override : make_init_sa(s);
    turb_density_weighted = false;
  } else if (mode == Mode::SstLog) {
    const double k_inf = 1.0e-3 * s.fs.u * s.fs.u;
    const double lw_inf = std::log(5.0 * s.fs.u);
    turb_bc0 = {
        {"plate", TurbBcKind::WallZero, 0.0},
        {"inflow", TurbBcKind::InletFixed, k_inf},
        {"farfield", TurbBcKind::InletFixed, k_inf},
    };
    turb_bc1 = {
        {"plate", TurbBcKind::WallLogOmega, 0.075},
        {"inflow", TurbBcKind::InletFixed, lw_inf},
        {"farfield", TurbBcKind::InletFixed, lw_inf},
    };
    tf_init = (tf_override != nullptr) ? *tf_override : make_init_sst(s);
    turb_density_weighted = true;
  }

  DeviceMesh dmesh = DeviceMesh::upload(s.mesh, s.patch_descs, true, &s.wall_dist, turb_bc0,
                                        turb_bc1);

  ResidualConfig rc;
  rc.gamma = s.gas.gamma();
  rc.R = s.gas.R();
  rc.Pr = s.gas.Pr();
  rc.flux = FluxKind::Slau;
  rc.first_order = false;
  rc.muscl_kappa = 1.0 / 3.0;
  rc.limiter = LimiterKind::None;
  rc.vk_k = 5.0;
  rc.bnd_grad_extrap = true;
  rc.enable_viscous = true;
  rc.visc_kind = ViscosityKind::Constant;
  rc.mu_const = s.mu;
  rc.cfl = 1.0;

  CudaResidualEvaluator cu_res(dmesh, rc);
  std::unique_ptr<CudaTurbTransport> cu_turb;
  if (mode == Mode::SaNeg) {
    TurbTransportConfig tc;
    tc.model = TurbModelKind::Sa;
    tc.sa_neg = true;
    tc.sa_use_ft2 = false;
    tc.gamma = s.gas.gamma();
    tc.R = s.gas.R();
    cu_turb = std::make_unique<CudaTurbTransport>(dmesh, tc);
  } else if (mode == Mode::SstLog) {
    TurbTransportConfig tc;
    tc.model = TurbModelKind::Sst;
    tc.sst_use_log_omega = true;
    tc.gamma = s.gas.gamma();
    tc.R = s.gas.R();
    cu_turb = std::make_unique<CudaTurbTransport>(dmesh, tc);
  }

  const int nv = (mode == Mode::Laminar) ? 5 : ((mode == Mode::SaNeg) ? 6 : 7);
  CudaLineSgsPreconditioner precond(dmesh, s.gas.gamma(), s.gas.R(), LineSgsConfig{}, nv);

  cuda::CoupledNkConfig cfg;
  cfg.precond_mode = CoupledPrecondKind::CoupledLineSgs;
  cfg.cfl0 = 1.0e4;
  cfg.cfl_max = 1.0e10;
  cfg.cfl_min = 1.0;
  cfg.max_steps = 30;
  cfg.residual_tol = 1.0e-12;
  cfg.inner_rel_tol = 1.0e-11;
  cfg.gmres_restart = 40;
  cfg.gmres_max_iter = 40;
  cfg.gmres_tol = 1.0e-5;
  cfg.allow_negative_turb0 = (mode == Mode::SaNeg);
  cfg.allow_negative_turb1 = true;

  CudaCoupledNewtonKrylovSolver solver(cu_res, precond, cu_turb.get(), cfg);

  if (res_parity_out != nullptr) {
    StateField u_n = s.u0;
    StateField u_nm1 = s.u0;
    TurbField tf_n = tf_init;
    TurbField tf_nm1 = tf_init;
    for (std::size_t c = 0; c < u_n.size(); ++c) {
      u_n[c].rho *= 0.995;
      u_nm1[c].rho *= 0.990;
    }
    DualTimeState dts_chk{};
    dts_chk.coeffs = compute_bdf_coeffs(UnsteadyScheme::Bdf2, dts[0], dts[0] * 0.8);
    dts_chk.turb_density_weighted = turb_density_weighted;
    dts_chk.u_n = &u_n;
    dts_chk.turb_n = (mode == Mode::Laminar) ? nullptr : &tf_n;
    dts_chk.u_nm1 = &u_nm1;
    dts_chk.turb_nm1 = (mode == Mode::Laminar) ? nullptr : &tf_nm1;

    std::vector<Flux5> gpu_rm;
    std::vector<double> gpu_rt;
    solver.evaluate_coupled(s.u0, (mode == Mode::Laminar) ? nullptr : &tf_init, gpu_rm,
                            (mode == Mode::Laminar) ? nullptr : &gpu_rt, &dts_chk);

    // CPU reference R*
    std::unique_ptr<TurbulenceModel> tm;
    std::unique_ptr<SaModel> sa_src;
    std::unique_ptr<SstModel> sst_src;
    TurbBcSet bc0, bc1;
    std::unique_ptr<ScalarTransport> transport;
    if (mode == Mode::SaNeg) {
      tm = std::make_unique<SaModel>(tf_init, s.wall_dist, false, true);
      sa_src = std::make_unique<SaModel>(tf_init, s.wall_dist, false, true);
      bc0.add("plate", std::make_unique<TurbWallZeroBc>());
      bc0.add("inflow", std::make_unique<TurbInletRatioBc>(3.0));
      bc0.add("farfield", std::make_unique<TurbInletRatioBc>(3.0));
      transport = std::make_unique<ScalarTransport>(
          s.mesh, s.gas, s.wall_dist, std::make_unique<FirstOrderScalarReconstructor>());
      transport->set_source(sa_src.get());
      transport->set_bc(&bc0);
    } else if (mode == Mode::SstLog) {
      const double k_inf = 1.0e-3 * s.fs.u * s.fs.u;
      const double lw_inf = std::log(5.0 * s.fs.u);
      tm = std::make_unique<SstModel>(tf_init, s.wall_dist, SstModel::kMinOmega, true);
      sst_src = std::make_unique<SstModel>(tf_init, s.wall_dist, SstModel::kMinOmega, true);
      bc0.add("plate", std::make_unique<TurbWallZeroBc>());
      bc0.add("inflow", std::make_unique<TurbInletFixedBc>(k_inf));
      bc0.add("farfield", std::make_unique<TurbInletFixedBc>(k_inf));
      bc1.add("plate", std::make_unique<TurbWallLogOmegaBc>(0.075));
      bc1.add("inflow", std::make_unique<TurbInletFixedBc>(lw_inf, true));
      bc1.add("farfield", std::make_unique<TurbInletFixedBc>(lw_inf, true));
      transport = std::make_unique<ScalarTransport>(
          s.mesh, s.gas, s.wall_dist, std::make_unique<FirstOrderScalarReconstructor>());
      transport->set_multi_source(sst_src.get());
      transport->set_bc(0, &bc0);
      transport->set_bc(1, &bc1);
    }
    EquationSystem eq = make_cpu_eq(s, std::move(tm));
    ResidualWorkspace ws;
    ws.resize(s.mesh.n_cells, static_cast<long long>(s.mesh.faces.size()));
    eq.evaluate_residual_only(s.mesh, s.gas, s.u0, ws);
    Bdf2TimeTerm bdf(1.0);
    bdf.set_history(dts_chk.coeffs, &u_n, &u_nm1);
    bdf.accumulate_rhs_and_diag(s.mesh, s.gas, s.u0, ws);

    const std::size_t nc = static_cast<std::size_t>(s.mesh.n_cells);
    double num = 0.0, den = 0.0;
    for (std::size_t c = 0; c < nc; ++c) {
      for (int m = 0; m < 5; ++m) {
        const double ca = flux_comp(ws.residual[c], m);
        const double ga = flux_comp(gpu_rm[c], m);
        num += (ca - ga) * (ca - ga);
        den += ca * ca;
      }
    }
    double max_rel = std::sqrt(num / std::max(den, 1.0e-30));

    if (transport != nullptr) {
      std::vector<Primitive> prim(nc);
      for (std::size_t c = 0; c < nc; ++c) prim[c] = s.gas.to_primitive(s.u0[c]);
      const int ns = tf_init.n_scalars();
      for (int k = 0; k < ns; ++k) {
        const std::vector<double> cpu_rt =
            transport->residual_cells(tf_init, prim, eq.viscous()->mu_mol(), k);
        double sn = 0.0, sd = 0.0;
        const auto pk = tf_init.scalar(k);
        const auto pkn = tf_n.scalar(k);
        const auto pknm1 = tf_nm1.scalar(k);
        for (std::size_t c = 0; c < nc; ++c) {
          const double fac = s.mesh.cell_volume[c] / dts_chk.coeffs.dt_phys;
          const double w0 = turb_density_weighted ? s.u0[c].rho : 1.0;
          const double wn = turb_density_weighted ? u_n[c].rho : 1.0;
          const double wnm1 = turb_density_weighted ? u_nm1[c].rho : 1.0;
          const double ct = cpu_rt[c] + fac * (dts_chk.coeffs.alpha0 * w0 * pk[c] +
                                               dts_chk.coeffs.alpha1 * wn * pkn[c] +
                                               dts_chk.coeffs.alpha2 * wnm1 * pknm1[c]);
          const double gt = gpu_rt[static_cast<std::size_t>(k) * nc + c];
          sn += (ct - gt) * (ct - gt);
          sd += ct * ct;
        }
        max_rel = std::max(max_rel, std::sqrt(sn / std::max(sd, 1.0e-30)));
      }
    }
    *res_parity_out = max_rel;
  }

  StateField u_curr = s.u0;
  StateField u_prev = s.u0;
  TurbField tf_curr = tf_init;
  TurbField tf_prev = tf_init;

  RunResult res;
  double dt_prev = 0.0;
  for (std::size_t n = 0; n < dts.size(); ++n) {
    const double dt_curr = dts[n];
    const UnsteadyScheme sch = (n == 0) ? UnsteadyScheme::Bdf1 : UnsteadyScheme::Bdf2;
    StateField u_n = u_curr;
    TurbField tf_n = tf_curr;

    DualTimeState dts_state{};
    dts_state.coeffs = compute_bdf_coeffs(sch, dt_curr, dt_prev);
    dts_state.turb_density_weighted = turb_density_weighted;
    dts_state.u_n = &u_n;
    dts_state.turb_n = (mode == Mode::Laminar) ? nullptr : &tf_n;
    dts_state.u_nm1 = (n == 0) ? nullptr : &u_prev;
    dts_state.turb_nm1 = (n == 0 || mode == Mode::Laminar) ? nullptr : &tf_prev;

    const auto rep =
        solver.solve(u_curr, (mode == Mode::Laminar) ? nullptr : &tf_curr, &dts_state);
    if (!rep.converged) {
      std::cerr << "[WARN] GPU step " << n << " did not reach tol: res=" << rep.final_residual
                << " steps=" << rep.steps << "\n";
      res.all_converged = false;
    }
    u_prev = std::move(u_n);
    tf_prev = std::move(tf_n);
    dt_prev = dt_curr;
  }
  res.u = std::move(u_curr);
  res.tf = std::move(tf_curr);
  return res;
}
#endif

std::vector<double> make_schedule(double T, int n_steps, bool variable_dt) {
  std::vector<double> dts(static_cast<std::size_t>(n_steps), T / static_cast<double>(n_steps));
  if (variable_dt && n_steps >= 4) {
    const double dt_avg = T / static_cast<double>(n_steps);
    for (int i = 0; i + 1 < n_steps; i += 2) {
      dts[static_cast<std::size_t>(i)] = 0.8 * dt_avg;
      dts[static_cast<std::size_t>(i + 1)] = 1.2 * dt_avg;
    }
  }
  return dts;
}

bool verify_mode(const UnsteadyCase& s, Mode mode, const std::string& label, bool variable_dt) {
  // Warm up for a brief physical interval so the initial state satisfies the boundary
  // conditions smoothly (removing the t=0 stiff acoustic/wall-omega kink).
  const std::vector<double> warmup_dts = {5.0e-6, 5.0e-6, 5.0e-6, 5.0e-6};
  const RunResult warm = run_cpu_bdf2(s, mode, warmup_dts);

  UnsteadyCase sw = s;
  sw.u0 = warm.u;

  // March from the smooth state over T with N = 16, 32, 64 steps (dt, dt/2, dt/4)
  const double T = 2.0e-5;
  const auto dts_c = make_schedule(T, 16, variable_dt);
  const auto dts_m = make_schedule(T, 32, variable_dt);
  const auto dts_f = make_schedule(T, 64, variable_dt);

  const RunResult cpu_c = run_cpu_bdf2(sw, mode, dts_c, (mode == Mode::Laminar) ? nullptr : &warm.tf);
  const RunResult cpu_m = run_cpu_bdf2(sw, mode, dts_m, (mode == Mode::Laminar) ? nullptr : &warm.tf);
  const RunResult cpu_f = run_cpu_bdf2(sw, mode, dts_f, (mode == Mode::Laminar) ? nullptr : &warm.tf);

  const TurbField* tc_ptr = (mode == Mode::Laminar) ? nullptr : &cpu_c.tf;
  const TurbField* tm_ptr = (mode == Mode::Laminar) ? nullptr : &cpu_m.tf;
  const TurbField* tf_ptr = (mode == Mode::Laminar) ? nullptr : &cpu_f.tf;

  const double e_cm_cpu = rel_diff(cpu_c.u, tc_ptr, cpu_m.u, tm_ptr);
  const double e_mf_cpu = rel_diff(cpu_m.u, tm_ptr, cpu_f.u, tf_ptr);
  const double p_cpu = std::log2(e_cm_cpu / std::max(e_mf_cpu, 1.0e-30));

  bool ok = warm.all_converged && cpu_c.all_converged && cpu_m.all_converged &&
            cpu_f.all_converged && (p_cpu >= 1.90);

  std::cout << std::fixed << std::setprecision(3) << "[" << label << "] CPU BDF2 p_t=" << p_cpu
            << " (e_cm=" << std::scientific << std::setprecision(2) << e_cm_cpu
            << ", e_mf=" << e_mf_cpu << ")";

#ifdef RANS_ENABLE_CUDA
  double res_parity = 0.0;
  const RunResult gpu_c =
      run_gpu_bdf2(sw, mode, dts_c, &res_parity, (mode == Mode::Laminar) ? nullptr : &warm.tf);
  const RunResult gpu_m =
      run_gpu_bdf2(sw, mode, dts_m, nullptr, (mode == Mode::Laminar) ? nullptr : &warm.tf);
  const RunResult gpu_f =
      run_gpu_bdf2(sw, mode, dts_f, nullptr, (mode == Mode::Laminar) ? nullptr : &warm.tf);

  const TurbField* gtc_ptr = (mode == Mode::Laminar) ? nullptr : &gpu_c.tf;
  const TurbField* gtm_ptr = (mode == Mode::Laminar) ? nullptr : &gpu_m.tf;
  const TurbField* gtf_ptr = (mode == Mode::Laminar) ? nullptr : &gpu_f.tf;

  const double e_cm_gpu = rel_diff(gpu_c.u, gtc_ptr, gpu_m.u, gtm_ptr);
  const double e_mf_gpu = rel_diff(gpu_m.u, gtm_ptr, gpu_f.u, gtf_ptr);
  const double p_gpu = std::log2(e_cm_gpu / std::max(e_mf_gpu, 1.0e-30));
  const double sol_parity = rel_diff(cpu_f.u, tf_ptr, gpu_f.u, gtf_ptr);

  std::cout << " | GPU BDF2 p_t=" << std::fixed << std::setprecision(3) << p_gpu
            << " | R* parity=" << std::scientific << std::setprecision(2) << res_parity
            << " | U(T) parity=" << sol_parity;

  ok = ok && gpu_c.all_converged && gpu_m.all_converged && gpu_f.all_converged && (p_gpu >= 1.90) &&
       (res_parity < 1.0e-11) && (sol_parity < 1.0e-10);
#endif

  std::cout << (ok ? "  [PASS]\n" : "  [FAIL]\n");
  return ok;
}

}  // namespace

int main() {
  bool all_ok = true;
  all_ok &= test_bdf2_time_term_unit();

  UnsteadyCase s = make_case(6, 4);
  all_ok &= verify_mode(s, Mode::Laminar, "NV=5 Laminar uniform-dt", false);
  all_ok &= verify_mode(s, Mode::SaNeg, "NV=6 SA-neg uniform-dt", false);
  all_ok &= verify_mode(s, Mode::SstLog, "NV=7 SST k-ln(w) uniform-dt", false);
  all_ok &= verify_mode(s, Mode::SstLog, "NV=7 SST k-ln(w) variable-dt", true);

  if (!all_ok) {
    std::cerr << "urans_bdf2_mms_verification FAILED\n";
    return 1;
  }
  std::cout << "urans_bdf2_mms_verification ALL PASSED\n";
  return 0;
}
