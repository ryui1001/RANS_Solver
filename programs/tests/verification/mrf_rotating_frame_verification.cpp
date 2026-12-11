// ============================================================================
// ① 役割 (Role):
//    Stage 8 (S8) 回転座標系（MRF）検証ゲート:
//    1. 静止一様流の機械精度保存（離散 GCL・軸対称＆任意傾斜 Ω・SLAU/SLAU2・CPU/GPU）
//    2. 厳密等エントロピー剛体回転平衡（遠心圧力勾配＋ロサルピー保存・2次空間収束・GPU NK 定常収束）
//    3. 閉領域離散保存則（質量保存・運動量-回転源項収支・エネルギー-壁面仕事収支・遠心/コリオリ分解）
//    4. 3D 粘性摂動回転流での CPU vs GPU 残差機械精度一致
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - main(): 4 検証テストを順次実行し全件 PASS で 0 を返す
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 8 (S8)
// ============================================================================
#include <algorithm>
#include <array>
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
#include "rans/core/rotating_frame.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/slau2_flux.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"

#ifdef RANS_ENABLE_CUDA
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/device_mesh.hpp"
#endif

#define MRF_CHECK(cond)                                                    \
  do {                                                                     \
    if (!(cond)) {                                                         \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond \
                << "\n";                                                   \
      std::exit(1);                                                        \
    }                                                                      \
  } while (0)

namespace {

using namespace rans;

Mesh make_shifted_box(int nx, int ny, int nz,
                      double x0, double x1, double y0, double y1, double z0, double z1) {
  BoxSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = nz;
  spec.x_nodes.resize(static_cast<std::size_t>(nx) + 1);
  spec.y_nodes.resize(static_cast<std::size_t>(ny) + 1);
  spec.z_nodes.resize(static_cast<std::size_t>(nz) + 1);
  for (int i = 0; i <= nx; ++i) spec.x_nodes[i] = x0 + (x1 - x0) * (double(i) / nx);
  for (int j = 0; j <= ny; ++j) spec.y_nodes[j] = y0 + (y1 - y0) * (double(j) / ny);
  for (int k = 0; k <= nz; ++k) spec.z_nodes[k] = z0 + (z1 - z0) * (double(k) / nz);
  return BoxMeshGenerator(spec).build();
}

double max_norm_flux5(const std::vector<Flux5>& r) {
  double mx = 0.0;
  for (const Flux5& f : r) {
    mx = std::max(mx, std::fabs(f.mass));
    mx = std::max(mx, std::fabs(f.mx));
    mx = std::max(mx, std::fabs(f.my));
    mx = std::max(mx, std::fabs(f.mz));
    mx = std::max(mx, std::fabs(f.energy));
  }
  return mx;
}

double rel_l2_flux5(const std::vector<Flux5>& a, const std::vector<Flux5>& b) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    const double d0 = a[i].mass - b[i].mass;
    const double d1 = a[i].mx - b[i].mx;
    const double d2 = a[i].my - b[i].my;
    const double d3 = a[i].mz - b[i].mz;
    const double d4 = a[i].energy - b[i].energy;
    num += d0 * d0 + d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4;
    den += a[i].mass * a[i].mass + a[i].mx * a[i].mx + a[i].my * a[i].my +
           a[i].mz * a[i].mz + a[i].energy * a[i].energy;
  }
  return std::sqrt(num / std::max(den, 1e-30));
}

// ============================================================================
// Test 1: Stationary uniform fluid preservation (GCL) in rotating frame
// ============================================================================
void test_uniform_stationary_preservation() {
  const IdealGas gas(1.4, 287.058, 0.72);
  const Mesh mesh = make_shifted_box(6, 5, 4, 0.2, 1.2, -0.3, 0.7, 0.1, 0.9);
  const double p0 = 101325.0, T0 = 300.0;
  const double rho0 = p0 / (gas.R() * T0);
  const double a0 = std::sqrt(gas.gamma() * gas.R() * T0);
  const FreestreamState fs{p0, T0, 0.0, 0.0, 0.0};
  const StateField states = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho0, 0.0, 0.0, 0.0, p0, T0, a0}));

  const std::array<RotatingFrame, 2> frames = {{
      RotatingFrame{{0.0, 0.0, 120.0}, {0.0, 0.0, 0.0}},
      RotatingFrame{{45.0, -70.0, 95.0}, {0.1, -0.2, 0.3}},
  }};

  for (int fi = 0; fi < 2; ++fi) {
    const RotatingFrame& mrf = frames[fi];
    for (int fk = 0; fk < 2; ++fk) {
      std::unique_ptr<InviscidFlux> flux =
          (fk == 0) ? std::unique_ptr<InviscidFlux>(std::make_unique<SlauFlux>())
                    : std::unique_ptr<InviscidFlux>(std::make_unique<Slau2Flux>());
      flux->set_rotating_frame(mrf);
      auto recon = std::make_unique<MusclReconstructor>(
          std::make_unique<NoLimiter>(), 1.0 / 3.0, false, false);
      auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
      auto src = std::make_unique<RotatingFrameSourceTerm>(mrf);
      BoundarySet bcs;
      for (const BoundaryPatch& p : mesh.patches) {
        bcs.add(p.name, std::make_unique<FarfieldBc>(fs));
      }
      EquationSystem eq(std::move(inv), nullptr, std::move(src), std::move(bcs),
                        std::make_unique<SteadyLocalTimeTerm>(10.0));
      ResidualWorkspace ws;
      ws.resize(static_cast<std::size_t>(mesh.n_cells), mesh.faces.size());
      eq.evaluate_residual_only(mesh, gas, states, ws);
      const double cpu_max = max_norm_flux5(ws.residual);
      const double scale = p0 * 1.0;
      MRF_CHECK(cpu_max / scale < 1e-13);

#ifdef RANS_ENABLE_CUDA
      std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
      for (const BoundaryPatch& p : mesh.patches) {
        gpu_bcs.push_back({p.name, cuda::BcKind::FarfieldRiemann, fs, p0, T0, 0.0, 0.0, 0.0});
      }
      cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, false);
      cuda::ResidualConfig rcfg;
      rcfg.gamma = gas.gamma();
      rcfg.R = gas.R();
      rcfg.Pr = gas.Pr();
      rcfg.flux = (fk == 0) ? cuda::FluxKind::Slau : cuda::FluxKind::Slau2;
      rcfg.first_order = false;
      rcfg.limiter = cuda::LimiterKind::None;
      rcfg.bnd_grad_extrap = false;
      rcfg.enable_viscous = false;
      rcfg.mrf = mrf;
      cuda::CudaResidualEvaluator eval(dm, rcfg);
      std::vector<Flux5> gpu_res;
      eval.evaluate(states, gpu_res);
      const double gpu_max = max_norm_flux5(gpu_res);
      MRF_CHECK(gpu_max / scale < 1e-13);
      std::cout << "[T1] frame=" << fi << " flux=" << (fk == 0 ? "SLAU" : "SLAU2")
                << " cpu_max/pA=" << (cpu_max / scale)
                << " gpu_max/pA=" << (gpu_max / scale) << "\n";
#endif
    }
  }
}

// ============================================================================
// Test 2: Exact isentropic rigid-body rotation equilibrium
//         (2nd-order spatial convergence + GPU NK steady convergence + rothalpy)
// ============================================================================
StateField make_rigid_body_state(const Mesh& mesh, const IdealGas& gas,
                                 const RotatingFrame& mrf, double p0, double T0) {
  const double gam = gas.gamma();
  const double cp = gas.cp();
  const double oz = mrf.omega[2];
  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double r[3] = {mesh.cell_centroid[3 * idx + 0],
                         mesh.cell_centroid[3 * idx + 1],
                         mesh.cell_centroid[3 * idx + 2]};
    double vg[3];
    mrf.frame_velocity(r, vg);
    const double rx = r[0] - mrf.origin[0], ry = r[1] - mrf.origin[1];
    const double r2 = rx * rx + ry * ry;
    const double T = T0 + 0.5 * oz * oz * r2 / cp;
    const double p = p0 * std::pow(T / T0, gam / (gam - 1.0));
    const double rho = p / (gas.R() * T);
    const double a = std::sqrt(gam * gas.R() * T);
    states[idx] = gas.to_conservative(Primitive{rho, vg[0], vg[1], vg[2], p, T, a});
  }
  return states;
}

void test_rigid_body_rotation() {
  const IdealGas gas(1.4, 287.058, 0.72);
  const RotatingFrame mrf{{0.0, 0.0, 150.0}, {0.0, 0.0, 0.0}};
  const double p0 = 100000.0, T0 = 300.0;

  // 2a: 2nd-order spatial truncation error convergence on interior cells (8 -> 16 -> 32)
  const std::array<int, 3> ns = {8, 16, 32};
  std::array<double, 3> err_cpu{};
  std::array<double, 3> err_gpu{};
  for (int gi = 0; gi < 3; ++gi) {
    const int n = ns[gi];
    const Mesh mesh = make_shifted_box(n, n, 4, 0.2, 0.7, 0.2, 0.7, 0.0, 0.2);
    const StateField exact = make_rigid_body_state(mesh, gas, mrf, p0, T0);

    const double I_ref = gas.cp() * T0;
    for (long long c = 0; c < mesh.n_cells; ++c) {
      const std::size_t idx = static_cast<std::size_t>(c);
      const Primitive w = gas.to_primitive(exact[idx]);
      const double I = mrf.rothalpy(gas, w, &mesh.cell_centroid[3 * idx]);
      MRF_CHECK(std::fabs(I - I_ref) / I_ref < 1e-14);
    }

    auto flux = std::make_unique<Slau2Flux>();
    flux->set_rotating_frame(mrf);
    auto recon = std::make_unique<MusclReconstructor>(
        std::make_unique<NoLimiter>(), 1.0 / 3.0, false, false);
    auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
    auto src = std::make_unique<RotatingFrameSourceTerm>(mrf);
    BoundarySet bcs;
    for (const BoundaryPatch& p : mesh.patches) {
      bcs.add(p.name, std::make_unique<SlipWallBc>());
    }
    EquationSystem eq(std::move(inv), nullptr, std::move(src), std::move(bcs),
                      std::make_unique<SteadyLocalTimeTerm>(10.0));
    ResidualWorkspace ws;
    ws.resize(static_cast<std::size_t>(mesh.n_cells), mesh.faces.size());
    eq.evaluate_residual_only(mesh, gas, exact, ws);

    auto interior_l2 = [&](const std::vector<Flux5>& res) {
      double s2 = 0.0;
      double vtot = 0.0;
      const double margin = 2.5 * (0.5 / n);
      for (long long c = 0; c < mesh.n_cells; ++c) {
        const std::size_t idx = static_cast<std::size_t>(c);
        const double x = mesh.cell_centroid[3 * idx + 0];
        const double y = mesh.cell_centroid[3 * idx + 1];
        if (x < 0.2 + margin || x > 0.7 - margin || y < 0.2 + margin || y > 0.7 - margin) {
          continue;
        }
        const double vol = mesh.cell_volume[idx];
        const double rx = res[idx].mx / vol;
        const double ry = res[idx].my / vol;
        const double rz = res[idx].mz / vol;
        s2 += vol * (rx * rx + ry * ry + rz * rz);
        vtot += vol;
      }
      return std::sqrt(s2 / vtot);
    };
    err_cpu[gi] = interior_l2(ws.residual);

#ifdef RANS_ENABLE_CUDA
    std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
    const FreestreamState fs{p0, T0, 0.0, 0.0, 0.0};
    for (const BoundaryPatch& p : mesh.patches) {
      gpu_bcs.push_back({p.name, cuda::BcKind::SlipWall, fs, p0, T0, 0.0, 0.0, 0.0});
    }
    cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, false);
    cuda::ResidualConfig rcfg;
    rcfg.gamma = gas.gamma();
    rcfg.R = gas.R();
    rcfg.Pr = gas.Pr();
    rcfg.flux = cuda::FluxKind::Slau2;
    rcfg.first_order = false;
    rcfg.limiter = cuda::LimiterKind::None;
    rcfg.bnd_grad_extrap = false;
    rcfg.enable_viscous = false;
    rcfg.mrf = mrf;
    cuda::CudaResidualEvaluator eval(dm, rcfg);
    std::vector<Flux5> gpu_res;
    eval.evaluate(exact, gpu_res);
    err_gpu[gi] = interior_l2(gpu_res);
#endif
  }

  const double order_cpu = std::log2(err_cpu[1] / err_cpu[2]);
  std::cout << "[T2a] rigid-body truncation L2 (CPU): n=8:" << err_cpu[0]
            << " n=16:" << err_cpu[1] << " n=32:" << err_cpu[2]
            << " order=" << order_cpu << "\n";
  MRF_CHECK(order_cpu > 1.85);
#ifdef RANS_ENABLE_CUDA
  const double order_gpu = std::log2(err_gpu[1] / err_gpu[2]);
  std::cout << "[T2a] rigid-body truncation L2 (GPU): n=8:" << err_gpu[0]
            << " n=16:" << err_gpu[1] << " n=32:" << err_gpu[2]
            << " order=" << order_gpu << "\n";
  MRF_CHECK(order_gpu > 1.85);

  // 2b: GPU Coupled NK + Line-SGS steady convergence on a viscous isothermal rotating box
  //     starting from uniform p0, T0, u = v_g -> must converge to exact isothermal
  //     centrifugal equilibrium: w = 0, T = T0, p(r) = p_ref * exp(Omega^2 * r^2 / (2 R T0)).
  const RotatingFrame mrf_nk{{0.0, 0.0, 50.0}, {0.0, 0.0, 0.0}};
  const Mesh mesh = make_shifted_box(12, 12, 2, 0.2, 0.7, 0.2, 0.7, 0.0, 0.1);
  const FreestreamState fs{p0, T0, 0.0, 0.0, 0.0};
  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  for (const BoundaryPatch& p : mesh.patches) {
    const cuda::BcKind bk =
        (p.name == "zmin" || p.name == "zmax") ? cuda::BcKind::SlipWall
                                               : cuda::BcKind::NoSlipIsothermal;
    gpu_bcs.push_back({p.name, bk, fs, p0, T0, 0.0, 0.0, 0.0});
  }
  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau2;
  rcfg.first_order = false;
  rcfg.limiter = cuda::LimiterKind::None;
  rcfg.bnd_grad_extrap = false;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Constant;
  rcfg.mu_const = 2.0e-2;
  rcfg.mrf = mrf_nk;
  cuda::CudaResidualEvaluator eval(dm, rcfg);
  cuda::CudaLineSgsPreconditioner prec(
      dm, gas.gamma(), gas.R(), {.omega = 1.0, .diag_mult = 1.0, .nsweeps = 2});
  cuda::CoupledNkConfig nk_cfg;
  nk_cfg.precond_mode = cuda::CoupledPrecondKind::Decoupled;
  nk_cfg.cfl0 = 20.0;
  nk_cfg.cfl_max = 1.0e8;
  nk_cfg.max_steps = 80;
  nk_cfg.gmres_restart = 60;
  nk_cfg.gmres_max_iter = 60;
  nk_cfg.gmres_tol = 1e-2;
  nk_cfg.residual_tol = 1e-10;
  cuda::CudaCoupledNewtonKrylovSolver nk(eval, prec, nullptr, nk_cfg);

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  const double rho0 = p0 / (gas.R() * T0);
  const double a0 = std::sqrt(gas.gamma() * gas.R() * T0);
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    double vg[3];
    mrf_nk.frame_velocity(&mesh.cell_centroid[3 * idx], vg);
    states[idx] = gas.to_conservative(Primitive{rho0, vg[0], vg[1], vg[2], p0, T0, a0});
  }

  const cuda::CoupledNkReport rep = nk.solve(states, nullptr);
  double max_rel_speed = 0.0;
  double max_p_err = 0.0;
  double max_T_err = 0.0;
  double max_I_err = 0.0;
  const Primitive w_ref = gas.to_primitive(states[0]);
  const double rx0 = mesh.cell_centroid[0], ry0 = mesh.cell_centroid[1];
  const double exp0 = std::exp(0.5 * mrf_nk.omega[2] * mrf_nk.omega[2] * (rx0 * rx0 + ry0 * ry0) /
                               (gas.R() * T0));
  const double p_scale = w_ref.p / exp0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const Primitive w = gas.to_primitive(states[idx]);
    double vg[3];
    mrf_nk.frame_velocity(&mesh.cell_centroid[3 * idx], vg);
    const double wr = std::sqrt((w.u - vg[0]) * (w.u - vg[0]) +
                                (w.v - vg[1]) * (w.v - vg[1]) +
                                (w.w - vg[2]) * (w.w - vg[2]));
    max_rel_speed = std::max(max_rel_speed, wr);
    const double rx = mesh.cell_centroid[3 * idx + 0];
    const double ry = mesh.cell_centroid[3 * idx + 1];
    const double r2 = rx * rx + ry * ry;
    const double p_ana =
        p_scale * std::exp(0.5 * mrf_nk.omega[2] * mrf_nk.omega[2] * r2 / (gas.R() * T0));
    max_p_err = std::max(max_p_err, std::fabs(w.p - p_ana) / p_ana);
    max_T_err = std::max(max_T_err, std::fabs(w.T - T0) / T0);
    const double I = mrf_nk.rothalpy(gas, w, &mesh.cell_centroid[3 * idx]);
    const double I_ana = gas.cp() * T0 - 0.5 * mrf_nk.omega[2] * mrf_nk.omega[2] * r2;
    max_I_err = std::max(max_I_err, std::fabs(I - I_ana) / (gas.cp() * T0));
  }
  std::cout << "[T2b] GPU Coupled NK rigid-body: steps=" << rep.steps
            << " res=" << rep.initial_residual << "->" << rep.final_residual
            << " max|w|=" << max_rel_speed
            << " max_p_rel_err=" << max_p_err
            << " max_T_rel_err=" << max_T_err
            << " max_I_rel_err=" << max_I_err << "\n";
  MRF_CHECK(rep.converged || rep.final_residual / rep.initial_residual < 1e-8);
  MRF_CHECK(max_p_err < 2e-3);
  MRF_CHECK(max_T_err < 1e-3);
  MRF_CHECK(max_I_err < 1e-3);
#endif
}

// ============================================================================
// Test 3: Discrete conservation laws in a closed rotating domain
// ============================================================================
void test_closed_domain_conservation() {
  const IdealGas gas(1.4, 287.058, 0.72);
  const Mesh mesh = make_shifted_box(6, 5, 4, 0.2, 0.8, -0.2, 0.5, 0.1, 0.6);
  const RotatingFrame mrf{{40.0, -60.0, 80.0}, {0.1, 0.2, -0.1}};

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double x = mesh.cell_centroid[3 * idx + 0];
    const double y = mesh.cell_centroid[3 * idx + 1];
    const double z = mesh.cell_centroid[3 * idx + 2];
    const double rho = 1.2 + 0.12 * std::sin(3.0 * x + 2.0 * y - z);
    const double u = 18.0 + 5.0 * std::cos(2.5 * y + z);
    const double v = -12.0 + 4.0 * std::sin(3.0 * x - 2.0 * z);
    const double w = 7.0 + 3.0 * std::cos(2.0 * x + 3.0 * y);
    const double p = 101000.0 + 3500.0 * std::cos(2.0 * x - y + 1.5 * z);
    const double T = p / (rho * gas.R());
    const double a = std::sqrt(gas.gamma() * p / rho);
    states[idx] = gas.to_conservative(Primitive{rho, u, v, w, p, T, a});

    const double uvec[3] = {u, v, w};
    const auto split = mrf.centrifugal_coriolis_split(rho, uvec, &mesh.cell_centroid[3 * idx]);
    const Flux5 sm = mrf.momentum_source(states[idx]);
    MRF_CHECK(std::fabs((split.centrifugal[0] + 0.5 * split.coriolis[0]) - sm.mx) < 1e-10);
    MRF_CHECK(std::fabs((split.centrifugal[1] + 0.5 * split.coriolis[1]) - sm.my) < 1e-10);
    MRF_CHECK(std::fabs((split.centrifugal[2] + 0.5 * split.coriolis[2]) - sm.mz) < 1e-10);
  }

  auto flux = std::make_unique<Slau2Flux>();
  flux->set_rotating_frame(mrf);
  auto recon = std::make_unique<MusclReconstructor>(
      std::make_unique<VenkatakrishnanLimiter>(5.0), 1.0 / 3.0, false, false);
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
  auto visc = std::make_unique<ViscousTerm>(
      std::make_unique<LeastSquaresGradient>(mesh),
      std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4),
      std::make_unique<LaminarModel>());
  auto src = std::make_unique<RotatingFrameSourceTerm>(mrf);
  BoundarySet bcs;
  for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
    if (pi < 3) {
      bcs.add(mesh.patches[pi].name, std::make_unique<SlipWallBc>());
    } else {
      bcs.add(mesh.patches[pi].name,
              std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic(),
                                             std::array<double, 3>{0.0, 0.0, 0.0}, mrf));
    }
  }
  EquationSystem eq(std::move(inv), std::move(visc), std::move(src), std::move(bcs),
                    std::make_unique<SteadyLocalTimeTerm>(10.0));
  ResidualWorkspace ws;
  ws.resize(static_cast<std::size_t>(mesh.n_cells), mesh.faces.size());
  eq.evaluate_residual_only(mesh, gas, states, ws);

  Flux5 sum_R{};
  Flux5 sum_S{};
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    sum_R += ws.residual[idx];
    const Flux5 s = mrf.momentum_source(states[idx]);
    const double vol = mesh.cell_volume[idx];
    sum_S.mx += vol * s.mx;
    sum_S.my += vol * s.my;
    sum_S.mz += vol * s.mz;
  }
  const double mass_err = std::fabs(sum_R.mass);
  const double mom_err = std::max({std::fabs(sum_R.mx - (ws.boundary_flux.mx - sum_S.mx)),
                                   std::fabs(sum_R.my - (ws.boundary_flux.my - sum_S.my)),
                                   std::fabs(sum_R.mz - (ws.boundary_flux.mz - sum_S.mz))});
  const double eng_err = std::fabs(sum_R.energy - ws.boundary_flux.energy);
  const double mom_scale = std::max(1.0, std::fabs(ws.boundary_flux.mx) + std::fabs(sum_S.mx));
  const double eng_scale = std::max(1.0, std::fabs(ws.boundary_flux.energy));
  std::cout << "[T3] closed-domain conservation: mass_err=" << mass_err
            << " mom_rel=" << (mom_err / mom_scale)
            << " eng_rel=" << (eng_err / eng_scale) << "\n";
  MRF_CHECK(mass_err < 1e-13);
  MRF_CHECK(mom_err / mom_scale < 1e-13);
  MRF_CHECK(eng_err / eng_scale < 1e-13);
}

// ============================================================================
// Test 4: CPU vs GPU residual equivalence on perturbed 3D viscous rotating flow
// ============================================================================
void test_cpu_gpu_equivalence() {
#ifdef RANS_ENABLE_CUDA
  const IdealGas gas(1.4, 287.058, 0.72);
  const Mesh mesh = make_shifted_box(6, 5, 4, 0.1, 0.7, -0.2, 0.4, 0.05, 0.55);
  const RotatingFrame mrf{{35.0, -55.0, 90.0}, {0.05, -0.1, 0.2}};
  const FreestreamState fs{101325.0, 300.0, 25.0, -10.0, 5.0};

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double x = mesh.cell_centroid[3 * idx + 0];
    const double y = mesh.cell_centroid[3 * idx + 1];
    const double z = mesh.cell_centroid[3 * idx + 2];
    const double rho = 1.18 + 0.09 * std::sin(4.0 * x + 3.0 * y - 2.0 * z);
    const double u = 22.0 + 6.0 * std::cos(3.0 * y + 2.0 * z);
    const double v = -14.0 + 5.0 * std::sin(2.5 * x - 3.0 * z);
    const double w = 9.0 + 4.0 * std::cos(2.0 * x + 2.5 * y);
    const double p = 100500.0 + 4000.0 * std::sin(3.0 * x - 2.0 * y + z);
    const double T = p / (rho * gas.R());
    const double a = std::sqrt(gas.gamma() * p / rho);
    states[idx] = gas.to_conservative(Primitive{rho, u, v, w, p, T, a});
  }

  for (int fk = 0; fk < 2; ++fk) {
    std::unique_ptr<InviscidFlux> flux =
        (fk == 0) ? std::unique_ptr<InviscidFlux>(std::make_unique<SlauFlux>())
                  : std::unique_ptr<InviscidFlux>(std::make_unique<Slau2Flux>());
    flux->set_rotating_frame(mrf);
    auto recon = std::make_unique<MusclReconstructor>(
        std::make_unique<NoLimiter>(), 1.0 / 3.0, false, false);
    auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
    auto visc = std::make_unique<ViscousTerm>(
        std::make_unique<LeastSquaresGradient>(mesh),
        std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4),
        std::make_unique<LaminarModel>());
    auto src = std::make_unique<RotatingFrameSourceTerm>(mrf);
    BoundarySet bcs;
    bcs.add("xmin", std::make_unique<FarfieldBc>(fs));
    bcs.add("xmax", std::make_unique<FarfieldBc>(fs));
    bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic(),
                                                   std::array<double, 3>{0.0, 0.0, 0.0}, mrf));
    bcs.add("ymax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(320.0),
                                                   std::array<double, 3>{0.0, 0.0, 0.0}, mrf));
    bcs.add("zmin", std::make_unique<SlipWallBc>());
    bcs.add("zmax", std::make_unique<SlipWallBc>());
    EquationSystem eq(std::move(inv), std::move(visc), std::move(src), std::move(bcs),
                      std::make_unique<SteadyLocalTimeTerm>(10.0));
    ResidualWorkspace ws;
    ws.resize(static_cast<std::size_t>(mesh.n_cells), mesh.faces.size());
    eq.evaluate_residual_only(mesh, gas, states, ws);

    std::vector<cuda::BoundaryPatchDesc> gpu_bcs = {
        {"xmin", cuda::BcKind::FarfieldRiemann, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
        {"xmax", cuda::BcKind::FarfieldRiemann, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
        {"ymin", cuda::BcKind::NoSlipAdiabatic, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
        {"ymax", cuda::BcKind::NoSlipIsothermal, fs, fs.p, 320.0, 0.0, 0.0, 0.0},
        {"zmin", cuda::BcKind::SlipWall, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
        {"zmax", cuda::BcKind::SlipWall, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
    };
    cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, false);
    cuda::ResidualConfig rcfg;
    rcfg.gamma = gas.gamma();
    rcfg.R = gas.R();
    rcfg.Pr = gas.Pr();
    rcfg.flux = (fk == 0) ? cuda::FluxKind::Slau : cuda::FluxKind::Slau2;
    rcfg.first_order = false;
    rcfg.limiter = cuda::LimiterKind::None;
    rcfg.bnd_grad_extrap = false;
    rcfg.enable_viscous = true;
    rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
    rcfg.mrf = mrf;
    cuda::CudaResidualEvaluator eval(dm, rcfg);
    std::vector<Flux5> gpu_res;
    eval.evaluate(states, gpu_res);

    const double diff = rel_l2_flux5(ws.residual, gpu_res);
    std::cout << "[T4] CPU vs GPU 3D viscous MRF (" << (fk == 0 ? "SLAU" : "SLAU2")
              << "): rel_L2=" << diff << "\n";
    MRF_CHECK(diff < 1e-12);
  }
#endif
}

}  // namespace

int main() {
  test_uniform_stationary_preservation();
  test_rigid_body_rotation();
  test_closed_domain_conservation();
  test_cpu_gpu_equivalence();
  std::cout << "mrf_rotating_frame_verification: ALL PASS\n";
  return 0;
}
