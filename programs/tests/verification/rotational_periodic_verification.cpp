// ============================================================================
// ① 役割 (Role):
//    Stage 9 (S9A) 回転周期境界 + MRF + 静止シュラウド検証ゲート:
//    1. 環状セクタ格子（Δθ=15°）における静止一様流の機械精度保存（CPU/GPU）
//    2. 3D 旋回粘性流での CPU vs GPU 残差機械精度一致（MUSCL+Venkat+粘性+MRF+静止シュラウド）
//    3. 回転周期境界付き環状クエット流（回転ハブ + 静止シュラウド）の GPU NK 定常収束・
//       軸対称性・周方向速度分布検証
//    4. 回転周期境界 + MRF + SA-neg 乱流連成（NV=6）の GPU 収束・軸対称性検証
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - main(): 4 検証テストを順次実行し全件 PASS で 0 を返す
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9)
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
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/periodic_pairing.hpp"
#include "rans/mesh/unstructured_builder.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/turb/turb_field.hpp"

#ifdef RANS_ENABLE_CUDA
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#endif

#define RP_CHECK(cond)                                                     \
  do {                                                                     \
    if (!(cond)) {                                                         \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond \
                << "\n";                                                   \
      std::exit(1);                                                        \
    }                                                                      \
  } while (0)

namespace {

using namespace rans;

constexpr double kPi = 3.14159265358979323846;

// Build a curved annular sector hex mesh:
// r in [r_in, r_out], theta in [0, dtheta_rad], z in [z0, z1]
// Patches: hub (r=r_in), shroud (r=r_out), per_lo (theta=0), per_hi (theta=dtheta),
//          inlet (z=z0), outlet (z=z1).
Mesh make_annular_sector(int nr, int nt, int nz,
                         double r_in, double r_out, double dtheta_rad,
                         double z0, double z1) {
  UnstructuredMeshBuilder b("annular_sector");
  auto nid = [&](int ir, int it, int iz) -> long long {
    return static_cast<long long>(ir) +
           static_cast<long long>(nr + 1) *
               (static_cast<long long>(it) + static_cast<long long>(nt + 1) * iz);
  };
  for (int iz = 0; iz <= nz; ++iz) {
    const double z = z0 + (z1 - z0) * (double(iz) / nz);
    for (int it = 0; it <= nt; ++it) {
      const double th = dtheta_rad * (double(it) / nt);
      const double c = std::cos(th), s = std::sin(th);
      for (int ir = 0; ir <= nr; ++ir) {
        const double r = r_in + (r_out - r_in) * (double(ir) / nr);
        b.add_node(r * c, r * s, z);
      }
    }
  }
  for (int iz = 0; iz < nz; ++iz) {
    for (int it = 0; it < nt; ++it) {
      for (int ir = 0; ir < nr; ++ir) {
        // Right-handed hex: (ir,it,iz) -> (ir+1,it,iz) -> (ir+1,it+1,iz) -> (ir,it+1,iz)
        // bottom (iz), top (iz+1)
        const long long hex[8] = {
            nid(ir, it, iz),         nid(ir + 1, it, iz),
            nid(ir + 1, it + 1, iz), nid(ir, it + 1, iz),
            nid(ir, it, iz + 1),     nid(ir + 1, it, iz + 1),
            nid(ir + 1, it + 1, iz + 1), nid(ir, it + 1, iz + 1),
        };
        b.add_cell(CellKind::Hex, hex);

        if (ir == 0) {
          const long long f[4] = {nid(0, it, iz), nid(0, it + 1, iz),
                                  nid(0, it + 1, iz + 1), nid(0, it, iz + 1)};
          b.add_patch_face("hub", f, 4);
        }
        if (ir == nr - 1) {
          const long long f[4] = {nid(nr, it, iz), nid(nr, it + 1, iz),
                                  nid(nr, it + 1, iz + 1), nid(nr, it, iz + 1)};
          b.add_patch_face("shroud", f, 4);
        }
        if (it == 0) {
          const long long f[4] = {nid(ir, 0, iz), nid(ir + 1, 0, iz),
                                  nid(ir + 1, 0, iz + 1), nid(ir, 0, iz + 1)};
          b.add_patch_face("per_lo", f, 4);
        }
        if (it == nt - 1) {
          const long long f[4] = {nid(ir, nt, iz), nid(ir + 1, nt, iz),
                                  nid(ir + 1, nt, iz + 1), nid(ir, nt, iz + 1)};
          b.add_patch_face("per_hi", f, 4);
        }
        if (iz == 0) {
          const long long f[4] = {nid(ir, it, 0), nid(ir + 1, it, 0),
                                  nid(ir + 1, it + 1, 0), nid(ir, it + 1, 0)};
          b.add_patch_face("inlet", f, 4);
        }
        if (iz == nz - 1) {
          const long long f[4] = {nid(ir, it, nz), nid(ir + 1, it, nz),
                                  nid(ir + 1, it + 1, nz), nid(ir, it + 1, nz)};
          b.add_patch_face("outlet", f, 4);
        }
      }
    }
  }
  Mesh mesh = b.build();
  const PeriodicPairingStats st = attach_periodic_rotation(
      mesh, "per_lo", "per_hi", {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, dtheta_rad);
  RP_CHECK(st.n_pairs == nr * nz);
  RP_CHECK(st.max_centroid_err < 1e-12);
  RP_CHECK(st.max_rel_area_err < 1e-12);
  RP_CHECK(st.min_normal_dot < -1.0 + 1e-12);
  mesh.validate();
  return mesh;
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
// Test 1: Stationary uniform preservation on rotational periodic annular sector
// ============================================================================
void test_uniform_preservation() {
  const IdealGas gas(1.4, 287.058, 0.72);
  const double dth = 15.0 * (kPi / 180.0);
  const Mesh mesh = make_annular_sector(6, 4, 4, 0.3, 0.5, dth, 0.0, 0.15);
  const RotatingFrame mrf{{0.0, 0.0, -366.52}, {0.0, 0.0, 0.0}};
  const double p0 = 101325.0, T0 = 300.0;
  const double rho0 = p0 / (gas.R() * T0);
  const double a0 = std::sqrt(gas.gamma() * gas.R() * T0);
  const FreestreamState fs{p0, T0, 0.0, 0.0, 0.0};
  const StateField states = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho0, 0.0, 0.0, 0.0, p0, T0, a0}));

  auto flux = std::make_unique<Slau2Flux>();
  flux->set_rotating_frame(mrf);
  auto recon = std::make_unique<MusclReconstructor>(
      std::make_unique<NoLimiter>(), 1.0 / 3.0, false, false);
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
  auto src = std::make_unique<RotatingFrameSourceTerm>(mrf);
  BoundarySet bcs;
  for (const BoundaryPatch& p : mesh.patches) {
    if (p.name == "per_lo" || p.name == "per_hi") continue;
    bcs.add(p.name, std::make_unique<FarfieldBc>(fs));
  }
  EquationSystem eq(std::move(inv), nullptr, std::move(src), std::move(bcs),
                    std::make_unique<SteadyLocalTimeTerm>(10.0));
  ResidualWorkspace ws;
  ws.resize(static_cast<std::size_t>(mesh.n_cells), mesh.faces.size());
  eq.evaluate_residual_only(mesh, gas, states, ws);
  const double cpu_max = max_norm_flux5(ws.residual) / p0;
  RP_CHECK(cpu_max < 1e-13);

#ifdef RANS_ENABLE_CUDA
  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  for (const BoundaryPatch& p : mesh.patches) {
    if (p.name == "per_lo" || p.name == "per_hi") continue;
    gpu_bcs.push_back({p.name, cuda::BcKind::FarfieldRiemann, fs, p0, T0, 0.0, 0.0, 0.0});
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
  eval.evaluate(states, gpu_res);
  const double gpu_max = max_norm_flux5(gpu_res) / p0;
  RP_CHECK(gpu_max < 1e-13);
  std::cout << "[T1] uniform preservation: cpu_max/p0=" << cpu_max
            << " gpu_max/p0=" << gpu_max << "\n";
#endif
}

// ============================================================================
// Test 2: CPU vs GPU exact residual match on swirling viscous + MRF +
//         stationary shroud + Venkatakrishnan MUSCL + rotational periodicity
// ============================================================================
void test_cpu_gpu_swirling_match() {
  const IdealGas gas(1.4, 287.058, 0.72);
  const double dth = 15.0 * (kPi / 180.0);
  const Mesh mesh = make_annular_sector(6, 5, 4, 0.3, 0.5, dth, 0.0, 0.15);
  const RotatingFrame mrf{{0.0, 0.0, -300.0}, {0.0, 0.0, 0.0}};
  const double p0 = 120000.0, T0 = 310.0;

  // Axisymmetric swirling state with radial & axial variations
  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double x = mesh.cell_centroid[3 * idx + 0];
    const double y = mesh.cell_centroid[3 * idx + 1];
    const double z = mesh.cell_centroid[3 * idx + 2];
    const double r = std::hypot(x, y);
    const double th = std::atan2(y, x);
    const double ur = 5.0 * std::sin(kPi * (r - 0.3) / 0.2);
    const double uth = -220.0 * r * (0.5 - r) / 0.2 + 25.0 * std::sin(kPi * z / 0.15);
    const double uz = 60.0 + 15.0 * (r - 0.4) + 5.0 * std::cos(kPi * z / 0.15);
    const double ux = ur * std::cos(th) - uth * std::sin(th);
    const double uy = ur * std::sin(th) + uth * std::cos(th);
    const double p = p0 + 4000.0 * (r - 0.3) - 1500.0 * z;
    const double T = T0 + 12.0 * (r - 0.3) + 4.0 * z;
    const double rho = p / (gas.R() * T);
    const double a = std::sqrt(gas.gamma() * gas.R() * T);
    states[idx] = gas.to_conservative(Primitive{rho, ux, uy, uz, p, T, a});
  }

  auto flux = std::make_unique<Slau2Flux>();
  flux->set_rotating_frame(mrf);
  auto recon = std::make_unique<MusclReconstructor>(
      std::make_unique<VenkatakrishnanLimiter>(0.3, false), 1.0 / 3.0, false, true);
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
  auto visc = std::make_unique<ViscousTerm>(
      std::make_unique<LeastSquaresGradient>(mesh),
      std::make_unique<SutherlandViscosity>(),
      std::make_unique<LaminarModel>());
  auto src = std::make_unique<RotatingFrameSourceTerm>(mrf);

  const FreestreamState fs{p0, T0, 0.0, 0.0, 60.0};
  BoundarySet bcs;
  auto hub_bc = std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(T0));
  hub_bc->set_rotating_frame(mrf);
  hub_bc->set_stationary_in_inertial(false);
  bcs.add("hub", std::move(hub_bc));

  auto shroud_bc = std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(T0));
  shroud_bc->set_rotating_frame(mrf);
  shroud_bc->set_stationary_in_inertial(true);
  bcs.add("shroud", std::move(shroud_bc));

  bcs.add("inlet", std::make_unique<SlipWallBc>());
  bcs.add("outlet", std::make_unique<SlipWallBc>());

  EquationSystem eq(std::move(inv), std::move(visc), std::move(src), std::move(bcs),
                    std::make_unique<SteadyLocalTimeTerm>(10.0));
  ResidualWorkspace ws;
  ws.resize(static_cast<std::size_t>(mesh.n_cells), mesh.faces.size());
  eq.evaluate_residual_only(mesh, gas, states, ws);

  // Check discrete mass conservation on closed annular sector (hub/shroud/inlet/outlet are walls)
  double sum_mass = 0.0, sum_abs_mass = 0.0;
  for (const Flux5& r : ws.residual) {
    sum_mass += r.mass;
    sum_abs_mass += std::fabs(r.mass);
  }
  const double mass_cons = std::fabs(sum_mass) / std::max(sum_abs_mass, 1e-30);
  RP_CHECK(mass_cons < 1e-13);

#ifdef RANS_ENABLE_CUDA
  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  {
    cuda::BoundaryPatchDesc d{"hub", cuda::BcKind::NoSlipIsothermal, fs, p0, T0, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = false;
    gpu_bcs.push_back(d);
  }
  {
    cuda::BoundaryPatchDesc d{"shroud", cuda::BcKind::NoSlipIsothermal, fs, p0, T0, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = true;
    gpu_bcs.push_back(d);
  }
  gpu_bcs.push_back({"inlet", cuda::BcKind::SlipWall, fs, p0, T0, 0.0, 0.0, 0.0});
  gpu_bcs.push_back({"outlet", cuda::BcKind::SlipWall, fs, p0, T0, 0.0, 0.0, 0.0});

  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau2;
  rcfg.first_order = false;
  rcfg.limiter = cuda::LimiterKind::Venkatakrishnan;
  rcfg.vk_k = 0.3;
  rcfg.vk_scale_invariant = false;
  rcfg.muscl_kappa = 1.0 / 3.0;
  rcfg.bnd_grad_extrap = true;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
  rcfg.mrf = mrf;
  cuda::CudaResidualEvaluator eval(dm, rcfg);
  std::vector<Flux5> gpu_res;
  eval.evaluate(states, gpu_res);

  const double diff = rel_l2_flux5(ws.residual, gpu_res);
  std::cout << "[T2] CPU vs GPU swirling viscous+MRF+stationary_shroud rel_L2=" << diff
            << " mass_cons=" << mass_cons << "\n";
  RP_CHECK(diff < 1e-12);
#endif
}

// ============================================================================
// Test 3: GPU Coupled NK convergence of rotating hub + stationary shroud
//         annular Couette flow (laminar) + axisymmetry check
// ============================================================================
void test_gpu_taylor_couette_stationary_shroud() {
#ifdef RANS_ENABLE_CUDA
  const IdealGas gas(1.4, 287.058, 0.72);
  const int nr = 10, nt = 4, nz = 2;
  const double r_in = 0.3, r_out = 0.4, dth = 15.0 * (kPi / 180.0);
  const Mesh mesh = make_annular_sector(nr, nt, nz, r_in, r_out, dth, 0.0, 0.05);
  const double omega_z = 120.0;
  const RotatingFrame mrf{{0.0, 0.0, omega_z}, {0.0, 0.0, 0.0}};
  const double p0 = 100000.0, T0 = 300.0;
  const double rho0 = p0 / (gas.R() * T0);
  const double a0 = std::sqrt(gas.gamma() * gas.R() * T0);
  const FreestreamState fs{p0, T0, 0.0, 0.0, 0.0};

  // Initialize with linear circumferential velocity from hub (omega*r_in) to shroud (0)
  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double x = mesh.cell_centroid[3 * idx + 0];
    const double y = mesh.cell_centroid[3 * idx + 1];
    const double r = std::hypot(x, y);
    const double th = std::atan2(y, x);
    const double frac = (r_out - r) / (r_out - r_in);
    const double uth = omega_z * r_in * frac;
    const double ux = -uth * std::sin(th);
    const double uy = uth * std::cos(th);
    states[idx] = gas.to_conservative(Primitive{rho0, ux, uy, 0.0, p0, T0, a0});
  }

  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  {
    cuda::BoundaryPatchDesc d{"hub", cuda::BcKind::NoSlipIsothermal, fs, p0, T0, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = false;
    gpu_bcs.push_back(d);
  }
  {
    cuda::BoundaryPatchDesc d{"shroud", cuda::BcKind::NoSlipIsothermal, fs, p0, T0, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = true;
    gpu_bcs.push_back(d);
  }
  gpu_bcs.push_back({"inlet", cuda::BcKind::SlipWall, fs, p0, T0, 0.0, 0.0, 0.0});
  gpu_bcs.push_back({"outlet", cuda::BcKind::SlipWall, fs, p0, T0, 0.0, 0.0, 0.0});

  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau2;
  rcfg.first_order = false;
  rcfg.limiter = cuda::LimiterKind::None;
  rcfg.vk_k = 0.3;
  rcfg.vk_scale_invariant = true;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Constant;
  rcfg.mu_const = 0.05;  // Re ~ 85 (strictly sub-critical laminar Taylor-Couette)
  rcfg.mrf = mrf;

  cuda::CudaResidualEvaluator eval(dm, rcfg);
  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = 2;
  cuda::CudaLineSgsPreconditioner precond(dm, gas.gamma(), gas.R(), lcfg);
  cuda::CoupledNkConfig nk;
  nk.max_steps = 120;
  nk.residual_tol = 1e-9;
  nk.cfl0 = 20.0;
  nk.cfl_max = 1e8;
  nk.gmres_restart = 40;
  nk.gmres_max_iter = 40;
  nk.gmres_tol = 1e-2;
  nk.precond_mode = cuda::CoupledPrecondKind::CoupledLineSgs;

  cuda::CudaCoupledNewtonKrylovSolver solver(eval, precond, nullptr, nk);
  const cuda::CoupledNkReport rep = solver.solve(states, nullptr);
  std::cout << "[T3] Couette stationary-shroud: steps=" << rep.steps
            << " res=" << rep.initial_residual << "->" << rep.final_residual
            << " conv=" << rep.converged << "\n";
  RP_CHECK(rep.converged);

  // Check axisymmetry across theta cells & monotonic uth from hub to shroud
  double max_th_spread = 0.0;
  std::vector<double> uth_r(nr, 0.0);
  for (int ir = 0; ir < nr; ++ir) {
    double uth_min = 1e30, uth_max = -1e30;
    for (int it = 0; it < nt; ++it) {
      const long long c = ir + nr * (it + nt * 0);
      const std::size_t idx = static_cast<std::size_t>(c);
      const Primitive q = gas.to_primitive(states[idx], c);
      const double x = mesh.cell_centroid[3 * idx + 0];
      const double y = mesh.cell_centroid[3 * idx + 1];
      const double th = std::atan2(y, x);
      const double uth = -q.u * std::sin(th) + q.v * std::cos(th);
      uth_min = std::min(uth_min, uth);
      uth_max = std::max(uth_max, uth);
      uth_r[ir] += uth / nt;
    }
    max_th_spread = std::max(max_th_spread, uth_max - uth_min);
  }
  std::cout << "[T3] uth(hub)=" << uth_r.front() << " uth(shroud)=" << uth_r.back()
            << " max_theta_spread=" << max_th_spread << "\n";
  RP_CHECK(max_th_spread < 1e-6);
  RP_CHECK(uth_r.front() > 0.7 * omega_z * r_in);
  RP_CHECK(uth_r.back() < 0.3 * omega_z * r_in);
  for (int ir = 0; ir + 1 < nr; ++ir) {
    RP_CHECK(uth_r[ir] > uth_r[ir + 1]);
  }
#endif
}

// ============================================================================
// Test 4: GPU SA-neg turbulence + MRF + rotational periodicity convergence
// ============================================================================
void test_gpu_sa_rotational_periodic() {
#ifdef RANS_ENABLE_CUDA
  const IdealGas gas(1.4, 287.058, 0.72);
  const int nr = 8, nt = 4, nz = 2;
  const double r_in = 0.3, r_out = 0.4, dth = 15.0 * (kPi / 180.0);
  const Mesh mesh = make_annular_sector(nr, nt, nz, r_in, r_out, dth, 0.0, 0.05);
  const double omega_z = 120.0;
  const RotatingFrame mrf{{0.0, 0.0, omega_z}, {0.0, 0.0, 0.0}};
  const double p0 = 100000.0, T0 = 300.0;
  const double rho0 = p0 / (gas.R() * T0);
  const double a0 = std::sqrt(gas.gamma() * gas.R() * T0);
  const double mu0 = 1.716e-5 * std::pow(T0 / 273.15, 1.5) * (273.15 + 110.4) / (T0 + 110.4);
  const double nu0 = mu0 / rho0;
  const double uz0 = 50.0;
  const FreestreamState fs{p0, T0, 0.0, 0.0, uz0};

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double x = mesh.cell_centroid[3 * idx + 0];
    const double y = mesh.cell_centroid[3 * idx + 1];
    const double r = std::hypot(x, y);
    const double th = std::atan2(y, x);
    const double frac = (r_out - r) / (r_out - r_in);
    const double uth = omega_z * r_in * frac;
    states[idx] = gas.to_conservative(
        Primitive{rho0, -uth * std::sin(th), uth * std::cos(th), uz0, p0, T0, a0});
  }
  TurbField turb;
  turb.resize(static_cast<std::size_t>(mesh.n_cells), 1);
  std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), 3.0 * nu0);

  WallDistance wd({.wall_patch_names = {"hub", "shroud"}, .n_candidate_faces = 12});
  const WallDistanceField& wf = wd.compute(mesh);

  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  {
    cuda::BoundaryPatchDesc d{"hub", cuda::BcKind::NoSlipIsothermal, fs, p0, T0, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = false;
    gpu_bcs.push_back(d);
  }
  {
    cuda::BoundaryPatchDesc d{"shroud", cuda::BcKind::NoSlipIsothermal, fs, p0, T0, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = true;
    gpu_bcs.push_back(d);
  }
  gpu_bcs.push_back({"inlet", cuda::BcKind::InflowTotal, fs, p0, T0, 0.0, 0.0, 0.0});
  gpu_bcs.push_back({"outlet", cuda::BcKind::OutflowPressure, fs, p0, T0, 0.0, 0.0, 0.0});

  std::vector<cuda::TurbPatchDesc> tbc0 = {
      {"hub", cuda::TurbBcKind::WallZero, 0.0},
      {"shroud", cuda::TurbBcKind::WallZero, 0.0},
      {"inlet", cuda::TurbBcKind::InletRatio, 3.0},
  };
  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true, &wf, tbc0, {});

  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau2;
  rcfg.first_order = false;
  rcfg.limiter = cuda::LimiterKind::None;
  rcfg.vk_k = 0.3;
  rcfg.vk_scale_invariant = true;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
  rcfg.mrf = mrf;

  cuda::CudaResidualEvaluator eval(dm, rcfg);
  cuda::TurbTransportConfig tcfg;
  tcfg.model = cuda::TurbModelKind::Sa;
  tcfg.sa_neg = true;
  tcfg.sa_use_ft2 = false;
  tcfg.gamma = gas.gamma();
  tcfg.R = gas.R();
  tcfg.mrf = mrf;
  cuda::CudaTurbTransport gturb(dm, tcfg);

  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = 2;
  cuda::CudaLineSgsPreconditioner precond(dm, gas.gamma(), gas.R(), lcfg);
  cuda::CoupledNkConfig nk;
  nk.max_steps = 120;
  nk.residual_tol = 1e-8;
  nk.cfl0 = 15.0;
  nk.cfl_max = 1e8;
  nk.gmres_restart = 40;
  nk.gmres_max_iter = 40;
  nk.gmres_tol = 1e-2;
  nk.precond_mode = cuda::CoupledPrecondKind::CoupledLineSgs;
  nk.allow_negative_turb0 = true;

  cuda::CudaCoupledNewtonKrylovSolver solver(eval, precond, &gturb, nk);
  const cuda::CoupledNkReport rep = solver.solve(states, &turb);
  std::cout << "[T4] SA-neg + MRF + rot-periodic: steps=" << rep.steps
            << " res=" << rep.initial_residual << "->" << rep.final_residual
            << " conv=" << rep.converged << "\n";
  RP_CHECK(rep.converged);

  // Check axisymmetry of nu_tilde across theta cells
  double max_nh_spread = 0.0;
  double max_nh = 0.0;
  for (int ir = 0; ir < nr; ++ir) {
    double lo = 1e30, hi = -1e30;
    for (int it = 0; it < nt; ++it) {
      const std::size_t idx = static_cast<std::size_t>(ir + nr * (it + nt * 0));
      const double nh = turb.scalar(0)[idx];
      lo = std::min(lo, nh);
      hi = std::max(hi, nh);
      max_nh = std::max(max_nh, std::fabs(nh));
    }
    max_nh_spread = std::max(max_nh_spread, hi - lo);
  }
  const double rel_spread = max_nh_spread / std::max(max_nh, 1e-12);
  std::cout << "[T4] SA-neg max_nh=" << max_nh << " rel_theta_spread=" << rel_spread << "\n";
  RP_CHECK(rel_spread < 1e-6);
#endif
}

}  // namespace

int main() {
  test_uniform_preservation();
  test_cpu_gpu_swirling_match();
  test_gpu_taylor_couette_stationary_shroud();
  test_gpu_sa_rotational_periodic();
  std::cout << "rotational_periodic_verification: ALL PASS\n";
  return 0;
}
