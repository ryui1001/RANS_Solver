// ============================================================================
// ① 役割 (Role):
//    S7-1 周期境界ペアリング・流束保存・斜め一様流保存・CPU/GPU 一致検証テスト。
//    attach_periodic_translation / attach_periodic_rotation の正常系・異常系、
//    および周期パッチを持つ 3D 翼列ダクトでの CPU/GPU 残差機械精度一致・流束保存を検証する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - Test 1-2: 並進/回転周期ペアリング精度検証 & 異常入力拒否（誤シフト・パッチ不存在）
//    - Test 3: 斜め一様流（InflowTotal + OutflowPressure + Periodic）保存性 < 1e-12
//    - Test 4: 摂動場での CPU/GPU 残差一致 < 1e-10 (Laminar & SST) & 3D 全周期流束保存 < 1e-13
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md §S7, docs/architecture_design.md §6.1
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
#include "rans/core/state.hpp"
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/periodic_pairing.hpp"
#include "rans/mesh/unstructured_builder.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

#define CHECK(cond)                                                          \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond   \
                << "\n";                                                     \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

namespace {

using namespace rans;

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

double rel_l2_scalar(const double* a, const double* b, std::size_t n) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double d = a[i] - b[i];
    num += d * d;
    den += a[i] * a[i];
  }
  return std::sqrt(num / std::max(den, 1e-30));
}

Mesh build_periodic_duct(int nx, int ny, int nz, double lx, double ly, double lz) {
  BoxSpec bspec;
  bspec.nx = nx;
  bspec.ny = ny;
  bspec.nz = nz;
  bspec.lx = lx;
  bspec.ly = ly;
  bspec.lz = lz;
  Mesh mesh = BoxMeshGenerator(bspec).build();
  const PeriodicPairingStats st = attach_periodic_translation(
      mesh, "ymin", "ymax", {0.0, ly, 0.0}, 1e-6);
  CHECK(st.n_pairs == static_cast<std::size_t>(nx * nz));
  CHECK(st.max_centroid_err < 1e-12);
  CHECK(st.max_rel_area_err < 1e-12);
  CHECK(st.min_normal_dot < -0.999999);
  mesh.validate();
  return mesh;
}

void test_pairing_and_errors() {
  BoxSpec bspec;
  bspec.nx = 4;
  bspec.ny = 3;
  bspec.nz = 2;
  bspec.lx = 2.0;
  bspec.ly = 1.5;
  bspec.lz = 0.5;
  Mesh m = BoxMeshGenerator(bspec).build();

  bool threw_wrong_shift = false;
  try {
    (void)attach_periodic_translation(m, "ymin", "ymax", {0.0, 1.2, 0.0}, 1e-4);
  } catch (const std::exception&) {
    threw_wrong_shift = true;
  }
  CHECK(threw_wrong_shift);

  bool threw_missing = false;
  try {
    (void)attach_periodic_translation(m, "ymin", "no_such_patch", {0.0, 1.5, 0.0}, 1e-4);
  } catch (const std::exception&) {
    threw_missing = true;
  }
  CHECK(threw_missing);

  // Rotational pairing on a 30-deg annular sector (1 radial x 2 theta x 1 axial hexes)
  const double pi = 3.14159265358979323846;
  const double dtheta = pi / 6.0;
  const double r0 = 1.0, r1 = 1.5, z0 = 0.0, z1 = 0.4;
  UnstructuredMeshBuilder b("annular_sector");
  for (int it = 0; it <= 2; ++it) {
    const double th = 0.5 * dtheta * it;
    for (int ir = 0; ir <= 1; ++ir) {
      const double r = (ir == 0) ? r0 : r1;
      for (int iz = 0; iz <= 1; ++iz) {
        b.add_node(r * std::cos(th), r * std::sin(th), (iz == 0) ? z0 : z1);
      }
    }
  }
  auto vid = [](int it, int ir, int iz) -> long long { return it * 4 + ir * 2 + iz; };
  for (int it = 0; it < 2; ++it) {
    const long long hex[8] = {
        vid(it, 0, 0), vid(it, 1, 0), vid(it + 1, 1, 0), vid(it + 1, 0, 0),
        vid(it, 0, 1), vid(it, 1, 1), vid(it + 1, 1, 1), vid(it + 1, 0, 1)};
    b.add_cell(CellKind::Hex, hex);
  }
  const long long f_lo[4] = {vid(0, 0, 0), vid(0, 1, 0), vid(0, 1, 1), vid(0, 0, 1)};
  const long long f_hi[4] = {vid(2, 0, 0), vid(2, 1, 0), vid(2, 1, 1), vid(2, 0, 1)};
  b.add_patch_face("theta_lo", f_lo, 4);
  b.add_patch_face("theta_hi", f_hi, 4);
  for (int it = 0; it < 2; ++it) {
    const long long f_r0[4] = {vid(it, 0, 0), vid(it + 1, 0, 0), vid(it + 1, 0, 1), vid(it, 0, 1)};
    const long long f_r1[4] = {vid(it, 1, 0), vid(it + 1, 1, 0), vid(it + 1, 1, 1), vid(it, 1, 1)};
    const long long f_z0[4] = {vid(it, 0, 0), vid(it, 1, 0), vid(it + 1, 1, 0), vid(it + 1, 0, 0)};
    const long long f_z1[4] = {vid(it, 0, 1), vid(it, 1, 1), vid(it + 1, 1, 1), vid(it + 1, 0, 1)};
    b.add_patch_face("walls", f_r0, 4);
    b.add_patch_face("walls", f_r1, 4);
    b.add_patch_face("walls", f_z0, 4);
    b.add_patch_face("walls", f_z1, 4);
  }
  Mesh sector = b.build();

  const PeriodicPairingStats rst = attach_periodic_rotation(
      sector, "theta_lo", "theta_hi", {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, dtheta, 1e-6);
  CHECK(rst.n_pairs == 1);
  CHECK(rst.max_centroid_err < 1e-12);
  CHECK(rst.max_rel_area_err < 1e-12);
  CHECK(rst.min_normal_dot < -0.999999);
  std::cout << "[PASS] Test 1-2: translational & rotational periodic pairing + error detection\n";
}

void test_oblique_uniform_and_parity() {
  const IdealGas gas(1.4, 287.05, 0.72);
  Mesh mesh = build_periodic_duct(8, 6, 3, 2.0, 1.2, 0.6);
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);

  const double T0 = 420.0, p0 = 1.4e6, M = 0.35;
  const double fac = 1.0 + 0.5 * (gas.gamma() - 1.0) * M * M;
  const double T_in = T0 / fac;
  const double p_in = p0 / std::pow(fac, gas.gamma() / (gas.gamma() - 1.0));
  const double a_in = std::sqrt(gas.gamma() * gas.R() * T_in);
  const double q_in = M * a_in;
  const double ang = 25.0 * (3.14159265358979323846 / 180.0);
  const double u_in = q_in * std::cos(ang), v_in = q_in * std::sin(ang);
  const double rho_in = p_in / (gas.R() * T_in);
  const FreestreamState fs{p_in, T_in, u_in, v_in, 0.0};

  StateField u_uni = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho_in, u_in, v_in, 0.0, p_in, T_in, a_in}));

  std::vector<cuda::BoundaryPatchDesc> gpu_bcs = {
      {"xmin", cuda::BcKind::InflowTotal, fs, p_in, T_in, 0.0, 0.0, 0.0},
      {"xmax", cuda::BcKind::OutflowPressure, fs, p_in, T_in, 0.0, 0.0, 0.0},
      {"zmin", cuda::BcKind::SlipWall, fs, p_in, T_in, 0.0, 0.0, 0.0},
      {"zmax", cuda::BcKind::SlipWall, fs, p_in, T_in, 0.0, 0.0, 0.0},
  };
  WallDistance wd({.wall_patch_names = {"zmin"}, .n_candidate_faces = 8});
  const WallDistanceField& wf = wd.compute(mesh);

  const double k_inf = 1.0, om_inf = 500.0;
  std::vector<cuda::TurbPatchDesc> tbc0 = {
      {"xmin", cuda::TurbBcKind::InletFixed, k_inf}};
  std::vector<cuda::TurbPatchDesc> tbc1 = {
      {"xmin", cuda::TurbBcKind::InletFixed, std::log(om_inf)}};

  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true, &wf, tbc0, tbc1);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.first_order = false;
  rcfg.limiter = cuda::LimiterKind::Venkatakrishnan;
  rcfg.vk_k = 1.0;
  rcfg.vk_scale_invariant = false;
  rcfg.flux = cuda::FluxKind::Slau;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
  cuda::CudaResidualEvaluator ge(dm, rcfg);

  // Test 3: Oblique uniform flow preservation on GPU
  std::vector<Flux5> r_uni;
  ge.evaluate(u_uni, r_uni);
  double max_uni = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    max_uni = std::max({max_uni, std::fabs(r_uni[c].mass), std::fabs(r_uni[c].mx),
                        std::fabs(r_uni[c].my), std::fabs(r_uni[c].mz), std::fabs(r_uni[c].energy)});
  }
  const double ref_scale = rho_in * q_in * q_in * q_in;
  std::cout << "  oblique uniform residual max_rel=" << (max_uni / ref_scale) << "\n";
  CHECK(max_uni / ref_scale < 1e-12);
  std::cout << "[PASS] Test 3: oblique uniform flow preservation across periodic boundaries\n";

  // Test 4: Perturbed periodic state -> CPU vs GPU parity (Laminar + SST) + periodic flux conservation
  StateField u_pert(nc);
  TurbField turb;
  turb.resize(nc, 2);
  const double pi = 3.14159265358979323846;
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = mesh.cell_centroid[3 * c + 0];
    const double y = mesh.cell_centroid[3 * c + 1];
    const double z = mesh.cell_centroid[3 * c + 2];
    const double s = std::sin(2.0 * pi * y / 1.2 + 1.3 * x) * std::cos(1.1 * z);
    const double rho = rho_in * (1.0 + 0.04 * s);
    const double u = u_in * (1.0 + 0.05 * s);
    const double v = v_in * (1.0 - 0.04 * s);
    const double w = 0.03 * q_in * s;
    const double T = T_in * (1.0 + 0.02 * s);
    const double p = rho * gas.R() * T;
    u_pert[c] = gas.to_conservative(Primitive{rho, u, v, w, p, T, a_in});
    turb.scalar(0)[c] = k_inf * (1.0 + 0.2 * s);
    turb.scalar(1)[c] = std::log(om_inf * (1.0 - 0.15 * s));
  }

  BoundarySet cpu_bcs;
  cpu_bcs.add("xmin", std::make_unique<SubsonicInflowBc>(fs, InflowMode::TotalConditions));
  cpu_bcs.add("xmax", std::make_unique<SubsonicOutflowBc>(p_in));
  cpu_bcs.add("zmin", std::make_unique<SlipWallBc>());
  cpu_bcs.add("zmax", std::make_unique<SlipWallBc>());

  EquationSystem eq(
      std::make_unique<InviscidTerm>(
          std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0, false),
                                               1.0 / 3.0, false, true),
          std::make_unique<SlauFlux>()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4),
                                    std::make_unique<LaminarModel>()),
      nullptr, std::move(cpu_bcs), std::make_unique<SteadyLocalTimeTerm>(10.0));
  ResidualWorkspace ws;
  ws.resize(nc, mesh.faces.size());
  eq.evaluate_residual_only(mesh, gas, u_pert, ws);

  std::vector<Flux5> r_gpu;
  ge.evaluate(u_pert, r_gpu);
  const double err_mean = rel_l2_flux5(ws.residual, r_gpu);
  std::cout << "  periodic perturbed mean CPU/GPU rel_L2=" << err_mean << "\n";
  CHECK(err_mean < 1e-11);

  // SST transport CPU vs GPU parity across periodic boundaries
  cuda::TurbTransportConfig tcfg;
  tcfg.model = cuda::TurbModelKind::Sst;
  tcfg.sst_use_log_omega = true;
  tcfg.gamma = gas.gamma();
  tcfg.R = gas.R();
  cuda::CudaTurbTransport gturb(dm, tcfg);

  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = 1;
  cuda::CudaLineSgsPreconditioner precond(dm, gas.gamma(), gas.R(), lcfg);
  cuda::CoupledNkConfig nk_cfg;
  cuda::CudaCoupledNewtonKrylovSolver solver(ge, precond, &gturb, nk_cfg);
  std::vector<Flux5> gpu_rmean_sst;
  std::vector<double> gpu_rt_all;
  solver.evaluate_coupled(u_pert, &turb, gpu_rmean_sst, &gpu_rt_all);

  SstModel sst_cpu(turb, wf, 1e-6, true);
  TurbBcSet tbc_cpu0, tbc_cpu1;
  tbc_cpu0.add("xmin", std::make_unique<TurbInletFixedBc>(k_inf));
  tbc_cpu1.add("xmin", std::make_unique<TurbInletFixedBc>(std::log(om_inf)));
  ScalarTransport transport(mesh, gas, wf, std::make_unique<FirstOrderScalarReconstructor>());
  transport.set_multi_source(&sst_cpu);
  transport.set_bc(0, &tbc_cpu0);
  transport.set_bc(1, &tbc_cpu1);
  std::vector<Primitive> prim(nc);
  for (std::size_t c = 0; c < nc; ++c) prim[c] = gas.to_primitive(u_pert[c]);
  const std::vector<double> r_cpu_t0 = transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 0);
  const std::vector<double> r_cpu_t1 = transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 1);

  const double err_k = rel_l2_scalar(r_cpu_t0.data(), gpu_rt_all.data(), nc);
  const double err_om = rel_l2_scalar(r_cpu_t1.data(), gpu_rt_all.data() + nc, nc);
  std::cout << "  periodic SST CPU/GPU rel_L2: k=" << err_k << " ln(omega)=" << err_om << "\n";
  CHECK(err_k < 1e-10);
  CHECK(err_om < 1e-10);

  // All-periodic 3D box flux conservation check: sum_c (V_c * R_c) == 0 to machine precision
  BoxSpec pspec;
  pspec.nx = 5;
  pspec.ny = 4;
  pspec.nz = 3;
  pspec.lx = 1.0;
  pspec.ly = 1.0;
  pspec.lz = 1.0;
  Mesh pbox = BoxMeshGenerator(pspec).build();
  (void)attach_periodic_translation(pbox, "xmin", "xmax", {1.0, 0.0, 0.0}, 1e-6);
  (void)attach_periodic_translation(pbox, "ymin", "ymax", {0.0, 1.0, 0.0}, 1e-6);
  (void)attach_periodic_translation(pbox, "zmin", "zmax", {0.0, 0.0, 1.0}, 1e-6);
  pbox.validate();
  const std::size_t ncp = static_cast<std::size_t>(pbox.n_cells);
  StateField u_box(ncp);
  for (std::size_t c = 0; c < ncp; ++c) {
    const double x = pbox.cell_centroid[3 * c + 0];
    const double y = pbox.cell_centroid[3 * c + 1];
    const double z = pbox.cell_centroid[3 * c + 2];
    const double s = std::sin(2.0 * pi * x) * std::cos(2.0 * pi * y) + 0.5 * std::sin(2.0 * pi * z);
    const double rho = rho_in * (1.0 + 0.05 * s);
    const double u = u_in * (1.0 + 0.06 * s);
    const double v = v_in * (1.0 - 0.04 * s);
    const double w = 0.05 * q_in * s;
    const double T = T_in * (1.0 + 0.03 * s);
    u_box[c] = gas.to_conservative(Primitive{rho, u, v, w, rho * gas.R() * T, T, a_in});
  }
  cuda::DeviceMesh dm_box = cuda::DeviceMesh::upload(pbox, {}, true, nullptr);
  cuda::CudaResidualEvaluator ge_box(dm_box, rcfg);
  std::vector<Flux5> r_box;
  ge_box.evaluate(u_box, r_box);
  Flux5 sum_f{};
  double l1_f = 0.0;
  for (std::size_t c = 0; c < ncp; ++c) {
    const double vol = pbox.cell_volume[c];
    sum_f.mass += vol * r_box[c].mass;
    sum_f.mx += vol * r_box[c].mx;
    sum_f.my += vol * r_box[c].my;
    sum_f.mz += vol * r_box[c].mz;
    sum_f.energy += vol * r_box[c].energy;
    l1_f += vol * (std::fabs(r_box[c].mass) + std::fabs(r_box[c].mx) + std::fabs(r_box[c].my) +
                   std::fabs(r_box[c].mz) + std::fabs(r_box[c].energy));
  }
  const double cons_err = (std::fabs(sum_f.mass) + std::fabs(sum_f.mx) + std::fabs(sum_f.my) +
                           std::fabs(sum_f.mz) + std::fabs(sum_f.energy)) / std::max(l1_f, 1e-30);
  std::cout << "  all-periodic 3D flux conservation rel_err=" << cons_err << "\n";
  CHECK(cons_err < 1e-13);
  std::cout << "[PASS] Test 4: periodic CPU/GPU parity (Laminar & SST) + flux conservation\n";
}

}  // namespace

int main() {
  test_pairing_and_errors();
  test_oblique_uniform_and_parity();
  std::cout << "periodic_cascade_verification: ALL PASSED\n";
  return 0;
}
