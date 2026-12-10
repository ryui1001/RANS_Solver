// ============================================================================
// ① 役割 (Role):
//    k-ω SST（Menter 1994 / TMR SSTm）2 方程式モデル・2 変数輸送・乱流 BC の統合 Gate。
//    定数と F_1/F_2 ブレンディングの Golden 値、未定義壁距離・スカラー数不一致の拒否、
//    均一流適合性、渦粘性非負性と κ_t 関係式、生成項 20 倍リミッタ、交差拡散の符号別陰化、
//    下限クリップ 1 種（k≥0, ω≥1e-10）、壁面 ω_wall=60ν/(β_1 d²)・入口固定 BC、
//    k・ω 両式の保存則収支（機械精度）、連成スモーク後の有限性・異常検知・JSON 出力を検査。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SstModel::blending_f1 / blending_f2 / eddy_viscosity / blend /
//      compute_eddy_viscosity / evaluate_cell / clip_floor
//    - ScalarTransport（set_multi_source + set_bc(0/1)）
//    - TurbWallZeroBc / TurbWallOmegaBc / TurbInletFixedBc / TurbPreserveBc
//    - CoupledSolver による NS + SST 連成スモーク
// ③ 対応する設計書セクション (Design Reference):
//    - openspec/changes/s6-turbulence-2d/tasks.md 6.1〜6.5, 7.1
//    - datasets/knowledge/tmr_equations/temp1sst.tex（Eq.(1)〜(39)）
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <span>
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
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/coupled_solver.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

std::vector<std::string> g_cases;

void check(bool passed, const char* expr, int line) {
  if (!passed) {
    std::cerr << "FAIL at " << __FILE__ << ':' << line << ": " << expr << '\n';
    std::exit(1);
  }
}
#define GATE_CHECK(cond) check((cond), #cond, __LINE__)

void report(const std::string& name) {
  g_cases.push_back(name);
  std::cout << "  " << name << ": PASS\n";
}

template <class Action>
bool rejects(Action&& action, ErrCode code = ErrCode::InvalidParameter) {
  try {
    action();
  } catch (const SolverError& e) {
    return e.code == code;
  }
  return false;
}

WallDistanceField make_defined_dist(long long n_cells, double value = 0.05) {
  WallDistanceField wf;
  wf.n_cells = n_cells;
  wf.distance.assign(static_cast<std::size_t>(n_cells), value);
  wf.defined.assign(static_cast<std::size_t>(n_cells), 1);
  wf.n_undefined = 0;
  wf.d_min = value;
  wf.d_max = value;
  return wf;
}

std::vector<Primitive> uniform_prim(long long n_cells, double rho, double u, double v) {
  std::vector<Primitive> prim(static_cast<std::size_t>(n_cells));
  for (auto& w : prim) {
    w.rho = rho;
    w.u = u;
    w.v = v;
    w.w = 0.0;
    w.p = 101325.0;
    w.T = 300.0;
    w.a = 347.2;
  }
  return prim;
}

class NegativeMultiPushSource final : public MultiTransportSource {
 public:
  NegativeMultiPushSource(double s0, double s1) : s0_(s0), s1_(s1) {}
  int n_scalars() const override { return 2; }
  void evaluate_cell(const MultiTransportCellContext& ctx,
                     MultiTransportCellResult& out) const override {
    out.diffusivity[0] = ctx.mu_mol;
    out.diffusivity[1] = ctx.mu_mol;
    out.s_explicit[0] = s0_;
    out.s_explicit[1] = s1_;
    out.d_implicit[0] = 0.0;
    out.d_implicit[1] = 0.0;
  }
  double clip_floor(int s) const override {
    return (s == 0) ? SstModel::kMinK : SstModel::kMinOmega;
  }

 private:
  double s0_, s1_;
};

void test_golden_constants_and_blending() {
  const double g1_ref = 0.075 / 0.09 - 0.5 * 0.41 * 0.41 / 0.3;
  const double g2_ref = 0.0828 / 0.09 - 0.856 * 0.41 * 0.41 / 0.3;
  GATE_CHECK(std::fabs(SstModel::kGamma1 - g1_ref) < 1e-15);
  GATE_CHECK(std::fabs(SstModel::kGamma2 - g2_ref) < 1e-15);

  // 中間域 F1, F2（飽和していない値で式を直接検証）
  const double f1 = SstModel::blending_f1(0.01, 20.0, 0.2, 1e-5, 1.0, 10.0);
  const double arg1_ref = 5.0 / 18.0;
  const double f1_ref = std::tanh(std::pow(arg1_ref, 4));
  GATE_CHECK(std::fabs(f1 - f1_ref) < 1e-14);

  const double f2 = SstModel::blending_f2(0.01, 20.0, 0.2, 1e-5);
  const double f2_ref = std::tanh(std::pow(5.0 / 9.0, 2));
  GATE_CHECK(std::fabs(f2 - f2_ref) < 1e-14);

  // Bradshaw 制限の非活性（小渦度）と活性（大渦度）
  const double mut_unlim = SstModel::eddy_viscosity(1.0, 0.01, 20.0, 1.0, f2);
  GATE_CHECK(std::fabs(mut_unlim - 0.01 / 20.0) < 1e-15);
  const double mut_lim = SstModel::eddy_viscosity(1.0, 0.01, 20.0, 100.0, f2);
  const double mut_lim_ref = 1.0 * 0.31 * 0.01 / (100.0 * f2_ref);
  GATE_CHECK(std::fabs(mut_lim - mut_lim_ref) < 1e-15);
  GATE_CHECK(mut_lim < mut_unlim);
  report("sst_golden_constants_and_blending");
}

void test_guard_rejections() {
  TurbField tf1;
  tf1.resize(4, 1);
  WallDistanceField wf = make_defined_dist(4);
  GATE_CHECK(rejects([&] { SstModel m(tf1, wf); }, ErrCode::CountMismatch));

  TurbField tf2;
  tf2.resize(4, 2);
  WallDistanceField undef = make_defined_dist(4);
  undef.defined[2] = 0;
  undef.n_undefined = 1;
  undef.distance[2] = kWallDistanceUndefined;
  GATE_CHECK(rejects([&] { SstModel m(tf2, undef); }, ErrCode::InvalidParameter));

  GATE_CHECK(rejects([] { TurbInletFixedBc bc(-1.0); }, ErrCode::InvalidParameter));
  GATE_CHECK(rejects([] { TurbWallOmegaBc bc(0.0); }, ErrCode::InvalidParameter));
  TurbWallOmegaBc wbc;
  GATE_CHECK(rejects([&] { (void)wbc.face_value(1.0, 1e-5, 0.0); }, ErrCode::InvalidParameter));
  report("sst_guard_rejections");
}

void test_conformability_and_closure() {
  BoxSpec spec{.nx = 4, .ny = 4, .nz = 1, .lx = 1.0, .ly = 1.0, .lz = 1.0};
  const Mesh mesh = BoxMeshGenerator(spec).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const IdealGas gas(1.4, 287.05, 0.72);
  const WallDistanceField wf = make_defined_dist(mesh.n_cells, 0.1);

  TurbField tf;
  tf.resize(nc, 2);
  std::fill(tf.scalar(0).begin(), tf.scalar(0).end(), 0.0);
  std::fill(tf.scalar(1).begin(), tf.scalar(1).end(), 10.0);
  const SstModel sst(tf, wf);

  // 均一流（∇u = 0, k = 0）で明示源項は機械精度で 0、μ_t = κ_t = 0。
  MultiTransportCellContext ctx{};
  ctx.phi[0] = 0.0;
  ctx.phi[1] = 10.0;
  ctx.d_wall = 0.1;
  ctx.nu = 1.5e-5;
  ctx.mu_mol = 1.8e-5;
  ctx.rho = 1.2;
  MultiTransportCellResult res{};
  sst.evaluate_cell(ctx, res);
  GATE_CHECK(res.s_explicit[0] == 0.0);
  GATE_CHECK(res.s_explicit[1] == 0.0);
  GATE_CHECK(res.d_implicit[0] >= 0.0 && res.d_implicit[1] >= 0.0);
  GATE_CHECK(std::fabs(res.diffusivity[0] - ctx.mu_mol) < 1e-15);
  GATE_CHECK(std::fabs(res.diffusivity[1] - ctx.mu_mol) < 1e-15);

  // 正の k, ω での閉包: μ_t ≥ 0、κ_t = (c_p / Pr_t) μ_t がビット一致。
  std::fill(tf.scalar(0).begin(), tf.scalar(0).end(), 0.25);
  std::fill(tf.scalar(1).begin(), tf.scalar(1).end(), 50.0);
  const auto prim = uniform_prim(mesh.n_cells, 1.2, 20.0, 0.0);
  std::vector<double> grad_u(3 * nc, 0.0), grad_v(3 * nc, 0.0), grad_w(3 * nc, 0.0);
  grad_u[1] = 120.0;  // せん断 ∂u/∂y
  std::vector<double> mu_mol(nc, 1.8e-5), mu_t(nc, -1.0), kappa_t(nc, -1.0);
  sst.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, grad_w, mu_mol, mu_t, kappa_t);
  const double cp_over_prt = gas.cp() / SstModel::kPrT;
  for (std::size_t c = 0; c < nc; ++c) {
    GATE_CHECK(std::isfinite(mu_t[c]) && mu_t[c] > 0.0);
    GATE_CHECK(kappa_t[c] == cp_over_prt * mu_t[c]);
  }
  report("sst_conformability_and_closure");
}

void test_production_limiter_and_cross_diffusion() {
  TurbField tf;
  tf.resize(2, 2);
  const WallDistanceField wf = make_defined_dist(2, 0.5);
  const SstModel sst(tf, wf);

  // 強せん断で生成項リミッタ 20 β* ρ ω k が発動する。
  MultiTransportCellContext ctx{};
  ctx.phi[0] = 0.05;
  ctx.phi[1] = 5.0;
  ctx.d_wall = 0.5;
  ctx.nu = 1.5e-5;
  ctx.mu_mol = 1.8e-5;
  ctx.rho = 1.2;
  ctx.du_dy = 1.0e4;
  ctx.omega_vort = 1.0e4;
  MultiTransportCellResult res{};
  sst.evaluate_cell(ctx, res);
  const double cap = 20.0 * SstModel::kBetaStar * ctx.rho * ctx.phi[1] * ctx.phi[0];
  GATE_CHECK(std::fabs(res.s_explicit[0] - cap) < 1e-12 * cap);

  // 交差拡散: 正の ∇k·∇ω は s_explicit[1] へ、負は d_implicit[1] へ入り不動点が一致。
  MultiTransportCellContext cpos{};
  cpos.phi[0] = 0.01;
  cpos.phi[1] = 20.0;
  cpos.d_wall = 0.5;
  cpos.nu = 1.5e-5;
  cpos.mu_mol = 1.8e-5;
  cpos.rho = 1.2;
  cpos.grad_phi0_dot_grad_phi1 = 5.0;
  MultiTransportCellResult rpos{};
  sst.evaluate_cell(cpos, rpos);
  const double f1_pos = SstModel::blending_f1(cpos.phi[0], cpos.phi[1], cpos.d_wall,
                                              cpos.nu, cpos.rho, cpos.grad_phi0_dot_grad_phi1);
  const double cd_pos_ref =
      2.0 * (1.0 - f1_pos) * cpos.rho * SstModel::kSigmaW2 * 5.0 / cpos.phi[1];
  GATE_CHECK(cd_pos_ref > 0.0);
  GATE_CHECK(std::fabs(rpos.s_explicit[1] - cd_pos_ref) < 1e-12);

  MultiTransportCellContext cneg = cpos;
  cneg.grad_phi0_dot_grad_phi1 = -5.0;
  MultiTransportCellResult rneg{};
  sst.evaluate_cell(cneg, rneg);
  const double f1_neg = SstModel::blending_f1(cneg.phi[0], cneg.phi[1], cneg.d_wall,
                                              cneg.nu, cneg.rho, cneg.grad_phi0_dot_grad_phi1);
  const double beta_neg = SstModel::blend(f1_neg, SstModel::kBeta1, SstModel::kBeta2);
  const double cd_neg_ref =
      2.0 * (1.0 - f1_neg) * cneg.rho * SstModel::kSigmaW2 * (-5.0) / cneg.phi[1];
  GATE_CHECK(cd_neg_ref < 0.0);
  GATE_CHECK(rneg.s_explicit[1] == 0.0);
  GATE_CHECK(rneg.d_implicit[1] > beta_neg * cneg.rho * cneg.phi[1]);
  const double eff_neg = rneg.s_explicit[1] - rneg.d_implicit[1] * cneg.phi[1];
  const double exact_neg = -beta_neg * cneg.rho * cneg.phi[1] * cneg.phi[1] + cd_neg_ref;
  GATE_CHECK(std::fabs(eff_neg - exact_neg) < 1e-12 * std::fabs(exact_neg));
  report("sst_production_limiter_and_cross_diffusion");
}

void test_clip_and_bcs() {
  BoxSpec spec{.nx = 6, .ny = 4, .nz = 1, .lx = 0.6, .ly = 0.4, .lz = 0.1};
  const Mesh mesh = BoxMeshGenerator(spec).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const IdealGas gas(1.4, 287.05, 0.72);
  const WallDistanceField wf = make_defined_dist(mesh.n_cells, 0.05);

  TurbField tf;
  tf.resize(nc, 2);
  std::fill(tf.scalar(0).begin(), tf.scalar(0).end(), 1e-3);
  std::fill(tf.scalar(1).begin(), tf.scalar(1).end(), 1.0);

  ScalarTransport transport(mesh, gas, wf);
  NegativeMultiPushSource push(-1.0e6, -1.0e6);
  transport.set_multi_source(&push);

  const auto prim = uniform_prim(mesh.n_cells, 1.2, 5.0, 0.0);
  std::vector<double> mu_mol(nc, 1.8e-5);
  transport.step(tf, prim, mu_mol, {.cfl = 5.0});

  GATE_CHECK(transport.clip_cells_last_step() > 0);
  for (std::size_t c = 0; c < nc; ++c) {
    GATE_CHECK(tf.scalar(0)[c] >= SstModel::kMinK);
    GATE_CHECK(tf.scalar(1)[c] >= SstModel::kMinOmega);
  }

  // BC 単体検査
  TurbWallOmegaBc wbc(SstModel::kBeta1);
  const double w_wall = wbc.face_value(10.0, 1.5e-5, 1.0e-3);
  const double w_ref = 60.0 * 1.5e-5 / (SstModel::kBeta1 * 1.0e-6);
  GATE_CHECK(std::fabs(w_wall - w_ref) < 1e-12 * w_ref);
  TurbInletFixedBc kbc(0.02);
  GATE_CHECK(kbc.face_value(99.0, 1.5e-5, 0.1) == 0.02);
  report("sst_clip_and_bcs");
}

void test_conservation_identity_both_scalars() {
  BoxSpec spec{.nx = 6, .ny = 5, .nz = 1, .lx = 0.6, .ly = 0.5, .lz = 0.1};
  spec.periodic_axes = {false, false, true};
  const Mesh mesh = BoxMeshGenerator(spec).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const IdealGas gas(1.4, 287.05, 0.72);
  const WallDistanceField wf = make_defined_dist(mesh.n_cells, 0.05);

  TurbField tf;
  tf.resize(nc, 2);
  std::vector<Primitive> prim(nc);
  std::vector<double> mu_mol(nc, 1.8e-5);
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = mesh.cell_centroid[3 * c];
    const double y = mesh.cell_centroid[3 * c + 1];
    tf.scalar(0)[c] = 0.05 + 0.02 * x + 0.03 * y;
    tf.scalar(1)[c] = 20.0 + 10.0 * x + 15.0 * y;
    prim[c] = Primitive{1.2 + 0.1 * x, 10.0 + 2.0 * y, 1.0 - 0.5 * x, 0.0,
                        101325.0, 300.0, 347.2};
  }

  SstModel sst(tf, wf);
  TurbBcSet bc_k, bc_w;
  bc_k.add("ymin", std::make_unique<TurbWallZeroBc>());
  bc_k.add("xmin", std::make_unique<TurbInletFixedBc>(0.04));
  bc_k.add("xmax", std::make_unique<TurbPreserveBc>());
  bc_k.add("ymax", std::make_unique<TurbPreserveBc>());

  bc_w.add("ymin", std::make_unique<TurbWallOmegaBc>(SstModel::kBeta1));
  bc_w.add("xmin", std::make_unique<TurbInletFixedBc>(25.0));
  bc_w.add("xmax", std::make_unique<TurbPreserveBc>());
  bc_w.add("ymax", std::make_unique<TurbPreserveBc>());

  ScalarTransport transport(mesh, gas, wf);
  transport.set_multi_source(&sst);
  transport.set_bc(0, &bc_k);
  transport.set_bc(1, &bc_w);

  // 保存則恒等式: Σ_c R_{c,s} = net_boundary_flux_sum_s + Σ_c V_c (Λ_{c,s} φ_{c,s} − s_{c,s})
  // 勾配を同じ LeastSquaresGradient で求めて各セルの Λ, s を照合する。
  LeastSquaresGradient grad(mesh);
  std::vector<double> u(nc), v(nc), gu(3 * nc), gv(3 * nc), gk(3 * nc), gw(3 * nc);
  for (std::size_t c = 0; c < nc; ++c) {
    u[c] = prim[c].u;
    v[c] = prim[c].v;
  }
  grad.compute_scalar_gradients(u, gu);
  grad.compute_scalar_gradients(v, gv);
  grad.compute_scalar_gradients(tf.scalar(0), gk);
  grad.compute_scalar_gradients(tf.scalar(1), gw);

  for (int s = 0; s < 2; ++s) {
    const std::vector<double> res = transport.residual_cells(tf, prim, mu_mol, s);
    const double bnd = transport.net_boundary_flux_sum(tf, prim, mu_mol, s);
    double sum_r = 0.0;
    double sum_src = 0.0;
    for (std::size_t c = 0; c < nc; ++c) {
      sum_r += res[c];
      const double gdot = gk[3 * c] * gw[3 * c] + gk[3 * c + 1] * gw[3 * c + 1] +
                          gk[3 * c + 2] * gw[3 * c + 2];
      const MultiTransportCellContext ctx{
          .phi = {tf.scalar(0)[c], tf.scalar(1)[c]},
          .d_wall = wf.at(static_cast<long long>(c)),
          .nu = mu_mol[c] / prim[c].rho,
          .mu_mol = mu_mol[c],
          .rho = prim[c].rho,
          .du_dx = gu[3 * c],
          .du_dy = gu[3 * c + 1],
          .dv_dx = gv[3 * c],
          .dv_dy = gv[3 * c + 1],
          .omega_vort = std::abs(gv[3 * c] - gu[3 * c + 1]),
          .grad_phi0_dot_grad_phi1 = gdot,
          .cell = static_cast<long long>(c)};
      MultiTransportCellResult r{};
      sst.evaluate_cell(ctx, r);
      sum_src += mesh.cell_volume[c] *
                 (r.d_implicit[s] * tf.scalar(s)[c] - r.s_explicit[s]);
    }
    const double rhs = bnd + sum_src;
    const double scale = std::max({1.0, std::fabs(sum_r), std::fabs(rhs)});
    GATE_CHECK(std::fabs(sum_r - rhs) <= 1e-12 * scale);
  }

  const std::vector<double> l2 = transport.residual_l2(tf, prim, mu_mol);
  GATE_CHECK(l2.size() == 2 && std::isfinite(l2[0]) && std::isfinite(l2[1]));
  report("sst_conservation_identity_both_scalars");
}

void test_coupled_smoke() {
  BoxSpec spec{.nx = 12, .ny = 8, .nz = 1, .lx = 0.3, .ly = 0.1, .lz = 0.1};
  spec.periodic_axes = {false, false, true};
  const Mesh mesh = BoxMeshGenerator(spec).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0, T_inf = 300.0, U_inf = 30.0, mu0 = 1.8e-5;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};

  WallDistance wd({.wall_patch_names = {"ymin"}, .n_candidate_faces = 4});
  const WallDistanceField& wf = wd.compute(mesh);

  const double k_inf = 1.0e-4 * U_inf * U_inf;
  const double w_inf = 5.0 * U_inf / 0.3;
  TurbField tf;
  tf.resize(nc, 2);
  std::fill(tf.scalar(0).begin(), tf.scalar(0).end(), k_inf);
  std::fill(tf.scalar(1).begin(), tf.scalar(1).end(), w_inf);

  BoundarySet bcs;
  bcs.add("xmin", std::make_unique<SubsonicInflowBc>(fs));
  bcs.add("xmax", std::make_unique<SubsonicOutflowBc>(p_inf));
  bcs.add("ymax", std::make_unique<FarfieldBc>(fs));
  bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));

  EquationSystem eq(
      std::make_unique<InviscidTerm>(std::make_unique<FirstOrderReconstructor>(),
                                     std::make_unique<RoeFlux>()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    std::make_unique<ConstantViscosity>(mu0),
                                    std::make_unique<SstModel>(tf, wf)),
      nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(4.0));
  Solver mean_solver(mesh, gas, std::move(eq), std::make_unique<LusgsIntegrator>(1.0));

  TurbBcSet bc_k, bc_w;
  bc_k.add("ymin", std::make_unique<TurbWallZeroBc>());
  bc_k.add("xmin", std::make_unique<TurbInletFixedBc>(k_inf));
  bc_k.add("xmax", std::make_unique<TurbPreserveBc>());
  bc_k.add("ymax", std::make_unique<TurbPreserveBc>());

  bc_w.add("ymin", std::make_unique<TurbWallOmegaBc>(SstModel::kBeta1));
  bc_w.add("xmin", std::make_unique<TurbInletFixedBc>(w_inf));
  bc_w.add("xmax", std::make_unique<TurbPreserveBc>());
  bc_w.add("ymax", std::make_unique<TurbPreserveBc>());

  ScalarTransport transport(mesh, gas, wf);
  SstModel sst_src(tf, wf);
  transport.set_multi_source(&sst_src);
  transport.set_bc(0, &bc_k);
  transport.set_bc(1, &bc_w);

  StateField states = make_uniform_field(
      mesh.n_cells,
      gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
  CoupledSolver coupled(mean_solver, transport);
  const CoupledReport rep =
      coupled.run(states, tf, {.max_steps = 10, .residual_tol = 1e-8},
                  OuterControl{.max_outer = 3, .transport_rel_tol = 1e-3,
                               .transport_steps_per_outer = 5});

  GATE_CHECK(!rep.mean_flow.aborted);
  GATE_CHECK(rep.outer_iterations == 3);
  GATE_CHECK(rep.transport_l2.size() == 3);
  for (double r : rep.transport_l2) GATE_CHECK(std::isfinite(r));
  for (std::size_t c = 0; c < nc; ++c) {
    GATE_CHECK(std::isfinite(tf.scalar(0)[c]) && tf.scalar(0)[c] >= 0.0);
    GATE_CHECK(std::isfinite(tf.scalar(1)[c]) && tf.scalar(1)[c] >= SstModel::kMinOmega);
    GATE_CHECK(std::isfinite(mean_solver.equation().viscous()->mu_t()[c]) &&
               mean_solver.equation().viscous()->mu_t()[c] >= 0.0);
  }
  report("sst_coupled_smoke");
}

void test_3d_shear_vorticity_and_gradient_bank() {
  BoxSpec spec{.nx = 4, .ny = 4, .nz = 4, .lx = 0.4, .ly = 0.4, .lz = 0.4};
  const Mesh mesh = BoxMeshGenerator(spec).build();
  const IdealGas gas(1.4, 287.05);
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const WallDistanceField wf = make_defined_dist(mesh.n_cells, 0.05);
  TurbField tf;
  tf.resize(nc, 2);
  std::fill(tf.scalar(0).begin(), tf.scalar(0).end(), 0.25);
  std::fill(tf.scalar(1).begin(), tf.scalar(1).end(), 10.0);
  const SstModel sst(tf, wf);

  // 純粋な 3D せん断（∂u/∂z = 80, ∂w/∂y = 60, xy せん断は 0）:
  // Ω_3D = sqrt(60² + 80² + 0²) = 100。旧 2D 実装なら Ω=0 で誤計算していた。
  std::vector<double> grad_u(3 * nc, 0.0), grad_v(3 * nc, 0.0), grad_w(3 * nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) {
    grad_u[3 * c + 2] = 80.0;
    grad_w[3 * c + 1] = 60.0;
  }
  const auto prim = uniform_prim(mesh.n_cells, 1.2, 20.0, 0.0);
  std::vector<double> mu_mol(nc, 1.8e-5), mu_t(nc, 0.0), kappa_t(nc, 0.0);
  sst.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, grad_w, mu_mol, mu_t, kappa_t);
  const double f2_ref = SstModel::blending_f2(0.25, 10.0, 0.05, 1.8e-5 / 1.2);
  const double mu_t_ref = SstModel::eddy_viscosity(1.2, 0.25, 10.0, 100.0, f2_ref);
  const double mu_t_2d_wrong = SstModel::eddy_viscosity(1.2, 0.25, 10.0, 0.0, f2_ref);
  GATE_CHECK(std::fabs(mu_t[0] - mu_t_ref) < 1e-12 * mu_t_ref);
  GATE_CHECK(mu_t[0] < mu_t_2d_wrong * 0.5);

  // 3D ひずみ生成項: du/dz = 50 のみ → strain_term = 50² = 2500 > 0。
  MultiTransportCellContext ctx{};
  ctx.phi[0] = 0.01;
  ctx.phi[1] = 20.0;
  ctx.d_wall = 0.05;
  ctx.nu = 1.5e-5;
  ctx.mu_mol = 1.8e-5;
  ctx.rho = 1.2;
  ctx.du_dz = 50.0;
  ctx.omega_vort = 50.0;
  MultiTransportCellResult res{};
  sst.evaluate_cell(ctx, res);
  GATE_CHECK(res.s_explicit[0] > 0.0);
  GATE_CHECK(res.s_explicit[1] > 0.0);

  // GradientBank 共有と ScalarTransport 自己計算の一致検証。
  std::vector<Primitive> shear_prim(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    const double z = mesh.cell_centroid[3 * c + 2];
    shear_prim[c] = Primitive{.rho = 1.2, .u = 10.0 + 40.0 * z, .v = 0.0, .w = 0.0,
                              .p = 101325.0, .T = 300.0, .a = 347.0};
  }
  LeastSquaresGradient ls_grad(mesh);
  GradientBank bank;
  bank.update(ls_grad, mesh, shear_prim);
  ScalarTransport tr_self(mesh, gas, wf);
  tr_self.set_multi_source(&sst);
  const auto r_self = tr_self.residual_l2(tf, shear_prim, mu_mol);
  tr_self.set_shared_gradients(&bank);
  const auto r_shared = tr_self.residual_l2(tf, shear_prim, mu_mol);
  GATE_CHECK(r_self.size() == 2 && r_shared.size() == 2);
  GATE_CHECK(std::fabs(r_self[0] - r_shared[0]) <= 1e-13 * std::max(1.0, r_self[0]));
  GATE_CHECK(std::fabs(r_self[1] - r_shared[1]) <= 1e-13 * std::max(1.0, r_self[1]));
  report("sst_3d_shear_vorticity_and_gradient_bank");
}

void test_log_omega_transformation() {
  BoxSpec spec{.nx = 6, .ny = 5, .nz = 1, .lx = 0.3, .ly = 0.1, .lz = 0.1};
  spec.periodic_axes = {false, false, true};
  const Mesh mesh = BoxMeshGenerator(spec).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const IdealGas gas(1.4, 287.05, 0.72);
  const WallDistanceField wf = make_defined_dist(mesh.n_cells, 0.05);

  const double k_val = 0.04;
  const double w_val = 35.0;
  const double tilde_w = std::log(w_val);

  TurbField tf_std, tf_log;
  tf_std.resize(nc, 2);
  tf_log.resize(nc, 2);
  std::fill(tf_std.scalar(0).begin(), tf_std.scalar(0).end(), k_val);
  std::fill(tf_std.scalar(1).begin(), tf_std.scalar(1).end(), w_val);
  std::fill(tf_log.scalar(0).begin(), tf_log.scalar(0).end(), k_val);
  std::fill(tf_log.scalar(1).begin(), tf_log.scalar(1).end(), tilde_w);

  const SstModel sst_std(tf_std, wf, SstModel::kMinOmega, false);
  const SstModel sst_log(tf_log, wf, SstModel::kMinOmega, true);
  GATE_CHECK(sst_log.use_log_omega());
  GATE_CHECK(sst_log.clip_floor(1) == SstModel::kMinLogOmega);

  // 1. 渦粘性の一致: ω = exp(ω̃) で μ_t, κ_t が標準 SST と機械精度一致。
  const auto prim = uniform_prim(mesh.n_cells, 1.2, 20.0, 0.0);
  std::vector<double> gu(3 * nc, 0.0), gv(3 * nc, 0.0), gw(3 * nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) gu[3 * c + 1] = 80.0;
  std::vector<double> mu_mol(nc, 1.8e-5);
  std::vector<double> mut_std(nc), kt_std(nc), mut_log(nc), kt_log(nc);
  sst_std.compute_eddy_viscosity(mesh, gas, prim, gu, gv, gw, mu_mol, mut_std, kt_std);
  sst_log.compute_eddy_viscosity(mesh, gas, prim, gu, gv, gw, mu_mol, mut_log, kt_log);
  for (std::size_t c = 0; c < nc; ++c) {
    GATE_CHECK(std::fabs(mut_log[c] - mut_std[c]) < 1e-13 * std::max(1.0, mut_std[c]));
    GATE_CHECK(std::fabs(kt_log[c] - kt_std[c]) < 1e-13 * std::max(1.0, kt_std[c]));
  }

  // 2. 源項の厳密変換関係:
  //    k 式は完全一致、ω̃ 式の正味源項 = (μ+σ_ω μ_t)|∇ω̃|² + (ω 式の正味源項)/ω。
  MultiTransportCellContext ctx_std{};
  ctx_std.phi[0] = k_val;
  ctx_std.phi[1] = w_val;
  ctx_std.d_wall = 0.05;
  ctx_std.nu = 1.5e-5;
  ctx_std.mu_mol = 1.8e-5;
  ctx_std.rho = 1.2;
  ctx_std.du_dy = 80.0;
  ctx_std.omega_vort = 80.0;
  const double grad_k_dot_grad_tilde_w = 0.3;
  ctx_std.grad_phi0_dot_grad_phi1 = w_val * grad_k_dot_grad_tilde_w;

  MultiTransportCellContext ctx_log = ctx_std;
  ctx_log.phi[1] = tilde_w;
  ctx_log.grad_phi0_dot_grad_phi1 = grad_k_dot_grad_tilde_w;
  ctx_log.grad_phi1_sq = 4.5;

  MultiTransportCellResult r_std{}, r_log{};
  sst_std.evaluate_cell(ctx_std, r_std);
  sst_log.evaluate_cell(ctx_log, r_log);
  GATE_CHECK(std::fabs(r_log.diffusivity[0] - r_std.diffusivity[0]) < 1e-14);
  GATE_CHECK(std::fabs(r_log.diffusivity[1] - r_std.diffusivity[1]) < 1e-14);
  GATE_CHECK(std::fabs(r_log.s_explicit[0] - r_std.s_explicit[0]) < 1e-13);
  GATE_CHECK(std::fabs(r_log.d_implicit[0] - r_std.d_implicit[0]) < 1e-13);
  const double net_w_std = r_std.s_explicit[1] - r_std.d_implicit[1] * w_val;
  const double net_w_log = r_log.s_explicit[1] - r_log.d_implicit[1] * tilde_w;
  const double expected_net_log =
      r_log.diffusivity[1] * ctx_log.grad_phi1_sq + net_w_std / w_val;
  GATE_CHECK(r_log.d_implicit[1] > 0.0);
  GATE_CHECK(std::fabs(net_w_log - expected_net_log) <
             1e-12 * std::max(1.0, std::fabs(expected_net_log)));

  // 3. TurbWallLogOmegaBc と負値許可 TurbInletFixedBc、および輸送 5 step での正値保証。
  TurbWallOmegaBc wbc_std(SstModel::kBeta1);
  TurbWallLogOmegaBc wbc_log(SstModel::kBeta1);
  GATE_CHECK(std::fabs(wbc_log.face_value(0.0, 1.5e-5, 1e-3) -
                       std::log(wbc_std.face_value(0.0, 1.5e-5, 1e-3))) < 1e-14);
  TurbInletFixedBc neg_inlet(-2.5, /*allow_negative=*/true);
  GATE_CHECK(neg_inlet.face_value(0.0, 1.5e-5, 0.1) == -2.5);

  TurbBcSet bc_k, bc_lw;
  bc_k.add("ymin", std::make_unique<TurbWallZeroBc>());
  bc_k.add("xmin", std::make_unique<TurbInletFixedBc>(k_val));
  bc_lw.add("ymin", std::make_unique<TurbWallLogOmegaBc>(SstModel::kBeta1));
  bc_lw.add("xmin", std::make_unique<TurbInletFixedBc>(tilde_w, true));
  ScalarTransport tr(mesh, gas, wf);
  tr.set_multi_source(&sst_log);
  tr.set_bc(0, &bc_k);
  tr.set_bc(1, &bc_lw);
  for (int it = 0; it < 5; ++it) {
    tr.step(tf_log, prim, mu_mol, {.cfl = 5.0});
  }
  for (std::size_t c = 0; c < nc; ++c) {
    GATE_CHECK(std::isfinite(tf_log.scalar(0)[c]) && tf_log.scalar(0)[c] >= 0.0);
    GATE_CHECK(std::isfinite(tf_log.scalar(1)[c]));
    GATE_CHECK(SstModel::omega_from_log(tf_log.scalar(1)[c]) > 0.0);
  }
  report("sst_log_omega_transformation");
}

}  // namespace

int main(int argc, char** argv) {
  std::string json_path;
  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--json" && i + 1 < argc) {
      json_path = argv[++i];
    }
  }

  std::cout << "s6_sst_gate:\n";
  test_golden_constants_and_blending();
  test_guard_rejections();
  test_conformability_and_closure();
  test_production_limiter_and_cross_diffusion();
  test_clip_and_bcs();
  test_conservation_identity_both_scalars();
  test_coupled_smoke();
  test_3d_shear_vorticity_and_gradient_bank();
  test_log_omega_transformation();

  if (!json_path.empty()) {
    std::ofstream os(json_path);
    os << "{\"gate\":\"s6_sst_gate\",\"verdict\":\"ALL PASS\",\"cases\":[";
    for (std::size_t i = 0; i < g_cases.size(); ++i) {
      if (i != 0) os << ',';
      os << '"' << g_cases[i] << '"';
    }
    os << "]}\n";
  }

  std::cout << "s6_sst_gate: ALL PASS (" << g_cases.size() << " cases)\n";
  return 0;
}
