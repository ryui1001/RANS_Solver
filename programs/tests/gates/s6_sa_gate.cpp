// ============================================================================
// ① 役割 (Role):
//    SA(Spalart-Allmaras) 閉包・源項の統合 Gate。Golden 値・渦粘性の非負性・
//    均一流での適合性（s=Λ=0）・未定義壁距離の拒否・f_t2 破壊寄与を検査する。
// ② 主な公開 API・数式 (Public API & Equations):
//    SaModel::f_v1 / f_v2 / f_w、compute_eddy_viscosity、evaluate。
//    χ = ν̂/ν、μ_t = ρν̂f_v1、κ_t = c_p μ_t/Pr_t、
//    Ŝ = Ω + ν̂f_v2/(κ²d²)、P = c_b1(1−f_t2)Ŝν̂、
//    s = P − [c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)² + c_b2/σ·|∇ν̂|²、
//    Λ = c_w1 f_w ν̂_old/d²（出典: temp1.tex Eq.(1) の破壊括弧）。
//    定数リテラルは temp1.tex の式から次の Python で算出した（g=10 は二分法で r を解く）:
//    python3 -c 'import math
//    cb1=0.1355; sigma=2/3; cb2=0.622; kappa=0.41; cw2=0.3; cw3=2.0; cv1=7.1
//    cw1=cb1/kappa**2+(1+cb2)/sigma
//    fv1=lambda x: 1/(1+(cv1/x)**3) if x>0 else 0.0
//    fv2=lambda x: 1-x/(1+x*fv1(x))
//    fw=lambda g: g*((1+cw3**6)/(g**6+cw3**6))**(1/6)
//    lo,hi=0.0,3.0
//    for _ in range(200):
//        m=(lo+hi)/2
//        lo,hi=(m,hi) if m+cw2*(m**6-m)<10 else (lo,m)
//    r10=(lo+hi)/2
//    print(cw1,fv1(1.0),fv2(1.0),fw(1.0),fw(10.0),r10)'
//    → 3.2390678167757287 0.0027862060510823023 0.0027784646759894116
//      1.0 2.005153357418275 1.7551907980755832
//    f_t2 破壊寄与ケース（χ=ν̂=ν=d=r=1、Ω は r=1 となるよう選択）の定数算出:
//    python3 -c 'import math
//    cb1=0.1355; cb2=0.622; sigma=2/3; kappa=0.41; cw2=0.3; cw3=2.0
//    cv1=7.1; ct3=1.2; ct4=0.5; cw1=cb1/kappa**2+(1+cb2)/sigma
//    fv1=lambda x: 1/(1+(cv1/x)**3) if x>0 else 0.0
//    fv2=lambda x: 1-x/(1+x*fv1(x)); ft2=lambda x: ct3*math.exp(-ct4*x*x)
//    fw=lambda g: g*((1+cw3**6)/(g**6+cw3**6))**(1/6)
//    chi=1.0; nh=1.0; d=1.0; r=1.0
//    s_hat=nh/(r*kappa**2*d**2); omega=s_hat-nh*fv2(chi)/(kappa**2*d**2)
//    fw_1=fw(r+cw2*(r**6-r)); q=(nh/d)**2
//    prod=cb1*(1-ft2(chi))*s_hat*nh
//    s_full=prod-cw1*fw_1*q+(cb1/kappa**2)*ft2(chi)*q
//    s_simple=prod-cw1*fw_1*q
//    print(omega,s_full,s_simple,s_full-s_simple,cw1*fw_1*nh/d**2)'
//    → 5.932311334467643 -2.433 -3.019685813618526 0.586685813618526 3.2390678167757287
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 6
//    - openspec/changes/s6-turbulence-2d/design.md
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <span>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_field.hpp"

namespace {
std::vector<std::string> g_cases;
double g_mu_t_worst = 0.0;
double g_conformability_s = 0.0;
double g_conformability_lambda = 0.0;

void check(bool passed, const char* expression, int line) {
  if (!passed) {
    std::cerr << "FAIL at " << __FILE__ << ':' << line << ": " << expression << '\n';
    std::exit(1);
  }
}
#define GATE_CHECK(cond) check((cond), #cond, __LINE__)

void report(const std::string& name) {
  g_cases.push_back(name);
  std::cout << "  " << name << ": PASS\n";
}

template <class Action>
bool rejects(Action&& action, rans::ErrCode code = rans::ErrCode::InvalidParameter) {
  try {
    action();
  } catch (const rans::SolverError& error) {
    return error.code == code;
  }
  return false;
}

// 全セルに正の壁距離を置いた定義済み場（実計算はこの Gate では行わない）。
rans::WallDistanceField make_defined_dist(long long n_cells, double value = 0.01) {
  rans::WallDistanceField field;
  field.n_cells = n_cells;
  field.distance.assign(static_cast<std::size_t>(n_cells), value);
  field.defined.assign(static_cast<std::size_t>(n_cells), 1);
  field.n_undefined = 0;
  field.d_min = value;
  field.d_max = value;
  return field;
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
std::vector<rans::Primitive> uniform_prim(long long n_cells, double rho, double u, double v) {
  std::vector<rans::Primitive> prim(static_cast<std::size_t>(n_cells));
  for (auto& w : prim) {
    w.rho = rho;
    w.u = u;
    w.v = v;
    w.w = 0.0;
    w.p = 1.0;
    w.T = 1.0;
    w.a = 1.0;
  }
  return prim;
}

void write_json(const std::string& path) {
  std::ofstream os(path);
  GATE_CHECK(os.good());
  os << std::setprecision(17)
     << "{\n  \"gate\": \"s6_sa_gate\",\n  \"cases\": [";
  for (std::size_t i = 0; i < g_cases.size(); ++i) {
    os << (i == 0 ? "\n" : ",\n") << "    {\"name\": \"" << g_cases[i]
       << "\", \"pass\": true}";
  }
  os << "\n  ],\n  \"mu_t_worst_error\": " << g_mu_t_worst
     << ",\n  \"conformability_s\": " << g_conformability_s
     << ",\n  \"conformability_lambda\": " << g_conformability_lambda << "\n}\n";
  os.close();
  GATE_CHECK(!os.fail());
}
}  // namespace

int main(int argc, char** argv) {
  using namespace rans;
  try {
    std::string json_path;
    for (int i = 1; i < argc; ++i) {
      if (std::string(argv[i]) == "--json" && i + 1 < argc) json_path = argv[++i];
    }
    std::cout << "s6_sa_gate: SA 閉包と源項の統合 Gate\n";

    // 1. Golden 値: temp1.tex の素の式を Python で評価したリテラルへ 1e-14。
    //    f_w は固定署名 f_w(r) なので、g=1 → r=1、g=10 → r=1.7551907980755832
    //    （g = r + c_w2(r^6 − r) を二分法で解いた値）を渡す。内部で r を
    //    クリップせず g の素の式を使うことを 2 点で確認する。
    {
      const double fv1_1 = SaModel::f_v1(1.0);
      const double fv2_1 = SaModel::f_v2(1.0);
      const double fw_g1 = SaModel::f_w(1.0);
      const double fw_g10 = SaModel::f_w(1.7551907980755832);
      std::cout << std::setprecision(17)
                << "  f_v1(1)=" << fv1_1 << " f_v2(1)=" << fv2_1
                << " f_w(g=1)=" << fw_g1 << " f_w(g=10)=" << fw_g10 << '\n';
      GATE_CHECK(std::abs(fv1_1 - 0.0027862060510823023) < 1.0e-14);
      GATE_CHECK(std::abs(fv2_1 - 0.0027784646759894116) < 1.0e-14);
      GATE_CHECK(std::abs(fw_g1 - 1.0) < 1.0e-14);
      GATE_CHECK(std::abs(fw_g10 - 2.005153357418275) < 1.0e-14);
      GATE_CHECK(std::abs(SaModel::kCw1 - 3.2390678167757287) < 1.0e-14);
      GATE_CHECK(SaModel::f_v1(0.0) == 0.0);
      GATE_CHECK(SaModel::f_v2(0.0) == 1.0);
      GATE_CHECK(SaModel::f_w(0.0) == 0.0);
      report("sa_golden_values");
    }

    // 2. ν̂ ≥ 0 の任意配列で μ_t = ρν̂f_v1(χ) ≥ 0 ・有限、κ_t = c_p μ_t/Pr_t。
    //    χ = ν̂/(μ_mol/ρ)。ν̂=0 のセルは μ_t=0 を要求する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 2, .ny = 2, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      GATE_CHECK(nc == 4);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      TurbField field;
      field.resize(nc, 1);
      const std::vector<double> nu_hat{0.0, 1.0e-12, 0.3, 7.0};
      std::copy(nu_hat.begin(), nu_hat.end(), field.scalar(0).begin());
      const SaModel model(field, dist);
      const auto prim = uniform_prim(mesh.n_cells, 1.2, 30.0, -5.0);
      const std::vector<double> mu_mol(nc, 0.02);
      const std::vector<double> grad_u(3 * nc, 0.0), grad_v(3 * nc, 0.0);
      std::vector<double> mu_t(nc, -1.0), kappa_t(nc, -1.0);
      model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, mu_mol,
                                   mu_t, kappa_t);
      double worst = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double chi = nu_hat[c] / (mu_mol[c] / prim[c].rho);
        const double chi3 = chi * chi * chi;
        const double expected = prim[c].rho * nu_hat[c] *
                                chi3 / (chi3 + std::pow(SaModel::kCv1, 3.0));
        GATE_CHECK(std::isfinite(mu_t[c]));
        GATE_CHECK(std::isfinite(kappa_t[c]));
        GATE_CHECK(mu_t[c] >= 0.0);
        worst = std::max(worst, std::abs(mu_t[c] - expected));
        const double expected_kappa = gas.cp() * expected / SaModel::kPrT;
        GATE_CHECK(std::abs(kappa_t[c] - expected_kappa) <
                   1.0e-14 * std::max(1.0, std::abs(expected_kappa)));
      }
      GATE_CHECK(mu_t[0] == 0.0 && kappa_t[0] == 0.0);
      std::cout << std::setprecision(17) << "  mu_t worst error: " << worst << '\n';
      GATE_CHECK(worst < 1.0e-14);
      // 分子粘性が 0 でも χ の特異点で NaN にならないこと。
      const std::vector<double> mu_zero(nc, 0.0);
      model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, mu_zero,
                                   mu_t, kappa_t);
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(std::isfinite(mu_t[c]) && mu_t[c] >= 0.0);
      }
      // サイズ不一致は例外（ErrCode::CountMismatch）。
      const std::vector<double> short_mu(nc - 1, 0.02);
      GATE_CHECK(rejects([&] {
        model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, short_mu,
                                     mu_t, kappa_t);
      }, ErrCode::CountMismatch));
      g_mu_t_worst = worst;
      report("sa_mu_t_nonnegative");
    }

    // 3. 一様流・ν̂≡0・壁距離定義済みでは r の 0/0 を避け、s と Λ が機械精度 0。
    //    Ω=0, ν̂=0 → χ=0 → f_v2=1 → Ŝ=0 → r=0 → f_w=0 → P=D=Λ=0。
    {
      TurbField field;
      field.resize(1, 1);
      const WallDistanceField dist = make_defined_dist(1);
      const SaModel model(field, dist);
      TransportCellContext ctx;
      ctx.nu_hat = 0.0;
      ctx.d_wall = 0.01;
      ctx.nu = 0.01;
      ctx.rho = 1.0;
      ctx.omega = 0.0;
      ctx.grad_nu_hat2 = 0.0;
      double s = 1.0;
      double lambda = 1.0;
      model.evaluate(ctx, s, lambda);
      std::cout << std::setprecision(17)
                << "  conformability s=" << s << " lambda=" << lambda << '\n';
      GATE_CHECK(s == 0.0);
      GATE_CHECK(lambda == 0.0);
      g_conformability_s = s;
      g_conformability_lambda = lambda;
      report("sa_conformability_zero");
    }

    // 4. 壁距離が 1 セルでも未定義なら構築時に SolverError。
    //    sentinel を源項へ渡さないための組立前検査（SaModel コンストラクタ）。
    {
      WallDistanceField undefined;
      undefined.n_cells = 1;
      undefined.distance.assign(1, kWallDistanceUndefined);
      undefined.defined.assign(1, 0);
      undefined.n_undefined = 1;
      TurbField field;
      field.resize(1, 1);
      GATE_CHECK(rejects([&] { (void)SaModel(field, undefined); }));
      const WallDistanceField defined = make_defined_dist(1);
      GATE_CHECK(!rejects([&] { (void)SaModel(field, defined); }));
      report("sa_undefined_wall_distance_throws");
    }

    // 5. temp1.tex Eq.(1) の破壊括弧 [c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)² を実際に見る。
    //    χ = ν̂/ν = 1、ν̂ = d = 1、r = 1（クリップ前）とし、Ω を r=1 となるよう選ぶ。
    //    f_t2(1)=0.7278367916551601 なので簡略式（f_t2 なし）との差は 0.5867 で明確。
    //    Λ は簡略式と同じ c_w1 f_w ν̂_old/d²（正寄与を対角へ入れない）であることも検査。
    {
      TurbField field;
      field.resize(1, 1);
      const WallDistanceField dist = make_defined_dist(1, 1.0);
      const SaModel model(field, dist);
      TransportCellContext ctx;
      ctx.nu_hat = 1.0;
      ctx.d_wall = 1.0;
      ctx.nu = 1.0;
      ctx.rho = 1.0;
      ctx.omega = 5.932311334467643;  // s_hat = ν̂/(rκ²d²) となる値（冒頭 Python で算出）
      ctx.grad_nu_hat2 = 0.0;
      double s = 0.0;
      double lambda = 0.0;
      model.evaluate(ctx, s, lambda);
      const double expected_full = -2.433;
      const double expected_simple = -3.019685813618526;
      std::cout << std::setprecision(17)
                << "  f_t2 s=" << s << " (full=" << expected_full
                << ", no f_t2=" << expected_simple << ") lambda=" << lambda << '\n';
      GATE_CHECK(std::abs(s - expected_full) < 1.0e-14);
      GATE_CHECK(std::abs(s - expected_simple) > 1.0e-6);
      GATE_CHECK(std::abs(expected_full - expected_simple) > 1.0e-6);
      GATE_CHECK(std::abs(lambda - 3.2390678167757287) < 1.0e-14);
      report("sa_destruction_ft2");
    }

    if (!json_path.empty()) write_json(json_path);
  } catch (const SolverError& error) {
    std::cerr << "FAIL: SolverError code=" << static_cast<int>(error.code)
              << " context=" << error.context << " what=" << error.what() << '\n';
    return 1;
  } catch (const std::exception& error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
  std::cout << "s6_sa_gate: ALL PASS\n";
  return 0;
}
