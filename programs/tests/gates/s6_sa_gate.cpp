// ============================================================================
// ① 役割 (Role):
//    SA(Spalart-Allmaras) 閉包・源項の統合 Gate。Golden 値・渦粘性の非負性・
//    均一流での適合性（s=Λ=0）・未定義壁距離の拒否・f_t2 破壊寄与に加え、
//    破壊項の陰線形化（clip 前値の有界性）と D4 クリップの非負性を検査する。
// ② 主な公開 API・数式 (Public API & Equations):
//    SaModel::f_v1 / f_v2 / f_w、compute_eddy_viscosity、evaluate。
//    χ = ν̂/ν、μ_t = ρν̂f_v1、κ_t = c_p μ_t/Pr_t、
//    Ŝ = Ω + ν̂f_v2/(κ²d²)、P = c_b1(1−f_t2)Ŝν̂、
//    s_out = P + c_b1/κ²·f_t2·q + c_b2/σ·|∇ν̂|²（q=(ν̂_old/d)²）、
//    Λ = c_w1 f_w ν̂_old/d²（出典: temp1.tex Eq.(1) の破壊括弧）。
//    破壊 D は陰項 −Λ·ν̂_new が全権表現（2026-11-24 裁定）。s_out へ −D を入れると
//    定常不動点で有効源が P−2D になり、陰化/明示の対照が原理的に成立しなかった。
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
//    ft2c=(cb1/kappa**2)*ft2(chi)*q
//    s_new=prod+ft2c                      # 新契約（破壊 D は陰項へ）
//    s_old=prod-cw1*fw_1*q+ft2c            # 旧契約（比較用・二重計上）
//    print(omega,prod,ft2c,s_new,s_old,cw1*fw_1*nh/d**2)'
//    → 5.932311334467643 0.2193820031572029 0.586685813618526
//      0.8060678167757289 -2.433 3.2390678167757287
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

// 全明示版のテスト用源項。新契約の s（P + f_t2' + grad）へ −Λ·ν̂_old = −D を戻し、
// 陰係数を 0 にした旧来の全明示形 s = P − D + f_t2' + grad を返す。
// （製品コードの SaModel / ScalarTransport は一切変更しない。）
class ExplicitSaSource final : public rans::TransportSource {
 public:
  explicit ExplicitSaSource(const rans::TransportSource& inner) : inner_(inner) {}
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): インタフェース固定の署名
  void evaluate(const rans::TransportCellContext& ctx, double& s_out,
                double& d_implicit_out) const override {
    double lambda = 0.0;
    inner_.evaluate(ctx, s_out, lambda);
    s_out -= lambda * std::max(0.0, ctx.nu_hat);  // Λ·ν̂_old = D を明示側へ戻す
    d_implicit_out = 0.0;
  }
  // NOLINTEND(bugprone-easily-swappable-parameters)

 private:
  const rans::TransportSource& inner_;
};

// 負方向へ押す合成源項（D4 のクリップ検査用）。s は一定、陰係数は 0。
class NegativePushSource final : public rans::TransportSource {
 public:
  explicit NegativePushSource(double s) : s_(s) {}
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): インタフェース固定の署名
  void evaluate(const rans::TransportCellContext&, double& s_out,
                double& d_implicit_out) const override {
    s_out = s_;
    d_implicit_out = 0.0;
  }
  // NOLINTEND(bugprone-easily-swappable-parameters)

 private:
  double s_;
};

// 1 セルの dt_c をメッシュから独立に求める参照計算
// （s6_turb_transport_gate.cpp の reference_dt_c と同じ体積重み・係数）。
// nu と nu_hat は役割が異なる（分子・乱流動粘性係数）。
// NOLINTBEGIN(bugprone-easily-swappable-parameters)
double sa_reference_dt_c(const rans::Mesh& mesh, const rans::Primitive& w, double nu,
                         double nu_hat, double cfl) {
  double denom = 0.0;
  for (const rans::FaceGeom& f : mesh.faces) {
    const double udotn = w.u * f.area_vec[0] + w.v * f.area_vec[1] + w.w * f.area_vec[2];
    const double delta = f.d_owner + f.d_neighbour;
    denom += std::abs(udotn) + (nu + nu_hat) / (2.0 / 3.0) * f.area / delta;
  }
  return cfl * mesh.cell_volume[0] / denom;
}
// NOLINTEND(bugprone-easily-swappable-parameters)

// ScalarTransport::assemble_system の 1 セル更新を clip 前に評価する。
// (V/dt + VΛ)ν̂_new = V/dt·ν̂_old + V·s より ν̂_new = (ν̂_old + dt·s)/(1 + dt·Λ)。
// クリップは step の最後にかかるので、発散・負化の検出にはこの clip 前値を見る。
double preclip_update(double nu_old, double dt, double s, double lambda) {
  return (nu_old + dt * s) / (1.0 + dt * lambda);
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

    // 5. temp1.tex Eq.(1) の f_t2 寄与を新契約で見る。
    //    χ = ν̂/ν = 1、ν̂ = d = 1、r = 1（クリップ前）とし、Ω を r=1 となるよう選ぶ。
    //    新契約の s_out = P + (c_b1/κ²)f_t2 q + c_b2/σ|∇ν̂|²（D は陰項 −Λν̂_new へ）。
    //    不動点の有効源 s − Λν̂ = 0.8060678167757289 − 3.2390678167757287 = −2.433
    //    が旧 s_out と一致し、temp1.tex Eq.(1) を再現することも同時に検査する。
    //    Λ は f_t2 on/off で不変（c_w1 f_w ν̂_old/d²）であること。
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
      const double expected_new = 0.8060678167757289;       // P + f_t2 寄与
      const double expected_no_ft2 = 0.2193820031572029;    // P のみ
      const double lambda_expected = 3.2390678167757287;
      std::cout << std::setprecision(17)
                << "  f_t2 s=" << s << " (with f_t2=" << expected_new
                << ", P only=" << expected_no_ft2 << ") lambda=" << lambda
                << " effective=" << (s - lambda * ctx.nu_hat) << '\n';
      GATE_CHECK(std::abs(s - expected_new) < 1.0e-14);
      GATE_CHECK(std::abs(s - expected_no_ft2) > 1.0e-6);  // f_t2 寄与が見える
      GATE_CHECK(std::abs(expected_new - expected_no_ft2) > 1.0e-6);
      GATE_CHECK(std::abs(lambda - lambda_expected) < 1.0e-14);
      // 陰項込みの有効源は旧 s_out（= −2.433）と一致 = temp1.tex Eq.(1)。
      GATE_CHECK(std::abs((s - lambda * ctx.nu_hat) - (-2.433)) < 1.0e-14);
      report("sa_destruction_ft2");
    }

    // 6. SA 破壊項の陰線形化: 単一合成セル・d=2e-3・ν̂=1・流束 0・cfl=1e3 で 10 step。
    //    新契約（破壊 D を陰項 −Λν̂_new で全権表現）では陰化の分子 ν̂+dt·s が正なので、
    //    10 step すべてで有限かつ厳格単調減少する。全明示版（s に −D を含み Λ=0）は
    //    同じ dt で clip 前の更新値が負化し、D4 が 0 へ戻す。分子共有の不具合は解消済み。
    {
      constexpr double kDWall = 2.0e-3;
      constexpr double kNu = 1.0;
      constexpr double kNuHat0 = 1.0;
      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells, kDWall);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.0, 0.0);  // 流束 0
      const std::vector<double> mu_mol(1, kNu);
      ScalarTransportSpec spec;
      spec.cfl = 1.0e3;
      spec.line_sweeps = 2;
      TransportCellContext ctx{kNuHat0, kDWall, kNu, 1.0, 0.0, 0.0};
      double s_probe = 0.0;
      double lambda_probe = 0.0;
      TurbField probe_field;
      probe_field.resize(1, 1);
      const SaModel probe_model(probe_field, dist);
      probe_model.evaluate(ctx, s_probe, lambda_probe);
      const double dt = sa_reference_dt_c(mesh, prim[0], kNu, kNuHat0, spec.cfl);
      // 陰化: s = P + f_t2' + grad > 0 → 分子が正。
      const double preclip_implicit = preclip_update(kNuHat0, dt, s_probe, lambda_probe);
      // 全明示: s_explicit = s − Λν̂_old = P − D + f_t2' + grad（旧契約の s）。
      const double s_explicit = s_probe - lambda_probe * kNuHat0;
      const double preclip_explicit = preclip_update(kNuHat0, dt, s_explicit, 0.0);
      std::cout << std::setprecision(17)
                << "  s(implicit)=" << s_probe << " s(explicit)=" << s_explicit
                << " Lambda=" << lambda_probe << " dt=" << dt
                << " preclip_implicit=" << preclip_implicit
                << " preclip_explicit=" << preclip_explicit << '\n';
      GATE_CHECK(std::isfinite(preclip_implicit));
      GATE_CHECK(preclip_implicit > 0.0);             // 陰化の分子は正
      GATE_CHECK(preclip_implicit < kNuHat0);         // 1 step で減衰
      GATE_CHECK(std::isfinite(preclip_explicit));
      GATE_CHECK(preclip_explicit < 0.0);             // 明示は負化
      GATE_CHECK(preclip_explicit < -1.0e6);          // 実際は -4e7 程度へ発散

      // 陰化版: 10 step すべてで有限・正・厳格単調減少。
      ScalarTransport implicit_transport(mesh, gas, dist);
      TurbField implicit_field;
      implicit_field.resize(1, 1);
      implicit_field.scalar(0)[0] = kNuHat0;
      const SaModel implicit_model(implicit_field, dist);
      implicit_transport.set_source(&implicit_model);
      double prev = kNuHat0;
      for (int k = 0; k < 10; ++k) {
        implicit_transport.step(implicit_field, prim, mu_mol, spec);
        const double nu_hat = implicit_field.scalar(0)[0];
        std::cout << std::setprecision(17)
                  << "  implicit step " << (k + 1) << ": nuhat=" << nu_hat << '\n';
        GATE_CHECK(std::isfinite(nu_hat));
        GATE_CHECK(nu_hat > 0.0);
        GATE_CHECK(nu_hat < prev);  // 厳格単調減少
        prev = nu_hat;
      }

      // 全明示版（同じ cfl・同じ条件）。clip 前は負化し、D4 が 0 へ戻す。
      ScalarTransport explicit_transport(mesh, gas, dist);
      TurbField explicit_field;
      explicit_field.resize(1, 1);
      explicit_field.scalar(0)[0] = kNuHat0;
      const SaModel explicit_model(explicit_field, dist);
      const ExplicitSaSource explicit_source(explicit_model);
      explicit_transport.set_source(&explicit_source);
      for (int k = 0; k < 10; ++k) {
        explicit_transport.step(explicit_field, prim, mu_mol, spec);
        const double nu_hat = explicit_field.scalar(0)[0];
        std::cout << std::setprecision(17)
                  << "  explicit step " << (k + 1) << ": nuhat=" << nu_hat << '\n';
        GATE_CHECK(std::isfinite(nu_hat));
        GATE_CHECK(nu_hat >= 0.0);
      }
      report("sa_destruction_implicit_stable");
    }

    // 7. D4: 負へ押す合成源項でも step 後 ν̂ ≥ 0、μ_t ≥ 0（クリップ形 1 種類のみ）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells, 2.0e-3);
      ScalarTransport transport(mesh, gas, dist);
      TurbField field;
      field.resize(1, 1);
      field.scalar(0)[0] = 1.0;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.0, 0.0);
      const std::vector<double> mu_mol(1, 1.0);
      const NegativePushSource source(-1.0e6);
      transport.set_source(&source);
      ScalarTransportSpec spec;
      spec.cfl = 1.0e3;
      spec.line_sweeps = 2;
      transport.step(field, prim, mu_mol, spec);
      const double nu_hat = field.scalar(0)[0];
      std::cout << std::setprecision(17) << "  clip nuhat=" << nu_hat << '\n';
      GATE_CHECK(std::isfinite(nu_hat));
      GATE_CHECK(nu_hat >= 0.0);

      // クリップ済み ν̂ を入れた SaModel の μ_t は非負・有限。
      const SaModel model(field, dist);
      const std::vector<double> grad_u(3, 0.0), grad_v(3, 0.0);
      std::vector<double> mu_t(1, -1.0), kappa_t(1, -1.0);
      model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, mu_mol,
                                   mu_t, kappa_t);
      GATE_CHECK(std::isfinite(mu_t[0]));
      GATE_CHECK(mu_t[0] >= 0.0);
      GATE_CHECK(std::isfinite(kappa_t[0]));
      GATE_CHECK(kappa_t[0] >= 0.0);
      std::cout << std::setprecision(17) << "  clip mu_t=" << mu_t[0] << '\n';
      report("sa_clip_no_negative");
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
