// ============================================================================
// ① 役割 (Role):
//    SA(Spalart-Allmaras) 閉包・源項・乱流 BC の統合 Gate。Golden 値・渦粘性の非負性・
//    均一流での適合性（s=Λ=0）・未定義壁距離の拒否・f_t2 破壊寄与に加え、
//    厳格単調減少する陰線形化（二重計上修正後の契約）・D4 クリップの非負性、
//    および壁 0 / 入口 ν̂/ν=3 / 遠方保存の BC 配線を検査する。
//    最終タスクでは連成実行後の有限性・χ 異常検知・保存則収支・JSON 完全性を加え、
//    final review 指摘の入力ガード 3 件（sweeps / ρ / 入口比）も検査する。
// ② 主な公開 API・数式 (Public API & Equations):
//    SaModel::f_v1 / f_v2 / f_w、compute_eddy_viscosity、evaluate。
//    χ = ν̂/ν、μ_t = ρν̂f_v1、κ_t = c_p μ_t/Pr_t、
//    Ŝ = Ω + ν̂f_v2/(κ²d²)、P = c_b1(1−f_t2)Ŝν̂、
//    s_out = P + c_b1/κ²·f_t2·q + c_b2/σ·|∇ν̂|²（q=(ν̂_old/d)²）、
//    Λ = c_w1 f_w ν̂_old/d²（出典: temp1.tex Eq.(1) の破壊括弧）。
//    破壊の主項は陰項 −Λ·ν̂_new が全権表現（2026-11-24 裁定）。s_out へ破壊の主項を
//    入れると定常不動点で有効源が P − 2×(破壊の主項) になり、陰化/明示の対照が
//    原理的に成立しなかった。D は Eq.(1) の括弧全体を指す。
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
//    s_new=prod+ft2c                      # 新契約（破壊の主項は陰項へ）
//    s_old=prod-cw1*fw_1*q+ft2c            # 旧契約（比較用・二重計上）
//    print(omega,prod,ft2c,s_new,s_old,cw1*fw_1*nh/d**2)'
//    → 5.932311334467643 0.2193820031572029 0.586685813618526
//      0.8060678167757289 -2.433 3.2390678167757287
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 6 / Task 8
//    - openspec/changes/s6-turbulence-2d/design.md
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/grad/ls_stencil.hpp"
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
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_line_sgs.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_bc.hpp"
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

// 全明示版のテスト用源項。新契約の s（P + f_t2' + grad）へ
// −Λ·ν̂_old = −(破壊の主項) を戻し、陰係数を 0 にした旧来の全明示形
// s = P − (破壊の主項) + f_t2' + grad を返す。
// （製品コードの SaModel / ScalarTransport は一切変更しない。）
class ExplicitSaSource final : public rans::TransportSource {
 public:
  explicit ExplicitSaSource(const rans::TransportSource& inner) : inner_(inner) {}
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): インタフェース固定の署名
  void evaluate(const rans::TransportCellContext& ctx, double& s_out,
                double& d_implicit_out) const override {
    double lambda = 0.0;
    inner_.evaluate(ctx, s_out, lambda);
    s_out -= lambda * std::max(0.0, ctx.nu_hat);  // Λ·ν̂_old = 破壊の主項を明示側へ戻す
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

// 平板チャネルの下面壁に対する解析壁距離 d = y_centroid を全セルへ埋める。
// 下面（ymin）だけが壁なので、セル中心の y 座標がそのまま壁面への垂直距離。
rans::WallDistanceField flatplate_wall_distance(const rans::Mesh& mesh) {
  rans::WallDistanceField field;
  field.n_cells = mesh.n_cells;
  field.distance.resize(static_cast<std::size_t>(mesh.n_cells));
  field.defined.assign(static_cast<std::size_t>(mesh.n_cells), 1);
  field.d_min = std::numeric_limits<double>::max();
  field.d_max = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double d = mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    field.distance[static_cast<std::size_t>(c)] = d;
    field.d_min = std::min(field.d_min, d);
    field.d_max = std::max(field.d_max, d);
  }
  field.n_undefined = 0;
  field.n_wall_faces = static_cast<long long>(mesh.find_patch("wall")->face_ids.size());
  field.check_finite_positive("flatplate_wall_distance");
  return field;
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
     << ",\n  \"conformability_lambda\": " << g_conformability_lambda
     << ",\n  \"verdict\": \"ALL PASS\"\n}\n";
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
      const std::vector<double> grad_u(3 * nc, 0.0), grad_v(3 * nc, 0.0),
          grad_w(3 * nc, 0.0);
      std::vector<double> mu_t(nc, -1.0), kappa_t(nc, -1.0);
      model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, grad_w,
                                   mu_mol, mu_t, kappa_t);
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
      model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, grad_w,
                                   mu_zero, mu_t, kappa_t);
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(std::isfinite(mu_t[c]) && mu_t[c] >= 0.0);
      }
      // サイズ不一致は例外（ErrCode::CountMismatch）。
      const std::vector<double> short_mu(nc - 1, 0.02);
      GATE_CHECK(rejects([&] {
        model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, grad_w,
                                     short_mu, mu_t, kappa_t);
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
    //    新契約の s_out = P + (c_b1/κ²)f_t2 q + c_b2/σ|∇ν̂|²（破壊の主項は陰項 −Λν̂_new へ）。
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
    //    新契約（破壊の主項を陰項 −Λν̂_new で全権表現）では陰化の分子 ν̂+dt·s が正なので、
    //    10 step すべてで有限かつ厳格単調減少する。全明示版（s に破壊の主項を含み Λ=0）は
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
      // 全明示: s_explicit = s − Λν̂_old = P − (破壊の主項) + f_t2' + grad（旧契約の s）。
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
      transport.step(field, prim, mu_mol, spec);
      const double nu_hat = field.scalar(0)[0];
      std::cout << std::setprecision(17) << "  clip nuhat=" << nu_hat << '\n';
      GATE_CHECK(std::isfinite(nu_hat));
      GATE_CHECK(nu_hat >= 0.0);

      // クリップ済み ν̂ を入れた SaModel の μ_t は非負・有限。
      const SaModel model(field, dist);
      const std::vector<double> grad_u(3, 0.0), grad_v(3, 0.0), grad_w(3, 0.0);
      std::vector<double> mu_t(1, -1.0), kappa_t(1, -1.0);
      model.compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, grad_w,
                                   mu_mol, mu_t, kappa_t);
      GATE_CHECK(std::isfinite(mu_t[0]));
      GATE_CHECK(mu_t[0] >= 0.0);
      GATE_CHECK(std::isfinite(kappa_t[0]));
      GATE_CHECK(kappa_t[0] >= 0.0);
      std::cout << std::setprecision(17) << "  clip mu_t=" << mu_t[0] << '\n';
      report("sa_clip_no_negative");
    }

    // 8. SA 値での壁 BC 配線: 壁 patch の face 外部値 0、壁接セル ν̂ > 0・流束 0。
    //    符号導出（実装の face_flux = (conv_o + diff)φ_o + (conv_e − diff)·ext）:
    //      u = v = 0 → mdot = 0 → conv_o = conv_e = 0；
    //      壁 patch 登録 → active_bc = 1 → diff = coef > 0；
    //      TurbWallZeroBc → ext = 0；
    //      ⇒ face_flux = coef·ν̂_o > 0、residual[o] += face_flux > 0。
    //    正符号は「壁へ引かれる向き（拡散流出）」を表す。residual_l2 は絶対値なので、
    //    上式で組み立てた符号付き面流束が正であることも同時に検査する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                           .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbBcSet set;
      set.add("ymin", std::make_unique<TurbWallZeroBc>());  // 下面を壁にする
      transport.set_bc(&set);
      TurbField field;
      field.resize(nc, 1);
      const double nu = 1.5;                  // μ_mol/ρ
      const double nu_hat = 3.0 * nu;         // SA の入口比 ν̂/ν = 3
      field.scalar(0)[0] = nu_hat;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.0, 0.0);  // 流束ゼロ
      const std::vector<double> mu_mol(nc, nu);
      const auto res = transport.residual_l2(field, prim, mu_mol);

      // 境界面の ν̂_f は BC の面上値（壁なら 0）で評価する。2 次化前は
      // 0.5·(ν̂_o+ν̂_ext) としていたが、評価点が面から h/4 内側へずれるため。
      const double coef = (nu + 0.0) / SaModel::kSigma / 0.5;
      const double signed_flux = (0.0 + coef) * nu_hat + (0.0 - coef) * 0.0;
      std::cout << std::setprecision(17)
                << "  wall zero face signed flux=" << signed_flux
                << " residual L2=" << res[0] << '\n';
      GATE_CHECK(signed_flux > 0.0);  // 壁への拡散流出（符号規約どおり正）
      GATE_CHECK(std::abs(res[0] - signed_flux) < 1.0e-12);
      report("sa_bc_wall_zero_face");
    }

    // 9. SA 値での入口 BC 配線: ν = 1.5 に対して ν̂_ext = ratio·ν = 3·1.5 = 4.5。
    //    1×1×1 セル・u=1 → xmin 面は流入 mdot = −1、xmax 面は流出 mdot = +1（未登録 preserve）。
    //    φ_o = 1 とし、xmin の ext = 4.5 を使って面流束を手計算し残差と突き合わせる。
    //      ν̂_f は面上値 ext=4.5 なので coef_in = (ν+ext)/σ · A/d_o = (1.5+4.5)/(2/3)·1/0.5 = 18
    //      F_xmin = (0+18)·1 + (−1−18)·4.5 = −67.5
    //      F_xmax = mdot·φ_o = +1（preserve は ext=owner で拡散寄与が相殺）
    //      ⇒ residual[0] = −67.5 + 1 = −66.5、residual_l2 = 66.5
    //      （2 次化前は coef_in=12.75, F_xmin=−49.125, residual_l2=48.125）
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                           .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbBcSet set;
      set.add("xmin", std::make_unique<TurbInletRatioBc>(3.0));
      transport.set_bc(&set);
      const TurbBc* inlet = set.find("xmin");
      GATE_CHECK(inlet != nullptr);
      GATE_CHECK(inlet->face_value(0.0, 1.5) == 4.5);  // ビット一致
      GATE_CHECK(inlet->face_value(0.0, 2.5) == 7.5);  // ν に比例

      TurbField field;
      field.resize(nc, 1);
      field.scalar(0)[0] = 1.0;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const std::vector<double> mu_mol(nc, 1.5);
      const auto res = transport.residual_l2(field, prim, mu_mol);
      const double expected = 66.5;  // 導出はケース 9 のコメントを参照
      std::cout << std::setprecision(17)
                << "  inlet ratio 3 residual L2=" << res[0]
                << " expected=" << expected << '\n';
      GATE_CHECK(std::abs(res[0] - expected) < 1.0e-12);
      report("sa_bc_inlet_ratio_3");
    }

    // 10. SA 値での遠方 BC 配線: 流出 patch の外部値が owner 値とビット一致。
    //     TurbPreserveBc::face_value(interior, ν) は interior をそのまま返す。
    //     収差の入った double でもビット一致することを確認する。
    //     残差経由でも確認: x 流入は inlet(ext=4.5)、x 流出は preserve(ext=φ_o=1)。
    //       F_xmin = 18·1 + (−1−18)·4.5 = −67.5（ケース 9 と同じ）
    //       F_xmax = (1+coef)·1 + (0−coef)·1 = +1 = mdot·φ_o（preserve は ext=owner）
    //       ⇒ residual_l2 = 66.5。ext が 1 でなければこの値にならない。
    {
      TurbPreserveBc preserve;
      const double odd = 0.1 + 0.2;  // 2 進で丸められた値（ビット一致の検証用）
      GATE_CHECK(preserve.face_value(odd, 1.5) == odd);
      GATE_CHECK(std::signbit(preserve.face_value(-0.0, 0.0)));  // 符号ビットも保持

      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                           .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      TurbField field;
      field.resize(nc, 1);
      field.scalar(0)[0] = 1.0;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const std::vector<double> mu_mol(nc, 1.5);

      TurbBcSet registered;
      registered.add("xmin", std::make_unique<TurbInletRatioBc>(3.0));
      registered.add("xmax", std::make_unique<TurbPreserveBc>());
      ScalarTransport tp(mesh, gas, dist);
      tp.set_bc(&registered);
      const auto res_registered = tp.residual_l2(field, prim, mu_mol);

      TurbBcSet unregistered;  // xmax を未登録のままにしても preserve と同じ
      unregistered.add("xmin", std::make_unique<TurbInletRatioBc>(3.0));
      ScalarTransport tu(mesh, gas, dist);
      tu.set_bc(&unregistered);
      const auto res_unregistered = tu.residual_l2(field, prim, mu_mol);

      std::cout << std::setprecision(17)
                << "  farfield preserve residual L2=" << res_registered[0]
                << " unregistered=" << res_unregistered[0] << '\n';
      GATE_CHECK(std::abs(res_registered[0] - 66.5) < 1.0e-12);
      GATE_CHECK(res_registered[0] == res_unregistered[0]);  // ビット一致
      report("sa_bc_farfield_preserve");
    }

    // 11. 平板チャネルのスモーク: 自作 20×10 直交メッシュ（下面 wall・左 inlet・
    //     右/上 farfield・z 面は未登録=preserve）。SaModel を TransportSource に使い、
    //     壁距離は下面 y 距離の解析値、prim は一様、coupled なしで輸送 20 step。
    //     単調性の厳密定義: 同一 x 列で壁（下）から遠ざかるほど ν̂ が単調非減少
    //       ν̂(i, j) ≤ ν̂(i, j+1)（i=列、j=行、j=0 が壁接）。
    //      壁 ν̂=0 → 入口値へ回復する境界層形状を表す（等価でない列も許す）。
    //     「壁接セル」= 最下列 j=0 のセル（wall パッチはその下面）。
    //     「入口列」 = 最上流列 i=0 の内部セル（inlet パッチはその左面）。
    //     検査: 全セル有限・各列で単調非減少・壁接行の最大 < 入口列の最大。
    {
      constexpr int kNx = 20;
      constexpr int kNy = 10;
      BoxSpec spec{.nx = kNx, .ny = kNy, .nz = 1,
                   .lx = 2.0, .ly = 1.0, .lz = 1.0,
                   .patch_names{"inlet", "farfield", "wall", "farfield", "side", "side"}};
      const Mesh mesh = BoxMeshGenerator(spec).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      GATE_CHECK(nc == static_cast<std::size_t>(kNx * kNy));
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = flatplate_wall_distance(mesh);
      const double nu = 1.5;                    // ν = μ_mol/ρ
      const double nu_inlet = 3.0 * nu;         // 入口 ν̂/ν = 3 → 4.5
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);

      TurbBcSet bc;
      bc.add("inlet", std::make_unique<TurbInletRatioBc>(3.0));
      bc.add("wall", std::make_unique<TurbWallZeroBc>());
      bc.add("farfield", std::make_unique<TurbPreserveBc>());
      // "side"（z 面）は未登録 → preserve。

      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), nu_inlet);
      const SaModel model(field, dist);
      // 境界層プロファイルの実測リテラルは 1 次対流の値。既定切替から守るため明示注入する。
      ScalarTransport transport(mesh, gas, dist,
                                 std::make_unique<FirstOrderScalarReconstructor>());
      transport.set_source(&model);
      transport.set_bc(&bc);
      const ScalarTransportSpec smoke_spec;  // 既定 cfl = 5.0
      for (int k = 0; k < 20; ++k) {
        transport.step(field, prim, std::vector<double>(nc, nu), smoke_spec);
      }

      const std::span<const double> nu_hat = field.scalar(0);
      // セル ID = i + nx·j（nx, ny は小さい正の定数なので size_t 演算で安全）。
      const auto cell_index = [kNx](int i, int j) -> std::size_t {
        return static_cast<std::size_t>(i) + static_cast<std::size_t>(kNx) *
                                                 static_cast<std::size_t>(j);
      };
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(std::isfinite(nu_hat[c]));
        GATE_CHECK(nu_hat[c] >= 0.0);
      }
      // 列別の最小・最大（壁接 j=0 → 遠方 j=kNy−1 の順）を出力する。
      for (int i = 0; i < kNx; i += 4) {
        double lo = nu_hat[cell_index(i, 0)];
        double hi = nu_hat[cell_index(i, 0)];
        for (int j = 1; j < kNy; ++j) {
          const double v = nu_hat[cell_index(i, j)];
          lo = std::min(lo, v);
          hi = std::max(hi, v);
        }
        std::cout << std::setprecision(17)
                  << "  column " << i << ": min=" << lo << " max=" << hi << '\n';
      }

      // 単調非減少: 各列 i について j を増やす（壁から離れる）と ν̂ は減らない。
      for (int i = 0; i < kNx; ++i) {
        for (int j = 0; j + 1 < kNy; ++j) {
          GATE_CHECK(nu_hat[cell_index(i, j)] <= nu_hat[cell_index(i, j + 1)]);
        }
      }
      // 壁接セル < 入口列。入口列は i=0 の全内部セル、壁接行は j=0 の全セル。
      double wall_row_max = 0.0;
      double inlet_col_max = 0.0;
      for (int i = 0; i < kNx; ++i) {
        wall_row_max = std::max(wall_row_max, nu_hat[cell_index(i, 0)]);
      }
      for (int j = 0; j < kNy; ++j) {
        inlet_col_max = std::max(inlet_col_max, nu_hat[cell_index(0, j)]);
      }
      std::cout << std::setprecision(17)
                << "  wall row max=" << wall_row_max
                << " inlet column max=" << inlet_col_max << '\n';
      GATE_CHECK(wall_row_max < inlet_col_max);
      report("sa_flatplate_channel_smoke");
    }

    // 12. 連成実行後の有限性（Task 9）: Task 8 と同じ 20×10 チャネルに SaModel を
    //     平均流の粘性項と輸送源項の両方へ注入し、CoupledSolver を 5 外側反復回す。
    //     平均流・ν̂・μ_t の全場が有限で、ν̂ と μ_t が非負であることを検査する。
    {
      constexpr int kNx = 20;
      constexpr int kNy = 10;
      const BoxSpec spec{.nx = kNx, .ny = kNy, .nz = 1,
                         .lx = 2.0, .ly = 1.0, .lz = 1.0,
                         .patch_names{"inlet", "farfield", "wall", "farfield", "side", "side"}};
      const Mesh mesh = BoxMeshGenerator(spec).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = flatplate_wall_distance(mesh);
      const double nu = 1.5;
      const FreestreamState fs{101325.0, 300.0, 30.0, 0.0, 0.0};
      BoundarySet bcs;
      bcs.add("inlet", std::make_unique<SubsonicInflowBc>(fs));
      bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
      bcs.add("wall", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
      bcs.add("side", std::make_unique<SlipWallBc>());

      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 3.0 * nu);
      const SaModel source(field, dist);
      EquationSystem eq(
          std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                         std::make_unique<RoeFlux>()),
          std::make_unique<ViscousTerm>(
              std::make_unique<LeastSquaresGradient>(mesh),
              std::make_unique<ConstantViscosity>(nu),
              std::make_unique<SaModel>(field, dist)),
          nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(1.0));
      Solver mean(mesh, gas, std::move(eq), std::make_unique<LusgsIntegrator>(1.0));

      // 連成後の最終 L2 は 1 次対流の実測値。既定切替から守るため明示注入する。
      ScalarTransport transport(mesh, gas, dist,
                                 std::make_unique<FirstOrderScalarReconstructor>());
      transport.set_source(&source);
      TurbBcSet tbc;
      tbc.add("inlet", std::make_unique<TurbInletRatioBc>(3.0));
      tbc.add("wall", std::make_unique<TurbWallZeroBc>());
      transport.set_bc(&tbc);

      StateField states(nc, gas.to_conservative(
          Primitive{1.2, 30.0, 0.0, 0.0, 101325.0, 300.0, 347.0}));
      const StepControl ctrl{.max_steps = 10, .residual_tol = 1.0e-8};
      const OuterControl outer{.max_outer = 5, .transport_rel_tol = 1.0e-3,
                               .transport_steps_per_outer = 20};
      CoupledSolver coupled(mean, transport);
      const CoupledReport rep = coupled.run(states, field, ctrl, outer);
      GATE_CHECK(rep.outer_iterations == 5);
      GATE_CHECK(rep.transport_l2.size() == static_cast<std::size_t>(outer.max_outer));
      for (double value : rep.transport_l2) GATE_CHECK(std::isfinite(value));
      for (std::size_t c = 0; c < nc; ++c) {
        const Conservative& q = states[c];
        GATE_CHECK(std::isfinite(q.rho) && std::isfinite(q.rho_u) &&
                   std::isfinite(q.rho_v) && std::isfinite(q.rho_w) &&
                   std::isfinite(q.rho_E));
        const double nu_hat = field.scalar(0)[c];
        GATE_CHECK(std::isfinite(nu_hat) && nu_hat >= 0.0);
      }
      const ViscousTerm* viscous = mean.equation().viscous();
      GATE_CHECK(viscous != nullptr);
      for (double mu_t : viscous->mu_t()) GATE_CHECK(std::isfinite(mu_t) && mu_t >= 0.0);
      std::cout << std::setprecision(17)
                << "  coupled outer=" << rep.outer_iterations
                << " final transport L2=" << rep.transport_l2.back() << '\n';
      report("sa_finite_after_coupled_run");
    }

    // 13. χ 異常検知（Task 9）: 通常の入口比 ν̂/ν=3 は正常と判定し、
    //     1e6 倍を注入した場は max_chi > 3e4 で検知する。閾値 3e4 はスキル
    //     cfd-sa-turbulence に記録された落とし穴（χ が大きすぎると f_v1 が 1 に
    //     張り付き ν̂ の変化が渦粘性へ反映されなくなる）に由来する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 2, .ny = 2, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const std::vector<double> nu(nc, 1.5);
      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 3.0 * nu[0]);
      GATE_CHECK(field.max_chi(nu) <= 3.0e4);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 1.0e6 * nu[0]);
      const double chi = field.max_chi(nu);
      std::cout << std::setprecision(17) << "  injected max chi=" << chi << '\n';
      GATE_CHECK(chi > 3.0e4);
      report("sa_chi_outlier_detected");
    }

    // 14. 保存則収支（Task 9）: 内部面流束は owner/neighbour で打ち消し合うため、
    //     Σ_c R_c = 境界正味流束 + Σ_c V_c(Λ_c φ_c − s_c)。
    //     右辺の面流束は ScalarTransport の診断アクセサ（net_boundary_flux_sum）を
    //     使い、Gate 内で流束ループを複写しない。源項ありの V(Λφ−s) は公開 API
    //     SaModel::evaluate から再計算する（一様場なので ω=∇ν̂=0）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 3, .nz = 1,
                                          .lx = 2.0, .ly = 1.0, .lz = 1.0,
                                          .patch_names{"inlet", "farfield", "wall",
                                                       "farfield", "side", "side"}}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = flatplate_wall_distance(mesh);
      const double nu = 1.5;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const std::vector<double> mu_mol(nc, nu);
      TurbBcSet bc;
      bc.add("inlet", std::make_unique<TurbInletRatioBc>(3.0));
      bc.add("wall", std::make_unique<TurbWallZeroBc>());
      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 3.0 * nu);

      ScalarTransport transport(mesh, gas, dist);
      transport.set_bc(&bc);
      transport.set_source(nullptr);
      const auto residual_none = transport.residual_cells(field, prim, mu_mol);
      const double bnd_none = transport.net_boundary_flux_sum(field, prim, mu_mol);
      double sum_none = 0.0;
      double mag_none = std::abs(bnd_none);
      for (std::size_t c = 0; c < nc; ++c) {
        sum_none += residual_none[c];
        mag_none += std::abs(residual_none[c]);
      }
      const double scale_none = std::max(1.0, mag_none);
      std::cout << std::setprecision(17)
                << "  no source: sum R=" << sum_none << " boundary=" << bnd_none
                << " err=" << std::abs(sum_none - bnd_none) << '\n';
      GATE_CHECK(std::abs(sum_none - bnd_none) <= 1.0e-12 * scale_none);

      const SaModel model(field, dist);
      transport.set_source(&model);
      const auto residual_sa = transport.residual_cells(field, prim, mu_mol);
      const double bnd_sa = transport.net_boundary_flux_sum(field, prim, mu_mol);
      double source_sum = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const TransportCellContext ctx{field.scalar(0)[c], dist.at(static_cast<long long>(c)),
                                       nu, prim[c].rho, 0.0, 0.0};
        double s = 0.0;
        double lambda = 0.0;
        model.evaluate(ctx, s, lambda);
        source_sum += mesh.cell_volume[c] * (lambda * field.scalar(0)[c] - s);
      }
      double sum_sa = 0.0;
      double mag_sa = std::abs(bnd_sa) + std::abs(source_sum);
      for (std::size_t c = 0; c < nc; ++c) {
        sum_sa += residual_sa[c];
        mag_sa += std::abs(residual_sa[c]);
      }
      const double scale_sa = std::max(1.0, mag_sa);
      const double expected_sa = bnd_sa + source_sum;
      std::cout << std::setprecision(17)
                << "  SA source: sum R=" << sum_sa << " expected=" << expected_sa
                << " (boundary=" << bnd_sa << " + source=" << source_sum
                << ") err=" << std::abs(sum_sa - expected_sa) << '\n';
      GATE_CHECK(std::abs(sum_sa - expected_sa) <= 1.0e-12 * scale_sa);
      report("sa_conservation_identity");
    }

    // 15. 入力ガード（final review 指摘）: sweeps<1・ρ<=0・入口比 NaN/0/負が
    //     SolverError で拒否されることを検査（ケース内で catch して「投げたこと」を見る）。
    //     正しい入力が拒否されないことも同時に確認する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      TurbField field;
      field.resize(nc, 1);
      field.scalar(0)[0] = 1.0;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.0, 0.0);
      const std::vector<double> mu_mol(nc, 1.0);

      ScalarTransport transport(mesh, gas, dist);
      // sweeps<1 の入口ガードは部品側 ScalarLineSgs::solve へ移行した
      // （5 章 Step 6 で ScalarTransportSpec::line_sweeps を削除）。
      const ScalarLineSgs sgs(mesh);
      const std::size_t nnz = sgs.stencil_csr().neighbours.size();
      std::vector<double> diag(nc, 1.0), rhs(nc, 0.0), x(nc, 0.0);
      std::vector<double> lower(nnz, 0.0), upper(nnz, 0.0);
      GATE_CHECK(rejects([&] { sgs.solve(diag, rhs, lower, upper, x, 0); }));
      GATE_CHECK(rejects([&] { sgs.solve(diag, rhs, lower, upper, x, 2); }));
      const ScalarTransportSpec valid_spec;
      GATE_CHECK(!rejects([&] { transport.step(field, prim, mu_mol, valid_spec); }));

      auto bad_rho = prim;
      bad_rho[0].rho = 0.0;
      GATE_CHECK(rejects([&] { transport.step(field, bad_rho, mu_mol, valid_spec); }));
      bad_rho[0].rho = -1.0;
      GATE_CHECK(rejects([&] { transport.step(field, bad_rho, mu_mol, valid_spec); }));
      bad_rho[0].rho = std::numeric_limits<double>::quiet_NaN();
      GATE_CHECK(rejects([&] { transport.step(field, bad_rho, mu_mol, valid_spec); }));

      GATE_CHECK(rejects([&] {
        (void)TurbInletRatioBc(std::numeric_limits<double>::quiet_NaN());
      }));
      GATE_CHECK(rejects([&] {
        (void)TurbInletRatioBc(std::numeric_limits<double>::infinity());
      }));
      GATE_CHECK(rejects([&] { (void)TurbInletRatioBc(0.0); }));
      GATE_CHECK(rejects([&] { (void)TurbInletRatioBc(-1.0); }));
      GATE_CHECK(!rejects([&] { (void)TurbInletRatioBc(3.0); }));
      report("sa_input_guards");
    }

    // 15b. SA-neg (Allmaras et al. 2012):
    //      - f_n(chi) の C² 連続性（f_n(0)=1, f_n'(0)=0, f_n''(0)=0, f_n(-inf)=-1）と正の拡散係数。
    //      - 負の ν̂ で μ_t = 0、P_n・D_n の符号、陰係数 Λ = -c_w1 ν̂/d² > 0、不動点一致。
    //      - 負初期値から clip なしで単調に 0 へ減衰。
    {
      GATE_CHECK(SaModel::f_n(0.0) == 1.0);
      GATE_CHECK(SaModel::f_n(2.0) == 1.0);
      GATE_CHECK(std::abs(SaModel::f_n(-1.0) - (15.0 / 17.0)) < 1.0e-14);
      GATE_CHECK(std::abs(SaModel::f_n(-1.0e6) - (-1.0)) < 1.0e-12);
      // C² 連続性確認: χ = -1e-4 で |f_n(χ) - 1| = O(|χ|³) < 1e-12。
      GATE_CHECK(std::abs(SaModel::f_n(-1.0e-4) - 1.0) < 1.0e-12);
      // すべての負 χ で 1 + χ f_n(χ) > 0（最小値 ≈ 0.0154、正の拡散係数保証）。
      for (double x : {-0.1, -0.5, -1.0, -1.46, -2.0, -2.52, -5.0, -50.0}) {
        GATE_CHECK(1.0 + x * SaModel::f_n(x) > 0.01);
      }

      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(1, 0.05);
      TurbField tf;
      tf.resize(1, 1);
      tf.scalar(0)[0] = -0.5;
      const SaModel sa_neg(tf, dist, /*use_ft2=*/true, /*sa_neg=*/true);
      GATE_CHECK(sa_neg.sa_neg());
      GATE_CHECK(!std::isfinite(sa_neg.clip_floor()));

      // 負の ν̂ で μ_t = κ_t = 0。
      const auto prim = uniform_prim(1, 1.2, 10.0, 0.0);
      const std::vector<double> mu_mol(1, 1.5e-5), g0(3, 0.0);
      std::vector<double> mu_t(1, 99.0), kappa_t(1, 99.0);
      sa_neg.compute_eddy_viscosity(mesh, gas, prim, g0, g0, g0, mu_mol, mu_t, kappa_t);
      GATE_CHECK(mu_t[0] == 0.0 && kappa_t[0] == 0.0);

      // 負分岐の源項と陰係数: s - Λ ν̂ = P_n - D_n + (c_b2/σ)|∇ν̂|²、Λ > 0。
      TransportCellContext ctx{-0.5, 0.05, 1.0, 1.0, 10.0, 0.25};
      double s = 0.0, lam = 0.0;
      sa_neg.evaluate(ctx, s, lam);
      const double p_n_ref = SaModel::kCb1 * (1.0 - SaModel::kCt3) * 10.0 * (-0.5);
      const double d_n_ref = -SaModel::kCw1 * (-0.5 / 0.05) * (-0.5 / 0.05);
      const double grad_ref = (SaModel::kCb2 / SaModel::kSigma) * 0.25;
      GATE_CHECK(lam > 0.0);
      GATE_CHECK(std::abs((s - lam * ctx.nu_hat) - (p_n_ref - d_n_ref + grad_ref)) < 1.0e-12);

      // 負初期値から ScalarTransport で 5 step 進め、clip せず 0 方向へ単調減衰すること。
      ScalarTransport tr(mesh, gas, dist);
      tr.set_source(&sa_neg);
      const std::vector<double> mu1(1, 1.0);
      double prev_abs = std::abs(tf.scalar(0)[0]);
      for (int k = 0; k < 5; ++k) {
        tr.step(tf, uniform_prim(1, 1.0, 0.0, 0.0), mu1, {.cfl = 5.0});
        GATE_CHECK(tr.clip_cells_last_step() == 0);
        GATE_CHECK(tf.scalar(0)[0] < 0.0);
        GATE_CHECK(std::abs(tf.scalar(0)[0]) < prev_abs);
        prev_abs = std::abs(tf.scalar(0)[0]);
      }
      report("sa_neg_branch_and_c2_smoothness");
    }

    // 16. JSON 完全性（Task 9）: --json 指定時も無指定時も 1 度書き出し、
    //     gate 名・全ケース名・verdict=ALL PASS が揃うことを読み返して検査する。
    {
      if (json_path.empty()) {
        json_path = (std::filesystem::temp_directory_path() / "s6_sa_gate.json").string();
      }
      const std::vector<std::string> expected{
          "sa_golden_values", "sa_mu_t_nonnegative", "sa_conformability_zero",
          "sa_undefined_wall_distance_throws", "sa_destruction_ft2",
          "sa_destruction_implicit_stable", "sa_clip_no_negative",
          "sa_bc_wall_zero_face", "sa_bc_inlet_ratio_3", "sa_bc_farfield_preserve",
          "sa_flatplate_channel_smoke", "sa_finite_after_coupled_run",
          "sa_chi_outlier_detected", "sa_conservation_identity", "sa_input_guards",
          "sa_neg_branch_and_c2_smoothness", "sa_json_written"};
      GATE_CHECK(g_cases.size() + 1 == expected.size());
      for (std::size_t i = 0; i < g_cases.size(); ++i) {
        GATE_CHECK(g_cases[i] == expected[i]);
      }
      // 全ケース名を JSON へ揃えるため、自身の名前を登録してから書き出す。
      // 検査に失敗した時点で exit するので、PASS の印字は検証の後に行う。
      g_cases.push_back("sa_json_written");
      write_json(json_path);
      std::ifstream is(json_path);
      GATE_CHECK(is.good());
      const std::string content((std::istreambuf_iterator<char>(is)),
                                std::istreambuf_iterator<char>());
      GATE_CHECK(content.find("\"gate\": \"s6_sa_gate\"") != std::string::npos);
      for (const std::string& name : expected) {
        GATE_CHECK(content.find("{\"name\": \"" + name + "\", \"pass\": true}") !=
                   std::string::npos);
      }
      GATE_CHECK(content.find("\"verdict\": \"ALL PASS\"") != std::string::npos);
      std::cout << "  json=" << json_path << " cases=" << expected.size() << '\n';
      std::cout << "  sa_json_written: PASS\n";
    }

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
