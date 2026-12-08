// ============================================================================
// ① 役割 (Role):
//    平板境界層解析の標準工場（ドライバ）実行プログラム。既定は層流、
//    --turb sa 指定時は SA 1 方程式を注入して CoupledSolver で外側連成する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - FlatPlateGenerator, IdealGas, ConstantViscosity / SutherlandViscosity,
//      LaminarModel / SaModel, InviscidTerm, ViscousTerm, BoundarySet,
//      SteadyLocalTimeTerm, TimeIntegrator（make_time_integrator で選択）, Solver を
//      部品として組み立てて実行
//    - --turb sa: WallDistanceField → TurbField（ν̂ 初期 --turb-inlet-ratio ν∞）→ SaModel →
//      ScalarTransport → CoupledSolver。壁距離は dump_field と共有する。
//      SA の標準出力には ν̂ クリップ発動数と μ_t 範囲を診断として添える（5 章）。
//    - --field-out 指定時は通常終了・異常終了の解場を write_field_dump で保存
//      （層流・SA とも同じ書式。ν̂ 列は追加しない）
//    - --wall-law-out 指定時は SA 経路のみ壁則用 CSV を別途保存（--field-out 書式は不変）。
//      u_τ = sqrt(τ_w/ρ) は NoSlipWallBc の G2/G3 壁面法線微分と LS 勾配の
//      接線成分から構成した粘性応力 τ_w とセル密度 ρ から算出し、
//      y+ = d u_τ ρ/μ、u+ = u/u_τ を各セル中心で評価する（d は壁面重心距離）。
//      ν̂ は TurbField のスカラー 0 をそのまま出力する。
//    - --sa-balance-out 指定時は SA 経路のみ、離散収支を項別（対流・拡散・生成・
//      f_t2・勾配・破壊）に並べた CSV を保存する。--sa-balance-steps N で
//      平均流を凍結したまま SA だけ N ステップ進めた状態を出力する（診断専用）。
//    - --mean-solver lusgs|newton で平均流の時間進行部品を交換する（既定 lusgs は
//      従来経路そのもの）。newton は NewtonKrylovIntegrator + LineSgsPreconditioner
//      （S5 Blasius 検証で 200 step 残差比 1.4e-6 を確認した構成）。層流・SA 両経路に
//      効き、選択はループ外の 1 回だけ。実測は docs/s6_implementation.md 5.19 節。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §1, §4.3, §8
//    - docs/refactoring_implementation_plan.md Task 4
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/ausm_flux.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/flux/shus_flux.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/io/field_dump.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/recon_factory.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/coupled_solver.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/integrator_factory.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

struct FlatPlateFlowRef {
  int nx = 32;
  int ny = 24;
  double p_inf = 0.0;
  double T_inf = 0.0;
  double rho_inf = 0.0;
  double U_inf = 0.0;
  double mu0 = 0.0;
  double nu_inf = 0.0;
  FreestreamState fs{};
};

void write_flat_plate_field_dump(const std::string& field_out, const FlatPlateFlowRef& ref,
                                 const Mesh& mesh, const IdealGas& gas,
                                 const StateField& states, const Solver& solver,
                                 const WallDistanceField* wall_override,
                                 const FieldDumpRun& run) {
  if (field_out.empty()) return;
  const ViscousTerm* viscous = solver.equation().viscous();
  if (!viscous) {
    std::cerr << "flat_plate_main: 粘性項がないため解場を出力できません\n";
    return;
  }
  try {
    std::unique_ptr<WallDistance> lazy_wd;
    const WallDistanceField* wf = wall_override;
    if (wf == nullptr) {
      lazy_wd = std::make_unique<WallDistance>(
          WallDistanceSpec{.wall_patch_names = {"plate"}, .n_candidate_faces = 4});
      wf = &lazy_wd->compute(mesh);
    }
    const FieldDumpSpec spec{
        .case_name = "flat_plate",
        .mesh_name = "flat_plate_" + std::to_string(ref.nx) + "x" + std::to_string(ref.ny),
        .wall_patch_names = {"plate"},
        .fs = {.p_inf = ref.p_inf, .T_inf = ref.T_inf, .rho_inf = ref.rho_inf,
               .q_inf = 0.5 * ref.rho_inf * ref.U_inf * ref.U_inf,
               .gamma = gas.gamma(), .R = gas.R(), .mu_inf = ref.mu0, .nu_inf = ref.nu_inf,
               .U_inf = {ref.fs.u, ref.fs.v, ref.fs.w}},
        .run = run};
    write_field_dump(field_out, spec,
                     {.mesh = &mesh, .gas = &gas, .states = &states, .wall = wf,
                      .mu_mol = viscous->mu_mol(), .mu_t = viscous->mu_t(),
                      .residual = solver.workspace().residual,
                      .wall_measures = viscous->wall_measures()});
  } catch (const SolverError& e) {
    // 出力失敗で計算側の終了コードや元の例外情報を覆い隠さない。
    std::cerr << "flat_plate_main: 解場出力に失敗しました: " << e.what() << "\n";
  }
}

void write_wall_law_csv(const std::string& wall_law_out, const FlatPlateFlowRef& ref,
                        const Mesh& mesh, const IdealGas& gas, const StateField& states,
                        const ViscousTerm* viscous, const TurbField& turb,
                        const WallDistanceField& wf) {
  try {
    const BoundaryPatch* plate_patch = mesh.find_patch("plate");
    std::vector<char> is_plate(mesh.faces.size(), 0);
    if (plate_patch) {
      for (long long face_id : plate_patch->face_ids) {
        if (face_id >= 0 && static_cast<std::size_t>(face_id) < is_plate.size()) {
          is_plate[static_cast<std::size_t>(face_id)] = 1;
        }
      }
    }
    std::vector<std::pair<double, double>> wall_x_utau;
    if (viscous) {
      for (const WallMeasure& measure : viscous->wall_measures()) {
        const auto fi = static_cast<std::size_t>(measure.face);
        if (fi >= is_plate.size() || is_plate[fi] == 0) continue;
        const long long owner = mesh.faces[fi].owner;
        if (owner < 0 || owner >= mesh.n_cells) continue;
        const Primitive q = gas.to_primitive(states[static_cast<std::size_t>(owner)], owner);
        if (q.rho > 0.0 && measure.tau_t >= 0.0) {
          wall_x_utau.emplace_back(mesh.faces[fi].centroid[0],
                                   std::sqrt(measure.tau_t / q.rho));
        }
      }
    }
    std::sort(wall_x_utau.begin(), wall_x_utau.end(),
              [](const std::pair<double, double>& a, const std::pair<double, double>& b) {
                return a.first < b.first;
              });
    // 時点同期の診断（外部照合 2026-11-25 対応）。mu_t は直前の平均流評価で
    // ViscousTerm がキャッシュした値、nu_hat は最後の輸送更新後の値で、同じ行でも
    // 評価時点が違う。同じ ν̂ から出力時点で再評価した mu_t_sync を併記する。
    std::vector<double> mu_t_sync(static_cast<std::size_t>(mesh.n_cells), 0.0);
    std::vector<double> kappa_t_sync(mu_t_sync.size(), 0.0);
    std::vector<double> grad_zero(3 * mu_t_sync.size(), 0.0);
    std::vector<Primitive> prim_sync(mu_t_sync.size());
    if (viscous) {
      gas.to_primitive_batch(states, prim_sync);
      const SaModel probe(turb, wf);
      probe.compute_eddy_viscosity(mesh, gas, prim_sync, grad_zero, grad_zero,
                                   viscous->mu_mol(), mu_t_sync, kappa_t_sync);
    }
    std::ofstream os(wall_law_out);
    os << std::setprecision(17)
       << "cell_id,x,y,d,u,v,rho,mu_mol,mu_t,nu_hat,u_tau,y_plus,u_plus,cf,"
          "chi,mu_t_sync\n";
    if (!wall_x_utau.empty() && viscous &&
        viscous->mu_mol().size() == static_cast<std::size_t>(mesh.n_cells)) {
      const auto& mu_mol = viscous->mu_mol();
      const auto& mu_t = viscous->mu_t();
      for (long long c = 0; c < mesh.n_cells; ++c) {
        const auto idx = static_cast<std::size_t>(c);
        const double x = mesh.cell_centroid[3 * idx];
        auto it = std::lower_bound(
            wall_x_utau.begin(), wall_x_utau.end(), x,
            [](const std::pair<double, double>& entry, double value) {
              return entry.first < value;
            });
        if (it == wall_x_utau.end()) --it;
        if (it != wall_x_utau.begin() &&
            std::fabs((it - 1)->first - x) < std::fabs(it->first - x)) {
          --it;
        }
        const double u_tau = it->second;
        if (!(u_tau > 0.0)) continue;
        const Primitive q = gas.to_primitive(states[idx], c);
        const double d = wf.distance[idx];
        const double nu_hat_c = turb.scalar(0)[idx];
        os << c << ',' << x << ',' << mesh.cell_centroid[3 * idx + 1] << ',' << d << ','
           << q.u << ',' << q.v << ',' << q.rho << ',' << mu_mol[idx] << ','
           << mu_t[idx] << ',' << nu_hat_c << ',' << u_tau << ','
           << d * u_tau * q.rho / mu_mol[idx] << ',' << q.u / u_tau << ','
           << (u_tau * u_tau * q.rho / (0.5 * ref.rho_inf * ref.U_inf * ref.U_inf)) << ','
           << q.rho * nu_hat_c / mu_mol[idx] << ',' << mu_t_sync[idx] << '\n';
      }
    }
  } catch (const SolverError& e) {
    std::cerr << "flat_plate_main: 壁則CSV出力に失敗しました: " << e.what() << "\n";
  }
}

void write_sst_wall_law_csv(const std::string& wall_law_out, const FlatPlateFlowRef& ref,
                            const Mesh& mesh, const IdealGas& gas, const StateField& states,
                            const ViscousTerm* viscous, const TurbField& turb,
                            const WallDistanceField& wf, double omega_floor) {
  try {
    const BoundaryPatch* plate_patch = mesh.find_patch("plate");
    std::vector<char> is_plate(mesh.faces.size(), 0);
    if (plate_patch) {
      for (long long face_id : plate_patch->face_ids) {
        if (face_id >= 0 && static_cast<std::size_t>(face_id) < is_plate.size()) {
          is_plate[static_cast<std::size_t>(face_id)] = 1;
        }
      }
    }
    std::vector<std::pair<double, double>> wall_x_utau;
    if (viscous) {
      for (const WallMeasure& measure : viscous->wall_measures()) {
        const auto fi = static_cast<std::size_t>(measure.face);
        if (fi >= is_plate.size() || is_plate[fi] == 0) continue;
        const long long owner = mesh.faces[fi].owner;
        if (owner < 0 || owner >= mesh.n_cells) continue;
        const Primitive q = gas.to_primitive(states[static_cast<std::size_t>(owner)], owner);
        if (q.rho > 0.0 && measure.tau_t >= 0.0) {
          wall_x_utau.emplace_back(mesh.faces[fi].centroid[0],
                                   std::sqrt(measure.tau_t / q.rho));
        }
      }
    }
    std::sort(wall_x_utau.begin(), wall_x_utau.end(),
              [](const std::pair<double, double>& a, const std::pair<double, double>& b) {
                return a.first < b.first;
              });
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    std::vector<double> mu_t_sync(nc, 0.0), kappa_t_sync(nc, 0.0);
    std::vector<Primitive> prim_sync(nc);
    if (viscous) {
      gas.to_primitive_batch(states, prim_sync);
      LeastSquaresGradient grad(mesh);
      std::vector<double> u_s(nc), v_s(nc), gu(3 * nc), gv(3 * nc);
      for (std::size_t c = 0; c < nc; ++c) {
        u_s[c] = prim_sync[c].u;
        v_s[c] = prim_sync[c].v;
      }
      grad.compute_scalar_gradients(u_s, gu);
      grad.compute_scalar_gradients(v_s, gv);
      const SstModel probe(turb, wf, omega_floor);
      probe.compute_eddy_viscosity(mesh, gas, prim_sync, gu, gv, viscous->mu_mol(),
                                   mu_t_sync, kappa_t_sync);
    }
    std::ofstream os(wall_law_out);
    os << std::setprecision(17)
       << "cell_id,x,y,d,u,v,rho,mu_mol,mu_t,k,omega,u_tau,y_plus,u_plus,cf,mu_t_sync\n";
    if (!wall_x_utau.empty() && viscous && viscous->mu_mol().size() == nc) {
      const auto& mu_mol = viscous->mu_mol();
      const auto& mu_t = viscous->mu_t();
      for (long long c = 0; c < mesh.n_cells; ++c) {
        const auto idx = static_cast<std::size_t>(c);
        const double x = mesh.cell_centroid[3 * idx];
        auto it = std::lower_bound(
            wall_x_utau.begin(), wall_x_utau.end(), x,
            [](const std::pair<double, double>& entry, double value) {
              return entry.first < value;
            });
        if (it == wall_x_utau.end()) --it;
        if (it != wall_x_utau.begin() &&
            std::fabs((it - 1)->first - x) < std::fabs(it->first - x)) {
          --it;
        }
        const double u_tau = it->second;
        if (!(u_tau > 0.0)) continue;
        const Primitive q = gas.to_primitive(states[idx], c);
        const double d = wf.distance[idx];
        os << c << ',' << x << ',' << mesh.cell_centroid[3 * idx + 1] << ',' << d << ','
           << q.u << ',' << q.v << ',' << q.rho << ',' << mu_mol[idx] << ','
           << mu_t[idx] << ',' << turb.scalar(0)[idx] << ',' << turb.scalar(1)[idx] << ','
           << u_tau << ',' << d * u_tau * q.rho / mu_mol[idx] << ',' << q.u / u_tau << ','
           << (u_tau * u_tau * q.rho / (0.5 * ref.rho_inf * ref.U_inf * ref.U_inf)) << ','
           << mu_t_sync[idx] << '\n';
      }
    }
  } catch (const SolverError& e) {
    std::cerr << "flat_plate_main: SST壁則CSV出力に失敗しました: " << e.what() << "\n";
  }
}

void write_sa_balance_csv(const std::string& sa_balance_out, int sa_balance_steps,
                          const Mesh& mesh, const IdealGas& gas, const StateField& states,
                          const ViscousTerm* viscous, TurbField& turb,
                          const WallDistanceField& wf, ScalarTransport& transport) {
  try {
    if (viscous == nullptr) {
      throw SolverError(ErrCode::InvalidParameter, "SA 収支出力には粘性項が必要");
    }
    std::vector<Primitive> prim(static_cast<std::size_t>(mesh.n_cells));
    gas.to_primitive_batch(states, prim);
    const std::vector<double>& mu_mol = viscous->mu_mol();
    const ScalarTransportSpec balance_spec;  // 連成ループと同じ既定 spec
    for (int k = 0; k < sa_balance_steps; ++k) {
      transport.step(turb, prim, mu_mol, balance_spec);
    }
    const ScalarTransport::CellBalance bal = transport.cell_balance(turb, prim, mu_mol);
    std::ofstream os(sa_balance_out);
    os << std::setprecision(17)
       << "cell_id,x,y,d,d_over_y,u,v,rho,nu_hat,chi,omega,s_tilde,r,f_v1,f_v2,f_t2,f_w,"
          "production,ft2_source,grad_source,destruction,lambda,source_explicit,"
          "source_implicit,convection,diffusion,residual,mu_t_ratio\n";
    for (long long c = 0; c < mesh.n_cells; ++c) {
      const auto idx = static_cast<std::size_t>(c);
      const TransportSourceTerms& t = bal.terms[idx];
      const double y = mesh.cell_centroid[3 * idx + 1];
      const double d = wf.distance[idx];
      os << c << ',' << mesh.cell_centroid[3 * idx] << ',' << y << ',' << d << ','
         << d / y << ',' << prim[idx].u << ',' << prim[idx].v << ',' << prim[idx].rho
         << ',' << turb.scalar(0)[idx] << ',' << t.chi << ',' << bal.omega[idx] << ','
         << t.s_tilde << ',' << t.r << ',' << t.f_v1 << ',' << t.f_v2 << ',' << t.f_t2
         << ',' << t.f_w << ',' << t.production << ',' << t.ft2 << ',' << t.grad << ','
         << t.destruction << ',' << t.lambda << ',' << bal.source_explicit[idx] << ','
         << bal.source_implicit[idx] << ',' << bal.convection[idx] << ','
         << bal.diffusion[idx] << ',' << bal.residual[idx] << ','
         << t.chi * t.f_v1 << '\n';
    }
  } catch (const SolverError& e) {
    std::cerr << "flat_plate_main: SA収支出力に失敗しました: " << e.what() << "\n";
  }
}

}  // namespace

int main(int argc, char** argv) {
  using namespace rans;

  std::string visc_mode = "constant";
  std::string flux_mode = "roe";
  std::string recon_mode;  // 空 = メッシュ種別で自動選択（構造=upwind4 / 非構造=muscl2）
  std::string turb_mode = "laminar";
  // 平均流の時間進行部品（"lusgs" = 従来経路・"newton" = Newton-KGMRES + Line-SGS）。
  std::string mean_solver = kDefaultMeanSolver;
  // newton 選択時の LUSGS 予備進行 step 数（0 で無効・S5 Blasius 検証の既定は 200）。
  long long nk_warm = 200;
  // 入口の ν̂/ν。既定 3.0 は従来のケース定義そのまま。SA は自然遷移を予測しないため、
  // 細格子ではこの値が低すぎると「ν̂ が育たず平均流も層流のまま」の不動点に落ちる
  // （2026-11-25 実測: 96×480・Newton で χ は y+>10 の全域で入口値 3 に張り付き μ_t/μ ≤ 0.59）。
  double turb_inlet_ratio = 3.0;
  std::string out_path;
  std::string field_out;
  std::string wall_law_out;
  double cfl = 8.0;
  long long steps = 200;
  int max_outer = 20;
  int transport_steps_per_outer = 20;
  bool residual_probe = false;
  std::string sa_balance_out;
  int sa_balance_steps = 0;
  int nx = 32;
  int ny = 24;

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto next = [&](const char* flag) -> std::string {
      if (i + 1 >= argc) {
        std::cerr << "missing argument for " << flag << "\n";
        std::exit(2);
      }
      return argv[++i];
    };
    if (arg == "--viscosity") visc_mode = next("--viscosity");
    else if (arg == "--flux") flux_mode = next("--flux");
    else if (arg == "--recon") {
      recon_mode = next("--recon");
      // 空文字の明示指定は自動選択と区別して従来どおり拒否（空 = 未指定の意味を保持）。
      if (recon_mode.empty()) {
        std::cerr << "invalid --recon: (empty)\n";
        std::exit(2);
      }
    }
    else if (arg == "--mean-solver") mean_solver = next("--mean-solver");
    else if (arg == "--nk-warm") nk_warm = std::stoll(next("--nk-warm"));
    else if (arg == "--turb-inlet-ratio") turb_inlet_ratio = std::stod(next("--turb-inlet-ratio"));
    else if (arg == "--cfl") cfl = std::stod(next("--cfl"));
    else if (arg == "--steps") steps = std::stoll(next("--steps"));
    else if (arg == "--nx") nx = std::stoi(next("--nx"));
    else if (arg == "--ny") ny = std::stoi(next("--ny"));
    else if (arg == "--out") out_path = next("--out");
    else if (arg == "--field-out") field_out = next("--field-out");
    else if (arg == "--wall-law-out") wall_law_out = next("--wall-law-out");
    else if (arg == "--outer-iters") max_outer = std::stoi(next("--outer-iters"));
    else if (arg == "--transport-steps") {
      transport_steps_per_outer = std::stoi(next("--transport-steps"));
    }
    else if (arg == "--residual-probe") residual_probe = true;
    else if (arg == "--sa-balance-out") sa_balance_out = next("--sa-balance-out");
    else if (arg == "--sa-balance-steps") {
      sa_balance_steps = std::stoi(next("--sa-balance-steps"));
    }
    else if (arg == "--turb") turb_mode = next("--turb");
    else if (arg == "--help") {
      std::cout << "Usage: flat_plate_main [--viscosity constant|sutherland] "
                   "[--flux roe|rusanov|ausm|shus|slau] [--recon upwind4|muscl2|first] "
                   "(既定: メッシュ種別で自動 = 構造 upwind4 / 非構造 muscl2) "
                   "[--turb laminar|sa] [--mean-solver lusgs|newton] [--nk-warm 200] [--turb-inlet-ratio 3.0] [--cfl 8.0] [--steps 200] "
                   "[--outer-iters 20] [--transport-steps 20] [--residual-probe] "
                   "[--nx 32] [--ny 24] [--out path] [--field-out stem] "
                   "[--wall-law-out path] [--sa-balance-out path] "
                   "[--sa-balance-steps 0]\n";
      return 0;
    } else {
      std::cerr << "unknown option: " << arg << "\n";
      return 2;
    }
  }

  // 平均流の時間進行部品はここで 1 回だけ選択する（ループ内分岐ゼロ）。
  const std::vector<std::string> solver_modes = mean_solver_modes();
  if (std::find(solver_modes.begin(), solver_modes.end(), mean_solver) == solver_modes.end()) {
    std::cerr << "invalid --mean-solver: " << mean_solver << " (選択可:";
    for (const std::string& m : solver_modes) std::cerr << ' ' << m;
    std::cerr << ")\n";
    return 2;
  }

  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0;
  const double T_inf = 300.0;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const double U_inf = 39.5326;
  const double mu0 = 1.8e-5;
  const double nu_inf = mu0 / rho_inf;

  // 1. Mesh builder
  const Mesh mesh = FlatPlateGenerator(
      {.nx = nx, .ny = ny, .nz = 1, .L = 0.3048, .U = U_inf, .nu = nu_inf}).build();

  // 2〜4. 部品の構築は lambda に寄せる。EquationSystem は 1 台とは限らない
  //     （Newton 経路は予備進行用に別台を組み立てる）ため、同じ部品を何度でも
  //     同じ順序で作れるようにする。不正なモード指定は従来どおり終了コード 2。
  if (visc_mode != "constant" && visc_mode != "sutherland") {
    std::cerr << "invalid --viscosity: " << visc_mode << "\n";
    return 2;
  }
  auto make_mol_visc = [&]() -> std::unique_ptr<MolecularViscosity> {
    if (visc_mode == "sutherland") {
      return std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4);
    }
    return std::make_unique<ConstantViscosity>(mu0);
  };

  // 3. Reconstructor & Riemann flux
  // --recon 未指定はメッシュ種別で自動選択（設計 §7.3 案 A。構造格子は upwind4 既定維持）。
  // 明示指定は mesh.structured を参照しない（非構造 + upwind4 は reconstructor 側の
  // fail-fast ガードで拒否し、ここで黙って MUSCL へ切り替えない）。
  if (recon_mode.empty()) {
    recon_mode = recon_auto_name(mesh);
  }
  if (recon_mode != "upwind4" && recon_mode != "muscl2" && recon_mode != "first") {
    std::cerr << "invalid --recon: " << recon_mode << "\n";
    return 2;
  }
  auto make_recon = [&]() -> std::unique_ptr<Reconstructor> {
    if (recon_mode == "muscl2") {
      return std::make_unique<MusclReconstructor>(
          std::make_unique<VenkatakrishnanLimiter>(1.0));
    }
    if (recon_mode == "first") return std::make_unique<FirstOrderReconstructor>();
    return std::make_unique<Upwind4Reconstructor>();
  };

  if (flux_mode != "roe" && flux_mode != "rusanov" && flux_mode != "ausm" &&
      flux_mode != "shus" && flux_mode != "slau") {
    std::cerr << "invalid --flux: " << flux_mode << "\n";
    return 2;
  }
  auto make_flux = [&]() -> std::unique_ptr<InviscidFlux> {
    if (flux_mode == "rusanov") return std::make_unique<RusanovFlux>();
    if (flux_mode == "ausm") return std::make_unique<AusmFlux>();  // Liou 2006 AUSM+-up（既定係数 Kp=1/4, Ku=3/4, M_coaf=1e-2）
    if (flux_mode == "shus") return std::make_unique<ShusFlux>();  // 嶋・城之内 SHUS（立石論文 Eq.4.12-4.19・パラメータなし）
    if (flux_mode == "slau") return std::make_unique<SlauFlux>();  // Shima-Kitamura 2009 SLAU（SU2 準拠・パラメータなし）
    return std::make_unique<RoeFlux>();
  };

  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
  const FlatPlateFlowRef flow_ref{
      .nx = nx, .ny = ny, .p_inf = p_inf, .T_inf = T_inf, .rho_inf = rho_inf,
      .U_inf = U_inf, .mu0 = mu0, .nu_inf = nu_inf, .fs = fs};
  auto make_bcs = [&]() {
    BoundarySet b;
    b.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
    b.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
    b.add("farfield", std::make_unique<FarfieldBc>(fs));
    b.add("symmetry", std::make_unique<SlipWallBc>());
    b.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    return b;
  };

  // Newton 経路の予備進行。一様初期状態から直接 Newton を走らせると線探索が全 step を
  // 却下して凍結する（2026-11-25 実測: blasius_verification --warm 0 の 24×16 は残差
  // 268.457 に張り付き、LUSGS 200 step 予備進行ありなら 1.66e-4 まで下がる）。
  // 予備進行は常に LUSGS + LaminarModel（S5 Blasius 検証のレシピと同じ）。
  double warm_res = std::numeric_limits<double>::quiet_NaN();
  const auto run_warm_up = [&](StateField& st) {
    if (mean_solver != "newton" || nk_warm <= 0) return;
    EquationSystem weq(
        std::make_unique<InviscidTerm>(make_recon(), make_flux()),
        std::make_unique<ViscousTerm>(
            std::make_unique<LeastSquaresGradient>(mesh), make_mol_visc(),
            std::make_unique<LaminarModel>()),
        nullptr, make_bcs(), std::make_unique<SteadyLocalTimeTerm>(cfl));
    Solver wsolver(mesh, gas, std::move(weq), make_time_integrator("lusgs"));
    const StepReport wrep =
        wsolver.run(st, {.max_steps = nk_warm, .residual_tol = 1e-30});
    warm_res = wrep.final_residual_l2;
  };

  // 予備進行を実際に走らせたときだけ報告欄を足す（既定経路の標準出力は不変に保つ）。
  const auto warm_tag = [&]() {
    if (mean_solver != "newton" || nk_warm <= 0) return std::string();
    std::ostringstream os;
    os << " nk_warm=" << nk_warm << " nk_warm_res=" << warm_res;
    return os.str();
  };
  const auto warm_json = [&]() {
    if (mean_solver != "newton" || nk_warm <= 0) return std::string();
    std::ostringstream os;
    os << ",\"nk_warm\":" << nk_warm << ",\"nk_warm_res\":" << warm_res;
    return os.str();
  };

  // 4b. SA 経路（--turb sa）: 既定の層流経路は下の 5 以降を 1 行も変えずに通す。
  //     WallDistance はここで 1 回だけ計算し、SaModel と解場ダンプで共有する。
  //     層流経路の dump_field 内にある遅延計算はそのまま残す（順序・回数を不変に保つ）。
  if (turb_mode == "sa") {
    WallDistance wd({.wall_patch_names = {"plate"}, .n_candidate_faces = 4});
    const WallDistanceField& wf = wd.compute(mesh);

    TurbBcSet turb_bcs;
    turb_bcs.add("plate", std::make_unique<TurbWallZeroBc>());
    turb_bcs.add("inflow", std::make_unique<TurbInletRatioBc>(turb_inlet_ratio));
    turb_bcs.add("farfield", std::make_unique<TurbPreserveBc>());
    turb_bcs.add("outflow", std::make_unique<TurbPreserveBc>());
    // "symmetry" は未登録（既定の preserve）。

    TurbField turb;
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 1);
    // 初期場と入口境界は同じ比に保つ（違うと初期過渡が入口条件と矛盾する）。
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), turb_inlet_ratio * nu_inf);

    EquationSystem eq(
        std::make_unique<InviscidTerm>(make_recon(), make_flux()),
        std::make_unique<ViscousTerm>(
            std::make_unique<LeastSquaresGradient>(mesh), make_mol_visc(),
            std::make_unique<SaModel>(turb, wf)),
        nullptr,
        make_bcs(),
        std::make_unique<SteadyLocalTimeTerm>(cfl));
    Solver sa_solver(mesh, gas, std::move(eq), make_time_integrator(mean_solver));

    ScalarTransport transport(mesh, gas, wf);
    const SaModel source(turb, wf);
    transport.set_source(&source);
    transport.set_bc(&turb_bcs);
    CoupledSolver coupled(sa_solver, transport);

    StateField states = make_uniform_field(
        mesh.n_cells,
        gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
    run_warm_up(states);

    // 書式は層流経路の dump_field と同一（ν̂ 列は追加しない）。
    const auto sa_dump = [&](const FieldDumpRun& run) {
      write_flat_plate_field_dump(field_out, flow_ref, mesh, gas, states, sa_solver, &wf, run);
    };

    CoupledReport creport;
    try {
      creport = coupled.run(
          states, turb, {.max_steps = steps, .residual_tol = 1e-8},
          OuterControl{.max_outer = max_outer, .transport_rel_tol = 1e-3,
                       .transport_steps_per_outer = transport_steps_per_outer,
                       .residual_probe = residual_probe});
    } catch (const SolverError& e) {
      if (field_out.empty()) throw;
      std::cerr << "flat_plate_main: " << e.what() << "\n";
      sa_dump({.steps = -1,
               .initial_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
               .final_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
               .converged = false, .aborted = true, .abort_detail = e.what()});
      return 3;
    }

    const double final_transport =
        creport.transport_l2.empty() ? std::numeric_limits<double>::quiet_NaN()
                                     : creport.transport_l2.back();
    // 5 章のスモーク実測用診断。ν̂ のクリップ発動数は ScalarTransport が
    // 非分岐で数えたものをそのまま読む（解・収束判定には使わない）。
    const ViscousTerm* viscous = sa_solver.equation().viscous();
    double mu_t_min = std::numeric_limits<double>::quiet_NaN();
    double mu_t_max = std::numeric_limits<double>::quiet_NaN();
    double mu_t_ratio_max = std::numeric_limits<double>::quiet_NaN();
    if (viscous && !viscous->mu_t().empty()) {
      const auto mu_bounds =
          std::minmax_element(viscous->mu_t().begin(), viscous->mu_t().end());
      mu_t_min = *mu_bounds.first;
      mu_t_max = *mu_bounds.second;
      // μ_t は Pa·s の次元付き値。これを比と誤読すると「μ_t/μ ≤ 1e-3」のような
      // 誤った報告になる（2026-11-24 の記録で実際に起きた）。無次元比も併記する。
      const auto& mu_mol_arr = viscous->mu_mol();
      const auto& mu_t_arr = viscous->mu_t();
      double ratio_max = 0.0;
      for (std::size_t c = 0; c < mu_t_arr.size() && c < mu_mol_arr.size(); ++c) {
        if (mu_mol_arr[c] > 0.0) {
          ratio_max = std::max(ratio_max, mu_t_arr[c] / mu_mol_arr[c]);
        }
      }
      mu_t_ratio_max = ratio_max;
    }
    std::cout << std::setprecision(8)
              << "flat_plate_main: nx=" << nx << " ny=" << ny
              << " turb=sa mean_solver=" << mean_solver
              << warm_tag() << " outer_iterations=" << creport.outer_iterations
              << " transport_l2=" << final_transport
              << " converged=" << (creport.converged ? "true" : "false")
              << " mean_steps=" << creport.mean_flow.steps
              << " mean_final_res=" << creport.mean_flow.final_residual_l2
              << " clip_last=" << transport.clip_cells_last_step()
              << " clip_total=" << transport.clip_cells_total()
              << " clip_steps=" << transport.clip_steps()
              << " mu_t_min=" << mu_t_min << " mu_t_max=" << mu_t_max
              << " mu_t_ratio_max=" << mu_t_ratio_max << "\n";

    if (!out_path.empty()) {
      std::ofstream os(out_path);
      os << std::setprecision(17)
         << "{\"nx\":" << nx << ",\"ny\":" << ny
         << ",\"viscosity\":\"" << visc_mode << "\""
         << ",\"flux\":\"" << flux_mode << "\""
         << ",\"recon\":\"" << recon_mode << "\""
         << ",\"mean_solver\":\"" << mean_solver << "\""
         << warm_json()
         << ",\"cfl\":" << cfl
         << ",\"transport_steps_per_outer\":" << transport_steps_per_outer
         << ",\"turb\":\"sa\""
         << ",\"steps\":" << creport.mean_flow.steps
         << ",\"outer_iterations\":" << creport.outer_iterations
         << ",\"transport_l2\":" << final_transport
         << ",\"converged\":" << (creport.converged ? "true" : "false")
         << ",\"mean_initial_res\":" << creport.mean_flow.initial_residual_l2
         << ",\"mean_final_res\":" << creport.mean_flow.final_residual_l2
         << ",\"mu_t_ratio_max\":" << mu_t_ratio_max
         << ",\"transport_l2_history\":[";
      for (std::size_t k = 0; k < creport.transport_l2.size(); ++k) {
        if (k != 0) os << ',';
        os << creport.transport_l2[k];
      }
      os << "]";
      // --residual-probe 時のみ。各外側反復の平均流生残差 ||R||_2 を
      // [平均流更新前, 更新後・輸送更新前, 輸送更新後] の順で並べる。
      if (!creport.residual_probes.empty()) {
        os << ",\"residual_probes\":[";
        for (std::size_t k = 0; k < creport.residual_probes.size(); ++k) {
          const OuterResidualProbe& p = creport.residual_probes[k];
          if (k != 0) os << ',';
          os << "{\"iter\":" << p.iteration << ",\"before_mean\":" << p.before_mean
             << ",\"after_mean\":" << p.after_mean
             << ",\"after_transport\":" << p.after_transport << "}";
        }
        os << "]";
      }
      os << "}\n";
    }

    // 壁則用の独立 CSV（--field-out の列・書式は一切変更しない）。
    if (!wall_law_out.empty()) {
      write_wall_law_csv(wall_law_out, flow_ref, mesh, gas, states, viscous, turb, wf);
    }

    // SA 離散収支の項別ダンプ（外部照合 2026-11-25 §6）。
    if (!sa_balance_out.empty()) {
      write_sa_balance_csv(sa_balance_out, sa_balance_steps, mesh, gas, states,
                           sa_solver.equation().viscous(), turb, wf, transport);
    }

    sa_dump({.steps = creport.mean_flow.steps,
             .initial_residual_l2 = creport.mean_flow.initial_residual_l2,
             .final_residual_l2 = creport.mean_flow.final_residual_l2,
             .converged = creport.converged, .aborted = creport.mean_flow.aborted,
             .abort_detail = creport.mean_flow.abort_detail});
    return creport.mean_flow.aborted ? 1 : 0;
  }
  if (turb_mode == "sst") {
    WallDistance wd({.wall_patch_names = {"plate"}, .n_candidate_faces = 4});
    const WallDistanceField& wf = wd.compute(mesh);

    // TMR (temp1sst.tex Eq.(23)-(24)) と SA 入口 ν̂/ν との対応:
    // ω_∞ = 5 U_∞ / L、μ_{t,∞}/μ_∞ = χ_∞ f_{v1}(χ_∞) より k_∞ = (μ_{t,∞}/μ_∞) ν_∞ ω_∞。
    const double omega_inf = 5.0 * U_inf / 0.3048;
    const double mut_ratio_inf = turb_inlet_ratio * SaModel::f_v1(turb_inlet_ratio);
    const double k_inf = mut_ratio_inf * nu_inf * omega_inf;

    TurbBcSet bc_k, bc_w;
    bc_k.add("plate", std::make_unique<TurbWallZeroBc>());
    bc_k.add("inflow", std::make_unique<TurbInletFixedBc>(k_inf));
    bc_k.add("farfield", std::make_unique<TurbPreserveBc>());
    bc_k.add("outflow", std::make_unique<TurbPreserveBc>());

    bc_w.add("plate", std::make_unique<TurbWallOmegaBc>(SstModel::kBeta1));
    bc_w.add("inflow", std::make_unique<TurbInletFixedBc>(omega_inf));
    bc_w.add("farfield", std::make_unique<TurbPreserveBc>());
    bc_w.add("outflow", std::make_unique<TurbPreserveBc>());

    TurbField turb;
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 2);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), k_inf);
    std::fill(turb.scalar(1).begin(), turb.scalar(1).end(), omega_inf);

    const double omega_floor = std::max(SstModel::kMinOmega, 0.01 * omega_inf);
    EquationSystem eq(
        std::make_unique<InviscidTerm>(make_recon(), make_flux()),
        std::make_unique<ViscousTerm>(
            std::make_unique<LeastSquaresGradient>(mesh), make_mol_visc(),
            std::make_unique<SstModel>(turb, wf, omega_floor)),
        nullptr, make_bcs(), std::make_unique<SteadyLocalTimeTerm>(cfl));
    Solver sst_solver(mesh, gas, std::move(eq), make_time_integrator(mean_solver));

    ScalarTransport transport(mesh, gas, wf);
    const SstModel source(turb, wf, omega_floor);
    transport.set_multi_source(&source);
    transport.set_bc(0, &bc_k);
    transport.set_bc(1, &bc_w);
    CoupledSolver coupled(sst_solver, transport);

    StateField states = make_uniform_field(
        mesh.n_cells,
        gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
    run_warm_up(states);

    OuterControl sst_outer;
    sst_outer.max_outer = max_outer;
    sst_outer.transport_rel_tol = 1e-3;
    sst_outer.transport_steps_per_outer = transport_steps_per_outer;
    sst_outer.residual_probe = residual_probe;
    sst_outer.transport_spec.cfl = 50.0;
    sst_outer.transport_spec.line_implicit = true;
    sst_outer.transport_spec.line_implicit_sweeps = 2;
    const CoupledReport creport =
        coupled.run(states, turb, {.max_steps = steps, .residual_tol = 1e-8}, sst_outer);
    const double final_transport =
        creport.transport_l2.empty() ? std::numeric_limits<double>::quiet_NaN()
                                     : creport.transport_l2.back();
    const ViscousTerm* viscous = sst_solver.equation().viscous();
    double mu_t_ratio_max = 0.0;
    if (viscous && !viscous->mu_t().empty()) {
      for (std::size_t c = 0; c < viscous->mu_t().size(); ++c) {
        if (viscous->mu_mol()[c] > 0.0) {
          mu_t_ratio_max = std::max(mu_t_ratio_max, viscous->mu_t()[c] / viscous->mu_mol()[c]);
        }
      }
    }
    const auto k_mm = std::minmax_element(turb.scalar(0).begin(), turb.scalar(0).end());
    const auto w_mm = std::minmax_element(turb.scalar(1).begin(), turb.scalar(1).end());
    std::cout << std::setprecision(8)
              << "flat_plate_main: nx=" << nx << " ny=" << ny
              << " turb=sst mean_solver=" << mean_solver
              << warm_tag() << " outer_iterations=" << creport.outer_iterations
              << " transport_l2=" << final_transport
              << " converged=" << (creport.converged ? "true" : "false")
              << " mean_steps=" << creport.mean_flow.steps
              << " mean_final_res=" << creport.mean_flow.final_residual_l2
              << " clip_total=" << transport.clip_cells_total()
              << " mu_t_ratio_max=" << mu_t_ratio_max
              << " k=[" << *k_mm.first << "," << *k_mm.second << "]"
              << " w=[" << *w_mm.first << "," << *w_mm.second << "]\n";
    if (!out_path.empty()) {
      std::ofstream os(out_path);
      os << std::setprecision(17)
         << "{\"nx\":" << nx << ",\"ny\":" << ny
         << ",\"viscosity\":\"" << visc_mode << "\""
         << ",\"flux\":\"" << flux_mode << "\""
         << ",\"recon\":\"" << recon_mode << "\""
         << ",\"mean_solver\":\"" << mean_solver << "\""
         << warm_json()
         << ",\"cfl\":" << cfl
         << ",\"transport_steps_per_outer\":" << transport_steps_per_outer
         << ",\"turb\":\"sst\""
         << ",\"steps\":" << creport.mean_flow.steps
         << ",\"outer_iterations\":" << creport.outer_iterations
         << ",\"transport_l2\":" << final_transport
         << ",\"converged\":" << (creport.converged ? "true" : "false")
         << ",\"mean_initial_res\":" << creport.mean_flow.initial_residual_l2
         << ",\"mean_final_res\":" << creport.mean_flow.final_residual_l2
         << ",\"mu_t_ratio_max\":" << mu_t_ratio_max
         << ",\"clip_total\":" << transport.clip_cells_total()
         << ",\"transport_l2_history\":[";
      for (std::size_t k = 0; k < creport.transport_l2.size(); ++k) {
        if (k != 0) os << ',';
        os << creport.transport_l2[k];
      }
      os << "]}\n";
    }
    if (!wall_law_out.empty()) {
      write_sst_wall_law_csv(wall_law_out, flow_ref, mesh, gas, states, viscous, turb, wf,
                             omega_floor);
    }
    return creport.mean_flow.aborted ? 1 : 0;
  }
  if (turb_mode != "laminar") {
    std::cerr << "invalid --turb: " << turb_mode << "\n";
    return 2;
  }

  // 5. Equation system & LU-SGS integrator
  EquationSystem eq(
      std::make_unique<InviscidTerm>(make_recon(), make_flux()),
      std::make_unique<ViscousTerm>(
          std::make_unique<LeastSquaresGradient>(mesh),
          make_mol_visc(),
          std::make_unique<LaminarModel>()),
      nullptr,
      make_bcs(),
      std::make_unique<SteadyLocalTimeTerm>(cfl));

  Solver solver(mesh, gas, std::move(eq), make_time_integrator(mean_solver));

  StateField states = make_uniform_field(
      mesh.n_cells,
      gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
  run_warm_up(states);

  const auto dump_field = [&](const FieldDumpRun& run) {
    write_flat_plate_field_dump(field_out, flow_ref, mesh, gas, states, solver, nullptr, run);
  };

  StepReport report;
  try {
    report = solver.run(states, {.max_steps = steps, .residual_tol = 1e-8});
  } catch (const SolverError& e) {
    if (field_out.empty()) throw;
    std::cerr << "flat_plate_main: " << e.what() << "\n";
    // run() の内部報告は返らないため、反復数は -1、未取得の残差はメタで null。
    dump_field({.steps = -1,
                .initial_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
                .final_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
                .converged = false, .aborted = true, .abort_detail = e.what()});
    return 3;
  }

  std::cout << std::setprecision(8)
            << "flat_plate_main: nx=" << nx << " ny=" << ny
            << " viscosity=" << visc_mode << " flux=" << flux_mode
            << " recon=" << recon_mode << " mean_solver=" << mean_solver
            << warm_tag() << " steps=" << report.steps
            << " local_time=" << (report.local_time ? "true" : "false")
            << " init_res=" << report.initial_residual_l2
            << " final_res=" << report.final_residual_l2
            << " converged=" << (report.converged ? "true" : "false")
            << " aborted=" << (report.aborted ? "true" : "false") << "\n";

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << std::setprecision(17)
       << "{\"nx\":" << nx << ",\"ny\":" << ny
       << ",\"viscosity\":\"" << visc_mode << "\""
       << ",\"flux\":\"" << flux_mode << "\""
       << ",\"recon\":\"" << recon_mode << "\""
       << ",\"mean_solver\":\"" << mean_solver << "\""
       << warm_json()
       << ",\"steps\":" << report.steps
       << ",\"local_time\":" << (report.local_time ? "true" : "false")
       << ",\"initial_residual_l2\":" << report.initial_residual_l2
       << ",\"final_residual_l2\":" << report.final_residual_l2
       << ",\"converged\":" << (report.converged ? "true" : "false")
       << ",\"aborted\":" << (report.aborted ? "true" : "false")
       << "}\n";
  }

  dump_field({.steps = report.steps,
              .initial_residual_l2 = report.initial_residual_l2,
              .final_residual_l2 = report.final_residual_l2,
              .converged = report.converged, .aborted = report.aborted,
              .abort_detail = report.abort_detail});
  return report.aborted ? 1 : 0;
}
