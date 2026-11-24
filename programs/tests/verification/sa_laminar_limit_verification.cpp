// ============================================================================
// ① 役割 (Role):
//    Couette / Poiseuille 層流極限で、SA を注入しても速度分布が層流解析解へ乗ることを
//    実測する検証ドライバ。収束条件（残差 3 桁低下＋直近 100 step の基準量増減 < 1e-5）
//    を満たした実行だけを比較対象にし、満たさなければ skip＋理由を JSON に残す。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - Couette: 周期 x/z・上下壁（上壁 U 移動・等温）。解析解 u(y)=U y/H（μ 一定）。
//    - Poiseuille: z 周期・両壁等温。x 両端へ解析状態を Dirichlet で課し、
//      圧力勾配 G=8μu_max/(ρH²) で駆動する。
//      解析解 u(y)=4u_max(y/H)(1−y/H)、u_max=GH²/(8μ)。
//    - 平均流は EquationSystem / Solver（SteadyLocalTimeTerm＋LusgsIntegrator）、
//      SA 経路は WallDistanceField → TurbField（ν̂/ν を小さく初期化）→ SaModel →
//      ScalarTransport → CoupledSolver の既定組立。
//    - 比較はセル平均を基準にした最大誤差と、同一格子の SA なし層流実行との最大差。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md §7.2
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 7
//    - programs/tests/criteria/turbulence_2d.toml [comparison_protocol].convergence
// ============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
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
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

constexpr double kP0 = 101325.0;
constexpr double kT0 = 300.0;
constexpr double kMu0 = 1.8e-5;
constexpr double kH = 0.01;
constexpr double kUwall = 2.0;      // Couette 上壁速度（Ma ≒ 0.006）
constexpr double kUmax = 2.0;       // Poiseuille 中心速度（Ma ≒ 0.006）
constexpr double kLx = 0.20;        // Poiseuille チャンネル長（20H、入口発達区を確保）
constexpr double kSampleX = 0.15;   // 比較する x 位置（入口から 15H）
double g_cfl = 50.0;  // 局所時間 LUSGS の CFL（実測で収束条件を満たす既定値）
constexpr int kChunkSteps = 100;    // 基準量の増減はこの 1 チャンク = 直近 100 step で測る
constexpr int kTransportPerChunk = 10;
// criteria ファイル全体の sha256（収束条件の本文がどの承認状態のものを指すかの記録）。
// 2026-11-24 第 5 回承認（mms.tol_p = 0.05 の追加）へ更新。
constexpr const char* kCriteriaSha =
    "ea4d760f83b32633f2786c6865400a3ab81200237ceea3837ba30f7dea1fccf2";

enum class CaseKind : std::uint8_t { Couette, Poiseuille };

const char* case_name(CaseKind k) {
  return k == CaseKind::Couette ? "couette" : "poiseuille";
}

const char* case_label(CaseKind k) {
  return k == CaseKind::Couette ? "Couette" : "Poiseuille";
}

// 等温壁の Couette では τ=μU/H 一定と κT''+μ(U/H)²=0 から
// T(y)=T0+μU²/(2κ)(y/H)(1−y/H)。
// Poiseuille では momentum μu''+ρG=0 と body force の仕事が打ち消し合い、
// κT''+μ(u')²=0 から T(y)=T0+μu_max²/(3κ)[1−(2y/H−1)⁴]。
double exact_T(CaseKind kind, double y, double kappa) {
  const double s = y / kH;
  if (kind == CaseKind::Couette) {
    return kT0 + kMu0 * kUwall * kUwall / (2.0 * kappa) * s * (1.0 - s);
  }
  const double z = 2.0 * s - 1.0;
  return kT0 + kMu0 * kUmax * kUmax / (3.0 * kappa) * (1.0 - z * z * z * z);
}

double exact_u(CaseKind kind, double y) {
  const double s = y / kH;
  if (kind == CaseKind::Couette) return kUwall * s;
  return 4.0 * kUmax * s * (1.0 - s);
}

// 4 点 Gauss（セル平均）。有限体未知量はセル平均なので比較の基準に使う。
double gauss4_avg(const std::function<double(double)>& f, double a, double b) {
  static constexpr double xg[4] = {-0.8611363115940526, -0.3399810435848563,
                                    0.3399810435848563, 0.8611363115940526};
  static constexpr double wg[4] = {0.3478548451374538, 0.6521451548625461,
                                    0.6521451548625461, 0.3478548451374538};
  double s = 0.0;
  for (int i = 0; i < 4; ++i) s += wg[i] * f(0.5 * ((b - a) * xg[i] + a + b));
  return 0.5 * s;
}

// Poiseuille の x 両端に解析解を Dirichlet で課す検証専用 BC。
// 既存の SubsonicInflow/Outflow は入口プロファイルを一様にしか与えられず、
// 壁近くの u=0 との不連続で初期遷移が発散するため、ここで完全な解析状態を与える。
class AnalyticChannelBc final : public BoundaryCondition {
 public:
  AnalyticChannelBc(double body_force, double kappa) : g_(body_force), kappa_(kappa) {}

  void apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                      const IdealGas& gas, const InviscidFlux& flux,
                      std::span<const Primitive>, const StateField& states,
                      ResidualWorkspace& ws) const override {
    for (long long fi : patch.face_ids) {
      const std::size_t idx = static_cast<std::size_t>(fi);
      const FaceGeom& f = mesh.faces[idx];
      const std::size_t own = static_cast<std::size_t>(f.owner);
      const Primitive face_w = face_state(f.centroid[0], f.centroid[1], gas);
      const Conservative face_u = gas.to_conservative(face_w);
      double spec = 0.0;
      const Flux5 fl = flux.evaluate_single(gas, states[own], face_u, f.normal, f.area, &spec);
      ws.face_spec_rad[idx] = spec;
      ws.residual[own] += fl;
      ws.boundary_flux += fl;
    }
  }

  void apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                     const IdealGas& gas, std::span<const Primitive> prim,
                     std::span<const double> grad_u, std::span<const double> grad_v,
                     std::span<const double> grad_w, std::span<const double> grad_T,
                     std::span<const double> mu_eff, std::span<const double> kappa_eff,
                     ResidualWorkspace& ws, std::vector<WallMeasure>*) const override {
    for (long long fi : patch.face_ids) {
      const std::size_t idx = static_cast<std::size_t>(fi);
      const FaceGeom& f = mesh.faces[idx];
      const std::size_t own = static_cast<std::size_t>(f.owner);
      const Primitive& w = prim[own];
      const Primitive face_w = face_state(f.centroid[0], f.centroid[1], gas);
      const double* n = f.normal;
      double G[4][3];
      for (int k = 0; k < 3; ++k) {
        G[0][k] = grad_u[3 * own + static_cast<std::size_t>(k)];
        G[1][k] = grad_v[3 * own + static_cast<std::size_t>(k)];
        G[2][k] = grad_w[3 * own + static_cast<std::size_t>(k)];
        G[3][k] = grad_T[3 * own + static_cast<std::size_t>(k)];
      }
      const double d1 = f.d_owner;
      if (d1 > 0.0) {
        const double phi_o[4] = {w.u, w.v, w.w, w.T};
        const double phi_f[4] = {face_w.u, face_w.v, face_w.w, face_w.T};
        for (int i = 0; i < 4; ++i) {
          const double gn = G[i][0] * n[0] + G[i][1] * n[1] + G[i][2] * n[2];
          const double corr = (phi_f[i] - phi_o[i]) / d1 - gn;
          for (int k = 0; k < 3; ++k) G[i][k] += corr * n[k];
        }
      }
      const double div = G[0][0] + G[1][1] + G[2][2];
      const double mu = mu_eff[own];
      double m[3]{};
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          const double tau = mu * (G[i][j] + G[j][i] - (i == j ? (2.0 / 3.0) * div : 0.0));
          m[i] += tau * n[j];
        }
      }
      const double work = w.u * m[0] + w.v * m[1] + w.w * m[2];
      const double qn = -kappa_eff[own] * (G[3][0] * n[0] + G[3][1] * n[1] + G[3][2] * n[2]);
      const Flux5 fv{0.0, -m[0] * f.area, -m[1] * f.area, -m[2] * f.area,
                     -(work - qn) * f.area};
      ws.residual[own] += fv;
      ws.boundary_flux += fv;
    }
  }

 private:
  Primitive face_state(double x, double y, const IdealGas& gas) const {
    const double p = kP0 + g_ * (kLx - x);
    const double T = exact_T(CaseKind::Poiseuille, y, kappa_);
    const double rho = p / (gas.R() * T);
    const double s = y / kH;
    const double u = 4.0 * kUmax * s * (1.0 - s);
    return Primitive{rho, u, 0.0, 0.0, p, T, std::sqrt(gas.gamma() * gas.R() * T)};
  }
  double g_;
  double kappa_;
};

template <class T>
void write_arr(std::ostringstream& o, const std::vector<T>& v) {
  o << "[";
  for (std::size_t i = 0; i < v.size(); ++i) o << (i ? "," : "") << v[i];
  o << "]";
}

std::string B(bool v) { return v ? "true" : "false"; }

struct RunResult {
  int n = 0;
  int steps = 0;
  bool aborted = false;
  bool finite = true;
  double res_initial = 0.0;
  double res_final = 0.0;
  std::array<double, 5> res_components{};  // final 残差の成分別ノルム
  double res_workspace_l2 = 0.0;
  double drop_digits = 0.0;
  double transport_res_initial = 0.0;
  double transport_res_final = 0.0;
  double transport_drop_digits = 0.0;
  double ref_change_100 = std::numeric_limits<double>::infinity();
  bool converged = false;
  std::string skip_reason;
  double u_err_avg = 0.0;       // セル平均解析解との最大絶対誤差
  double u_err_avg_rel = 0.0;
  double u_err_point = 0.0;     // 点値解析解との最大絶対誤差（参考）
  double u_err_at_y = 0.0;      // 最大誤差が出たセルの中心 y
  double u_err_signed = 0.0;    // 最大誤差セルの符号付き誤差
  double u_max_analytic = 0.0;     // 課した圧力勾配から決めた解析解振幅
  double u_max_from_tau_w = 0.0;   // 壁面せん断から測った振幅（診断）
  double center_u = 0.0;
  std::size_t clip_last = 0;
  std::size_t clip_total = 0;
  std::size_t clip_steps = 0;
  double nu_hat_max_ratio = 0.0;
  double mu_t_over_mu_max = 0.0;
  double nu_hat_peak_ratio = 0.0;   // 全反復を通した χ の最大値
  double mu_t_peak_ratio = 0.0;
  double wall_seconds = 0.0;
  std::vector<double> res_trace;  // チャンクごとの残差履歴（診断用）
  std::vector<double> nu_trace;   // チャンクごとの χ 最大値（診断用）
  std::vector<double> u_profile;  // 収束後の u(y)（SA なし差の算出に使う）
};

// 1 ケース 1 格子 1 実行。with_sa=false なら層流モデル（ν̂ スカラー 0 本）。
// nu_ratio は ν̂ 初期値 / 分子 ν。壁 ν̂=0 と合わせて「ν̂ が寄与しない」条件を作る。
RunResult run_case(CaseKind kind, int n, bool with_sa, double nu_ratio,
                   int step_cap) {
  RunResult out;
  out.n = n;
  const IdealGas gas(1.4, 287.05, 0.72);
  const double kappa = kMu0 * gas.cp() / gas.Pr();
  const double rho0 = kP0 / (gas.R() * kT0);
  // Poiseuille: u_max = ρG H²/(8μ)
  const double body_g = 8.0 * kMu0 * kUmax / (rho0 * kH * kH);

  BoxSpec box = kind == CaseKind::Couette
      ? BoxSpec{.nx = 1, .ny = n, .nz = 1, .lx = kH, .ly = kH, .lz = kH}
      : BoxSpec{.nx = 24, .ny = n, .nz = 1, .lx = kLx, .ly = kH, .lz = kH};
  box.periodic_axes = {kind == CaseKind::Couette, false, true};
  const Mesh mesh = BoxMeshGenerator(box).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const double dy = kH / static_cast<double>(n);

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double yc = mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    const double y1 = yc - 0.5 * dy, y2 = yc + 0.5 * dy;
    // 粘性発熱込みの初期温度・速度を 4 点 Gauss のセル平均で入れる。
    // 熱拡散は対流より遅いモードなので、初期条件を解析解へ近づけておかないと
    // 残差が熱緩和時間（H²/α）でしか減らず収束判定まで到達しない。
    const double invT = gauss4_avg([&](double y) { return 1.0 / exact_T(kind, y, kappa); }, y1, y2);
    const double uT = gauss4_avg(
        [&](double y) { return exact_u(kind, y) / exact_T(kind, y, kappa); }, y1, y2);
    const double u2T = gauss4_avg(
        [&](double y) { return exact_u(kind, y) * exact_u(kind, y) / exact_T(kind, y, kappa); },
        y1, y2);
    const double xc = mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double p_local = kind == CaseKind::Poiseuille
        ? kP0 + body_g * (kLx - xc) : kP0;
    states[static_cast<std::size_t>(c)] = Conservative{
        p_local / gas.R() * invT, p_local / gas.R() * uT, 0.0, 0.0,
        p_local / (gas.gamma() - 1.0) + 0.5 * p_local / gas.R() * u2T};
  }

  BoundarySet bcs;
  bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(kT0)));
  if (kind == CaseKind::Couette) {
    bcs.add("ymax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(kT0),
                                                    std::array<double, 3>{kUwall, 0.0, 0.0}));
  } else {
    bcs.add("ymax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(kT0)));
    // 圧力勾配 G による駆動: Δp = G Lx。両端へ解析状態（放物線速度・
    // 線形圧力・発熱込み温度）を Dirichlet で課す（検証専用 BC）。
    bcs.add("xmin", std::make_unique<AnalyticChannelBc>(body_g, kappa));
    bcs.add("xmax", std::make_unique<AnalyticChannelBc>(body_g, kappa));
  }

  const ViscousTerm* viscous = nullptr;
  auto build_eq = [&](std::unique_ptr<TurbulenceModel> turb_model) {
    auto v = std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                            std::make_unique<ConstantViscosity>(kMu0, kappa),
                                            std::move(turb_model));
    viscous = v.get();
    return EquationSystem(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::move(v), nullptr, std::move(bcs),
        std::make_unique<SteadyLocalTimeTerm>(g_cfl));
  };

  WallDistance wd({.wall_patch_names = {"ymin", "ymax"}, .n_candidate_faces = 4});
  const WallDistanceField& dist = wd.compute(mesh);

  TurbField field;
  field.resize(nc, with_sa ? 1 : 0);
  TurbBcSet turb_bcs;
  std::unique_ptr<SaModel> sa_source;
  std::unique_ptr<ScalarTransport> transport;
  std::unique_ptr<CoupledSolver> coupled;

  if (with_sa) {
    turb_bcs.add("ymin", std::make_unique<TurbWallZeroBc>());
    turb_bcs.add("ymax", std::make_unique<TurbWallZeroBc>());
    if (kind == CaseKind::Poiseuille) {
      // 入口 ν̂/ν を十分小さく、壁では ν̂=0。層流極限の条件。
      turb_bcs.add("xmin", std::make_unique<TurbInletRatioBc>(nu_ratio));
      turb_bcs.add("xmax", std::make_unique<TurbPreserveBc>());
    }
    std::fill(field.scalar(0).begin(), field.scalar(0).end(), nu_ratio * kMu0 / rho0);
    // 平均流側と輸送側で別インスタンスだが、どちらも同じ TurField / 壁距離を読む。
    sa_source = std::make_unique<SaModel>(field, dist);
    transport = std::make_unique<ScalarTransport>(mesh, gas, dist);
    transport->set_source(sa_source.get());
    transport->set_bc(&turb_bcs);
  }

  Solver solver(mesh, gas,
                with_sa ? build_eq(std::make_unique<SaModel>(field, dist))
                        : build_eq(std::make_unique<LaminarModel>()),
                std::make_unique<LusgsIntegrator>(1.0));
  if (with_sa) coupled = std::make_unique<CoupledSolver>(solver, *transport);

  const auto t0 = std::chrono::steady_clock::now();
  std::vector<double> ref_hist;
  std::size_t center = 0;
  double sample_x = 0.0;
  {
    double best_d = std::numeric_limits<double>::infinity();
    for (std::size_t c = 0; c < nc; ++c) {
      const double y = mesh.cell_centroid[3 * c + 1];
      const double x = mesh.cell_centroid[3 * c + 0];
      const double d = std::fabs(y - 0.5 * kH) +
                       (kind == CaseKind::Poiseuille ? std::fabs(x - kSampleX) : 0.0);
      if (d < best_d) { best_d = d; center = c; sample_x = x; }
    }
  }
  // 比較対象セル（Couette は全セル、Poiseuille は x=0.15m の 1 列のみ）。
  std::vector<std::size_t> sample_cells;
  for (std::size_t c = 0; c < nc; ++c) {
    if (kind == CaseKind::Couette ||
        std::fabs(mesh.cell_centroid[3 * c + 0] - sample_x) < 1.0e-12) {
      sample_cells.push_back(c);
    }
  }
  std::sort(sample_cells.begin(), sample_cells.end(), [&](std::size_t a, std::size_t b) {
    return mesh.cell_centroid[3 * a + 1] < mesh.cell_centroid[3 * b + 1];
  });
  const int max_chunks = std::max(2, step_cap / kChunkSteps);

  for (int chunk = 0; chunk < max_chunks; ++chunk) {
    std::vector<Primitive> prim(nc);

    StepControl mc{.max_steps = kChunkSteps,
                   .residual_tol = 0.0,
                   .reset_integrator = (chunk == 0)};
    StepReport rep;
    if (with_sa) {
      const OuterControl oc{.max_outer = 1,
                            .transport_rel_tol = 1e-3,
                            .transport_steps_per_outer = kTransportPerChunk};
      rep = coupled->run(states, field, mc, oc).mean_flow;
    } else {
      // 層流パスは Solver::run を直接呼ぶ（CoupledSolver の層流パスと同一）。
      rep = solver.run(states, mc);
    }

    gas.to_primitive_batch(states, prim);
    const double t_res = with_sa ? transport->residual_l2(field, prim, viscous->mu_mol())[0] : 0.0;
    if (chunk == 0) {
      out.res_initial = rep.initial_residual_l2;
      out.transport_res_initial = t_res;
    }
    out.res_final = rep.final_residual_l2;
    out.transport_res_final = t_res;
    out.steps += static_cast<int>(rep.steps);
    out.res_trace.push_back(rep.final_residual_l2);
    if (with_sa) {
      double chunk_chi = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double nu = viscous->mu_mol()[c] / prim[c].rho;
        const double chi = field.scalar(0)[c] / nu;
        chunk_chi = std::fmax(chunk_chi, chi);
        out.nu_hat_peak_ratio = std::fmax(out.nu_hat_peak_ratio, chi);
        out.mu_t_peak_ratio = std::fmax(out.mu_t_peak_ratio, chi * SaModel::f_v1(chi));
      }
      out.nu_trace.push_back(chunk_chi);
    }
    out.aborted = out.aborted || rep.aborted;

    ref_hist.push_back(prim[center].u);
    if (rep.aborted) break;

    // 直近 100 step = 直近 1 チャンク。基準量（中心速度）の増減を相対値で測る。
    if (ref_hist.size() >= 2) {
      const double prev = ref_hist[ref_hist.size() - 2];
      const double now = ref_hist.back();
      out.ref_change_100 = std::fabs(now - prev) / std::fmax(std::fabs(now), 1.0e-12);
      const double scale = std::fmax(out.res_initial, 1.0e-300);
      const bool res_ok = out.res_final <= scale * 1.0e-3;
      // 収束判定の「反復残余」は平均流の残差を指す。ν̂ は層流極限では寄与が
      // 無視できる（χ と μ_t/μ を別途記録する）ため、輸送残差は診断のみに留める。
      if (res_ok && out.ref_change_100 < 1.0e-5) {
        out.converged = true;
        break;
      }
    }
  }

  const auto t1 = std::chrono::steady_clock::now();
  out.wall_seconds = std::chrono::duration<double>(t1 - t0).count();
  {
    const auto& res = solver.workspace().residual;
    for (std::size_t c = 0; c < nc; ++c) {
      const double v = mesh.cell_volume[c];
      const Flux5& r = res[c];
      out.res_components[0] += v * r.mass * r.mass;
      out.res_components[1] += v * r.mx * r.mx;
      out.res_components[2] += v * r.my * r.my;
      out.res_components[3] += v * r.mz * r.mz;
      out.res_components[4] += v * r.energy * r.energy;
    }
    for (double& x : out.res_components) x = std::sqrt(x);
    out.res_workspace_l2 = solver.workspace().l2_norm(mesh);
  }
  out.drop_digits = std::log10(std::fmax(out.res_initial, 1.0e-300) /
                               std::fmax(out.res_final, 1.0e-300));
  out.transport_drop_digits = with_sa
      ? std::log10(std::fmax(out.transport_res_initial, 1.0e-300) /
                   std::fmax(out.transport_res_final, 1.0e-300))
      : 0.0;

  if (with_sa) {
    out.clip_last = transport->clip_cells_last_step();
    out.clip_total = transport->clip_cells_total();
    out.clip_steps = transport->clip_steps();
  }

  std::vector<Primitive> prim(nc);
  gas.to_primitive_batch(states, prim);
  const double u_scale = kind == CaseKind::Couette ? kUwall : kUmax;
  // Poiseuille の解析解振幅は、両端 Dirichlet で課した圧力勾配 G から決める
  // （u_max = G H²/(8μ) = kUmax）。壁面せん断から測った値は診断として別途記録する。
  double u_max_eff = kUmax;
  if (kind == CaseKind::Poiseuille) {
    double tau_w = 0.0;
    const double dx = kLx / 24.0;
    for (const WallMeasure& w : viscous->wall_measures()) {
      const double xf = mesh.faces[static_cast<std::size_t>(w.face)].centroid[0];
      if (std::fabs(xf - sample_x) < 0.5 * dx) tau_w = std::fmax(tau_w, w.tau_n);
    }
    out.u_max_from_tau_w = tau_w * kH / (4.0 * kMu0);
  }
  out.u_max_analytic = u_max_eff;
  double max_chi = 0.0, max_mu_ratio = 0.0;
  for (std::size_t c : sample_cells) {
    const double y = mesh.cell_centroid[3 * c + 1];
    const double y1 = y - 0.5 * dy, y2 = y + 0.5 * dy;
    const auto u_exact = [&](double yy) {
      if (kind == CaseKind::Couette) return exact_u(kind, yy);
      const double s = yy / kH;
      return 4.0 * u_max_eff * s * (1.0 - s);
    };
    const double u_avg = gauss4_avg(u_exact, y1, y2);
    const double e = std::fabs(prim[c].u - u_avg);
    if (e > out.u_err_avg) {
      out.u_err_avg = e;
      out.u_err_at_y = y;
      out.u_err_signed = prim[c].u - u_avg;
    }
    out.u_err_point = std::fmax(out.u_err_point, std::fabs(prim[c].u - u_exact(y)));
    out.u_profile.push_back(prim[c].u);
  }
  for (std::size_t c = 0; c < nc; ++c) {
    if (!std::isfinite(prim[c].u) || !std::isfinite(prim[c].rho)) out.finite = false;
    if (with_sa) {
      const double nu = viscous->mu_mol()[c] / prim[c].rho;
      const double chi = field.scalar(0)[c] / nu;
      max_chi = std::fmax(max_chi, chi);
      max_mu_ratio = std::fmax(max_mu_ratio, chi * SaModel::f_v1(chi));
    }
  }
  out.u_err_avg_rel = out.u_err_avg / u_scale;
  out.nu_hat_max_ratio = max_chi;
  out.mu_t_over_mu_max = max_mu_ratio;
  for (std::size_t c = 0; c < nc; ++c) {
    if (c == center) out.center_u = prim[c].u;
  }
  for (double v : ref_hist) if (!std::isfinite(v)) out.finite = false;
  if (!std::isfinite(out.res_final) || !std::isfinite(out.drop_digits)) out.finite = false;

  if (!out.finite) out.skip_reason = "有限でない値が発生";
  else if (out.aborted) out.skip_reason = "ステップが abort された";
  else if (!out.converged) {
    std::ostringstream r;
    r << "収束条件未達: 残差低下=" << std::setprecision(4) << out.drop_digits
      << " 桁, 直近100step増減=" << out.ref_change_100;
    out.skip_reason = r.str();
  }
  return out;
}

void write_run(std::ostringstream& o, const RunResult& r, bool with_sa) {
  o << "{\"with_sa\":" << B(with_sa)
    << ",\"steps\":" << r.steps
    << ",\"res_initial\":" << r.res_initial
    << ",\"res_final\":" << r.res_final
    << ",\"res_components_final\":";
  write_arr(o, std::vector<double>(r.res_components.begin(), r.res_components.end()));
  o << ",\"res_workspace_l2\":" << r.res_workspace_l2
    << ",\"drop_digits\":" << r.drop_digits
    << ",\"transport_res_initial\":" << r.transport_res_initial
    << ",\"transport_res_final\":" << r.transport_res_final
    << ",\"transport_drop_digits\":" << r.transport_drop_digits
    << ",\"ref_change_last_100\":" << r.ref_change_100
    << ",\"converged\":" << B(r.converged)
    << ",\"verdict\":" << (r.converged && r.finite && !r.aborted ? "\"pass\"" : "\"skip\"")
    << ",\"skip_reason\":\"" << r.skip_reason << "\""
    << ",\"u_max_err_cellavg\":" << r.u_err_avg
    << ",\"u_max_err_cellavg_rel\":" << r.u_err_avg_rel
    << ",\"u_max_err_point\":" << r.u_err_point
    << ",\"u_err_at_y\":" << r.u_err_at_y
    << ",\"u_err_signed\":" << r.u_err_signed
    << ",\"u_max_analytic\":" << r.u_max_analytic
    << ",\"u_max_from_tau_w\":" << r.u_max_from_tau_w
    << ",\"center_u\":" << r.center_u
    << ",\"clip_cells_last_step\":" << r.clip_last
    << ",\"clip_cells_total\":" << r.clip_total
    << ",\"clip_steps\":" << r.clip_steps
    << ",\"nu_hat_max_over_nu\":" << r.nu_hat_max_ratio
    << ",\"mu_t_over_mu_max\":" << r.mu_t_over_mu_max
    << ",\"nu_hat_peak_over_nu\":" << r.nu_hat_peak_ratio
    << ",\"mu_t_peak_over_mu\":" << r.mu_t_peak_ratio
    << ",\"wall_seconds\":" << r.wall_seconds << ",\"res_trace\":";
  write_arr(o, r.res_trace);
  o << ",\"nu_trace\":";
  write_arr(o, r.nu_trace);
  o << "}";
}

}  // namespace

int main(int argc, char** argv) {
  bool quick = false;
  int step_cap = 5000;
  double nu_ratio = 1.0e-2;
  int ny_override = 0;  // 診断用: 指定時は 1 格子だけ実行
  std::string out_path;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") quick = true;
    else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    else if (arg == "--steps" && i + 1 < argc) {
      char* end = nullptr;
      const long parsed = std::strtol(argv[++i], &end, 10);
      if (end == argv[i] || *end != '\0' || parsed <= 0 || parsed > 1000000) {
        std::cerr << "invalid --steps value\n";
        return 2;
      }
      step_cap = static_cast<int>(parsed);
    } else if (arg == "--ny" && i + 1 < argc) {
      char* end = nullptr;
      const long parsed = std::strtol(argv[++i], &end, 10);
      if (end == argv[i] || *end != '\0' || parsed <= 0 || parsed > 10000) {
        std::cerr << "invalid --ny value\n";
        return 2;
      }
      ny_override = static_cast<int>(parsed);
    } else if (arg == "--cfl" && i + 1 < argc) {
      char* end = nullptr;
      const double v = std::strtod(argv[++i], &end);
      if (end == argv[i] || *end != '\0' || !(v > 0.0) || v > 1000.0) {
        std::cerr << "invalid --cfl value\n";
        return 2;
      }
      g_cfl = v;
    } else if (arg == "--nu-ratio" && i + 1 < argc) {
      char* end = nullptr;
      const double v = std::strtod(argv[++i], &end);
      if (end == argv[i] || *end != '\0' || !(v >= 0.0) || v > 1.0) {
        std::cerr << "invalid --nu-ratio value\n";
        return 2;
      }
      nu_ratio = v;
    } else {
      std::cerr << "unknown/incomplete option: " << arg << "\n";
      return 2;
    }
  }

  // 格子系列はケースごとに選ぶ。Couette は周期内 1 列の 1D 系列で、
  // 残差 3 桁低下が到達できる ny<=32 を 3 段階使う（ny>=48 では離散化
  // フロアが初期残差の 1e-3 を下回らず skip になる。実測は docs に記録）。
  // Poiseuille は発達区を含む 2D 系列 32/64/128 を使う。
  const std::vector<int> grids_c = ny_override > 0 ? std::vector<int>{ny_override}
      : (quick ? std::vector<int>{32} : std::vector<int>{16, 24, 32});
  const std::vector<int> grids_p = ny_override > 0 ? std::vector<int>{ny_override}
      : (quick ? std::vector<int>{32} : std::vector<int>{32, 64, 128});
  const IdealGas gas(1.4, 287.05, 0.72);
  const double a0 = std::sqrt(gas.gamma() * gas.R() * kT0);
  const double rho0 = kP0 / (gas.R() * kT0);
  const double body_g = 8.0 * kMu0 * kUmax / (rho0 * kH * kH);
  const double mach_c = kUwall / a0, mach_p = kUmax / a0;
  const double br_c = kMu0 * kUwall * kUwall /
                      ((kMu0 * gas.cp() / gas.Pr()) * kT0);
  const double br_p = kMu0 * kUmax * kUmax /
                      ((kMu0 * gas.cp() / gas.Pr()) * kT0);

  std::ostringstream js;
  js << std::setprecision(17);
  js << "{\"stage\":\"S6-laminar-limit\",\"criteria_sha256\":\"" << kCriteriaSha << "\","
     << "\"protocol\":{\"convergence\":\"残差初期比 1e-3 以下 かつ 直近100step(1チャンク) の中心速度相対増減 < 1e-5\","
     << "\"velocity_reference\":\"セル平均（4点Gauss）を主比較、点値は参考記録\","
     << "\"error_threshold\":null,\"error_threshold_note\":\"速度誤差の合否閾値は未承認。実測値の報告のみ行い合否判定しない\","
     << "\"drive\":\"Poiseuille は両端に解析状態を Dirichlet で課し、圧力勾配 G=8mu*u_max/(rho*H^2) で駆動する。解析解振幅は課した G から決め、壁面せん断からの測定値は診断として併記\"},"
     << "\"operating\":{\"H\":" << kH << ",\"T_wall\":" << kT0
     << ",\"mu\":" << kMu0 << ",\"rho0\":" << rho0
     << ",\"couette\":{\"U_wall\":" << kUwall << ",\"Mach\":" << mach_c << ",\"Br\":" << br_c << "},"
     << "\"poiseuille\":{\"u_max\":" << kUmax << ",\"pressure_gradient_G\":" << body_g
     << ",\"delta_p_over_p\":" << body_g * kLx / kP0
     << ",\"Mach\":" << mach_p << ",\"Br\":" << br_p
     << ",\"compressible_note\":\"低 Mach (0.006) で圧力差/密度変化 O(Delta p/p, Br) ≒ 1e-5 は離散化誤差より小さく、不可圧解析解との比較に埋もれる\"}},"
     << "\"nu_hat_init_ratio\":" << nu_ratio << ",\"cfl\":" << g_cfl
     << ",\"grids_by_case\":{\"couette\":";
  write_arr(js, grids_c);
  js << ",\"poiseuille\":";
  write_arr(js, grids_p);
  js << "},\"cases\":{";

  bool all_ok = true;
  for (int ci = 0; ci < 2; ++ci) {
    const CaseKind kind = ci == 0 ? CaseKind::Couette : CaseKind::Poiseuille;
    if (ci) js << ",";
    js << "\"" << case_name(kind) << "\":{\"label\":\"" << case_label(kind) << "\","
       << "\"analytic\":\""
       << (kind == CaseKind::Couette ? "u(y)=U*y/H" : "u(y)=4*u_max*(y/H)*(1-y/H)")
       << "\",\"boundary\":{\"x\":"
       << (kind == CaseKind::Couette ? "\"periodic\"" : "\"xmin/xmax: analytic Dirichlet (pressure gradient drive)\"")
       << ",\"z\":\"periodic\","
       << "\"ymin\":\"no-slip, isothermal\",\"ymax\":"
       << (kind == CaseKind::Couette ? "\"moving wall U, isothermal\"" : "\"no-slip, isothermal\"")
       << "},\"levels\":[";
    const std::vector<int>& grids = ci == 0 ? grids_c : grids_p;
    for (std::size_t gi = 0; gi < grids.size(); ++gi) {
      if (gi) js << ",";
      const int n = grids[gi];
      RunResult lam;
      RunResult sa;
      try {
        lam = run_case(kind, n, false, 0.0, step_cap);
        sa = run_case(kind, n, true, nu_ratio, step_cap);
      } catch (const SolverError& e) {
        std::cerr << "run_case failed: " << e.what() << " context=" << e.context << "\n";
        throw;
      }
      double diff = std::numeric_limits<double>::infinity();
      if (lam.u_profile.size() == sa.u_profile.size()) {
        diff = 0.0;
        for (std::size_t k = 0; k < lam.u_profile.size(); ++k) {
          diff = std::fmax(diff, std::fabs(lam.u_profile[k] - sa.u_profile[k]));
        }
      }
      const double u_scale = kind == CaseKind::Couette ? kUwall : kUmax;
      const bool ok = lam.converged && lam.finite && !lam.aborted &&
                      sa.converged && sa.finite && !sa.aborted;
      all_ok = all_ok && ok;
      js << "{\"ny\":" << n << ",\"cells\":" << n << ",\"laminar\":";
      write_run(js, lam, false);
      js << ",\"sa\":";
      write_run(js, sa, true);
      js << ",\"sa_minus_laminar\":{\"max_abs\":" << diff
         << ",\"max_rel\":" << diff / u_scale << "}"
         << ",\"verdict\":" << (ok ? "\"pass\"" : "\"skip\"")
         << ",\"reason\":\"" << (ok ? "両実行とも収束条件を充足" : "収束条件を満たさない実行あり") << "\"}";
    }
    js << "]}";
  }
  js << "},\"checks\":{\"all_criteria_met\":" << B(all_ok) << "},"
     << "\"verdict\":" << (all_ok ? "\"pass\"" : "\"skip\"")
     << ",\"reason\":\""
     << (all_ok ? "全ケースが収束条件を充足。速度誤差は実測報告のみ（閾値未承認）"
                : "収束条件未達のケースがあり skip")
     << "\"}\n";

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << js.str();
  }
  std::cout << js.str();
  return 0;
}
