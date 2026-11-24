// ============================================================================
// ① 役割 (Role):
//    S1〜S5 ソルバの計算性能を定点観測するベンチドライバ。同一条件で
//    残差評価 / LU-SGS step / Newton step の 1 単位あたり実時間と、
//    数値不変性検査用のチェックサムを JSON（schema "s5_perf_v1"）で出力する。
//    高速化の変更が数値を変えていないことを機械判定するための基盤であり、
//    検証の合格判定そのものは ctest（Gate テスト）と acceptance が担う。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - main(): --mode residual|lusgs|newton
//    - residual_l2       = ||R||_2 = sqrt(Σ_c ΔV_c ||R_c/ΔV_c||_2^2)
//    - residual_checksum = Σ_c ΔV_c ||R_c/ΔV_c||_1 = Σ_c Σ_k |R_{c,k}|
//    - state_checksum    = Σ_c Σ_k |U_{c,k}|
//    - ms_per_unit = 中央値（repeats の median）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/s5_perf_design.md §5 A1（計測基盤）、§6（検証プロトコル）
//    - docs/superpowers/plans/2026-11-19-s5-performance.md Task 1
// ============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "blasius_report.hpp"
#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/ausm_flux.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/flux/shus_flux.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/time/newton_krylov_integrator.hpp"

namespace {

using namespace rans;
using rans::verif::BlasiusCond;

struct Options {
  std::string mode = "residual";
  int nx = 64;
  int ny = 48;
  long long steps = 50;
  long long warm = 0;
  int repeats = 3;
  std::string recon = "muscl";
  std::string flux = "roe";
  double kappa = 1.0 / 3.0;
  double cfl = 8.0;
  int gmres_max = 120;
  double resid_tol = 1e-30;  // 収束打ち切り（既定は実質無効＝全 steps 走行。スキャンでは 1e-8）
  // 前処理設定（S5.5 スキャン配線・既定は現行構成と同一）。
  double precond_omega = 1.0;
  double precond_diag_mult = 1.0;
  bool precond_low_mach = true;
  int precond_nsweeps = 1;
  std::string precond_scheme = "sym";  // sym=対称 Line-GS（既定・現行）/ rb=赤黒 GS
  bool gmres_parallel = true;  // 既定 ON（2026-11-19 数値 PASS 優先）。env=0 で無効化可
  bool line_parallel = true;   // 同上（RANS_LINE_PARALLEL=0 で無効化可）
  std::string out;
};

std::string env_or(const char* name, const char* fallback) {
  const char* v = std::getenv(name);
  return (v != nullptr && *v != '\0') ? std::string(v) : std::string(fallback);
}

bool parse_args(int argc, char** argv, Options& o) {
  auto take_double = [&](int& i, double& dst) -> bool {
    if (i + 1 >= argc) {
      std::cerr << "missing value for " << argv[i] << "\n";
      return false;
    }
    dst = std::stod(argv[++i]);
    return true;
  };
  auto take_string = [&](int& i, std::string& dst) -> bool {
    if (i + 1 >= argc) {
      std::cerr << "missing value for " << argv[i] << "\n";
      return false;
    }
    dst = argv[++i];
    return true;
  };

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    double num = 0.0;
    if (arg == "--mode") {
      if (!take_string(i, o.mode)) return false;
    } else if (arg == "--nx") {
      if (!take_double(i, num)) return false;
      o.nx = static_cast<int>(num);
    } else if (arg == "--ny") {
      if (!take_double(i, num)) return false;
      o.ny = static_cast<int>(num);
    } else if (arg == "--steps") {
      if (!take_double(i, num)) return false;
      o.steps = static_cast<long long>(num);
    } else if (arg == "--warm") {
      if (!take_double(i, num)) return false;
      o.warm = static_cast<long long>(num);
    } else if (arg == "--repeats") {
      if (!take_double(i, num)) return false;
      o.repeats = static_cast<int>(num);
    } else if (arg == "--recon") {
      if (!take_string(i, o.recon)) return false;
    } else if (arg == "--flux") {
      if (!take_string(i, o.flux)) return false;
    } else if (arg == "--kappa") {
      if (!take_double(i, o.kappa)) return false;
    } else if (arg == "--cfl") {
      if (!take_double(i, o.cfl)) return false;
    } else if (arg == "--gmres-max") {
      if (!take_double(i, num)) return false;
      o.gmres_max = static_cast<int>(num);
    } else if (arg == "--resid-tol") {
      if (!take_double(i, o.resid_tol)) return false;
    } else if (arg == "--omega") {
      if (!take_double(i, o.precond_omega)) return false;
    } else if (arg == "--diag-mult") {
      if (!take_double(i, o.precond_diag_mult)) return false;
    } else if (arg == "--low-mach") {
      if (!take_double(i, num)) return false;
      o.precond_low_mach = num != 0.0;
    } else if (arg == "--nsweeps") {
      if (!take_double(i, num)) return false;
      o.precond_nsweeps = static_cast<int>(num);
    } else if (arg == "--scheme") {
      if (!take_string(i, o.precond_scheme)) return false;
    } else if (arg == "--gmres-parallel") {
      o.gmres_parallel = true;
    } else if (arg == "--line-parallel") {
      o.line_parallel = true;
    } else if (arg == "--out") {
      if (!take_string(i, o.out)) return false;
    } else {
      std::cerr << "unknown/incomplete option: " << arg << "\n";
      return false;
    }
  }
  if (o.mode != "residual" && o.mode != "lusgs" && o.mode != "newton") {
    std::cerr << "--mode must be residual|lusgs|newton\n";
    return false;
  }
  if (o.steps <= 0 || o.repeats <= 0 || o.nx <= 0 || o.ny <= 0) {
    std::cerr << "--steps/--repeats/--nx/--ny must be positive\n";
    return false;
  }
  return true;
}

std::unique_ptr<InviscidFlux> make_flux(const std::string& mode) {
  if (mode == "roe") return std::make_unique<RoeFlux>();
  if (mode == "l2roe") return std::make_unique<LowMachRoeFlux>();
  if (mode == "rusanov") return std::make_unique<RusanovFlux>();
  if (mode == "ausm") return std::make_unique<AusmFlux>();
  if (mode == "shus") return std::make_unique<ShusFlux>();
  if (mode == "slau") return std::make_unique<SlauFlux>();
  throw SolverError(ErrCode::InvalidParameter, "invalid flux mode: " + mode);
}

std::unique_ptr<Reconstructor> make_recon(const std::string& mode, double kappa) {
  if (mode == "muscl") {
    return std::make_unique<MusclReconstructor>(
        std::make_unique<VenkatakrishnanLimiter>(1.0), kappa);
  }
  if (mode == "muscl_va") {
    return std::make_unique<MusclReconstructor>(
        std::make_unique<VanAlbadaLimiter>(1.0), kappa);
  }
  if (mode == "upwind4") {
    return std::make_unique<Upwind4Reconstructor>();
  }
  throw SolverError(ErrCode::InvalidParameter, "invalid recon mode: " + mode);
}

// NASA GRC 層流平板条件（blasius_verification と同一の定数源を使う）。
struct Case {
  BlasiusCond c;
  IdealGas gas;
  Mesh mesh;
  StateField base_states;
};

Case build_case(const Options& o) {
  Case k{BlasiusCond{}, IdealGas(1.4, 287.05, 0.72), Mesh{}, StateField{}};
  k.c.rho = k.c.p / (k.c.R * k.c.T);
  k.c.mu = k.c.rho * k.c.nu;
  k.c.ReL = k.c.U * k.c.L / k.c.nu;

  const std::vector<double> eta = blasius_eta_nodes(o.ny);
  k.mesh = FlatPlateGenerator(
                {.nx = o.nx, .ny = o.ny, .nz = 1, .L = k.c.L, .U = k.c.U, .nu = k.c.nu, .eta = eta})
                .build();
  k.base_states = make_uniform_field(
      k.mesh.n_cells,
      k.gas.to_conservative(Primitive{k.c.rho, k.c.U, 0.0, 0.0, k.c.p, k.c.T, 0.0}));
  return k;
}

// 境界条件・部品構成は blasius_verification の run_one_grid と揃える。
EquationSystem make_equation_system(const Mesh& mesh, const BlasiusCond& c,
                                    const Options& o, double cfl) {
  const FreestreamState fs{c.p, c.T, c.U, 0.0, 0.0};
  BoundarySet bcs;
  bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
  bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(c.p));
  bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  return EquationSystem(
      std::make_unique<InviscidTerm>(make_recon(o.recon, o.kappa), make_flux(o.flux)),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    std::make_unique<ConstantViscosity>(c.mu),
                                    std::make_unique<LaminarModel>()),
      nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(cfl));
}

double residual_checksum(const ResidualWorkspace& ws) {
  double sum = 0.0;
  for (const Flux5& r : ws.residual) {
    sum += std::fabs(r.mass) + std::fabs(r.mx) + std::fabs(r.my) + std::fabs(r.mz) +
           std::fabs(r.energy);
  }
  return sum;
}

double state_checksum(const StateField& states) {
  double sum = 0.0;
  for (const Conservative& u : states) {
    sum += std::fabs(u.rho) + std::fabs(u.rho_u) + std::fabs(u.rho_v) +
           std::fabs(u.rho_w) + std::fabs(u.rho_E);
  }
  return sum;
}

struct Measurement {
  std::vector<double> repeat_ms;
  double residual_l2 = 0.0;
  double residual_checksum = 0.0;
  double state_checksum = 0.0;
  long long steps_done = 0;
  long long warm_steps_done = 0;
  int matvecs_last_step = 0;
  long long matvecs_total = 0;       // run 累計 GMRES matvec（スキャン判定用）
  int matvecs_max_step = 0;          // run 中最大（消化率判定用）
  double ew_eta_min = 0.0, ew_eta_median = 0.0, ew_eta_max = 0.0;
  double precond_apply_s = 0.0;
  std::string precond_scheme;
  double initial_residual_l2 = 0.0;  // ratio = final/initial 算出用
  bool converged = false;
  bool aborted = false;
  std::string abort_detail;
};

double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

Measurement measure_residual(const Case& k, const Options& o) {
  Measurement m;
  EquationSystem eq = make_equation_system(k.mesh, k.c, o, o.cfl);
  ResidualWorkspace ws;
  StateField states = k.base_states;
  for (int r = 0; r < o.repeats; ++r) {
    const auto t0 = std::chrono::steady_clock::now();
    for (long long s = 0; s < o.steps; ++s) {
      eq.evaluate(k.mesh, k.gas, states, ws);
    }
    m.repeat_ms.push_back(1000.0 * seconds_since(t0) / static_cast<double>(o.steps));
  }
  m.steps_done = o.steps;
  m.residual_l2 = ws.l2_norm(k.mesh);
  m.residual_checksum = residual_checksum(ws);
  m.state_checksum = state_checksum(states);
  return m;
}

Measurement measure_lusgs(const Case& k, const Options& o) {
  Measurement m;
  for (int r = 0; r < o.repeats; ++r) {
    StateField states = k.base_states;
    Solver solver(k.mesh, k.gas, make_equation_system(k.mesh, k.c, o, o.cfl),
                  std::make_unique<LusgsIntegrator>(1.0));
    const auto t0 = std::chrono::steady_clock::now();
    const StepReport rep =
        solver.run(states, {.max_steps = o.steps, .residual_tol = o.resid_tol});
    const double ms = 1000.0 * seconds_since(t0);
    m.repeat_ms.push_back(ms / static_cast<double>(std::max<long long>(1, rep.steps)));
    m.steps_done = rep.steps;
    m.aborted = rep.aborted;
    m.abort_detail = rep.abort_detail;
    m.residual_l2 = rep.final_residual_l2;
    m.residual_checksum = residual_checksum(solver.workspace());
    m.state_checksum = state_checksum(states);
  }
  return m;
}

Measurement measure_newton(const Case& k, const Options& o) {
  Measurement m;
  for (int r = 0; r < o.repeats; ++r) {
    StateField states = k.base_states;
    if (o.warm > 0) {
      Solver warm_solver(k.mesh, k.gas, make_equation_system(k.mesh, k.c, o, o.cfl),
                         std::make_unique<LusgsIntegrator>(1.0));
      const StepReport wrep =
          warm_solver.run(states, {.max_steps = o.warm, .residual_tol = 1e-30});
      m.warm_steps_done = wrep.steps;
    }
    NewtonKrylovConfig nk;
    nk.gmres.restart = o.gmres_max;
    nk.gmres.max_iter = o.gmres_max;
    nk.gmres_parallel = o.gmres_parallel && env_or("RANS_GMRES_PARALLEL", "") != "0";
    nk.line_parallel = o.line_parallel && env_or("RANS_LINE_PARALLEL", "") != "0";
    PrecondOptions popt;  // 前処理設定（既定は現行構成と同一・CLI で上書き）
    popt.omega = o.precond_omega;
    popt.diag_mult = o.precond_diag_mult;
    popt.low_mach = o.precond_low_mach;
    popt.nsweeps = o.precond_nsweeps;
    popt.scheme = (o.precond_scheme == "rb" || o.precond_scheme == "redblack")
                      ? StreamScheme::RedBlackGS
                      : StreamScheme::SymmetricLineGS;
    auto integrator = std::make_unique<NewtonKrylovIntegrator>(
        nk, std::make_unique<LineSgsPreconditioner>(popt));
    NewtonKrylovIntegrator* probe = integrator.get();
    Solver solver(k.mesh, k.gas, make_equation_system(k.mesh, k.c, o, o.cfl),
                  std::move(integrator));
    const auto t0 = std::chrono::steady_clock::now();
    const StepReport rep =
        solver.run(states, {.max_steps = o.steps, .residual_tol = o.resid_tol});
    const double ms = 1000.0 * seconds_since(t0);
    m.repeat_ms.push_back(ms / static_cast<double>(std::max<long long>(1, rep.steps)));
    m.steps_done = rep.steps;
    m.aborted = rep.aborted;
    m.abort_detail = rep.abort_detail;
    m.matvecs_last_step = probe->last_gmres_matvecs();
    m.matvecs_total = probe->total_gmres_matvecs();
    m.matvecs_max_step = probe->matvecs_max_step();
    m.ew_eta_min = probe->ew_eta_min();
    m.ew_eta_median = probe->ew_eta_median();
    m.ew_eta_max = probe->ew_eta_max();
    m.precond_apply_s = probe->precond_apply_s();
    if (const NewtonPreconditioner* pc = probe->preconditioner())
      m.precond_scheme = pc->scheme_name();
    m.initial_residual_l2 = rep.initial_residual_l2;
    m.converged = rep.converged;
    m.residual_l2 = rep.final_residual_l2;
    m.residual_checksum = residual_checksum(solver.workspace());
    m.state_checksum = state_checksum(states);
  }
  return m;
}

std::string json_num(double v) {
  std::ostringstream s;
  if (!std::isfinite(v)) {
    s << "null";
    return s.str();
  }
  s << std::setprecision(17) << v;
  return s.str();
}

std::string json_str(const std::string& v) {
  std::ostringstream s;
  s << '"';
  for (const char ch : v) {
    if (ch == '"' || ch == '\\') s << '\\' << ch;
    else if (ch == '\n') s << "\\n";
    else s << ch;
  }
  s << '"';
  return s.str();
}

void write_json(std::ostream& os, const Options& o, const Case& k, const Measurement& m,
                double median_ms, double min_ms, double max_ms) {
  os << "{\n";
  os << "  \"schema\": \"s5_perf_v1\",\n";
  os << "  \"mode\": " << json_str(o.mode) << ",\n";
  os << "  \"nx\": " << o.nx << ",\n";
  os << "  \"ny\": " << o.ny << ",\n";
  os << "  \"n_cells\": " << k.mesh.n_cells << ",\n";
  os << "  \"n_faces\": " << k.mesh.faces.size() << ",\n";
  os << "  \"n_interior_faces\": " << k.mesh.n_interior_faces << ",\n";
  os << "  \"n_boundary_faces\": " << k.mesh.n_boundary_faces << ",\n";
  os << "  \"recon\": " << json_str(o.recon) << ",\n";
  os << "  \"flux\": " << json_str(o.flux) << ",\n";
  os << "  \"kappa\": " << json_num(o.kappa) << ",\n";
  os << "  \"cfl\": " << json_num(o.cfl) << ",\n";
  os << "  \"gmres_max\": " << o.gmres_max << ",\n";
  os << "  \"precond_omega\": " << json_num(o.precond_omega) << ",\n";
  os << "  \"precond_diag_mult\": " << json_num(o.precond_diag_mult) << ",\n";
  os << "  \"precond_low_mach\": " << (o.precond_low_mach ? "true" : "false") << ",\n";
  os << "  \"precond_nsweeps\": " << o.precond_nsweeps << ",\n";
  os << "  \"precond_scheme\": " << json_str(m.precond_scheme) << ",\n";
  os << "  \"gmres_parallel\": " << (o.gmres_parallel && env_or("RANS_GMRES_PARALLEL", "") != "0"
                                            ? "true"
                                            : "false")
     << ",\n";
  os << "  \"line_parallel\": " << (o.line_parallel || env_or("RANS_LINE_PARALLEL", "") == "1"
                                          ? "true"
                                          : "false")
     << ",\n";
  os << "  \"steps\": " << o.steps << ",\n";
  os << "  \"warm\": " << o.warm << ",\n";
  os << "  \"repeats\": " << o.repeats << ",\n";
  os << "  \"steps_done\": " << m.steps_done << ",\n";
  os << "  \"warm_steps_done\": " << m.warm_steps_done << ",\n";
  os << "  \"threads_env\": " << json_str(env_or("RANS_THREADS", env_or("OMP_NUM_THREADS", "unset").c_str())) << ",\n";
  os << "  \"omp_threads_env\": " << json_str(env_or("OMP_NUM_THREADS", "unset")) << ",\n";
  os << "  \"ms_per_unit\": " << json_num(median_ms) << ",\n";
  os << "  \"median_ms\": " << json_num(median_ms) << ",\n";
  os << "  \"min_ms\": " << json_num(min_ms) << ",\n";
  os << "  \"max_ms\": " << json_num(max_ms) << ",\n";
  os << "  \"per_repeat_ms\": [";
  for (std::size_t i = 0; i < m.repeat_ms.size(); ++i) {
    if (i > 0) os << ", ";
    os << json_num(m.repeat_ms[i]);
  }
  os << "],\n";
  os << "  \"matvecs_last_step\": " << m.matvecs_last_step << ",\n";
  os << "  \"matvecs_total\": " << m.matvecs_total << ",\n";
  os << "  \"matvecs_max_step\": " << m.matvecs_max_step << ",\n";
  os << "  \"ew_eta_min\": " << json_num(m.ew_eta_min) << ",\n";
  os << "  \"ew_eta_median\": " << json_num(m.ew_eta_median) << ",\n";
  os << "  \"ew_eta_max\": " << json_num(m.ew_eta_max) << ",\n";
  os << "  \"precond_apply_s\": " << json_num(m.precond_apply_s) << ",\n";
  os << "  \"initial_residual_l2\": " << json_num(m.initial_residual_l2) << ",\n";
  os << "  \"residual_ratio\": "
     << json_num(m.initial_residual_l2 > 0.0 ? m.residual_l2 / m.initial_residual_l2 : 0.0)
     << ",\n";
  os << "  \"converged\": " << (m.converged ? "true" : "false") << ",\n";
  os << "  \"residual_l2\": " << json_num(m.residual_l2) << ",\n";
  os << "  \"residual_checksum\": " << json_num(m.residual_checksum) << ",\n";
  os << "  \"state_checksum\": " << json_num(m.state_checksum) << ",\n";
  os << "  \"aborted\": " << (m.aborted ? "true" : "false") << ",\n";
  os << "  \"abort_detail\": " << json_str(m.abort_detail) << "\n";
  os << "}\n";
}

}  // namespace

int main(int argc, char** argv) {
  Options o;
  if (!parse_args(argc, argv, o)) return 2;
  // 計測中にスレッド数がぶれないよう起動時に 1 度だけ確定させる（Task 6）。
  set_thread_env(max_threads());

  try {
    const Case k = build_case(o);
    Measurement m;
    if (o.mode == "residual") {
      m = measure_residual(k, o);
    } else if (o.mode == "lusgs") {
      m = measure_lusgs(k, o);
    } else {
      m = measure_newton(k, o);
    }

    std::vector<double> sorted = m.repeat_ms;
    std::sort(sorted.begin(), sorted.end());
    const double min_ms = sorted.front();
    const double max_ms = sorted.back();
    const double median_ms = sorted[sorted.size() / 2];

    std::ostringstream os;
    write_json(os, o, k, m, median_ms, min_ms, max_ms);
    std::cout << os.str();
    if (!o.out.empty()) {
      std::ofstream file(o.out);
      if (!file) {
        std::cerr << "cannot open --out: " << o.out << "\n";
        return 1;
      }
      file << os.str();
    }
    return m.aborted ? 1 : 0;
  } catch (const SolverError& e) {
    std::cerr << "perf_bench SolverError: " << e.what() << "\n";
    return 1;
  } catch (const std::exception& e) {
    std::cerr << "perf_bench error: " << e.what() << "\n";
    return 1;
  }
}
