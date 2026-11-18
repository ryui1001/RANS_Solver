#pragma once
// ============================================================================
// ① 役割 (Role):
//    保存量・原始変数・流束ベクトルおよびソルバー共通例外型を定義する部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - enum class rans::ErrCode, struct rans::SolverError
//    - struct rans::Conservative (Q = (ρ, ρu, ρv, ρw, ρE))
//    - struct rans::Primitive (q = (ρ, u, v, w, p, T, a))
//    - struct rans::Flux5, using StateField = std::vector<Conservative>
//    - validate_conservative(), validate_primitive(), check_finite_flux()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §2, §4.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include <stdexcept>
#include <string>
#include <vector>

namespace rans {

enum class ErrCode {
  InvalidGas,
  InvalidParameter,
  InvalidMesh,
  InvalidBc,
  CountMismatch,
  NonFiniteState,
  NonPositiveState,
  StepAbort
};

const char* err_name(ErrCode c);

struct SolverError : std::runtime_error {
  ErrCode code;
  std::string context;

  SolverError(ErrCode c, std::string msg, std::string ctx = "")
      : std::runtime_error(std::move(msg)), code(c), context(std::move(ctx)) {}
};

struct Conservative {
  double rho = 0.0;
  double rho_u = 0.0;
  double rho_v = 0.0;
  double rho_w = 0.0;
  double rho_E = 0.0;
};

struct Primitive {
  double rho = 0.0;
  double u = 0.0;
  double v = 0.0;
  double w = 0.0;
  double p = 0.0;
  double T = 0.0;
  double a = 0.0;
};

struct Flux5 {
  double mass = 0.0;
  double mx = 0.0;
  double my = 0.0;
  double mz = 0.0;
  double energy = 0.0;

  Flux5& operator+=(const Flux5& o) {
    mass += o.mass;
    mx += o.mx;
    my += o.my;
    mz += o.mz;
    energy += o.energy;
    return *this;
  }

  Flux5& operator-=(const Flux5& o) {
    mass -= o.mass;
    mx -= o.mx;
    my -= o.my;
    mz -= o.mz;
    energy -= o.energy;
    return *this;
  }
};

using StateField = std::vector<Conservative>;

void validate_conservative_raw(const Conservative& u, long long cell = -1);
void validate_primitive(const Primitive& w, long long cell = -1);
void check_finite_flux(const Flux5& f, long long face = -1);
StateField make_uniform_field(long long n_cells, const Conservative& u0);

}  // namespace rans
