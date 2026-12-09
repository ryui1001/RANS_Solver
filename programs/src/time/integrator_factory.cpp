// ============================================================================
// ① 役割 (Role):
//    時間進行部品の選択ファクトリ実装（モード名 → LusgsIntegrator /
//    NewtonKrylovIntegrator + LineSgsPreconditioner の組み立て）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::mean_solver_modes()
//    - rans::make_time_integrator(mode)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.3, §6.2, §7.1
// ============================================================================
#include "rans/time/integrator_factory.hpp"

#include <utility>

#include "rans/core/state.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/time/newton_krylov_integrator.hpp"

namespace rans {

std::vector<std::string> mean_solver_modes() { return {"lusgs", "newton"}; }

std::unique_ptr<TimeIntegrator> make_time_integrator(const std::string& mode) {
  if (mode == "lusgs") {
    return std::make_unique<LusgsIntegrator>(1.0);
  }
  if (mode == "newton") {
    // 既定設定は並列 Red-Black Line-SGS 前処理付き Matrix-free Newton-Krylov。
    PrecondOptions popt;
    popt.scheme = StreamScheme::RedBlackGS;
    return std::make_unique<NewtonKrylovIntegrator>(
        NewtonKrylovConfig{}, std::make_unique<LineSgsPreconditioner>(popt));
  }
  throw SolverError(ErrCode::InvalidParameter, "unknown mean solver: " + mode,
                    "make_time_integrator");
}

}  // namespace rans
