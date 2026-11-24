#pragma once
// ============================================================================
// ① 役割 (Role):
//    時間進行部品（TimeIntegrator）の選択ファクトリ。ドライバがモード名だけで
//    部品を交換できるようにし、前処理・GMRES 設定の依存を 1 箇所に寄せる。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::mean_solver_modes(): 選択可能なモード名の列挙
//    - rans::make_time_integrator(mode):
//        "lusgs"  → LusgsIntegrator(omega=1)
//                   (D+L) D^{-1} (D+U) ΔQ = -R(Q^n)（前進・後退 1 スイープ）
//        "newton" → NewtonKrylovIntegrator + LineSgsPreconditioner
//                   (J + D_ptc) D_col P^{-1} y = -S R(Q)、SER・Eisenstat-Walker・線探索
//    - rans::kDefaultMeanSolver: 既定モード名（従来経路 "lusgs"）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.3, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include <memory>
#include <string>
#include <vector>

#include "rans/time/time_integrator.hpp"

namespace rans {

inline constexpr const char* kDefaultMeanSolver = "lusgs";

std::vector<std::string> mean_solver_modes();

// mode が未知のときは ErrCode::InvalidParameter で SolverError を投げる。
std::unique_ptr<TimeIntegrator> make_time_integrator(const std::string& mode);

}  // namespace rans
