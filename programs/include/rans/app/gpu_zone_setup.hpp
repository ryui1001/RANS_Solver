// ============================================================================
// ① 役割 (Role):
//    単領域 (cgns_rans_driver) および多領域 (multizone_driver) の GPU ソルバ
//    ドライバ間で共有する流体物性・流入全圧条件・GPU スキーム変換ユーティリティを提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::sutherland_mu(T)
//    - rans::app::make_inflow_total_fs(pt, Tt, dir, gas, Mref)
//    - rans::app::parse_gpu_flux(name), parse_gpu_limiter(name)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/cuda_backend_design.md §6
// ============================================================================
#pragma once

#include <array>
#include <string>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/cuda/cuda_residual.hpp"

namespace rans::app {

double sutherland_mu(double T);

FreestreamState make_inflow_total_fs(double pt, double Tt, const std::array<double, 3>& dir,
                                     const IdealGas& gas, double Mref = 0.25);

cuda::FluxKind parse_gpu_flux(const std::string& name);

cuda::LimiterKind parse_gpu_limiter(const std::string& name);

}  // namespace rans::app
