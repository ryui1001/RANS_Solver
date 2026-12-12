#pragma once
// ============================================================================
// ① 役割 (Role):
//    汎用 N 領域ターボ機械連成 GPU ソルバドライバ。
//    各領域の DeviceMesh・MRF・回転周期境界・連成 JFNK を構築し、外側反復で
//    保存型 Mixed-Out Mixing-Plane 境界条件を双方向更新して定常解を求める。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - run_multizone_gpu(cfg) -> int
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9C)
// ============================================================================
#include "rans/app/multizone_config.hpp"

namespace rans::app {

int run_multizone_gpu(const MultiZoneConfig& cfg);

}  // namespace rans::app
