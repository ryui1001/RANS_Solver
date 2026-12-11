#pragma once
// ============================================================================
// ① 役割 (Role):
//    3D CGNS / .rmesh 対応 GPU/CPU 連成 RANS 解析 CLI (cgns_rans_main) のドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_cgns_rans_cli(int argc, char** argv)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/cuda_backend_design.md §6
// ============================================================================
namespace rans::app {

int run_cgns_rans_cli(int argc, char** argv);

}  // namespace rans::app
