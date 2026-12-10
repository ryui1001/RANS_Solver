#pragma once
// ============================================================================
// ① 役割 (Role):
//    汎用 .rmesh RANS 解析 CLI (rmesh_rans_main) のドライバエントリ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_rmesh_rans_cli(int argc, char** argv)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W4-04
// ============================================================================
namespace rans::app {

int run_rmesh_rans_cli(int argc, char** argv);

}  // namespace rans::app
