#pragma once
// ============================================================================
// ① 役割 (Role):
//    rmesh_field_dump CLI の実行ドライバ（.rmesh 読み込み・壁距離 CSV/JSON 出力）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_rmesh_dump_cli(int argc, char** argv)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W4-04
// ============================================================================
namespace rans::app {

int run_rmesh_dump_cli(int argc, char** argv);

}  // namespace rans::app
