// ============================================================================
// ① 役割 (Role):
//    .rmesh のセル幾何・壁距離を CSV/JSON 出力する薄い CLI エントリポイント。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W4-04
// ============================================================================
#include "rans/app/rmesh_dump_driver.hpp"

int main(int argc, char** argv) {
  return rans::app::run_rmesh_dump_cli(argc, argv);
}
