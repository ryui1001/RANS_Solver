// ============================================================================
// ① 役割 (Role):
//    汎用 N 領域ターボ機械連成 GPU ソルバ実行エントリポイント。
//    --config <path.cfg> を受け取り multizone_driver を起動する薄いラッパ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - main(argc, argv)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9C)
// ============================================================================
#include <exception>
#include <iostream>
#include <string>

#include "rans/app/multizone_config.hpp"
#include "rans/app/multizone_driver.hpp"

int main(int argc, char** argv) {
  std::string cfg_path;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if ((arg == "--config" || arg == "-c") && i + 1 < argc) {
      cfg_path = argv[++i];
    } else if (arg == "--help" || arg == "-h") {
      std::cout << "Usage: multizone_rans_main --config <file.cfg>\n";
      return 0;
    }
  }
  if (cfg_path.empty()) {
    std::cerr << "Error: --config <file.cfg> is required\n";
    return 1;
  }
  try {
    const auto cfg = rans::app::parse_multizone_config(cfg_path);
    return rans::app::run_multizone_gpu(cfg);
  } catch (const std::exception& e) {
    std::cerr << "Fatal error: " << e.what() << "\n";
    return 1;
  }
}
