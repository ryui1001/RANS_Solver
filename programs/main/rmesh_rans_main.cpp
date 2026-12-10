// ============================================================================
// ① 役割 (Role):
//    汎用 .rmesh RANS 解析ドライバの薄い CLI エントリポイント。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W4-04
// ============================================================================
#include <cstdlib>
#include <cstring>

#include "rans/app/rmesh_rans_driver.hpp"
#include "rans/core/parallel_for.hpp"
#include "rans/core/profiler.hpp"

int main(int argc, char** argv) {
  if (const char* t = std::getenv("RANS_THREADS")) {
    const int n = std::atoi(t);
    if (n > 0) rans::set_thread_env(n);
  } else if (const char* t = std::getenv("OMP_NUM_THREADS")) {
    const int n = std::atoi(t);
    if (n > 0) rans::set_thread_env(n);
  }
  if (const char* p = std::getenv("RANS_PROFILE")) {
    if (p[0] != '\0' && std::strcmp(p, "0") != 0) rans::PhaseProfiler::set_enabled(true);
  }
  return rans::app::run_rmesh_rans_cli(argc, argv);
}
