// ============================================================================
// ① 役割 (Role):
//    rans::parallel_for の実装。OpenMP が有効な構成では num_threads を
//    RANS_THREADS/OMP_NUM_THREADS から解決して並列実行し、Otherwise 逐次ループ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - parallel_for(begin, end, body): 添字 i ごとに独立データのみ触る前提。
//      結果はスレッド数に依存しない（呼出順・chunk によらず各 i が 1 回ずつ実行される）。
//    - max_threads()/set_thread_env(): 解像順 RANS_THREADS > OMP_NUM_THREADS >
//      min(アフィニティ内物理コア数, kDefaultThreadCap=6) > OpenMP 既定。
//      集約はスレッド数非依存・ビット一致。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/s5_perf_design.md §5 A5 / §6
//    - docs/superpowers/plans/2026-11-19-s5-performance.md Task 6
// ============================================================================
#include "rans/core/parallel_for.hpp"

#include <cstdio>
#include <cstdlib>
#include <set>

#ifdef RANS_HAVE_OPENMP
#include <omp.h>
#endif

#ifdef __linux__
#include <sched.h>  // CPU_ISSET / CPU_SETSIZE
#endif

namespace rans {
namespace {

int read_positive_env(const char* name) {
  const char* v = std::getenv(name);
  if (!v) return 0;
  const int n = std::atoi(v);
  return n > 0 ? n : 0;
}

// プロセスの CPU アフィニティマスクに含まれる「物理コア数」を数える。
// SMT シス（例: EPYC の cpu18 と cpu42 は同一物理コア）で OpenMP を過剰に
// 立てると実測で約 14% 減速したため、論理 CPU 数ではなく物理コア数を既定にする。
// thread_siblings_list（例 "18,42"）の最小値を物理コア代表として重複排除する。
// 読取失敗時は 0 を返し呼び出し側で OpenMP 既定へフォールバックする。
int physical_cores_in_affinity() {
#ifdef __linux__
  cpu_set_t mask;
  if (sched_getaffinity(0, sizeof(mask), &mask) != 0) return 0;
  std::set<int> cores;
  for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
    if (!CPU_ISSET(cpu, &mask)) continue;
    char path[160];
    std::snprintf(path, sizeof(path),
                  "/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list", cpu);
    FILE* f = std::fopen(path, "r");
    if (!f) return 0;  // sysfs が読めない環境では推定不能
    char line[256];
    int rep = cpu;
    if (std::fgets(line, sizeof(line), f)) rep = std::atoi(line);
    std::fclose(f);
    cores.insert(rep);
  }
  return static_cast<int>(cores.size());
#else
  return 0;
#endif
}

}  // namespace

// 既定スレッド数の上限（2026-11-20 指定）。本機 24 物理スレッド既定で
// Blasius acceptance（Newton–KGMRES–LineSGS・128x64 相当）を走らせたところ
// GMRES 停滞域で step あたり分オーダーへ膨張（基準は taskset で物理 6 コア固定の
// ≈1 s/step）。中〜小規模問題の GMRES matvec / Line-SGS 列並列は同期オーバヘッドが
// 優位になるため、明示指定がない既定は物理コア数でも 6 の小さい方に抑える。
// 高スレッド実行は RANS_THREADS（または OMP_NUM_THREADS）で明示する。
constexpr int kDefaultThreadCap = 6;

int max_threads() {
  // 解決順: RANS_THREADS → OMP_NUM_THREADS → min(アフィニティ内物理コア数, 6) → OpenMP 既定。
  // 集約規約によりスレッド数はどこでもビット一致なので、既定変更は数値結果へ影響しない。
  // （明示的に 1 へ戻す場合は RANS_THREADS=1）。
  int n = read_positive_env("RANS_THREADS");
  if (n == 0) n = read_positive_env("OMP_NUM_THREADS");
  if (n == 0) {
    static const int physical = physical_cores_in_affinity();  // 起動時 1 回だけ走査
    if (physical > 0) n = physical < kDefaultThreadCap ? physical : kDefaultThreadCap;
  }
  if (n == 0) {
#ifdef RANS_HAVE_OPENMP
    n = omp_get_max_threads();
#endif
  }
  return n > 0 ? n : 1;
}

int effective_threads(long long n_tasks) {
  // max_threads() の要求があっても、1 スレッドあたりのタスクが
  // kMinTasksPerThread を下回るならスレッド数を減らす（逐次なら 1）。
  const int nmax = max_threads();
  if (nmax <= 1 || n_tasks <= 0) return nmax > 1 ? nmax : 1;
  const long long cap = n_tasks / kMinTasksPerThread;
  if (cap <= 1) return 1;
  return static_cast<int>(cap < static_cast<long long>(nmax) ? cap : nmax);
}

void set_thread_env(int n_threads) {
  if (n_threads < 1) n_threads = 1;
  char buf[24];
  std::snprintf(buf, sizeof(buf), "%d", n_threads);
#ifdef _WIN32
  _putenv_s("RANS_THREADS", buf);  // MSVC CRT に setenv は無い
#else
  setenv("RANS_THREADS", buf, 1);
#endif
#ifdef RANS_HAVE_OPENMP
  omp_set_num_threads(n_threads);
#endif
}

void parallel_for(long long begin, long long end, const std::function<void(long long)>& body) {
  const long long n = end - begin;
  if (n <= 0) return;
#ifdef RANS_HAVE_OPENMP
  const int nt = effective_threads(n);
  if (nt > 1) {
#pragma omp parallel for schedule(static) num_threads(nt)
    for (long long i = 0; i < n; ++i) body(begin + i);
    return;
  }
#endif
  for (long long i = 0; i < n; ++i) body(begin + i);
}

// Task 9: 1 件が重い（Line-SGS の 1 列 = ny×(5x5 Block-Thomas) でおよそ 10^5 flops）
// ループ用。件数ヒューリスティクス（kMinTasksPerThread）は軽量タスク前提のため
// ここでは使わず max_threads() をそのまま使う。body(i) が添字 i 専用のデータだけ
// 触す前提は parallel_for と同じ → 結果はスレッド数非依存。
void parallel_for_heavy(long long begin, long long end,
                        const std::function<void(long long)>& body) {
  const long long n = end - begin;
  if (n <= 0) return;
#ifdef RANS_HAVE_OPENMP
  const int nt = max_threads();
  if (nt > 1) {
#pragma omp parallel for schedule(static) num_threads(nt)
    for (long long i = 0; i < n; ++i) body(begin + i);
    return;
  }
#endif
  for (long long i = 0; i < n; ++i) body(begin + i);
}

}  // namespace rans
