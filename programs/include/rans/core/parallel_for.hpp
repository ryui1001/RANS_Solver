#pragma once
// ============================================================================
// ① 役割 (Role):
//    OpenMP の有無・スレッド数を抽象化する並列ループ共通部品。
//    ループ本文は添字で決まる独立データのみ書き、スレッド数に依らず
//    同一結果（ビット一致）になる使い方だけを想定する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - int  rans::max_threads(): RANS_THREADS → OMP_NUM_THREADS →
//      min(アフィニティ内物理コア数, 既定上限 6) → OpenMP 既定の順で解決
//    - void rans::set_thread_env(int n): 環境変数 RANS_THREADS に固定（ perf_bench 用）
//    - int  rans::effective_threads(n): max_threads() を「1 スレッドあたり最低
//      kMinTasksPerThread 件」の下限で抑えた実効スレッド数（チーム作成オーバーヘッド対策）
//    - void parallel_for(begin, end, body): body(i) を [begin, end) で呼ぶ
//      （ OpenMP 無効構成では逐次ループにフォールバック）
//    - void parallel_for_heavy(begin, end, body): 同上だが kMinTasksPerThread
//      の減スレッドを適用しない（タスク数が少ないが 1 件が重い Loop 用。
//      Task 9 の Line-SGS 列求解のように 48〜128 列 × 1 列 25 万 flops 規模では
//      件数ヒューリスティクスが誤作動するため）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/s5_perf_design.md §5 A5 / §6
//    - docs/superpowers/plans/2026-11-19-s5-performance.md Task 6
// ============================================================================
#include <functional>

#ifdef RANS_HAVE_OPENMP
#include <omp.h>
#endif

namespace rans {

// 1 件あたり ~10-50ns 規模（面・セル単位の流束/勾配/リミッタ）を想定した定数。
// 1 スレッドあたりの割当がこれを下回るならスレッド数を減らす（結果は非依存で同じ）。
// 4096 → 512 の根拠（2026-11-19 ABBA・node3・bit 一致確認済み）: 4096 では
// 64×48 級（面 6080・セル 3072）が逐次扱いになり小メッシュで OpenMP の元本化が
// 遅れていた。実測 median
// lusgs 64×48 1.388×・48×36 1.139×・residual 48×36 1.166×・newton 48×36 1.075×、
// 大メッシュ（256×96）は中立（rounds の交代外乱のみ・同一コード経路で確認）。
inline constexpr long long kMinTasksPerThread = 512;

int max_threads();
void set_thread_env(int n_threads);
int effective_threads(long long n_tasks);
void parallel_for(long long begin, long long end, const std::function<void(long long)>& body);
void parallel_for_heavy(long long begin, long long end,
                        const std::function<void(long long)>& body);

// ホットループ用テンプレート版（face 単位など呼出回数が多い箇所は std::function の
// 間接呼び出しが数 % のオーバーヘッドになるため、型を固定したまま展開できるようにする）。
// std::function 版と同一のセマンティクス（スレッド数非依存・body は 1 回ずつ実行）。
template <typename F>
inline void parallel_for(long long begin, long long end, F&& body) {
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

// parallel_for_heavy のテンプレート版（std::function 版と同一セマンティクス・
// 減スレッドヒューリスティクス非適用）。
template <typename F>
inline void parallel_for_heavy(long long begin, long long end, F&& body) {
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
