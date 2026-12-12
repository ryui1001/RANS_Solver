// ============================================================================
// ① 役割 (Role):
//    軽量スコープ計測・フェーズ別タイミング集計ユーティリティを提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::PhaseTimer / rans::ScopedTimer
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3.1
// ============================================================================
#pragma once
// ============================================================================
// ① 役割 (Role):
//    環境変数 RANS_PROFILE=1 指定時のみ有効になる軽量フェーズプロファイラ。
//    通常実行時（RANS_PROFILE 未設定）は static bool 1 回の分岐のみでほぼゼロ負荷、
//    数値結果・丸め順・並列挙動には一切影響しない。
// ============================================================================
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rans {

class PhaseProfiler {
 public:
  struct Entry {
    double seconds = 0.0;
    long long calls = 0;
  };

  static void set_enabled(bool on) { enabled_flag() = on; }

  static bool enabled() { return enabled_flag(); }

  static PhaseProfiler& instance() {
    static PhaseProfiler inst;
    return inst;
  }

  void add(const char* name, double sec) {
    auto& e = entries_[name];
    e.seconds += sec;
    e.calls += 1;
  }

  void count(const char* name, long long delta = 1) {
    counters_[name] += delta;
  }

  void dump() const {
    if (entries_.empty() && counters_.empty()) return;
    std::vector<std::pair<std::string, Entry>> rows(entries_.begin(), entries_.end());
    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
      return a.second.seconds > b.second.seconds;
    });
    std::fprintf(stderr, "\n=== RANS_PROFILE breakdown ===\n");
    std::fprintf(stderr, "%-36s %10s %10s %10s\n", "phase", "total_s", "calls", "ms/call");
    for (const auto& [name, e] : rows) {
      const double ms_per = e.calls > 0 ? (1000.0 * e.seconds / static_cast<double>(e.calls)) : 0.0;
      std::fprintf(stderr, "%-36s %10.4f %10lld %10.4f\n",
                   name.c_str(), e.seconds, e.calls, ms_per);
    }
    if (!counters_.empty()) {
      std::vector<std::pair<std::string, long long>> crows(counters_.begin(), counters_.end());
      std::sort(crows.begin(), crows.end());
      std::fprintf(stderr, "--- counters ---\n");
      for (const auto& [name, val] : crows) {
        std::fprintf(stderr, "%-36s %10lld\n", name.c_str(), val);
      }
    }
    std::fprintf(stderr, "==============================\n");
  }

 private:
  PhaseProfiler() = default;
  ~PhaseProfiler() {
    if (enabled()) dump();
  }

  static bool& enabled_flag() {
    static bool on = false;
    return on;
  }

  std::unordered_map<std::string, Entry> entries_;
  std::unordered_map<std::string, long long> counters_;
};

class ScopedPhaseTimer {
 public:
  explicit ScopedPhaseTimer(const char* name) : name_(name), on_(PhaseProfiler::enabled()) {
    if (on_) t0_ = std::chrono::steady_clock::now();
  }
  ~ScopedPhaseTimer() {
    if (on_) {
      const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_).count();
      PhaseProfiler::instance().add(name_, dt);
    }
  }
  ScopedPhaseTimer(const ScopedPhaseTimer&) = delete;
  ScopedPhaseTimer& operator=(const ScopedPhaseTimer&) = delete;

 private:
  const char* name_;
  bool on_;
  std::chrono::steady_clock::time_point t0_{};
};

}  // namespace rans
