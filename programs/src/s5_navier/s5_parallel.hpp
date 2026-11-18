#pragma once

#include <cstddef>
#include <string>
#include <type_traits>
#include <vector>

namespace s5::detail {

struct ParallelPlan {
  int threads = 1;
  bool parallel = false;
};

using ChunkCallback = void (*)(void*, std::size_t, std::size_t);
using WavefrontCallback = void (*)(void*, int, std::size_t);

struct WavefrontSchedule {
  std::vector<std::size_t> offsets;
  std::vector<std::size_t> items;
  std::vector<std::size_t> serial_order;
  std::size_t max_width = 0;
};

// `order` is a valid serial Gauss-Seidel ordering. Each listed dependency must
// precede its item in that order; output levels preserve all those edges.
WavefrontSchedule make_wavefront_schedule(
    const std::vector<std::size_t>& order,
    const std::vector<std::vector<std::size_t>>& dependencies);

// Pure policy helper. `hardware_cpus` is the available physical-core cap;
// zero `quota_cpus` means that no cgroup quota could be read.
ParallelPlan make_parallel_plan(long long requested, std::size_t count,
                                std::size_t min_items_per_thread,
                                int affinity_cpus, int hardware_cpus,
                                int quota_cpus,
                                int preferred_threads = 4);
ParallelPlan make_configured_thread_plan(long long requested,
                                         int affinity_cpus, int hardware_cpus,
                                         int quota_cpus,
                                         int preferred_threads = 4);
int parse_thread_request(const char* text, int fallback);
bool cgroup_relative_path(const std::string& process_path,
                          const std::string& mount_root,
                          std::string& relative_path);
int parse_cgroup_cpu_quota(const char* quota, long long period);

// S5 shares S3_THREADS for coordinated outer-loop sizing. The environment is
// read once; malformed, absent, or non-positive values select serial mode.
// Requests above the S5 resource/preference cap also select serial mode.
int configured_threads();
bool openmp_available();

// Each worker receives one contiguous static chunk. The callback must make
// writes only to its own chunk and catch any per-item errors it wants to
// report deterministically. Unexpected exceptions are joined and rethrown.
int parallel_chunks(std::size_t count, std::size_t min_items_per_thread,
                    long long requested, ChunkCallback callback, void* context);
int parallel_two_wavefronts(const WavefrontSchedule& first,
                            const WavefrontSchedule& second,
                            long long requested,
                            std::size_t min_items_per_thread,
                            WavefrontCallback callback, void* context);

template <typename Function>
int parallel_chunks(std::size_t count, std::size_t min_items_per_thread,
                    long long requested, Function&& function) {
  using Callback = std::remove_reference_t<Function>;
  auto trampoline = [](void* context, std::size_t begin, std::size_t end) {
    (*static_cast<Callback*>(context))(begin, end);
  };
  return parallel_chunks(count, min_items_per_thread, requested, trampoline,
                         &function);
}

template <typename Function>
int parallel_two_wavefronts(const WavefrontSchedule& first,
                            const WavefrontSchedule& second,
                            long long requested,
                            std::size_t min_items_per_thread,
                            Function&& function) {
  using Callback = std::remove_reference_t<Function>;
  auto trampoline = [](void* context, int stage, std::size_t item) {
    (*static_cast<Callback*>(context))(stage, item);
  };
  return parallel_two_wavefronts(first, second, requested,
                                 min_items_per_thread, trampoline, &function);
}

}  // namespace s5::detail
