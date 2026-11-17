// OpenMP-only S5 thread policy and static chunk dispatcher. Keep this separate
// from solver translation units so their default serial code is not compiled
// with -fopenmp.
#include "s5_parallel.hpp"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace s5::detail {
namespace {

int affinity_cpu_count() {
#if defined(__linux__)
  cpu_set_t allowed;
  CPU_ZERO(&allowed);
  if (sched_getaffinity(0, sizeof(allowed), &allowed) == 0) {
    const int count = CPU_COUNT(&allowed);
    if (count > 0) return count;
  }
#endif
  return 0;
}

int physical_core_count() {
#if defined(__linux__)
  std::ifstream input("/proc/cpuinfo");
  if (!input) return 0;
  cpu_set_t allowed;
  CPU_ZERO(&allowed);
  const bool have_affinity =
      sched_getaffinity(0, sizeof(allowed), &allowed) == 0;
  std::set<std::pair<int, int>> cores;
  int processor = -1, package = -1, core = -1;
  auto save = [&] {
    if (processor >= 0 && package >= 0 && core >= 0 &&
        (!have_affinity ||
         (processor < CPU_SETSIZE && CPU_ISSET(processor, &allowed))))
      cores.emplace(package, core);
  };
  std::string line;
  while (std::getline(input, line)) {
    const std::size_t colon = line.find(':');
    if (colon == std::string::npos) {
      if (line.empty()) {
        save();
        processor = package = core = -1;
      }
      continue;
    }
    const std::string key = line.substr(0, colon);
    std::istringstream value(line.substr(colon + 1));
    if (key == "processor") value >> processor;
    else if (key == "physical id") value >> package;
    else if (key == "core id") value >> core;
  }
  save();
  if (!cores.empty()) return static_cast<int>(cores.size());
#endif
  return 0;
}

std::string decode_mountinfo_path(const std::string& encoded) {
  std::string decoded;
  for (std::size_t i = 0; i < encoded.size(); ++i) {
    if (encoded[i] == '\\' && i + 3 < encoded.size() &&
        encoded[i + 1] >= '0' && encoded[i + 1] <= '7' &&
        encoded[i + 2] >= '0' && encoded[i + 2] <= '7' &&
        encoded[i + 3] >= '0' && encoded[i + 3] <= '7') {
      const int value = (encoded[i + 1] - '0') * 64 +
                        (encoded[i + 2] - '0') * 8 + (encoded[i + 3] - '0');
      decoded.push_back(static_cast<char>(value));
      i += 3;
    } else {
      decoded.push_back(encoded[i]);
    }
  }
  return decoded;
}

std::string join_path(const std::string& base, const std::string& relative) {
  std::string result = base;
  while (result.size() > 1 && result.back() == '/') result.pop_back();
  std::size_t start = 0;
  while (start < relative.size() && relative[start] == '/') ++start;
  if (start < relative.size()) {
    if (result != "/") result.push_back('/');
    result.append(relative, start, std::string::npos);
  }
  return result;
}

std::vector<std::string> cgroup_ancestor_paths(const std::string& mount_point,
                                               const std::string& relative) {
  std::vector<std::string> paths;
  const std::string mount = decode_mountinfo_path(mount_point);
  std::string current = join_path(mount, relative);
  while (current == mount ||
         (current.size() > mount.size() && current.compare(0, mount.size(),
                                                           mount) == 0 &&
          current[mount.size()] == '/')) {
    paths.push_back(current);
    if (current == mount) break;
    const std::size_t slash = current.find_last_of('/');
    if (slash == std::string::npos || slash < mount.size()) break;
    current.resize(slash);
  }
  return paths;
}

int read_v2_quota(const std::string& directory) {
  std::ifstream input(join_path(directory, "cpu.max"));
  std::string quota;
  long long period = 0;
  return input >> quota >> period ? parse_cgroup_cpu_quota(quota.c_str(), period)
                                  : 0;
}

int read_v1_quota(const std::string& directory) {
  std::ifstream quota_file(join_path(directory, "cpu.cfs_quota_us"));
  std::ifstream period_file(join_path(directory, "cpu.cfs_period_us"));
  long long quota = -1, period = 0;
  if (!(quota_file >> quota) || !(period_file >> period) || quota <= 0)
    return 0;
  return parse_cgroup_cpu_quota(std::to_string(quota).c_str(), period);
}

bool has_controller(const std::string& options, const std::string& name) {
  std::istringstream fields(options);
  std::string field;
  while (std::getline(fields, field, ','))
    if (field == name) return true;
  return false;
}

int quota_cpu_count() {
  std::string v2_path, v1_cpu_path;
  {
    std::ifstream input("/proc/self/cgroup");
    std::string line;
    while (std::getline(input, line)) {
      const std::size_t first = line.find(':');
      const std::size_t second =
          first == std::string::npos ? first : line.find(':', first + 1);
      if (first == std::string::npos || second == std::string::npos) continue;
      const std::string controllers = line.substr(first + 1, second - first - 1);
      const std::string path = line.substr(second + 1);
      if (controllers.empty()) v2_path = path;
      if (has_controller(controllers, "cpu")) v1_cpu_path = path;
    }
  }

  int quota_limit = 0;
  bool found_v2_mount = false, found_v1_cpu_mount = false;
  {
    std::ifstream input("/proc/self/mountinfo");
    std::string line;
    while (std::getline(input, line)) {
      const std::size_t separator = line.find(" - ");
      if (separator == std::string::npos) continue;
      std::istringstream before(line.substr(0, separator));
      std::string id, parent, device, root, mount_point;
      if (!(before >> id >> parent >> device >> root >> mount_point)) continue;
      std::istringstream after(line.substr(separator + 3));
      std::string filesystem, source, options;
      if (!(after >> filesystem >> source >> options)) continue;

      const std::string decoded_root = decode_mountinfo_path(root);
      if (filesystem == "cgroup2" && !v2_path.empty()) {
        std::string relative;
        if (!cgroup_relative_path(v2_path, decoded_root, relative)) continue;
        found_v2_mount = true;
        for (const std::string& path :
             cgroup_ancestor_paths(mount_point, relative)) {
          const int value = read_v2_quota(path);
          if (value > 0)
            quota_limit = quota_limit > 0 ? std::min(quota_limit, value) : value;
        }
      } else if (filesystem == "cgroup" && !v1_cpu_path.empty() &&
                 has_controller(options, "cpu")) {
        std::string relative;
        if (!cgroup_relative_path(v1_cpu_path, decoded_root, relative)) continue;
        found_v1_cpu_mount = true;
        for (const std::string& path :
             cgroup_ancestor_paths(mount_point, relative)) {
          const int value = read_v1_quota(path);
          if (value > 0)
            quota_limit = quota_limit > 0 ? std::min(quota_limit, value) : value;
        }
      }
    }
  }

  // Conventional mount fallbacks are useful in containers that hide mountinfo
  // or cgroup membership; an unreadable quota stays unknown (zero).
  if (!found_v2_mount) {
    const int value = read_v2_quota("/sys/fs/cgroup");
    if (value > 0) quota_limit = quota_limit > 0 ? std::min(quota_limit, value)
                                                 : value;
  }
  if (!found_v1_cpu_mount) {
    const int value = read_v1_quota("/sys/fs/cgroup/cpu");
    if (value > 0) quota_limit = quota_limit > 0 ? std::min(quota_limit, value)
                                                 : value;
  }
  return quota_limit;
}

int physical_or_logical_threads() {
  const int physical = physical_core_count();
  if (physical > 0) return physical;
  const int affinity = affinity_cpu_count();
  return affinity > 0 ? affinity : 1;
}

struct CpuLimits {
  int affinity = 0;
  int physical = 1;
  int quota = 0;
};

const CpuLimits& cpu_limits() {
  static const CpuLimits limits{affinity_cpu_count(), physical_or_logical_threads(),
                                quota_cpu_count()};
  return limits;
}

}  // namespace

bool cgroup_relative_path(const std::string& process_path,
                          const std::string& mount_root,
                          std::string& relative_path) {
  if (process_path.empty() || process_path.front() != '/' ||
      mount_root.empty() || mount_root.front() != '/')
    return false;
  std::string root = mount_root;
  while (root.size() > 1 && root.back() == '/') root.pop_back();
  if (root == "/") {
    relative_path = process_path.size() > 1 ? process_path.substr(1) : "";
    return true;
  }
  if (process_path == root) {
    relative_path.clear();
    return true;
  }
  if (process_path.size() <= root.size() ||
      process_path.compare(0, root.size(), root) != 0 ||
      process_path[root.size()] != '/')
    return false;
  relative_path = process_path.substr(root.size() + 1);
  return true;
}

int parse_cgroup_cpu_quota(const char* quota, long long period) {
  if (!quota || period <= 0 || std::string(quota) == "max") return 0;
  char* end = nullptr;
  errno = 0;
  const long long amount = std::strtoll(quota, &end, 10);
  if (end == quota || *end != '\0' || errno != 0 || amount <= 0) return 0;
  const long long count = std::max(1LL, amount / period);
  return static_cast<int>(std::min(count, static_cast<long long>(INT_MAX)));
}

ParallelPlan make_parallel_plan(long long requested, std::size_t count,
                                std::size_t min_items_per_thread,
                                int affinity_cpus, int hardware_cpus,
                                int quota_cpus, int preferred_threads) {
  if (requested < 1 || count == 0 || min_items_per_thread == 0 ||
      count < min_items_per_thread)
    return {};
  long long limit = requested;
  if (affinity_cpus > 0)
    limit = std::min(limit, static_cast<long long>(affinity_cpus));
  if (hardware_cpus > 0)
    limit = std::min(limit, static_cast<long long>(hardware_cpus));
  if (quota_cpus > 0)
    limit = std::min(limit, static_cast<long long>(quota_cpus));
  if (preferred_threads > 0)
    limit = std::min(limit, static_cast<long long>(preferred_threads));
  limit = std::min(limit, static_cast<long long>(INT_MAX));
  const std::size_t work_limit = count / min_items_per_thread;
  if (work_limit < static_cast<std::size_t>(limit))
    limit = static_cast<long long>(work_limit);
  if (limit < 2) return {};
  return {static_cast<int>(limit), true};
}

ParallelPlan make_configured_thread_plan(long long requested,
                                         int affinity_cpus, int hardware_cpus,
                                         int quota_cpus,
                                         int preferred_threads) {
  const ParallelPlan plan = make_parallel_plan(
      requested, std::numeric_limits<std::size_t>::max(), 1, affinity_cpus,
      hardware_cpus, quota_cpus, preferred_threads);
  // Keep the legacy S3 team size and S5 team size from diverging when an
  // explicit request exceeds S5's resource/preference cap. S5 remains serial
  // for that process configuration instead of repeatedly forming smaller
  // OpenMP teams than the shared S3_THREADS request.
  if (requested > plan.threads) return {};
  return plan;
}

int parse_thread_request(const char* text, int fallback) {
  const int safe_fallback = fallback > 0 ? fallback : 1;
  if (!text || !*text) return safe_fallback;
  char* end = nullptr;
  errno = 0;
  const long long parsed = std::strtoll(text, &end, 10);
  if (end == text || *end != '\0' || errno != 0 || parsed < 1 ||
      parsed > INT_MAX)
    return safe_fallback;
  return static_cast<int>(parsed);
}

int configured_threads() {
  static const int threads = [] {
    if (!openmp_available()) return 1;
    const char* env = std::getenv("S3_THREADS");
    const long long requested = parse_thread_request(env, 1);
    const CpuLimits& limits = cpu_limits();
    return make_configured_thread_plan(requested, limits.affinity,
                                       limits.physical, limits.quota)
        .threads;
  }();
  return threads;
}

WavefrontSchedule make_wavefront_schedule(
    const std::vector<std::size_t>& order,
    const std::vector<std::vector<std::size_t>>& dependencies) {
  const std::size_t count = order.size();
  if (dependencies.size() != count)
    throw std::invalid_argument("wavefront dependency count mismatch");
  const std::size_t missing = count;
  std::vector<std::size_t> position(count, missing);
  for (std::size_t p = 0; p < count; ++p) {
    const std::size_t item = order[p];
    if (item >= count || position[item] != missing)
      throw std::invalid_argument("wavefront order is not a permutation");
    position[item] = p;
  }
  std::vector<std::size_t> level(count, 0);
  std::size_t level_count = 0;
  for (std::size_t p = 0; p < count; ++p) {
    const std::size_t item = order[p];
    for (std::size_t dependency : dependencies[item]) {
      if (dependency >= count || position[dependency] >= p)
        throw std::invalid_argument("wavefront dependency violates serial order");
      level[item] = std::max(level[item], level[dependency] + 1);
    }
    level_count = std::max(level_count, level[item] + 1);
  }
  WavefrontSchedule schedule;
  schedule.serial_order = order;
  schedule.offsets.assign(level_count + 1, 0);
  for (std::size_t item : order) ++schedule.offsets[level[item] + 1];
  for (std::size_t l = 0; l < level_count; ++l)
    schedule.offsets[l + 1] += schedule.offsets[l];
  std::vector<std::size_t> next(schedule.offsets.begin(),
                                schedule.offsets.end() - 1);
  schedule.items.resize(count);
  for (std::size_t item : order)
    schedule.items[next[level[item]]++] = item;
  for (std::size_t l = 0; l < level_count; ++l)
    schedule.max_width =
        std::max(schedule.max_width, schedule.offsets[l + 1] - schedule.offsets[l]);
  return schedule;
}

namespace {
void invoke_wavefront(WavefrontCallback callback, void* context, int stage,
                      std::size_t item, std::exception_ptr& error) {
  try {
    callback(context, stage, item);
  } catch (...) {
#ifdef _OPENMP
#pragma omp critical(s5_wavefront_unexpected_error)
#endif
    {
      if (!error) error = std::current_exception();
    }
  }
}
}  // namespace

int parallel_two_wavefronts(const WavefrontSchedule& first,
                            const WavefrontSchedule& second,
                            long long requested,
                            std::size_t min_items_per_thread,
                            WavefrontCallback callback, void* context) {
  if (!callback) return 1;
  const std::size_t width = std::max(first.max_width, second.max_width);
  const CpuLimits& limits = cpu_limits();
  const ParallelPlan plan = make_parallel_plan(
      requested, width, min_items_per_thread, limits.affinity,
      limits.physical, limits.quota);
  if (!plan.parallel) {
    std::exception_ptr error;
    for (std::size_t item : first.serial_order)
      invoke_wavefront(callback, context, 0, item, error);
    for (std::size_t item : second.serial_order)
      invoke_wavefront(callback, context, 1, item, error);
    if (error) std::rethrow_exception(error);
    return 1;
  }
#ifdef _OPENMP
  if (omp_in_parallel()) {
    std::exception_ptr error;
    for (std::size_t item : first.serial_order)
      invoke_wavefront(callback, context, 0, item, error);
    for (std::size_t item : second.serial_order)
      invoke_wavefront(callback, context, 1, item, error);
    if (error) std::rethrow_exception(error);
    return 1;
  }
  std::exception_ptr error;
  int actual_workers = 1;
#pragma omp parallel num_threads(plan.threads) shared(error, actual_workers)
  {
#pragma omp single
    actual_workers = omp_get_num_threads();
    for (int stage = 0; stage < 2; ++stage) {
      const WavefrontSchedule& schedule = stage == 0 ? first : second;
      for (std::size_t level = 0; level + 1 < schedule.offsets.size(); ++level) {
        const std::size_t begin = schedule.offsets[level];
        const std::size_t end = schedule.offsets[level + 1];
        if (end - begin >= static_cast<std::size_t>(actual_workers)) {
#pragma omp for schedule(static)
          for (long long slot = static_cast<long long>(begin);
               slot < static_cast<long long>(end); ++slot)
            invoke_wavefront(callback, context, stage,
                             schedule.items[static_cast<std::size_t>(slot)], error);
        } else {
#pragma omp single
          for (std::size_t slot = begin; slot < end; ++slot)
            invoke_wavefront(callback, context, stage, schedule.items[slot], error);
        }
      }
    }
  }
  if (error) std::rethrow_exception(error);
  return actual_workers;
#else
  std::exception_ptr error;
  for (std::size_t item : first.serial_order)
    invoke_wavefront(callback, context, 0, item, error);
  for (std::size_t item : second.serial_order)
    invoke_wavefront(callback, context, 1, item, error);
  if (error) std::rethrow_exception(error);
  return 1;
#endif
}

bool openmp_available() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}

int parallel_chunks(std::size_t count, std::size_t min_items_per_thread,
                    long long requested, ChunkCallback callback, void* context) {
  if (!callback || count == 0) return 1;
  const CpuLimits& limits = cpu_limits();
  const ParallelPlan plan = make_parallel_plan(
      requested, count, min_items_per_thread, limits.affinity,
      limits.physical, limits.quota);
  if (!plan.parallel) {
    callback(context, 0, count);
    return 1;
  }
#ifdef _OPENMP
  // Do not create nested teams; S3's assembler may use the same requested
  // setting, but production calls it outside S5 chunk dispatches.
  if (omp_in_parallel()) {
    callback(context, 0, count);
    return 1;
  }
  std::exception_ptr error;
  int actual_workers = 1;
#pragma omp parallel num_threads(plan.threads) shared(error, actual_workers)
  {
    const int worker = omp_get_thread_num();
    const int workers = omp_get_num_threads();
#pragma omp single
    actual_workers = workers;
    const std::size_t begin = count * static_cast<std::size_t>(worker) /
                              static_cast<std::size_t>(workers);
    const std::size_t end = count * static_cast<std::size_t>(worker + 1) /
                            static_cast<std::size_t>(workers);
    try {
      callback(context, begin, end);
    } catch (...) {
#pragma omp critical(s5_parallel_unexpected_error)
      {
        if (!error) error = std::current_exception();
      }
    }
  }
  if (error) std::rethrow_exception(error);
  return actual_workers;
#else
  callback(context, 0, count);
  return 1;
#endif
}

}  // namespace s5::detail
