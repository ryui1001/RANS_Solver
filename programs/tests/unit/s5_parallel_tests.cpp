// S5 parallel runtime policy and chunk partitioning tests.
#include <cstdio>
#include <atomic>
#include <limits>
#include <stdexcept>
#include <vector>

#include "s5_parallel.hpp"

#define CHECK(expr) check((expr), #expr, __LINE__)

namespace {
int failures = 0;

void check(bool ok, const char* expr, int line) {
  if (!ok) {
    ++failures;
    std::printf("FAIL s5_parallel_tests.cpp:%d: %s\n", line, expr);
  }
}

void test_policy_caps_to_resources_and_work() {
  using s5::detail::make_parallel_plan;
  auto p = make_parallel_plan(16, 4096, 128, 8, 12, 3);
  CHECK(p.threads == 3);
  CHECK(p.parallel);

  p = make_parallel_plan(16, 4096, 128, 8, 12, 0, 0);
  CHECK(p.threads == 8);

  p = make_parallel_plan(0, 4096, 128, 8, 12, 3);
  CHECK(p.threads == 1);
  CHECK(!p.parallel);

  p = make_parallel_plan(8, 127, 128, 8, 12, 0);
  CHECK(p.threads == 1);
  CHECK(!p.parallel);

  p = make_parallel_plan(8, 4096, 128, 8, 8, 0);
  CHECK(p.threads == 4);
  CHECK(p.parallel);

  p = make_parallel_plan(8, std::numeric_limits<std::size_t>::max(), 1,
                         8, 8, 0);
  CHECK(p.threads == 4);
  CHECK(p.parallel);

  p = make_parallel_plan(std::numeric_limits<long long>::max(),
                         std::numeric_limits<std::size_t>::max(), 1,
                         0, 0, 0, 0);
  CHECK(p.threads == std::numeric_limits<int>::max());
  CHECK(p.parallel);

  p = make_parallel_plan(8, 0, 128, 8, 12, 0);
  CHECK(p.threads == 1);
  CHECK(!p.parallel);
}

void test_configured_policy_falls_back_when_request_exceeds_s5_cap() {
  using s5::detail::make_configured_thread_plan;
  auto p = make_configured_thread_plan(8, 4, 8, 0, 4);
  CHECK(p.threads == 1);
  CHECK(!p.parallel);

  p = make_configured_thread_plan(4, 4, 8, 0, 4);
  CHECK(p.threads == 4);
  CHECK(p.parallel);

  p = make_configured_thread_plan(4, 2, 8, 0, 4);
  CHECK(p.threads == 1);
  CHECK(!p.parallel);

  p = make_configured_thread_plan(1, 4, 8, 0, 4);
  CHECK(p.threads == 1);
  CHECK(!p.parallel);
}

void test_request_parser_falls_back_safely() {
  using s5::detail::parse_thread_request;
  CHECK(parse_thread_request(nullptr, 1) == 1);
  CHECK(parse_thread_request("4", 1) == 4);
  CHECK(parse_thread_request("0", 1) == 1);
  CHECK(parse_thread_request("-9", 1) == 1);
  CHECK(parse_thread_request("4workers", 1) == 1);
  CHECK(parse_thread_request("999999999999999999999999", 1) == 1);
  if (!s5::detail::openmp_available())
    CHECK(s5::detail::configured_threads() == 1);
}

void test_cgroup_path_mapping_and_quota_parser() {
  using s5::detail::cgroup_relative_path;
  using s5::detail::parse_cgroup_cpu_quota;
  std::string relative;
  CHECK(cgroup_relative_path("/user.slice/user-1001/app", "/", relative));
  CHECK(relative == "user.slice/user-1001/app");
  CHECK(cgroup_relative_path("/user.slice/user-1001/app", "/user.slice",
                             relative));
  CHECK(relative == "user-1001/app");
  CHECK(!cgroup_relative_path("/other/user", "/user.slice", relative));

  CHECK(parse_cgroup_cpu_quota("max", 100000) == 0);
  CHECK(parse_cgroup_cpu_quota("250000", 100000) == 2);
  CHECK(parse_cgroup_cpu_quota("150000", 100000) == 1);
  CHECK(parse_cgroup_cpu_quota("50000", 100000) == 1);
  CHECK(parse_cgroup_cpu_quota("not-a-number", 100000) == 0);
}

struct VisitContext {
  std::vector<int> visits;
};

void visit_chunk(void* opaque, std::size_t begin, std::size_t end) {
  auto& context = *static_cast<VisitContext*>(opaque);
  for (std::size_t i = begin; i < end; ++i) ++context.visits[i];
}

void forbidden_chunk(void*, std::size_t, std::size_t) {
  CHECK(false);
}

void test_chunks_cover_each_item_once_and_small_ranges_stay_serial() {
  using s5::detail::parallel_chunks;
  VisitContext context{std::vector<int>(4096, 0)};
  const int workers = parallel_chunks(context.visits.size(), 64, 4,
                                      visit_chunk, &context);
  CHECK(workers >= 1 && workers <= 4);
  for (int count : context.visits) CHECK(count == 1);

  CHECK(parallel_chunks(0, 1, 4, forbidden_chunk, nullptr) == 1);
  VisitContext tiny{std::vector<int>(8, 0)};
  CHECK(parallel_chunks(tiny.visits.size(), 16, 4, visit_chunk, &tiny) == 1);
  for (int count : tiny.visits) CHECK(count == 1);
}

struct WavefrontContext {
  const std::vector<std::vector<std::size_t>>* dependencies = nullptr;
  std::vector<int> first;
  std::vector<int> second;
  std::atomic<int> dependency_errors{0};
};

void visit_wavefront(void* opaque, int stage, std::size_t item) {
  auto& context = *static_cast<WavefrontContext*>(opaque);
  std::vector<int>& done = stage == 0 ? context.first : context.second;
  for (std::size_t dependency : (*context.dependencies)[item])
    if (done[dependency] == 0) ++context.dependency_errors;
  done[item] = 1;
}

void test_level_schedule_and_persistent_sweep_barriers() {
  using s5::detail::make_wavefront_schedule;
  using s5::detail::parallel_two_wavefronts;
  const std::vector<std::size_t> order{0, 1, 2, 3, 4, 5};
  std::vector<std::vector<std::size_t>> dependencies(6);
  dependencies[1] = {0};
  dependencies[2] = {0};
  dependencies[3] = {1, 2};
  dependencies[4] = {2};
  dependencies[5] = {3, 4};
  const auto schedule = make_wavefront_schedule(order, dependencies);
  CHECK(schedule.offsets.size() == 5);
  CHECK(schedule.offsets[0] == 0 && schedule.offsets[1] == 1);
  CHECK(schedule.offsets[2] == 3 && schedule.offsets[3] == 5);
  CHECK(schedule.offsets[4] == 6);
  CHECK(schedule.max_width == 2);

  WavefrontContext context;
  context.dependencies = &dependencies;
  context.first.assign(order.size(), 0);
  context.second.assign(order.size(), 0);
  const int workers = parallel_two_wavefronts(schedule, schedule, 4, 1,
                                             visit_wavefront, &context);
  CHECK(workers >= 1 && workers <= 4);
  CHECK(context.dependency_errors.load() == 0);
  for (int done : context.first) CHECK(done == 1);
  for (int done : context.second) CHECK(done == 1);

  std::vector<std::vector<std::size_t>> invalid(2);
  invalid[0] = {1};
  bool rejected = false;
  try {
    (void)make_wavefront_schedule({0, 1}, invalid);
  } catch (const std::invalid_argument&) {
    rejected = true;
  }
  CHECK(rejected);
}

struct NestedContext {
  std::atomic<int> inner_visits{0};
  std::atomic<int> bad_worker_count{0};
};

void count_inner(void* opaque, std::size_t begin, std::size_t end) {
  auto& context = *static_cast<NestedContext*>(opaque);
  context.inner_visits.fetch_add(static_cast<int>(end - begin));
}

void dispatch_nested(void* opaque, std::size_t, std::size_t) {
  auto& context = *static_cast<NestedContext*>(opaque);
  const int workers = s5::detail::parallel_chunks(8, 1, 4, count_inner, &context);
  if (workers != 1) ++context.bad_worker_count;
}

void test_nested_parallel_request_falls_back_to_serial_inner_loop() {
  NestedContext context;
  const int outer_workers =
      s5::detail::parallel_chunks(4096, 64, 4, dispatch_nested, &context);
  CHECK(outer_workers >= 1 && outer_workers <= 4);
  CHECK(context.inner_visits == outer_workers * 8);
  CHECK(context.bad_worker_count == 0);
}
}  // namespace

int main() {
  test_policy_caps_to_resources_and_work();
  test_configured_policy_falls_back_when_request_exceeds_s5_cap();
  test_request_parser_falls_back_safely();
  test_cgroup_path_mapping_and_quota_parser();
  test_chunks_cover_each_item_once_and_small_ranges_stay_serial();
  test_level_schedule_and_persistent_sweep_barriers();
  test_nested_parallel_request_falls_back_to_serial_inner_loop();
  if (failures) return 1;
  std::puts("ALL PASS");
  return 0;
}
