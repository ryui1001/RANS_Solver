#pragma once
// Tiny test helper for S2 CTest binaries (test-only code).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace s2test {

inline int failures = 0;

inline void check(bool ok, const char* expr, const char* file, int line) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s\n", file, line, expr);
  }
}

inline void check_near(double a, double b, double rel, const char* expr,
                       const char* file, int line) {
  const double scale = std::fmax(std::fabs(a), std::fabs(b));
  const double err = std::fabs(a - b);
  const bool ok = (scale == 0.0) ? (err == 0.0) : (err <= rel * scale);
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s (a=%.17g b=%.17g err=%.3g rel=%.3g)\n", file,
                line, expr, a, b, err, rel);
  }
}

inline void summary(const char* name) {
  if (failures == 0)
    std::printf("ALL PASS %s\n", name);
  else
    std::printf("%d FAILURE(S) %s\n", failures, name);
}

}  // namespace s2test

#define CHECK(cond) \
  ::s2test::check((cond), #cond, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, rel) \
  ::s2test::check_near((a), (b), (rel), #a " ~ " #b, __FILE__, __LINE__)
#define CHECK_EQ(a, b) ::s2test::check((a) == (b), #a " == " #b, __FILE__, __LINE__)
