// docs/conventions/cpp-style.md 参照: snake_case 関数、std::array 優先、整数演算。
#include "smoke/sum.hpp"

#include <numeric>

namespace smoke {
int sum3(const std::array<int, 3>& v) {
    return std::accumulate(v.begin(), v.end(), 0);
}
} // namespace smoke
