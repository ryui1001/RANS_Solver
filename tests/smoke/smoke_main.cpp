// 参考: /tmp/opencode/smoke/hello.cpp をプロジェクト内へ移設したもの(手順書 A4)。
// C++20(std::format, CTAD)のスモーク。CTest で PASS_REGULAR_EXPRESSION は "sum=6"。
// std::format は std::format_error を投げ得るため main で catch する
// (clang-tidy bugprone-exception-escape 対応。main は暗黙 noexcept)。
#include <array>
#include <cstdio>
#include <format>

#include "smoke/sum.hpp"

int main() {
    try {
        std::array v{1, 2, 3};
        std::printf("%s\n", std::format("sum={}", smoke::sum3(v)).c_str());
    } catch (const std::exception&) {
        return 1;
    }
    return 0;
}
