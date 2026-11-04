#pragma once
// files 構成は docs/conventions/cpp-style.md に従う(tests/smoke/include/smoke, tests/smoke/src)。
// 準備用 smoke(A4): ビルド・CTest・clang-format/clang-tidy・C++20 が生きていることを
// リポジトリ内で確認するための最小コード。ソルバー本体には含めない。
#include <array>

namespace smoke {
// 3 要素の和(std::format と共に tests/smoke/smoke_main.cpp で出力する)。
int sum3(const std::array<int, 3>& v);
} // namespace smoke
