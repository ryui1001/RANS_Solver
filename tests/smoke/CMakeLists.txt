# A4 準備用 smoke(手順書 docs/setup/phase2_completion_procedure.md A4)。
# 空のビルドディレクトリから CMake configure/build/CTest が通ることの検証用。
add_executable(smoke_sums
  smoke_main.cpp
  src/sum.cpp)
target_include_directories(smoke_sums PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

add_test(NAME smoke_sums COMMAND smoke_sums)
set_tests_properties(smoke_sums PROPERTIES
  PASS_REGULAR_EXPRESSION "sum=6")
