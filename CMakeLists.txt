# RANS_Solver 最小 CMake フレームワーク。
# ソルバーターゲット本体は次のフェーズで追加する(OpenSpec 仕様先行)。
# ここではビルド・CTest パイプラインが生きていることを検証する smoke テストのみ。
cmake_minimum_required(VERSION 3.20)
project(rans_solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ソルバー実装時: src/rans を有効化し、include/rans を公開ヘッダとして登録する。
# add_subdirectory(src/rans)
# target_include_directories(rans PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/include)

enable_testing()
add_subdirectory(tests/smoke)
add_test(NAME harness_smoke COMMAND ${CMAKE_COMMAND} -E echo "harness ok")
set_tests_properties(harness_smoke PROPERTIES
  PASS_REGULAR_EXPRESSION "harness ok")
set_property(TEST harness_smoke PROPERTY LABELS harness)
