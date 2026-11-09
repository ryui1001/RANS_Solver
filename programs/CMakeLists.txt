# RANS_Solver CMake framework.
# S1 mesh-IO phase: s1_mesh library + s1_mesh_cli + fixture builder + CTest.
# Smoke tests are kept from the harness phase.
cmake_minimum_required(VERSION 3.20)
project(rans_solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ---------------------------------------------------------------------------
# CGNS 4.5.0 (built from the supplied official source under <repo>/build,
# ADF-only, CGNS_64BIT=1). Not vendored into Git; path overridable via -DCGNS_DIR.
# ---------------------------------------------------------------------------
set(CGNS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../build/cgns-bld"
    CACHE PATH "CGNS build tree (contains src/libcgns.a)")
set(CGNS_SRC_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../build/CGNS-4.5.0/src"
    CACHE PATH "CGNS source src/ (cgnslib.h etc.)")
find_file(CGNS_LIB libcgns.a PATHS "${CGNS_DIR}/src" NO_DEFAULT_PATH REQUIRED)
find_file(CGNS_HDR cgnslib.h PATHS "${CGNS_SRC_DIR}" NO_DEFAULT_PATH REQUIRED)
get_filename_component(CGNS_INC "${CGNS_HDR}" DIRECTORY)
# cgnstypes.h is generated into the build tree when building out-of-source.
find_file(CGNS_TYPES cgnstypes.h PATHS "${CGNS_DIR}/src" NO_DEFAULT_PATH REQUIRED)
get_filename_component(CGNS_BIN_INC "${CGNS_TYPES}" DIRECTORY)
add_library(CGNS::cgns STATIC IMPORTED)
set_target_properties(CGNS::cgns PROPERTIES
  IMPORTED_LOCATION "${CGNS_LIB}"
  INTERFACE_INCLUDE_DIRECTORIES "${CGNS_INC};${CGNS_BIN_INC}")

# ---------------------------------------------------------------------------
# S1 mesh-IO library + CLI
# ---------------------------------------------------------------------------
add_library(s1_mesh STATIC
  src/s1_mesh/s1_read.cpp
  src/s1_mesh/s1_geom.cpp
  src/s1_mesh/s1_bc.cpp
  src/s1_mesh/s1_fixture.cpp)
target_include_directories(s1_mesh PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/s1_mesh)
target_link_libraries(s1_mesh PUBLIC CGNS::cgns m)

add_executable(s1_mesh_cli src/s1_mesh/s1_cli.cpp)
target_link_libraries(s1_mesh_cli PRIVATE s1_mesh)

add_executable(s1_fixture_builder tests/s1/tools/build_fixture_cases.cpp)
target_link_libraries(s1_fixture_builder PRIVATE CGNS::cgns m)

# ---------------------------------------------------------------------------
# S2 conservative state / EOS / zeroth-order interface flux (additive).
# S1 source and tests are not modified. Criteria remain draft/pending.
# ---------------------------------------------------------------------------
add_library(s2_flux STATIC
  src/s2_flux/s2_state.cpp
  src/s2_flux/s2_flux.cpp
  src/s2_flux/s2_mesh_view.cpp)
target_include_directories(s2_flux PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/s2_flux)
target_link_libraries(s2_flux PUBLIC s1_mesh m)

# ---------------------------------------------------------------------------
# Tests: smoke (harness) + S1 functional/negative via the real CLI.
# CTest here needs no TMR data (fixtures are built into the binary dir);
# TMR-level checks live in tests/s1/acceptance.py (gate step 4).
# ---------------------------------------------------------------------------
enable_testing()
add_subdirectory(tests/smoke)
add_test(NAME harness_smoke COMMAND ${CMAKE_COMMAND} -E echo "harness ok")
set_tests_properties(harness_smoke PROPERTIES
  PASS_REGULAR_EXPRESSION "harness ok")
set_property(TEST harness_smoke PROPERTY LABELS harness)

set(S1_FIX ${CMAKE_CURRENT_SOURCE_DIR}/tests/s1/fixtures)
set(S1_BIN ${CMAKE_CURRENT_BINARY_DIR}/s1_work)
file(MAKE_DIRECTORY ${S1_BIN})

# Build fixture CGNS files from the .msh descriptions (real CGNS writer path).
foreach(m unit_cube right_tet sliver_tet warped_hex shear_hex
          interior_pair_hexes interior_pair_tets)
  add_test(NAME s1_fixture_${m}
    COMMAND s1_fixture_builder --mesh ${S1_FIX}/meshes/${m}.msh
            --out ${S1_BIN}/${m}.cgns)
  set_tests_properties(s1_fixture_${m} PROPERTIES LABELS s1)
endforeach()

# Positive CLI path on fixtures: info reads back the counts the builder wrote.
add_test(NAME s1_cli_info_hex
  COMMAND s1_mesh_cli info --input ${S1_BIN}/unit_cube.cgns)
add_test(NAME s1_cli_info_tet
  COMMAND s1_mesh_cli info --input ${S1_BIN}/right_tet.cgns)
set_tests_properties(s1_cli_info_hex s1_cli_info_tet PROPERTIES
  LABELS s1 PASS_REGULAR_EXPRESSION "\"ok\": true")

# Topology + geometry on the two-cell interior fixtures (shared-face census).
add_test(NAME s1_cli_topology_pair
  COMMAND s1_mesh_cli topology --input ${S1_BIN}/interior_pair_hexes.cgns)
add_test(NAME s1_cli_geometry_pair
  COMMAND s1_mesh_cli geometry --input ${S1_BIN}/interior_pair_tets.cgns)
set_tests_properties(s1_cli_topology_pair s1_cli_geometry_pair PROPERTIES
  LABELS s1 PASS_REGULAR_EXPRESSION "\"ok\": true")

# Roundtrip: internal model -> CGNS -> re-read bitwise identical (R1).
add_test(NAME s1_cli_roundtrip
  COMMAND s1_mesh_cli roundtrip --input ${S1_BIN}/warped_hex.cgns
          --out ${S1_BIN}/warped_hex_rt.cgns)
set_tests_properties(s1_cli_roundtrip PROPERTIES
  LABELS s1 PASS_REGULAR_EXPRESSION "\"identical\": true")

# Negative: missing file -> structured error, exit 1.
add_test(NAME s1_cli_neg_missing
  COMMAND s1_mesh_cli info --input ${S1_BIN}/does_not_exist.cgns)
set_tests_properties(s1_cli_neg_missing PROPERTIES
  LABELS s1 WILL_FAIL TRUE)

# Negative: usage error -> exit 2 (WILL_FAIL covers nonzero).
add_test(NAME s1_cli_neg_usage
  COMMAND s1_mesh_cli info)
set_tests_properties(s1_cli_neg_usage PROPERTIES
  LABELS s1 WILL_FAIL TRUE)

# ---------------------------------------------------------------------------
# S2 tests: state/EOS, flux properties, mesh-view integration, residual.
# Proposed tolerances are test values pending human criteria approval.
# ---------------------------------------------------------------------------
foreach(t s2_state_tests s2_flux_tests s2_residual_tests)
  add_executable(${t} tests/unit/${t}.cpp)
  target_link_libraries(${t} PRIVATE s2_flux)
  add_test(NAME ${t} COMMAND ${t})
  set_tests_properties(${t} PROPERTIES
    LABELS s2 PASS_REGULAR_EXPRESSION "ALL PASS")
endforeach()

add_executable(s2_mesh_view_tests tests/unit/s2_mesh_view_tests.cpp)
target_link_libraries(s2_mesh_view_tests PRIVATE s2_flux)

# Self-contained CTest fixture setup for the S2 mesh-view test: `ctest -L s2`
# must work in a fresh build directory without running the unfiltered suite
# first. These setup tests write the same files as the S1 fixture tests.
foreach(m interior_pair_hexes interior_pair_tets unit_cube)
  add_test(NAME s2_fixture_${m}
    COMMAND s1_fixture_builder --mesh ${S1_FIX}/meshes/${m}.msh
            --out ${S1_BIN}/${m}.cgns)
  set_tests_properties(s2_fixture_${m} PROPERTIES
    LABELS s2 FIXTURES_SETUP s2_mesh_fixtures)
endforeach()

add_test(NAME s2_mesh_view_tests
  COMMAND s2_mesh_view_tests
          ${S1_BIN}/interior_pair_hexes.cgns
          ${S1_BIN}/interior_pair_tets.cgns
          ${S1_BIN}/unit_cube.cgns)
set_tests_properties(s2_mesh_view_tests PROPERTIES
  LABELS s2 PASS_REGULAR_EXPRESSION "ALL PASS"
  FIXTURES_REQUIRED s2_mesh_fixtures)
