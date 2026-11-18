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
# S3 Euler verification kernel (additive): selectable Rusanov/Roe + Central
# diagnostic baseline, conservative residual, SSP-RK2, slip wall / periodic.
# S1/S2 source, public API and tests are unchanged. S3 criteria are the
# human-approved proposal document; results cite its SHA256, not a TOML edit.
# ---------------------------------------------------------------------------
add_library(s3_euler STATIC
  src/s3_euler/s3_flux.cpp
  src/s3_euler/s3_residual.cpp
  src/s3_euler/s3_parallel.cpp
  src/s3_euler/s3_time.cpp
  src/s3_euler/s3_mesh.cpp
  src/s3_euler/s3_verify.cpp
  src/s3_euler/s3_identity.cpp)
target_include_directories(s3_euler PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/s3_euler)
target_link_libraries(s3_euler PUBLIC s2_flux)

# OpenMP is optional and deliberately confined to s3_parallel.cpp, the only
# file with `#pragma omp` regions (S3_THREADS, default 1 = the historical serial
# run). Applying -fopenmp to the serial translation unit cost the default
# single-threaded path 2.8-3.5% (measured, see docs/s4_implementation.md), so
# only that one source gets the compile flags and only the runtime library is
# propagated. Without OpenMP the pragmas are ignored and the same loops run
# serially, bitwise identical.
find_package(OpenMP QUIET COMPONENTS CXX)
if(OpenMP_CXX_FOUND)
  separate_arguments(_s3_omp_flags NATIVE_COMMAND "${OpenMP_CXX_FLAGS}")
  set_source_files_properties(src/s3_euler/s3_parallel.cpp PROPERTIES
    COMPILE_OPTIONS "${_s3_omp_flags}")
  # Consumers must link the OpenMP runtime (GOMP_* live in libgomp): the runtime
  # library, plus the driver flag where a toolchain only provides it that way.
  # Neither is a compile option, so no other TU is compiled with -fopenmp.
  set_property(TARGET s3_euler APPEND PROPERTY
    INTERFACE_LINK_LIBRARIES "${OpenMP_CXX_LIBRARIES}")
  set_property(TARGET s3_euler APPEND PROPERTY
    INTERFACE_LINK_OPTIONS "${_s3_omp_flags}")
endif()

add_executable(s3_euler_cli src/s3_euler/s3_cli.cpp)
target_link_libraries(s3_euler_cli PRIVATE s3_euler)

# ---------------------------------------------------------------------------
# S5 compressible Navier-Stokes verification module (additive). Reuses the
# frozen S3 inviscid assembler through a reduced MeshView; adds viscous flux,
# no-slip/adiabatic/isothermal/moving walls, subsonic inflow/outflow, farfield,
# wall heat flux diagnostics, and explicit SSP-RK2 with diffusion limits.
# S1-S4 source, public API and tests are not modified.
# ---------------------------------------------------------------------------
add_library(s5_navier STATIC
  src/s5_navier/s5_mesh.cpp
  src/s5_navier/s5_operator.cpp
  src/s5_navier/s5_time.cpp
  src/s5_navier/s5_steady.cpp
  src/s5_navier/s5_newton.cpp
  src/s5_navier/s5_verify.cpp
  src/s5_navier/s5_blasius.cpp)
target_include_directories(s5_navier PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/s5_navier)
target_link_libraries(s5_navier PUBLIC s3_euler)

add_executable(s5_navier_cli src/s5_navier/s5_cli.cpp)
target_link_libraries(s5_navier_cli PRIVATE s5_navier)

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

# ---------------------------------------------------------------------------
# S3 tests: flux/time/residual unit tests, harness smoke and the Python
# acceptance driver. `ctest -L s3` must run them all without skips (S3-P-01).
# The approved criteria document is READ ONLY; its SHA256 is cited in results.
# ---------------------------------------------------------------------------
foreach(t s3_flux_tests)
  add_executable(${t} tests/unit/${t}.cpp)
  target_link_libraries(${t} PRIVATE s3_euler)
  add_test(NAME ${t} COMMAND ${t})
  set_tests_properties(${t} PROPERTIES
    LABELS s3 PASS_REGULAR_EXPRESSION "ALL PASS")
endforeach()
# Review additions: reconstruction/contact-sensor and cached-step checks.
foreach(t s3_reconstruct_tests s3_stable_dt_tests)
  add_executable(${t} tests/unit/${t}.cpp)
  target_link_libraries(${t} PRIVATE s3_euler)
  add_test(NAME ${t} COMMAND ${t})
  set_tests_properties(${t} PROPERTIES
    LABELS s3 PASS_REGULAR_EXPRESSION "ALL PASS")
endforeach()
add_executable(s3_time_tests tests/unit/s3_time_tests.cpp)
target_link_libraries(s3_time_tests PRIVATE s3_euler)
add_test(NAME s3_time_tests COMMAND s3_time_tests)
set_tests_properties(s3_time_tests PROPERTIES
  LABELS s3 PASS_REGULAR_EXPRESSION "ALL PASS")

add_executable(s3_residual_tests tests/unit/s3_residual_tests.cpp)
target_link_libraries(s3_residual_tests PRIVATE s3_euler)
add_executable(s3_verify_tests tests/unit/s3_verify_tests.cpp)
target_link_libraries(s3_verify_tests PRIVATE s3_euler)

# Self-contained fixture for `ctest -L s3` in a fresh build tree.
add_test(NAME s3_unit_cube_fixture
  COMMAND s1_fixture_builder --mesh ${S1_FIX}/meshes/unit_cube.msh
          --out ${S1_BIN}/unit_cube_s3.cgns)
set_tests_properties(s3_unit_cube_fixture PROPERTIES
  LABELS s3 FIXTURES_SETUP s3_unit_cube)

add_test(NAME s3_residual_tests_cli
  COMMAND s3_residual_tests ${S1_BIN}/unit_cube_s3.cgns)
set_tests_properties(s3_residual_tests_cli PROPERTIES
  LABELS s3 PASS_REGULAR_EXPRESSION "ALL PASS"
  FIXTURES_REQUIRED s3_unit_cube)

add_test(NAME s3_verify_tests COMMAND s3_verify_tests ${S1_BIN}/unit_cube_s3.cgns)
set_tests_properties(s3_verify_tests PROPERTIES
  LABELS s3 PASS_REGULAR_EXPRESSION "ALL PASS"
  FIXTURES_REQUIRED s3_unit_cube)

file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../results/S3)

add_test(NAME s3_identity_cli
  COMMAND s3_euler_cli identity --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S3/identity.json)
set_tests_properties(s3_identity_cli PROPERTIES
  LABELS s3 PASS_REGULAR_EXPRESSION "\"S3-I-01\": \\{\"pass\": true")

add_test(NAME s3_verification_full
  COMMAND s3_euler_cli verify --unit-cube ${S1_BIN}/unit_cube_s3.cgns
          --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S3/verify.json)
set_tests_properties(s3_verification_full PROPERTIES
  LABELS s3 FIXTURES_REQUIRED s3_unit_cube
  PASS_REGULAR_EXPRESSION "\"scheme_default\": \"none\"")

add_test(NAME s3_harness_smoke
  COMMAND s3_euler_cli verify --unit-cube ${S1_BIN}/unit_cube_s3.cgns
          --max-grid 32)
set_tests_properties(s3_harness_smoke PROPERTIES
  LABELS s3 FIXTURES_REQUIRED s3_unit_cube
  PASS_REGULAR_EXPRESSION "\"scheme_default\": \"none\"")

# The full approved-grid acceptance driver (tests/s3/acceptance.py) is run as
# the S3 criteria gate after `ctest -L s3`; it is not registered recursively.

# ---------------------------------------------------------------------------
# S4 tests: least-squares gradient, MUSCL2, Venkatakrishnan limiter, scalar
# boundedness and the S4 verification/identity records. Additive only; S3
# remains selectable and keeps its own tests and gate.
# ---------------------------------------------------------------------------
foreach(t s4_reconstruct_tests s4_limiter_boundedness_tests)
  add_executable(${t} tests/unit/${t}.cpp)
  target_link_libraries(${t} PRIVATE s3_euler)
  add_test(NAME ${t} COMMAND ${t})
  set_tests_properties(${t} PROPERTIES
    LABELS s4 PASS_REGULAR_EXPRESSION "ALL PASS")
endforeach()

add_executable(s4_v5_nonlinear_tests tests/unit/s4_v5_nonlinear_tests.cpp)
target_link_libraries(s4_v5_nonlinear_tests PRIVATE s3_euler)
add_test(NAME s4_v5_nonlinear_tests COMMAND s4_v5_nonlinear_tests)
set_tests_properties(s4_v5_nonlinear_tests PROPERTIES
  LABELS s4 PASS_REGULAR_EXPRESSION "ALL PASS")

file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../results/S4)

add_test(NAME s4_identity_cli
  COMMAND s3_euler_cli s4-identity --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S4/identity.json)
set_tests_properties(s4_identity_cli PROPERTIES
  LABELS s4 PASS_REGULAR_EXPRESSION "\"S4-I-01\": \\{\"pass\": true")

add_test(NAME s4_scalar_advection_cli
  COMMAND s3_euler_cli s4-scalar-advection --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S4/scalar_advection.json)
set_tests_properties(s4_scalar_advection_cli PROPERTIES
  LABELS s4 PASS_REGULAR_EXPRESSION "\"stage\": \"S4-C-01\"")

add_test(NAME s4_verification_full
  COMMAND s3_euler_cli verify --recon MUSCL2
          --limiter vk-eps --upwind-bound off
          --unit-cube ${S1_BIN}/unit_cube_s3.cgns
          --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S4/verify.json)
set_tests_properties(s4_verification_full PROPERTIES
  LABELS s4 FIXTURES_REQUIRED s3_unit_cube
  PASS_REGULAR_EXPRESSION "\"scheme_default\": \"none\"")

# The full approved-grid S4 acceptance driver (tests/s3/acceptance.py
# --stage s4) is run after `ctest -L s4`; it is not registered recursively.

# ---------------------------------------------------------------------------
# S5 tests: viscous kernels, mesh/periodic pairing, boundary-flux operator and
# the identity/cases/MMS/Blasius verification records. Additive only; S1-S4
# remain selectable and keep their own tests and gates.
# ---------------------------------------------------------------------------
foreach(t s5_kernel_tests s5_mesh_tests s5_operator_tests)
  add_executable(${t} tests/unit/${t}.cpp)
  target_link_libraries(${t} PRIVATE s5_navier)
  add_test(NAME ${t} COMMAND ${t})
  set_tests_properties(${t} PROPERTIES
    LABELS s5 PASS_REGULAR_EXPRESSION "ALL PASS")
endforeach()

add_executable(s5_newton_operator_tests tests/unit/s5_newton_operator_tests.cpp)
target_link_libraries(s5_newton_operator_tests PRIVATE s5_navier)
add_test(NAME s5_newton_operator_tests COMMAND s5_newton_operator_tests)
set_tests_properties(s5_newton_operator_tests PROPERTIES
  LABELS s5 PASS_REGULAR_EXPRESSION "ALL PASS")

add_executable(s5_newton_scaling_tests tests/unit/s5_newton_scaling_tests.cpp)
target_link_libraries(s5_newton_scaling_tests PRIVATE s5_navier)
add_test(NAME s5_newton_scaling_tests COMMAND s5_newton_scaling_tests)
set_tests_properties(s5_newton_scaling_tests PROPERTIES
  LABELS s5 PASS_REGULAR_EXPRESSION "ALL PASS")

add_executable(s5_blasius_seq_tests tests/unit/s5_blasius_seq_tests.cpp)
target_link_libraries(s5_blasius_seq_tests PRIVATE s5_navier)
add_test(NAME s5_blasius_seq_tests COMMAND s5_blasius_seq_tests)
set_tests_properties(s5_blasius_seq_tests PROPERTIES
  LABELS s5 PASS_REGULAR_EXPRESSION "ALL PASS")

file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../results/S5)

add_test(NAME s5_identity_cli
  COMMAND s5_navier_cli identity
          --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S5/identity.json)
set_tests_properties(s5_identity_cli PROPERTIES
  LABELS s5 PASS_REGULAR_EXPRESSION "\"exact_zero\":true")

add_test(NAME s5_mms_cli
  COMMAND s5_navier_cli mms
          --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S5/mms.json)
set_tests_properties(s5_mms_cli PROPERTIES
  LABELS s5 PASS_REGULAR_EXPRESSION "\"p_obs\":1.99")

# The full cases/Blasius runs are long (explicit pseudo-time to a residual
# gate). They are the actual measurements, so they are kept off the fast
# `ctest -L s5` label and run explicitly or through acceptance.py.
add_test(NAME s5_cases_cli
  COMMAND ${CMAKE_COMMAND} -E env S5_VERIFY_CAP=8000
          $<TARGET_FILE:s5_navier_cli> cases
          --out ${CMAKE_CURRENT_SOURCE_DIR}/../results/S5/cases.json)
set_tests_properties(s5_cases_cli PROPERTIES
  LABELS s5 PASS_REGULAR_EXPRESSION "\"state_unchanged\":true")

# Fast smoke check only (boundary tagging): a 40-step run cannot converge, so it
# must NOT overwrite the real measurement evidence in results/S5/blasius.json.
# The full converged Blasius measurement is produced separately and saved to
# results/S5/blasius.json (see acceptance.py inputs / P-01).
add_test(NAME s5_blasius_cli
  COMMAND ${CMAKE_COMMAND} -E env S5_BLAS_MAXSTEPS=40
          $<TARGET_FILE:s5_navier_cli> blasius
          --dataset ${CMAKE_CURRENT_SOURCE_DIR}/../datasets/benchmarks/nasa_grc_laminar_flat_plate
          --out ${CMAKE_CURRENT_BINARY_DIR}/blasius_smoke.json)
set_tests_properties(s5_blasius_cli PROPERTIES
  LABELS s5 PASS_REGULAR_EXPRESSION "\"wrong_tags\":0")

find_package(Python3 COMPONENTS Interpreter REQUIRED)
add_test(NAME s5_blasius_grid_labels
  COMMAND ${Python3_EXECUTABLE}
          ${CMAKE_CURRENT_SOURCE_DIR}/tests/unit/test_blasius_grid_labels.py
          $<TARGET_FILE:s5_navier_cli>
          ${CMAKE_CURRENT_SOURCE_DIR}/../datasets/benchmarks/nasa_grc_laminar_flat_plate
          ${CMAKE_CURRENT_BINARY_DIR}/blasius_grid_labels.json)
set_tests_properties(s5_blasius_grid_labels PROPERTIES
  LABELS s5
  PASS_REGULAR_EXPRESSION "PASS: reference/C-06 labels follow the finest grid"
  TIMEOUT 200)

# Synthetic-data regression for the independent S5-R-07 acceptance gate.
# It does not read or overwrite shared measurement results.
add_test(NAME s5_r07_acceptance_regression
  COMMAND ${Python3_EXECUTABLE} -B
          ${CMAKE_CURRENT_SOURCE_DIR}/tests/s5/test_r07_acceptance.py)
set_tests_properties(s5_r07_acceptance_regression PROPERTIES LABELS s5)

# The full S5 acceptance driver (programs/tests/s5/acceptance.py) re-reads the
# saved JSON and the criteria hash; it is run after `ctest -L s5` and is not
# registered recursively.

# ---------------------------------------------------------------------------
# Modular RANS Solver Library (include/rans/, src/) and Integration Gates
# ---------------------------------------------------------------------------
add_library(rans_solver_lib STATIC
  src/core/state.cpp
  src/core/ideal_gas.cpp
  src/core/workspace.cpp
  src/mesh/mesh.cpp
  src/mesh/cgns_reader.cpp
  src/mesh/box_generator.cpp
  src/mesh/flat_plate_generator.cpp
  src/flux/inviscid_flux.cpp
  src/flux/rusanov_flux.cpp
  src/flux/roe_flux.cpp
  src/recon/slope_limiter.cpp
  src/recon/reconstructor.cpp
  src/bc/boundary_condition.cpp
  src/bc/wall_bc.cpp
  src/bc/farfield_bc.cpp
  src/terms/inviscid_term.cpp
  src/terms/source_term.cpp
  src/terms/time_term.cpp
  src/terms/viscous_term.cpp
  src/model/molecular_viscosity.cpp
  src/model/turbulence_model.cpp
  src/grad/gradient_evaluator.cpp
  src/time/time_integrator.cpp
  src/time/ssprk2_integrator.cpp
  src/time/lusgs_integrator.cpp
  src/solver/equation_system.cpp
  src/solver/solver.cpp)
target_include_directories(rans_solver_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(rans_solver_lib PUBLIC CGNS::cgns m)

foreach(gate_name s1_mesh_gate s2_s3_euler_gate s4_muscl_gate s5_navier_gate)
  add_executable(${gate_name} tests/gates/${gate_name}.cpp)
  target_link_libraries(${gate_name} PRIVATE rans_solver_lib)
  add_test(NAME ${gate_name} COMMAND ${gate_name})
  set_tests_properties(${gate_name} PROPERTIES LABELS "gate")
endforeach()
