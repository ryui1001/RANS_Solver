cmake_minimum_required(VERSION 3.20)
project(rans_solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# コンパイラ / プラットフォーム固有の調整:
#   /utf-8            … 日本語コメント・文字列を UTF-8 として解釈（MSVC）
#   _USE_MATH_DEFINES … Windows CRT の <cmath> で M_PI を有効化
#   NOMINMAX          … Windows ヘッダの min/max マクロ衝突回避
if(MSVC)
  add_compile_options(/utf-8)
endif()
if(WIN32)
  # Windows の CRT（MSVC / clang 共通）では M_PI に _USE_MATH_DEFINES が必要。
  add_compile_definitions(_USE_MATH_DEFINES NOMINMAX _CRT_SECURE_NO_WARNINGS)
endif()

# ---------------------------------------------------------------------------
# CGNS 4.5.0 (ADF-only static library under <repo>/build)
# ---------------------------------------------------------------------------
set(CGNS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../build/cgns-bld"
    CACHE PATH "CGNS build tree (contains src/libcgns.a)")
set(CGNS_SRC_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../build/CGNS-4.5.0/src"
    CACHE PATH "CGNS source src/ (cgnslib.h etc.)")
# Linux/MinGW は libcgns.a、MSVC は cgns.lib を出力する（CGNS 4.5.0 の
# cgns_static はプラットフォーム既定の接頭辞・拡張子に従う）。
find_file(CGNS_LIB NAMES libcgns.a cgns.lib libcgns.lib cgns.a
          PATHS "${CGNS_DIR}/src" NO_DEFAULT_PATH REQUIRED)
find_file(CGNS_HDR cgnslib.h PATHS "${CGNS_SRC_DIR}" NO_DEFAULT_PATH REQUIRED)
get_filename_component(CGNS_INC "${CGNS_HDR}" DIRECTORY)
find_file(CGNS_TYPES cgnstypes.h PATHS "${CGNS_DIR}/src" NO_DEFAULT_PATH REQUIRED)
get_filename_component(CGNS_BIN_INC "${CGNS_TYPES}" DIRECTORY)

add_library(CGNS::cgns STATIC IMPORTED)
set_target_properties(CGNS::cgns PROPERTIES
  IMPORTED_LOCATION "${CGNS_LIB}"
  INTERFACE_INCLUDE_DIRECTORIES "${CGNS_INC};${CGNS_BIN_INC}")

# ---------------------------------------------------------------------------
# Modular RANS Solver Library (include/rans/ <-> src/ 1-to-1 components)
# ---------------------------------------------------------------------------
add_library(rans_solver_lib STATIC
  src/core/state.cpp
  src/core/ideal_gas.cpp
  src/core/workspace.cpp
  src/core/parallel_for.cpp
  src/mesh/mesh.cpp
  src/mesh/mesh_topology.cpp
  src/mesh/line_topology.cpp
  src/mesh/spatial_index.cpp
  src/mesh/unstructured_builder.cpp
  src/mesh/native_mesh_reader.cpp
  src/mesh/cgns_reader.cpp
  src/mesh/box_generator.cpp
  src/mesh/flat_plate_generator.cpp
  src/mesh/periodic_pairing.cpp
  src/mesh/wall_distance.cpp
  src/flux/inviscid_flux.cpp
  src/flux/rusanov_flux.cpp
  src/flux/roe_flux.cpp
  src/flux/ausm_flux.cpp
  src/flux/shus_flux.cpp
  src/flux/slau_flux.cpp
  src/flux/slau2_flux.cpp
  src/flux/l2roe_flux.cpp
  src/recon/slope_limiter.cpp
  src/recon/reconstructor.cpp
  src/recon/recon_factory.cpp
  src/bc/boundary_condition.cpp
  src/bc/wall_bc.cpp
  src/bc/farfield_bc.cpp
  src/grad/gradient_evaluator.cpp
  src/grad/gradient_bank.cpp
  src/grad/ls_stencil.cpp
  src/model/molecular_viscosity.cpp
  src/model/turbulence_model.cpp
  src/terms/inviscid_term.cpp
  src/terms/viscous_term.cpp
  src/terms/source_term.cpp
  src/terms/time_term.cpp
  src/time/time_integrator.cpp
  src/time/ssprk2_integrator.cpp
  src/time/lusgs_integrator.cpp
  src/time/block_linalg.cpp
  src/time/newton_preconditioner.cpp
  src/time/line_sgs_preconditioner.cpp
  src/time/gmres_solver.cpp
  src/time/newton_krylov_integrator.cpp
  src/time/coupled_newton_krylov.cpp
  src/time/integrator_factory.cpp
  src/solver/equation_system.cpp
  src/solver/solver.cpp
  src/solver/coupled_solver.cpp
  src/io/field_dump.cpp
  src/io/vtk_writer.cpp
  src/solver/grid_sequencing.cpp
  src/turb/turb_field.cpp
  src/turb/scalar_line_sgs.cpp
  src/turb/scalar_slope_limiter.cpp
  src/turb/scalar_reconstructor.cpp
  src/turb/scalar_transport.cpp
  src/turb/scalar_transport_multi.cpp
  src/turb/scalar_transport_diagnostics.cpp
  src/turb/sa_model.cpp
  src/turb/sst_model.cpp
  src/turb/turb_bc.cpp
  src/app/rmesh_dump_driver.cpp
  src/app/flat_plate_io.cpp
  src/app/flat_plate_driver.cpp
  src/app/rmesh_rans_io.cpp
  src/app/rmesh_rans_driver.cpp
  src/coupling/mixing_plane.cpp)
target_include_directories(rans_solver_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)

# libm は POSIX 系のみ。Windows の CRT には独立した数学ライブラリが無い。
if(WIN32)
  target_link_libraries(rans_solver_lib PUBLIC CGNS::cgns)
else()
  target_link_libraries(rans_solver_lib PUBLIC CGNS::cgns m)
endif()

# OpenMP があれば parallel_for が使用する（無くても逐路で動作）。
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
  target_link_libraries(rans_solver_lib PUBLIC OpenMP::OpenMP_CXX)
  target_compile_definitions(rans_solver_lib PUBLIC RANS_HAVE_OPENMP)
endif()

option(RANS_ENABLE_NATIVE_ARCH "Enable -march=native on GCC/Clang Release builds" ON)
if(RANS_ENABLE_NATIVE_ARCH AND NOT MSVC AND NOT CMAKE_CROSSCOMPILING)
  target_compile_options(rans_solver_lib PUBLIC
    $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>:-march=native>)
endif()

# ---------------------------------------------------------------------------
# Factory Main Drivers (main/)
# ---------------------------------------------------------------------------
add_executable(flat_plate_main main/flat_plate_main.cpp)
target_link_libraries(flat_plate_main PRIVATE rans_solver_lib)

add_executable(rmesh_field_dump main/rmesh_field_dump.cpp)
target_link_libraries(rmesh_field_dump PRIVATE rans_solver_lib)

add_executable(rmesh_rans_main main/rmesh_rans_main.cpp)
target_link_libraries(rmesh_rans_main PRIVATE rans_solver_lib)

# ---------------------------------------------------------------------------
# Integration Gate Tests (tests/gates/) — Primary Program Correctness Axis
# ---------------------------------------------------------------------------
enable_testing()

foreach(gate_name mesh_gate euler_gate muscl_gate navier_gate wall_distance_gate rmesh_gate field_dump_gate turb_transport_gate sa_gate sst_gate scalar_recon_gate unstructured_recon_gate mean_solver_gate coupled_jfnk_gate mesh_3d_gate)
  add_executable(${gate_name} tests/gates/${gate_name}.cpp)
  target_link_libraries(${gate_name} PRIVATE rans_solver_lib)
  add_test(NAME ${gate_name} COMMAND ${gate_name})
  set_tests_properties(${gate_name} PROPERTIES LABELS "gate")
endforeach()

# ---------------------------------------------------------------------------
# Numerical Verification Drivers (tests/verification/)
# ---------------------------------------------------------------------------
foreach(verif_name euler_verification navier_mms_verification navier_3d_mms_verification navier_identity_verification navier_cases_verification sa_mms_verification sa_laminar_limit_verification sa_coupled_mms_verification sst_coupled_mms_verification)
  add_executable(${verif_name} tests/verification/${verif_name}.cpp)
  target_link_libraries(${verif_name} PRIVATE rans_solver_lib)
endforeach()

add_executable(blasius_verification
  tests/verification/blasius_verification.cpp
  tests/verification/blasius_report.cpp)
target_link_libraries(blasius_verification PRIVATE rans_solver_lib)

add_executable(perf_bench
  tests/verification/perf_bench.cpp
  tests/verification/blasius_report.cpp)
target_link_libraries(perf_bench PRIVATE rans_solver_lib)

add_test(NAME euler_verification_quick COMMAND euler_verification --quick)
set_tests_properties(euler_verification_quick PROPERTIES LABELS "verification")
add_test(NAME navier_mms_verification_quick COMMAND navier_mms_verification --quick)
set_tests_properties(navier_mms_verification_quick PROPERTIES LABELS "verification")
add_test(NAME navier_3d_mms_verification_quick COMMAND navier_3d_mms_verification --quick)
set_tests_properties(navier_3d_mms_verification_quick PROPERTIES LABELS "verification")
add_test(NAME sa_mms_verification_quick COMMAND sa_mms_verification --quick)
set_tests_properties(sa_mms_verification_quick PROPERTIES LABELS "verification")
add_test(NAME sa_laminar_limit_verification_quick COMMAND sa_laminar_limit_verification --quick)
set_tests_properties(sa_laminar_limit_verification_quick PROPERTIES LABELS "verification")
add_test(NAME sa_coupled_mms_verification_quick COMMAND sa_coupled_mms_verification --quick)
set_tests_properties(sa_coupled_mms_verification_quick PROPERTIES LABELS "verification")
add_test(NAME sst_coupled_mms_verification_quick COMMAND sst_coupled_mms_verification --quick)
set_tests_properties(sst_coupled_mms_verification_quick PROPERTIES LABELS "verification")
add_test(NAME blasius_verification_quick COMMAND blasius_verification --quick)
set_tests_properties(blasius_verification_quick PROPERTIES LABELS "verification")

add_test(NAME perf_bench_smoke
  COMMAND perf_bench --mode residual --nx 16 --ny 12 --steps 3 --repeats 1)
set_tests_properties(perf_bench_smoke PROPERTIES LABELS "perf")

# ---------------------------------------------------------------------------
# Optional CUDA Backend (-DRANS_ENABLE_CUDA=ON)
# ---------------------------------------------------------------------------
option(RANS_ENABLE_CUDA "Enable GPU-resident CUDA backend (SoA FP64 residual + FP32 Line-SGS + cuBLAS GMRES)" OFF)
if(RANS_ENABLE_CUDA)
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  set(CMAKE_CUDA_STANDARD 20)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES 86)
  endif()

  add_library(rans_cuda_lib STATIC
    src/cuda/device_mesh.cu
    src/cuda/device_mesh_bc.cu
    src/cuda/cuda_residual.cu
    src/cuda/cuda_residual_grad.cu
    src/cuda/cuda_residual_flux.cu
    src/cuda/cuda_residual_bc.cu
    src/cuda/cuda_line_sgs.cu
    src/cuda/cuda_line_sgs_mean.cu
    src/cuda/cuda_line_sgs_coupled_interior.cu
    src/cuda/cuda_line_sgs_coupled_bc.cu
    src/cuda/cuda_newton_krylov.cu
    src/cuda/cuda_turb_transport.cu
    src/cuda/cuda_turb_sa.cu
    src/cuda/cuda_turb_sst.cu
    src/cuda/cuda_coupled_nk.cu
    src/cuda/cuda_coupled_nk_eval.cu
    src/cuda/cuda_coupled_nk_precond_build.cu
    src/cuda/cuda_coupled_nk_precond_apply.cu
    src/cuda/cuda_coupled_nk_gmres.cu)
  target_include_directories(rans_cuda_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
  target_link_libraries(rans_cuda_lib PUBLIC rans_solver_lib CUDA::cudart CUDA::cublas)
  target_compile_definitions(rans_cuda_lib PUBLIC RANS_ENABLE_CUDA)
  target_compile_options(rans_cuda_lib PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr -O3>)

  add_executable(cuda_backend_gate tests/gates/cuda_backend_gate.cpp)
  target_link_libraries(cuda_backend_gate PRIVATE rans_cuda_lib)
  add_test(NAME cuda_backend_gate COMMAND cuda_backend_gate)
  set_tests_properties(cuda_backend_gate PROPERTIES LABELS "gate;cuda")

  add_executable(cuda_coupled_gate tests/gates/cuda_coupled_gate.cpp)
  target_link_libraries(cuda_coupled_gate PRIVATE rans_cuda_lib)
  add_test(NAME cuda_coupled_gate COMMAND cuda_coupled_gate)
  set_tests_properties(cuda_coupled_gate PROPERTIES LABELS "gate;cuda")

  add_executable(cuda_3d_gate tests/gates/cuda_3d_gate.cpp)
  target_link_libraries(cuda_3d_gate PRIVATE rans_cuda_lib)
  add_test(NAME cuda_3d_gate COMMAND cuda_3d_gate)
  set_tests_properties(cuda_3d_gate PROPERTIES LABELS "gate;cuda")

  add_executable(urans_bdf2_mms_verification tests/verification/urans_bdf2_mms_verification.cpp)
  target_link_libraries(urans_bdf2_mms_verification PRIVATE rans_cuda_lib)
  add_test(NAME urans_bdf2_mms_verification COMMAND urans_bdf2_mms_verification)
  set_tests_properties(urans_bdf2_mms_verification PROPERTIES LABELS "verification;cuda")

  add_executable(urans_vortex_verification tests/verification/urans_vortex_verification.cpp)
  target_link_libraries(urans_vortex_verification PRIVATE rans_cuda_lib)
  add_test(NAME urans_vortex_verification COMMAND urans_vortex_verification)
  set_tests_properties(urans_vortex_verification PROPERTIES LABELS "verification;cuda")

  add_executable(periodic_cascade_verification tests/verification/periodic_cascade_verification.cpp)
  target_link_libraries(periodic_cascade_verification PRIVATE rans_cuda_lib)
  add_test(NAME periodic_cascade_verification COMMAND periodic_cascade_verification)
  set_tests_properties(periodic_cascade_verification PROPERTIES LABELS "verification;cuda")

  add_executable(mrf_rotating_frame_verification tests/verification/mrf_rotating_frame_verification.cpp)
  target_link_libraries(mrf_rotating_frame_verification PRIVATE rans_cuda_lib)
  add_test(NAME mrf_rotating_frame_verification COMMAND mrf_rotating_frame_verification)
  set_tests_properties(mrf_rotating_frame_verification PROPERTIES LABELS "verification;cuda")

  add_executable(rotational_periodic_verification tests/verification/rotational_periodic_verification.cpp)
  target_link_libraries(rotational_periodic_verification PRIVATE rans_cuda_lib)
  add_test(NAME rotational_periodic_verification COMMAND rotational_periodic_verification)
  set_tests_properties(rotational_periodic_verification PROPERTIES LABELS "verification;cuda")

  add_executable(mixing_plane_verification tests/verification/mixing_plane_verification.cpp)
  target_link_libraries(mixing_plane_verification PRIVATE rans_cuda_lib)
  add_test(NAME mixing_plane_verification COMMAND mixing_plane_verification)
  set_tests_properties(mixing_plane_verification PROPERTIES LABELS "verification;cuda")

  add_executable(wall_function_verification tests/verification/wall_function_verification.cpp)
  target_link_libraries(wall_function_verification PRIVATE rans_cuda_lib)
  add_test(NAME wall_function_verification COMMAND wall_function_verification)
  set_tests_properties(wall_function_verification PROPERTIES LABELS "verification;cuda")

  add_executable(cgns_rans_main
    main/cgns_rans_main.cpp
    src/app/cgns_cli_opts.cpp
    src/app/gpu_zone_setup.cpp
    src/app/cgns_rans_driver.cpp
    src/app/unsteady_driver.cpp)
  target_link_libraries(cgns_rans_main PRIVATE rans_cuda_lib)

  add_executable(multizone_rans_main
    main/multizone_rans_main.cpp
    src/app/gpu_zone_setup.cpp
    src/app/multizone_config.cpp
    src/app/multizone_driver.cpp)
  target_link_libraries(multizone_rans_main PRIVATE rans_cuda_lib)

  add_executable(cuda_perf_bench
    tests/verification/cuda_perf_bench.cpp
    tests/verification/blasius_report.cpp)
  target_link_libraries(cuda_perf_bench PRIVATE rans_cuda_lib)
endif()
