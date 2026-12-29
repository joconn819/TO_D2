cmake_minimum_required(VERSION 3.18)
include("${CMAKE_CURRENT_LIST_DIR}/cmake/TO_D2Cuda.cmake")

project(TO_D2 LANGUAGES CXX)

# Keep the build identity with captured SAND KKT snapshots so later replay
# results can be tied to the source and compiler that produced the QP.
set(TOPD2_GIT_REVISION "unknown")
set(TOPD2_TRACKED_SOURCE_CHANGES "unknown")
find_package(Git QUIET)
if(GIT_FOUND)
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" rev-parse --verify HEAD
    WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    OUTPUT_VARIABLE TOPD2_GIT_REVISION
    OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE TOPD2_GIT_REVISION_RESULT
    ERROR_QUIET)
  if(NOT TOPD2_GIT_REVISION_RESULT EQUAL 0)
    set(TOPD2_GIT_REVISION "unknown")
  endif()
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" diff --quiet HEAD --
    WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    RESULT_VARIABLE TOPD2_GIT_DIFF_RESULT
    ERROR_QUIET)
  if(TOPD2_GIT_DIFF_RESULT EQUAL 0)
    set(TOPD2_TRACKED_SOURCE_CHANGES "false")
  elseif(TOPD2_GIT_DIFF_RESULT EQUAL 1)
    set(TOPD2_TRACKED_SOURCE_CHANGES "true")
  endif()
endif()
if(CMAKE_BUILD_TYPE)
  set(TOPD2_BUILD_TYPE "${CMAKE_BUILD_TYPE}")
else()
  set(TOPD2_BUILD_TYPE "unspecified")
endif()
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated")
configure_file(cmake/TO_D2BuildInfo.hpp.in
  "${CMAKE_CURRENT_BINARY_DIR}/generated/TO_D2BuildInfo.hpp" @ONLY)

find_package(deal.II 9.9.0 REQUIRED
  HINTS "${DEAL_II_DIR}" "$ENV{DEAL_II_DIR}")
find_package(Kokkos CONFIG REQUIRED)
deal_ii_initialize_cached_variables()
to_d2_configure_cuda_build_environment()
to_d2_remove_duplicate_cuda_optimization_flags()

# deal.II may contain its own Kokkos. Keep the standalone static Kokkos
# symbols local so its global objects cannot interpose on deal.II's copies.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  add_link_options("-Wl,--exclude-libs,libkokkoscore.a:libkokkoscontainers.a:libkokkosalgorithms.a:libkokkossimd.a")
endif()

add_executable(topd2
  App/main.cc
  App/LocalTransferCLI.cc
  Optimizers/SparseUMFPACKKKT.cc
  Models/Elasticity.cc
  Models/ElasticitySAND.cc
  Models/ElasticitySANDOptimizationCallbacks.cc
  Models/ElasticitySANDOptimization.cc
  Models/ElasticityGmshOptimization.cc
  Models/PortableElasticityGmsh.cc
  Models/LBracketStress3D.cc
  Models/LBracketStress3DOptimization.cc
  Models/ElasticityGmshSolidReanalysis.cc
  Models/Elasticity3D.cc
  Models/Heat.cc Models/PortableHeatQ1.cc
  Models/LocalHeatTransfer.cc
  Models/LocalHeatTransfer3D.cc
  Models/LocalElasticityTransfer.cc
  Models/LocalElasticityTransfer3D.cc
  Models/HeatSAND.cc
  Models/HeatSANDOptimization.cc
  Models/Heat3D.cc
  Models/ImplicitHeat2D.cc
  Models/ImplicitHeatNested2D.cc
  Models/ImplicitElasticity2D.cc
  Models/ConformalEllipseHeat2D.cc
  Models/ImplicitHeatSAND2D.cc)
target_include_directories(topd2 PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
deal_ii_setup_target(topd2)

add_executable(kkt_snapshot_replay
  tools/kkt_snapshot_replay.cc
  Optimizers/SparseUMFPACKKKT.cc)
deal_ii_setup_target(kkt_snapshot_replay)

add_executable(conformal_ellipse_heat_convergence
  benchmarks/conformal_ellipse_heat_convergence.cc
  Models/ConformalEllipseHeat2D.cc Models/ImplicitHeat2D.cc)
deal_ii_setup_target(conformal_ellipse_heat_convergence)

add_executable(implicit_heat_circle_shape_derivative
  benchmarks/implicit_heat_circle_shape_derivative.cc
  Models/ImplicitHeat2D.cc Models/ConformalSampledHeat2D.cc)
deal_ii_setup_target(implicit_heat_circle_shape_derivative)

add_executable(implicit_heat_holes_conformal
  benchmarks/implicit_heat_holes_conformal.cc)
deal_ii_setup_target(implicit_heat_holes_conformal)

add_executable(implicit_elasticity_holes_conformal
  benchmarks/implicit_elasticity_holes_conformal.cc)
deal_ii_setup_target(implicit_elasticity_holes_conformal)

add_executable(implicit_heat_interface_evolution
  benchmarks/implicit_heat_interface_evolution.cc Models/ImplicitHeat2D.cc
  Models/ConformalSampledHeat2D.cc)
deal_ii_setup_target(implicit_heat_interface_evolution)

add_executable(implicit_heat_holes_evolution
  benchmarks/implicit_heat_holes_evolution.cc Models/ImplicitHeat2D.cc
  Models/ConformalSampledHeat2D.cc)
deal_ii_setup_target(implicit_heat_holes_evolution)

add_executable(implicit_elasticity_interface_evolution
  benchmarks/implicit_elasticity_interface_evolution.cc
  benchmarks/elasticity_interface_conformal.cc Models/ImplicitElasticity2D.cc)
deal_ii_setup_target(implicit_elasticity_interface_evolution)

add_executable(implicit_elasticity_nested_nand
  benchmarks/implicit_elasticity_nested_nand.cc Models/ImplicitElasticity2D.cc)
deal_ii_setup_target(implicit_elasticity_nested_nand)

add_executable(implicit_elasticity_method_comparison
  benchmarks/implicit_elasticity_method_comparison.cc benchmarks/conformal_cut_elasticity.cc
  Models/ImplicitElasticity2D.cc Models/ImplicitElasticitySAND2D.cc
  Optimizers/SparseUMFPACKKKT.cc)
deal_ii_setup_target(implicit_elasticity_method_comparison)

add_executable(implicit_heat_nested_nand
  benchmarks/implicit_heat_nested_nand.cc
  Models/ImplicitHeat2D.cc Models/ImplicitHeatNested2D.cc
  Models/ConformalEllipseHeat2D.cc)
deal_ii_setup_target(implicit_heat_nested_nand)

add_executable(implicit_heat_method_comparison
  benchmarks/implicit_heat_method_comparison.cc Models/ImplicitHeat2D.cc
  Models/ImplicitHeatNested2D.cc Models/ImplicitHeatSAND2D.cc
  Models/ConformalSampledHeat2D.cc Optimizers/SparseUMFPACKKKT.cc)
deal_ii_setup_target(implicit_heat_method_comparison)

add_executable(implicit_heat_density_transfer
  benchmarks/implicit_heat_density_transfer.cc
  Models/ImplicitHeat2D.cc Models/ConformalEllipseHeat2D.cc)
deal_ii_setup_target(implicit_heat_density_transfer)

add_executable(implicit_heat_sampled_conformal_comparison
  benchmarks/implicit_heat_sampled_conformal_comparison.cc
  Models/ImplicitHeat2D.cc Models/ConformalSampledHeat2D.cc)
deal_ii_setup_target(implicit_heat_sampled_conformal_comparison)

add_executable(implicit_heat_cut_refinement
  benchmarks/implicit_heat_cut_refinement.cc Models/ImplicitHeat2D.cc)
deal_ii_setup_target(implicit_heat_cut_refinement)

if(DEAL_II_WITH_KOKKOS)
  add_executable(portable_heat_q1 benchmarks/portable_heat_q1.cc)
  deal_ii_setup_target(portable_heat_q1)
  add_executable(portable_elasticity_q1 benchmarks/portable_elasticity_q1.cc)
  deal_ii_setup_target(portable_elasticity_q1)
endif()

include(CTest)
if(BUILD_TESTING)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME implicit_elasticity_method_comparison
    COMMAND implicit_elasticity_method_comparison
      "${CMAKE_BINARY_DIR}/case-runs/implicit-elasticity-method-comparison")
  add_test(NAME implicit_elasticity_method_comparison_refined
    COMMAND implicit_elasticity_method_comparison
      "${CMAKE_BINARY_DIR}/case-runs/implicit-elasticity-method-comparison-16" 16)
  set_tests_properties(implicit_elasticity_method_comparison
    implicit_elasticity_method_comparison_refined PROPERTIES RUN_SERIAL TRUE TIMEOUT 600)
  add_test(NAME implicit_heat_holes_conformal COMMAND implicit_heat_holes_conformal 65)
  set_tests_properties(implicit_heat_holes_conformal PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_elasticity_holes_conformal
    COMMAND implicit_elasticity_holes_conformal 65)
  set_tests_properties(implicit_elasticity_holes_conformal PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_heat_holes_evolution COMMAND implicit_heat_holes_evolution)
  set_tests_properties(implicit_heat_holes_evolution PROPERTIES RUN_SERIAL TRUE)
  if(TARGET portable_heat_q1)
    add_test(NAME portable_heat_q1 COMMAND portable_heat_q1)
    set_tests_properties(portable_heat_q1 PROPERTIES RUN_SERIAL TRUE)
    add_test(NAME portable_elasticity_q1 COMMAND portable_elasticity_q1)
    set_tests_properties(portable_elasticity_q1 PROPERTIES RUN_SERIAL TRUE)
  endif()
  add_test(NAME implicit_elasticity_nested_nand
    COMMAND implicit_elasticity_nested_nand
      ${CMAKE_CURRENT_BINARY_DIR}/implicit-elasticity-nested-nand)
  set_tests_properties(implicit_elasticity_nested_nand PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_heat_method_comparison
    COMMAND implicit_heat_method_comparison
      ${CMAKE_CURRENT_BINARY_DIR}/implicit-heat-method-comparison)
  set_tests_properties(implicit_heat_method_comparison PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_heat_interface_evolution
    COMMAND implicit_heat_interface_evolution
      ${CMAKE_CURRENT_BINARY_DIR}/implicit-heat-interface-evolution.csv --conformal)
  set_tests_properties(implicit_heat_interface_evolution PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_elasticity_interface_evolution
    COMMAND implicit_elasticity_interface_evolution
      ${CMAKE_CURRENT_BINARY_DIR}/implicit-elasticity-interface-evolution.csv --conformal)
  set_tests_properties(implicit_elasticity_interface_evolution PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_elasticity_discrete_shape_direction
    COMMAND implicit_elasticity_interface_evolution discrete 65 0.5)
  set_tests_properties(implicit_elasticity_discrete_shape_direction PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_elasticity_nodal_shape_reference
    COMMAND implicit_elasticity_interface_evolution nodal 17 0.5)
  set_tests_properties(implicit_elasticity_nodal_shape_reference PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  add_test(NAME implicit_elasticity_area_descent_reference
    COMMAND implicit_elasticity_interface_evolution descent 17 0.5)
  set_tests_properties(implicit_elasticity_area_descent_reference PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  foreach(nodes 17 25 33)
    add_test(NAME implicit_elasticity_analytic_reinit_${nodes}
      COMMAND implicit_elasticity_interface_evolution analytic-evolve-reinit ${nodes} 0.5)
    set_tests_properties(implicit_elasticity_analytic_reinit_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  add_test(NAME implicit_elasticity_shape_sequence_reference
    COMMAND implicit_elasticity_interface_evolution sequence 17 0.5)
  set_tests_properties(implicit_elasticity_shape_sequence_reference PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  foreach(nodes 17 25 33)
    add_test(NAME implicit_elasticity_analytic_evolution_${nodes}
      COMMAND implicit_elasticity_interface_evolution analytic-evolve ${nodes} 0.5)
    set_tests_properties(implicit_elasticity_analytic_evolution_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  foreach(nodes 49 65)
    add_test(NAME implicit_elasticity_seeded_evolution_${nodes}
      COMMAND implicit_elasticity_interface_evolution seeded-analytic-evolve ${nodes} 0.5)
    set_tests_properties(implicit_elasticity_seeded_evolution_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  add_test(NAME implicit_elasticity_reinitialized_evolution
    COMMAND implicit_elasticity_interface_evolution evolve 17 0.5)
  set_tests_properties(implicit_elasticity_reinitialized_evolution PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  foreach(nodes 17 25 33)
    add_test(NAME implicit_elasticity_bilinear_comparison_${nodes}
      COMMAND implicit_elasticity_interface_evolution compare ${nodes} 0.5)
    set_tests_properties(implicit_elasticity_bilinear_comparison_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  if(Kokkos_ENABLE_CUDA AND CMAKE_GENERATOR MATCHES "Makefiles")
    add_test(NAME cuda_build_environment_rules
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_cuda_build_environment.py"
        "${CMAKE_BINARY_DIR}")
    set_tests_properties(cuda_build_environment_rules PROPERTIES RUN_SERIAL TRUE)
  endif()
  add_executable(test_projected_kkt tests/test_projected_kkt.cc)
  add_test(NAME projected_kkt COMMAND test_projected_kkt)
  add_executable(test_original_inequality_kkt
    tests/test_original_inequality_kkt.cc)
  add_test(NAME original_inequality_kkt
    COMMAND test_original_inequality_kkt)
  set_tests_properties(original_inequality_kkt PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_elasticity_mbb
    tests/test_elasticity_mbb.cc Models/Elasticity.cc
    Models/PortableElasticityGmsh.cc)
  deal_ii_setup_target(test_elasticity_mbb)
  add_test(NAME elasticity_mbb_serial COMMAND test_elasticity_mbb serial)
  set_tests_properties(elasticity_mbb_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_executable(test_elasticity_gmsh_solid_reanalysis
    tests/test_elasticity_gmsh_solid_reanalysis.cc
    Models/Elasticity.cc
    Models/ElasticityGmshSolidReanalysis.cc Models/PortableElasticityGmsh.cc)
  deal_ii_setup_target(test_elasticity_gmsh_solid_reanalysis)
  target_compile_definitions(test_elasticity_gmsh_solid_reanalysis PRIVATE
    TO_D2_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests")
  add_test(NAME elasticity_gmsh_solid_reanalysis
    COMMAND test_elasticity_gmsh_solid_reanalysis)
  set_tests_properties(elasticity_gmsh_solid_reanalysis PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  add_test(NAME gmsh_bracket_solid_operators
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_bracket_solid_operators.py"
      --executable "$<TARGET_FILE:topd2>")
  set_tests_properties(gmsh_bracket_solid_operators PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  add_executable(test_linear_solver_warm_start
    tests/test_linear_solver_warm_start.cc)
  deal_ii_setup_target(test_linear_solver_warm_start)
  add_test(NAME linear_solver_warm_start
    COMMAND test_linear_solver_warm_start)
  set_tests_properties(linear_solver_warm_start PROPERTIES RUN_SERIAL TRUE)

  if(Python3_Interpreter_FOUND)
    add_test(NAME gmsh_l_bracket_stress_case
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_gmsh_l_bracket_stress.py"
        --executable "$<TARGET_FILE:topd2>")
    set_tests_properties(gmsh_l_bracket_stress_case PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  endif()
  if(Python3_Interpreter_FOUND)
    add_test(NAME l_bracket_stress_3d_pilot
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_l_bracket_stress_3d_pilot.py"
        --executable "$<TARGET_FILE:topd2>")
    set_tests_properties(l_bracket_stress_3d_pilot PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
    add_test(NAME l_bracket_stress_3d_case
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_l_bracket_stress_3d_case.py"
        --executable "$<TARGET_FILE:topd2>")
    set_tests_properties(l_bracket_stress_3d_case PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  endif()
  add_executable(test_l_bracket_stress_3d_optimization
    tests/test_l_bracket_stress_3d_optimization.cc Models/LBracketStress3D.cc
    Models/LBracketStress3DOptimization.cc Models/PortableElasticityGmsh.cc)
  deal_ii_setup_target(test_l_bracket_stress_3d_optimization)
  target_link_libraries(test_l_bracket_stress_3d_optimization Kokkos::kokkos)
  add_test(NAME l_bracket_stress_3d_optimization
    COMMAND test_l_bracket_stress_3d_optimization)
  set_tests_properties(l_bracket_stress_3d_optimization PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  add_executable(test_l_bracket_stress_3d
    tests/test_l_bracket_stress_3d.cc Models/LBracketStress3D.cc
    Models/PortableElasticityGmsh.cc)
  deal_ii_setup_target(test_l_bracket_stress_3d)
  target_link_libraries(test_l_bracket_stress_3d Kokkos::kokkos)
  add_test(NAME l_bracket_stress_3d COMMAND test_l_bracket_stress_3d)
  add_test(NAME l_bracket_scoped_displacement_3d COMMAND test_l_bracket_stress_3d --scoped)
  add_test(NAME l_bracket_scoped_optimization_3d COMMAND test_l_bracket_stress_3d_optimization --scoped)
  add_test(NAME l_bracket_principal_stress_3d
    COMMAND test_l_bracket_stress_3d --principal)
  set_tests_properties(l_bracket_principal_stress_3d PROPERTIES RUN_SERIAL TRUE
    TIMEOUT 180)
  add_test(NAME l_bracket_stress_3d_refined
    COMMAND test_l_bracket_stress_3d --refined)
  set_tests_properties(l_bracket_stress_3d l_bracket_stress_3d_refined PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_executable(test_gmsh_l_bracket_stress
    tests/test_gmsh_l_bracket_stress.cc Models/ElasticityGmshOptimization.cc
    Models/PortableElasticityGmsh.cc)
  deal_ii_setup_target(test_gmsh_l_bracket_stress)
  target_link_libraries(test_gmsh_l_bracket_stress Kokkos::kokkos)
  target_compile_definitions(test_gmsh_l_bracket_stress PRIVATE
    TO_D2_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests")
  add_test(NAME gmsh_l_bracket_stress COMMAND test_gmsh_l_bracket_stress)
  set_tests_properties(gmsh_l_bracket_stress PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  add_executable(test_elasticity_multigrid_3d tests/test_elasticity_multigrid_3d.cc)
  deal_ii_setup_target(test_elasticity_multigrid_3d)
  add_test(NAME elasticity_multigrid_3d COMMAND test_elasticity_multigrid_3d)
  set_tests_properties(elasticity_multigrid_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_test(NAME elasticity_multigrid_3d_case
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_elasticity_multigrid_3d.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(elasticity_multigrid_3d_case PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_executable(test_local_heat_transfer
    tests/test_local_heat_transfer.cc Models/LocalHeatTransfer.cc)
  deal_ii_setup_target(test_local_heat_transfer)
  add_test(NAME local_heat_transfer COMMAND test_local_heat_transfer)
  set_tests_properties(local_heat_transfer PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_executable(test_local_heat_transfer_3d
    tests/test_local_heat_transfer_3d.cc Models/LocalHeatTransfer3D.cc)
  deal_ii_setup_target(test_local_heat_transfer_3d)
  add_test(NAME local_heat_transfer_3d COMMAND test_local_heat_transfer_3d)
  set_tests_properties(local_heat_transfer_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_executable(test_local_elasticity_transfer_3d
    tests/test_local_elasticity_transfer_3d.cc Models/LocalElasticityTransfer3D.cc)
  deal_ii_setup_target(test_local_elasticity_transfer_3d)
  add_test(NAME local_elasticity_transfer_3d COMMAND test_local_elasticity_transfer_3d)
  set_tests_properties(local_elasticity_transfer_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_test(NAME local_heat_case
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_transfer_case.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(local_heat_case PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME local_heat_adaptive_case
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_adaptive_case.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(local_heat_adaptive_case PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME adaptive_energy_case
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_adaptive_energy_case.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(adaptive_energy_case PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME fixed_patch_case
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_fixed_patch_case.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(fixed_patch_case PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME fixed_patch_selection
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_fixed_patch_selection.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(fixed_patch_selection PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME two_scoped_stresses_case
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_two_scoped_stresses_case.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(two_scoped_stresses_case PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  if(Kokkos_ENABLE_CUDA)
    set(_scoped_3d_backend cuda)
  else()
    set(_scoped_3d_backend serial)
  endif()
  add_test(NAME scoped_stress_displacement_case_3d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_scoped_stress_displacement_3d.py"
      "$<TARGET_FILE:topd2>" "${_scoped_3d_backend}")
  set_tests_properties(scoped_stress_displacement_case_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME gmsh_scoped_loads
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_gmsh_scoped_loads.py"
      "$<TARGET_FILE:topd2>" "${_scoped_3d_backend}")
  set_tests_properties(gmsh_scoped_loads PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;HWLOC_COMPONENTS=-gl"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME scoped_load_isolation
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_scoped_load_isolation.py"
      "$<TARGET_FILE:topd2>" "${_scoped_3d_backend}")
  set_tests_properties(scoped_load_isolation PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME projected_spectral_phase_case_3d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_projected_spectral_phase_3d.py"
      "$<TARGET_FILE:topd2>" "${_scoped_3d_backend}")
  set_tests_properties(projected_spectral_phase_case_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME projected_quasi_phase_case_3d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_projected_spectral_phase_3d.py"
      "$<TARGET_FILE:topd2>" "${_scoped_3d_backend}" quasi)
  set_tests_properties(projected_quasi_phase_case_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME projected_quasi_phase_case_2d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_projected_quasi_phase_2d.py"
      "$<TARGET_FILE:topd2>" "${_scoped_3d_backend}")
  set_tests_properties(projected_quasi_phase_case_2d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;HWLOC_COMPONENTS=-gl"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME local_heat_adaptive_case_3d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_adaptive_case.py"
      "$<TARGET_FILE:topd2>" "${CMAKE_SOURCE_DIR}/cases/local-heat-adaptive-3d.json")
  set_tests_properties(local_heat_adaptive_case_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  foreach(suffix IN ITEMS "" "-3d")
    add_test(NAME local_elasticity_adaptive_case${suffix}
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_adaptive_case.py"
        "$<TARGET_FILE:topd2>" "${CMAKE_SOURCE_DIR}/cases/local-elasticity-adaptive${suffix}.json")
    set_tests_properties(local_elasticity_adaptive_case${suffix} PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    foreach(physics IN ITEMS heat elasticity)
      add_test(NAME local_${physics}_adaptive_patch_case${suffix}
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_adaptive_case.py"
          "$<TARGET_FILE:topd2>" "${CMAKE_SOURCE_DIR}/cases/local-${physics}-adaptive-patch${suffix}.json")
      set_tests_properties(local_${physics}_adaptive_patch_case${suffix} PROPERTIES RUN_SERIAL TRUE
        ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
        ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
      add_test(NAME local_${physics}_adaptive_hp_case${suffix}
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_adaptive_case.py"
          "$<TARGET_FILE:topd2>" "${CMAKE_SOURCE_DIR}/cases/local-${physics}-adaptive-hp${suffix}.json")
      set_tests_properties(local_${physics}_adaptive_hp_case${suffix} PROPERTIES RUN_SERIAL TRUE
        ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
        ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    endforeach()
  endforeach()
  add_test(NAME local_heat_case_3d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_transfer_case.py"
      "$<TARGET_FILE:topd2>" "${CMAKE_SOURCE_DIR}/cases/local-heat-transfer-3d.json")
  set_tests_properties(local_heat_case_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME local_elasticity_case
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_transfer_case.py"
      "$<TARGET_FILE:topd2>" "${CMAKE_SOURCE_DIR}/cases/local-elasticity-transfer.json")
  set_tests_properties(local_elasticity_case PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME local_elasticity_case_3d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_local_transfer_case.py"
      "$<TARGET_FILE:topd2>" "${CMAKE_SOURCE_DIR}/cases/local-elasticity-transfer-3d.json")
  set_tests_properties(local_elasticity_case_3d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_executable(test_local_elasticity_transfer
    tests/test_local_elasticity_transfer.cc Models/LocalElasticityTransfer.cc)
  deal_ii_setup_target(test_local_elasticity_transfer)
  add_test(NAME local_elasticity_transfer COMMAND test_local_elasticity_transfer)
  set_tests_properties(local_elasticity_transfer PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_executable(test_heat_optimization
    tests/test_heat_optimization.cc Models/Heat.cc Models/Heat3D.cc Models/PortableHeatQ1.cc)
  deal_ii_setup_target(test_heat_optimization)
  target_compile_definitions(test_heat_optimization PRIVATE
    TO_D2_CASES_DIR="${CMAKE_SOURCE_DIR}/cases"
    TO_D2_TEST_SOURCE_DIR="${CMAKE_SOURCE_DIR}/tests")
  add_test(NAME heat_optimization_serial
    COMMAND test_heat_optimization serial)
  set_tests_properties(heat_optimization_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  if(Kokkos_ENABLE_CUDA)
    add_test(NAME heat_optimization_cuda
      COMMAND test_heat_optimization cuda)
    set_tests_properties(heat_optimization_cuda PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  set(_heat_domain_regions_case
    "${CMAKE_SOURCE_DIR}/cases/heat-domain-regions-2d.json")
  set(_heat_domain_regions_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-domain-regions-2d-serial")
  set(_heat_domain_regions_serial_prefix
    "${_heat_domain_regions_serial_directory}/heat-domain-regions-2d")
  add_test(NAME heat_domain_regions_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_heat_domain_regions_case}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_domain_regions_serial_directory}")
  add_test(NAME heat_domain_regions_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_domain_regions.py"
      "${_heat_domain_regions_serial_prefix}")
  set_tests_properties(heat_domain_regions_case_outputs_serial PROPERTIES
    DEPENDS heat_domain_regions_case_run_serial)
  set_tests_properties(heat_domain_regions_case_run_serial
    heat_domain_regions_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    set(_heat_domain_regions_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-domain-regions-2d-cuda")
    set(_heat_domain_regions_cuda_prefix
      "${_heat_domain_regions_cuda_directory}/heat-domain-regions-2d")
    add_test(NAME heat_domain_regions_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_heat_domain_regions_case}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_domain_regions_cuda_directory}")
    add_test(NAME heat_domain_regions_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_domain_regions.py"
        "${_heat_domain_regions_cuda_prefix}")
    add_test(NAME heat_domain_regions_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_domain_regions_serial_prefix}.csv"
        "${_heat_domain_regions_cuda_prefix}.csv")
    set_tests_properties(heat_domain_regions_case_outputs_cuda PROPERTIES
      DEPENDS heat_domain_regions_case_run_cuda)
    set_tests_properties(heat_domain_regions_backend_parity PROPERTIES
      DEPENDS "heat_domain_regions_case_run_serial;heat_domain_regions_case_run_cuda")
    set_tests_properties(heat_domain_regions_case_run_cuda
      heat_domain_regions_case_outputs_cuda heat_domain_regions_backend_parity
      PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(heat_domain_regions_case_run_serial
      heat_domain_regions_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  set(_heat_domain_regions_3d_case
    "${CMAKE_SOURCE_DIR}/cases/heat-domain-regions-3d.json")
  set(_heat_domain_regions_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-domain-regions-3d-serial")
  set(_heat_domain_regions_3d_serial_prefix
    "${_heat_domain_regions_3d_serial_directory}/heat-domain-regions-3d")
  add_test(NAME heat_domain_regions_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_heat_domain_regions_3d_case}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_domain_regions_3d_serial_directory}"
      --no-realization)
  add_test(NAME heat_domain_regions_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_domain_regions_3d.py"
      "${_heat_domain_regions_3d_serial_prefix}")
  set_tests_properties(heat_domain_regions_3d_case_outputs_serial PROPERTIES
    DEPENDS heat_domain_regions_3d_case_run_serial)
  set_tests_properties(heat_domain_regions_3d_case_run_serial
    heat_domain_regions_3d_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    set(_heat_domain_regions_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-domain-regions-3d-cuda")
    set(_heat_domain_regions_3d_cuda_prefix
      "${_heat_domain_regions_3d_cuda_directory}/heat-domain-regions-3d")
    add_test(NAME heat_domain_regions_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_heat_domain_regions_3d_case}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_domain_regions_3d_cuda_directory}"
        --no-realization)
    add_test(NAME heat_domain_regions_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_domain_regions_3d.py"
        "${_heat_domain_regions_3d_cuda_prefix}")
    add_test(NAME heat_domain_regions_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_domain_regions_3d_serial_prefix}.csv"
        "${_heat_domain_regions_3d_cuda_prefix}.csv")
    set_tests_properties(heat_domain_regions_3d_case_outputs_cuda PROPERTIES
      DEPENDS heat_domain_regions_3d_case_run_cuda)
    set_tests_properties(heat_domain_regions_3d_backend_parity PROPERTIES
      DEPENDS "heat_domain_regions_3d_case_run_serial;heat_domain_regions_3d_case_run_cuda")
    set_tests_properties(heat_domain_regions_3d_case_run_cuda
      heat_domain_regions_3d_case_outputs_cuda heat_domain_regions_3d_backend_parity
      PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(heat_domain_regions_3d_case_run_serial
      heat_domain_regions_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  set(_elasticity_domain_regions_3d_case
    "${CMAKE_SOURCE_DIR}/cases/elasticity-domain-regions-3d.json")
  set(_elasticity_domain_regions_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-domain-regions-3d-serial")
  set(_elasticity_domain_regions_3d_serial_prefix
    "${_elasticity_domain_regions_3d_serial_directory}/elasticity-domain-regions-3d")
  add_test(NAME elasticity_domain_regions_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_elasticity_domain_regions_3d_case}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_elasticity_domain_regions_3d_serial_directory}"
      --no-realization)
  add_test(NAME elasticity_domain_regions_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_elasticity_domain_regions_3d.py"
      "${_elasticity_domain_regions_3d_serial_prefix}")
  set_tests_properties(elasticity_domain_regions_3d_case_outputs_serial PROPERTIES
    DEPENDS elasticity_domain_regions_3d_case_run_serial)
  set_tests_properties(elasticity_domain_regions_3d_case_run_serial
    elasticity_domain_regions_3d_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    set(_elasticity_domain_regions_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-domain-regions-3d-cuda")
    set(_elasticity_domain_regions_3d_cuda_prefix
      "${_elasticity_domain_regions_3d_cuda_directory}/elasticity-domain-regions-3d")
    add_test(NAME elasticity_domain_regions_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_elasticity_domain_regions_3d_case}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_elasticity_domain_regions_3d_cuda_directory}"
        --no-realization)
    add_test(NAME elasticity_domain_regions_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_elasticity_domain_regions_3d.py"
        "${_elasticity_domain_regions_3d_cuda_prefix}")
    add_test(NAME elasticity_domain_regions_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_elasticity_domain_regions_3d_serial_prefix}.csv"
        "${_elasticity_domain_regions_3d_cuda_prefix}.csv")
    set_tests_properties(elasticity_domain_regions_3d_case_outputs_cuda PROPERTIES
      DEPENDS elasticity_domain_regions_3d_case_run_cuda)
    set_tests_properties(elasticity_domain_regions_3d_backend_parity PROPERTIES
      DEPENDS "elasticity_domain_regions_3d_case_run_serial;elasticity_domain_regions_3d_case_run_cuda")
    set_tests_properties(elasticity_domain_regions_3d_case_run_cuda
      elasticity_domain_regions_3d_case_outputs_cuda elasticity_domain_regions_3d_backend_parity
      PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(elasticity_domain_regions_3d_case_run_serial
      elasticity_domain_regions_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  set(_elasticity_domain_regions_case
    "${CMAKE_SOURCE_DIR}/cases/elasticity-domain-regions-2d.json")
  set(_elasticity_domain_regions_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-domain-regions-2d-serial")
  set(_elasticity_domain_regions_serial_prefix
    "${_elasticity_domain_regions_serial_directory}/elasticity-domain-regions-2d")
  add_test(NAME elasticity_domain_regions_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_elasticity_domain_regions_case}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_elasticity_domain_regions_serial_directory}"
      --no-realization)
  add_test(NAME elasticity_domain_regions_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_elasticity_domain_regions.py"
      "${_elasticity_domain_regions_serial_prefix}")
  set_tests_properties(elasticity_domain_regions_case_outputs_serial PROPERTIES
    DEPENDS elasticity_domain_regions_case_run_serial)
  set_tests_properties(elasticity_domain_regions_case_run_serial
    elasticity_domain_regions_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    set(_elasticity_domain_regions_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-domain-regions-2d-cuda")
    set(_elasticity_domain_regions_cuda_prefix
      "${_elasticity_domain_regions_cuda_directory}/elasticity-domain-regions-2d")
    add_test(NAME elasticity_domain_regions_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_elasticity_domain_regions_case}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_elasticity_domain_regions_cuda_directory}"
        --no-realization)
    add_test(NAME elasticity_domain_regions_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_elasticity_domain_regions.py"
        "${_elasticity_domain_regions_cuda_prefix}")
    add_test(NAME elasticity_domain_regions_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_elasticity_domain_regions_serial_prefix}.csv"
        "${_elasticity_domain_regions_cuda_prefix}.csv")
    set_tests_properties(elasticity_domain_regions_case_outputs_cuda PROPERTIES
      DEPENDS elasticity_domain_regions_case_run_cuda)
    set_tests_properties(elasticity_domain_regions_backend_parity PROPERTIES
      DEPENDS "elasticity_domain_regions_case_run_serial;elasticity_domain_regions_case_run_cuda")
    set_tests_properties(elasticity_domain_regions_case_run_cuda
      elasticity_domain_regions_case_outputs_cuda elasticity_domain_regions_backend_parity
      PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(elasticity_domain_regions_case_run_serial
      elasticity_domain_regions_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  set(_beso_cgm_case_file
    "${CMAKE_SOURCE_DIR}/cases/beso-swap-reanalysis-64x32-80.json")
  set(_beso_cgm_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/beso-cgm-64x32-serial")
  set(_beso_cgm_serial_prefix
    "${_beso_cgm_serial_directory}/beso-swap-reanalysis-64x32-80")
  add_test(NAME beso_cgm_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_beso_cgm_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_beso_cgm_serial_directory}")
  add_test(NAME beso_cgm_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_beso_cgm_diagnostic.py"
      "${_beso_cgm_serial_prefix}" "$<TARGET_FILE:topd2>")
  set_tests_properties(beso_cgm_case_outputs_serial PROPERTIES
    DEPENDS beso_cgm_case_run_serial)
  set_tests_properties(beso_cgm_case_run_serial beso_cgm_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  if(Kokkos_ENABLE_CUDA)
    set(_beso_cgm_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/beso-cgm-64x32-cuda")
    set(_beso_cgm_cuda_prefix
      "${_beso_cgm_cuda_directory}/beso-swap-reanalysis-64x32-80")
    add_test(NAME beso_cgm_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_beso_cgm_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_beso_cgm_cuda_directory}")
    add_test(NAME beso_cgm_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_beso_cgm_serial_prefix}.csv" "${_beso_cgm_cuda_prefix}.csv")
    add_test(NAME beso_cgm_candidate_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_beso_cgm_diagnostic.py"
        "${_beso_cgm_serial_prefix}" "$<TARGET_FILE:topd2>" "${_beso_cgm_cuda_prefix}")
    set_tests_properties(beso_cgm_backend_parity PROPERTIES
      DEPENDS "beso_cgm_case_run_serial;beso_cgm_case_run_cuda")
    set_tests_properties(beso_cgm_candidate_parity PROPERTIES
      DEPENDS "beso_cgm_case_outputs_serial;beso_cgm_case_run_cuda")
    set_tests_properties(beso_cgm_case_run_cuda beso_cgm_backend_parity
      beso_cgm_candidate_parity PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  add_executable(test_dense_equality_sqp
    tests/test_dense_equality_sqp.cc Optimizers/SparseUMFPACKKKT.cc)
  deal_ii_setup_target(test_dense_equality_sqp)
  add_test(NAME dense_equality_sqp COMMAND test_dense_equality_sqp)
  set_tests_properties(dense_equality_sqp PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_implicit_circle2d tests/test_implicit_circle2d.cc)
  add_test(NAME implicit_circle2d COMMAND test_implicit_circle2d)
  set_tests_properties(implicit_circle2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_sampled_level_set2d
    tests/test_sampled_level_set2d.cc)
  add_test(NAME sampled_level_set2d COMMAND test_sampled_level_set2d)
  set_tests_properties(sampled_level_set2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_cut_cell2d tests/test_cut_cell2d.cc)
  add_test(NAME cut_cell2d COMMAND test_cut_cell2d)
  set_tests_properties(cut_cell2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_cut_cell_variation2d tests/test_cut_cell_variation2d.cc)
  add_test(NAME cut_cell_variation2d COMMAND test_cut_cell_variation2d)
  add_executable(test_cut_polygon_q1_variation2d tests/test_cut_polygon_q1_variation2d.cc)
  add_test(NAME cut_polygon_q1_variation2d COMMAND test_cut_polygon_q1_variation2d)
  add_executable(test_cut_polygon_heat_adjoint2d tests/test_cut_polygon_heat_adjoint2d.cc)
  add_test(NAME cut_polygon_heat_adjoint2d COMMAND test_cut_polygon_heat_adjoint2d)
  add_executable(test_cut_polygon_elastic_adjoint2d tests/test_cut_polygon_elastic_adjoint2d.cc)
  add_test(NAME cut_polygon_elastic_adjoint2d COMMAND test_cut_polygon_elastic_adjoint2d)
  add_executable(test_levelset_hole_seeding2d tests/test_levelset_hole_seeding2d.cc)
  add_test(NAME levelset_hole_seeding2d COMMAND test_levelset_hole_seeding2d)
  add_executable(test_levelset_reinitialization2d
    tests/test_levelset_reinitialization2d.cc)
  add_test(NAME levelset_reinitialization2d
    COMMAND test_levelset_reinitialization2d)
  set_tests_properties(levelset_reinitialization2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_levelset_evolution2d
    tests/test_levelset_evolution2d.cc)
  add_test(NAME levelset_evolution2d COMMAND test_levelset_evolution2d)
  set_tests_properties(levelset_evolution2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_levelset_translation2d
    tests/test_levelset_translation2d.cc)
  add_test(NAME levelset_translation2d COMMAND test_levelset_translation2d)
  set_tests_properties(levelset_translation2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_bilinear_cut_compliance_gradient2d tests/test_bilinear_cut_compliance_gradient2d.cc)
  add_test(NAME bilinear_cut_compliance_gradient2d COMMAND test_bilinear_cut_compliance_gradient2d)
  set_tests_properties(bilinear_cut_compliance_gradient2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_bilinear_cut_boundary_gradient2d tests/test_bilinear_cut_boundary_gradient2d.cc)
  add_test(NAME bilinear_cut_boundary_gradient2d COMMAND test_bilinear_cut_boundary_gradient2d)
  set_tests_properties(bilinear_cut_boundary_gradient2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_bilinear_cut_q1_volume_gradient2d tests/test_bilinear_cut_q1_volume_gradient2d.cc)
  add_test(NAME bilinear_cut_q1_volume_gradient2d COMMAND test_bilinear_cut_q1_volume_gradient2d)
  set_tests_properties(bilinear_cut_q1_volume_gradient2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_bilinear_cut_area_gradient2d tests/test_bilinear_cut_area_gradient2d.cc)
  add_test(NAME bilinear_cut_area_gradient2d COMMAND test_bilinear_cut_area_gradient2d)
  set_tests_properties(bilinear_cut_area_gradient2d PROPERTIES RUN_SERIAL TRUE)
  add_executable(test_polygon_area_derivative2d
    tests/test_polygon_area_derivative2d.cc)
  add_test(NAME polygon_area_derivative2d COMMAND test_polygon_area_derivative2d)
  set_tests_properties(polygon_area_derivative2d PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_heat_discrete_shape_direction
    COMMAND implicit_heat_circle_shape_derivative 65 10 0.5 discrete)
  set_tests_properties(implicit_heat_discrete_shape_direction PROPERTIES RUN_SERIAL TRUE)
  add_test(NAME implicit_heat_nodal_shape_reference
    COMMAND implicit_heat_circle_shape_derivative 17 10 0.5 nodal)
  set_tests_properties(implicit_heat_nodal_shape_reference PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  add_test(NAME implicit_heat_area_descent_reference
    COMMAND implicit_heat_circle_shape_derivative 17 10 0.5 descent)
  set_tests_properties(implicit_heat_area_descent_reference PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  foreach(nodes 17 25 33)
    add_test(NAME implicit_heat_analytic_reinit_${nodes}
      COMMAND implicit_heat_circle_shape_derivative ${nodes} 10 0.5 analytic-evolve-reinit)
    set_tests_properties(implicit_heat_analytic_reinit_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  add_test(NAME implicit_heat_shape_sequence_reference
    COMMAND implicit_heat_circle_shape_derivative 17 10 0.5 sequence)
  set_tests_properties(implicit_heat_shape_sequence_reference PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  foreach(nodes 17 25 33)
    add_test(NAME implicit_heat_analytic_evolution_${nodes}
      COMMAND implicit_heat_circle_shape_derivative ${nodes} 10 0.5 analytic-evolve)
    set_tests_properties(implicit_heat_analytic_evolution_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  foreach(nodes 49 65)
    add_test(NAME implicit_heat_seeded_evolution_${nodes}
      COMMAND implicit_heat_circle_shape_derivative ${nodes} 10 0.5 seeded-analytic-evolve)
    set_tests_properties(implicit_heat_seeded_evolution_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  add_test(NAME implicit_heat_reinitialized_evolution
    COMMAND implicit_heat_circle_shape_derivative 17 10 0.5 evolve)
  set_tests_properties(implicit_heat_reinitialized_evolution PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  foreach(nodes 17 25 33)
    add_test(NAME implicit_heat_bilinear_comparison_${nodes}
      COMMAND implicit_heat_circle_shape_derivative ${nodes} 10 0.5 compare)
    set_tests_properties(implicit_heat_bilinear_comparison_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
    add_test(NAME implicit_heat_bilinear_high_order_${nodes}
      COMMAND implicit_heat_circle_shape_derivative ${nodes} 10 0.5 compare 1e-6 /dev/null 6)
    set_tests_properties(implicit_heat_bilinear_high_order_${nodes} PROPERTIES RUN_SERIAL TRUE TIMEOUT 300)
  endforeach()
  add_executable(test_implicit_heat2d
    tests/test_implicit_heat2d.cc Models/ImplicitHeat2D.cc
    Models/ImplicitHeatSAND2D.cc Optimizers/SparseUMFPACKKKT.cc)
  deal_ii_setup_target(test_implicit_heat2d)
  add_test(NAME implicit_heat2d COMMAND test_implicit_heat2d)
  set_tests_properties(implicit_heat2d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  add_test(NAME sampled_heat_reference_cli
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_sampled_heat_reference_cli.py"
      "$<TARGET_FILE:topd2>")
  set_tests_properties(sampled_heat_reference_cli PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  add_executable(test_conformal_ellipse_heat2d
    tests/test_conformal_ellipse_heat2d.cc
    Models/ConformalEllipseHeat2D.cc Models/ImplicitHeat2D.cc)
  deal_ii_setup_target(test_conformal_ellipse_heat2d)
  add_test(NAME conformal_ellipse_heat2d COMMAND test_conformal_ellipse_heat2d)
  set_tests_properties(conformal_ellipse_heat2d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
  add_executable(test_implicit_elasticity2d
    tests/test_implicit_elasticity2d.cc Models/ImplicitElasticity2D.cc
    Models/ImplicitHeat2D.cc)
  deal_ii_setup_target(test_implicit_elasticity2d)
  add_test(NAME implicit_elasticity2d COMMAND test_implicit_elasticity2d)
  set_tests_properties(implicit_elasticity2d PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")

  if(NOT Kokkos_ENABLE_CUDA)
    add_executable(test_heat_sand
      tests/test_heat_sand.cc Models/HeatSAND.cc Models/Heat.cc Models/PortableHeatQ1.cc)
    deal_ii_setup_target(test_heat_sand)
    target_link_libraries(test_heat_sand Kokkos::kokkos)
    add_test(NAME heat_sand_actions COMMAND test_heat_sand)
    set_tests_properties(heat_sand_actions PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  endif()

  add_executable(test_elasticity_sand
    tests/test_elasticity_sand.cc Models/ElasticitySAND.cc)
  deal_ii_setup_target(test_elasticity_sand)
  add_test(NAME elasticity_sand_jacobian_actions
    COMMAND test_elasticity_sand)
  set_tests_properties(elasticity_sand_jacobian_actions PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1")

  add_executable(test_elasticity_sand_optimization_callbacks
    tests/test_elasticity_sand_optimization_callbacks.cc
    Optimizers/SparseUMFPACKKKT.cc
    Models/ElasticitySAND.cc
    Models/ElasticitySANDOptimization.cc
    Models/ElasticitySANDOptimizationCallbacks.cc)
  target_include_directories(test_elasticity_sand_optimization_callbacks PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/generated")
  deal_ii_setup_target(test_elasticity_sand_optimization_callbacks)
  add_test(NAME elasticity_sand_optimization_callbacks
    COMMAND test_elasticity_sand_optimization_callbacks)
  set_tests_properties(elasticity_sand_optimization_callbacks PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")

  add_executable(test_spectral_volume_step tests/test_spectral_volume_step.cc)
  add_test(NAME spectral_volume_step COMMAND test_spectral_volume_step)
  add_executable(test_displacement_objective_3d
    tests/test_displacement_objective_3d.cc Models/Elasticity3D.cc
    Models/PortableElasticityGmsh.cc)
  deal_ii_setup_target(test_displacement_objective_3d)
  add_test(NAME displacement_objective_3d_gradient
    COMMAND test_displacement_objective_3d)
  set_tests_properties(displacement_objective_3d_gradient PROPERTIES
    RUN_SERIAL TRUE ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1")

  add_executable(test_elasticity_stress_gradient
    tests/test_elasticity_stress_gradient.cc Models/Elasticity.cc
    Models/PortableElasticityGmsh.cc)
  target_link_libraries(test_elasticity_stress_gradient Kokkos::kokkos)
  deal_ii_setup_target(test_elasticity_stress_gradient)
  add_test(NAME elasticity_ks_stress_total_gradient
    COMMAND test_elasticity_stress_gradient)
  set_tests_properties(elasticity_ks_stress_total_gradient PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1")

  add_executable(test_mma tests/test_mma.cc)
  target_link_libraries(test_mma PRIVATE Kokkos::kokkos)
  add_test(NAME mma_update_serial COMMAND test_mma serial)
  set_tests_properties(mma_update_serial PROPERTIES RUN_SERIAL TRUE)
  if(Kokkos_ENABLE_CUDA)
    add_test(NAME mma_update_cuda COMMAND test_mma cuda)
    set_tests_properties(mma_update_cuda PROPERTIES RUN_SERIAL TRUE)
  endif()
  add_executable(test_mma_constraints tests/test_mma_constraints.cc)
  target_link_libraries(test_mma_constraints PRIVATE Kokkos::kokkos)
  add_test(NAME mma_constraints_serial COMMAND test_mma_constraints serial)
  set_tests_properties(mma_constraints_serial PROPERTIES RUN_SERIAL TRUE)
  if(Kokkos_ENABLE_CUDA)
    add_test(NAME mma_constraints_cuda COMMAND test_mma_constraints cuda)
    set_tests_properties(mma_constraints_cuda PROPERTIES RUN_SERIAL TRUE)
  endif()
  add_executable(test_gcmma_update tests/test_gcmma_update.cc)
  target_link_libraries(test_gcmma_update PRIVATE Kokkos::kokkos)
  add_test(NAME gcmma_update_serial COMMAND test_gcmma_update serial)
  set_tests_properties(gcmma_update_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    add_test(NAME gcmma_update_cuda COMMAND test_gcmma_update cuda)
    set_tests_properties(gcmma_update_cuda PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  endif()
  add_executable(test_nand_volume_adapters tests/test_nand_volume_adapters.cc)
  target_link_libraries(test_nand_volume_adapters PRIVATE Kokkos::kokkos)
  add_test(NAME nand_volume_adapters_serial
    COMMAND test_nand_volume_adapters serial)
  set_tests_properties(nand_volume_adapters_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    add_test(NAME nand_volume_adapters_cuda
      COMMAND test_nand_volume_adapters cuda)
    set_tests_properties(nand_volume_adapters_cuda PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  endif()
  set(_gcmma_case_file "${CMAKE_SOURCE_DIR}/cases/gcmma-cantilever-2d.json")
  set(_gcmma_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/gcmma-cantilever-2d-serial")
  set(_gcmma_serial_prefix
    "${_gcmma_serial_directory}/gcmma-cantilever-2d")
  add_test(NAME gcmma_cantilever_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_gcmma_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_gcmma_serial_directory}")
  add_test(NAME gcmma_cantilever_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_gcmma_serial_prefix}")
  set_tests_properties(gcmma_cantilever_case_outputs_serial PROPERTIES
    DEPENDS gcmma_cantilever_case_run_serial)
  set_tests_properties(gcmma_cantilever_case_run_serial
    gcmma_cantilever_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  set(_gcmma_heat_case_file "${CMAKE_SOURCE_DIR}/cases/gcmma-heat-2d.json")
  set(_gcmma_heat_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/gcmma-heat-2d-serial")
  set(_gcmma_heat_serial_prefix
    "${_gcmma_heat_serial_directory}/gcmma-heat-2d")
  add_test(NAME gcmma_heat_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_gcmma_heat_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_gcmma_heat_serial_directory}")
  add_test(NAME gcmma_heat_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_gcmma_heat_serial_prefix}")
  set_tests_properties(gcmma_heat_case_outputs_serial PROPERTIES
    DEPENDS gcmma_heat_case_run_serial)
  set_tests_properties(gcmma_heat_case_run_serial
    gcmma_heat_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  foreach(_physics elasticity heat)
    set(_fixture "gcmma-${_physics}-loads-2d")
    set(_suite "gcmma_${_physics}_loads")
    set(_backends serial)
    if(Kokkos_ENABLE_CUDA)
      list(APPEND _backends cuda)
    endif()
    foreach(_backend IN LISTS _backends)
      set(_directory "${CMAKE_BINARY_DIR}/case-runs/${_fixture}-${_backend}")
      set(_run "${_suite}_case_run_${_backend}")
      set(_outputs "${_suite}_case_outputs_${_backend}")
      add_test(NAME "${_run}"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${CMAKE_SOURCE_DIR}/cases/${_fixture}.json"
          --executable "$<TARGET_FILE:topd2>" --backend "${_backend}"
          --output-dir "${_directory}")
      add_test(NAME "${_outputs}"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
          "${_directory}/${_fixture}")
      set_tests_properties("${_outputs}" PROPERTIES DEPENDS "${_run}")
      set_tests_properties("${_run}" "${_outputs}" PROPERTIES RUN_SERIAL TRUE
        ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
      if(Kokkos_ENABLE_CUDA)
        set_tests_properties("${_run}" PROPERTIES ENVIRONMENT_MODIFICATION
          "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
      endif()
    endforeach()
    if(Kokkos_ENABLE_CUDA)
      add_test(NAME "${_suite}_backend_parity"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
          "${CMAKE_BINARY_DIR}/case-runs/${_fixture}-serial/${_fixture}.csv"
          "${CMAKE_BINARY_DIR}/case-runs/${_fixture}-cuda/${_fixture}.csv")
      set_tests_properties("${_suite}_backend_parity" PROPERTIES
        DEPENDS "${_suite}_case_run_serial;${_suite}_case_run_cuda")
    endif()
  endforeach()
  set(_sand_heat_case_file "${CMAKE_SOURCE_DIR}/cases/sand-sqp-heat-2d.json")
  set(_sand_heat_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/sand-sqp-heat-2d-serial")
  set(_sand_heat_serial_prefix
    "${_sand_heat_serial_directory}/sand-sqp-heat-2d")
  add_test(NAME sand_sqp_heat_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sand_heat_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sand_heat_serial_directory}")
  add_test(NAME sand_sqp_heat_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sand_sqp_outputs.py"
      "${_sand_heat_serial_prefix}")
  set_tests_properties(sand_sqp_heat_case_outputs_serial PROPERTIES
    DEPENDS sand_sqp_heat_case_run_serial)
  set_tests_properties(sand_sqp_heat_case_run_serial
    sand_sqp_heat_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  set(_sand_elasticity_stress_case_file
    "${CMAKE_SOURCE_DIR}/cases/sand-sqp-elasticity-ks-stress-2d-8x4.json")
  set(_sand_elasticity_stress_directory
    "${CMAKE_BINARY_DIR}/case-runs/sand-sqp-elasticity-ks-stress-2d-8x4-ctest")
  set(_sand_elasticity_stress_prefix
    "${_sand_elasticity_stress_directory}/sand-sqp-elasticity-ks-stress-2d-8x4")
  add_test(NAME sand_sqp_elasticity_ks_stress_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_sand_elasticity_stress_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sand_elasticity_stress_directory}")
  add_test(NAME sand_sqp_elasticity_ks_stress_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sand_sqp_elasticity_ks_outputs.py"
      "${_sand_elasticity_stress_prefix}")
  set_tests_properties(sand_sqp_elasticity_ks_stress_case_outputs_serial
    PROPERTIES DEPENDS sand_sqp_elasticity_ks_stress_case_run_serial)
  set_tests_properties(sand_sqp_elasticity_ks_stress_case_run_serial
    sand_sqp_elasticity_ks_stress_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  set(_sand_heat_constraint_case_file
    "${CMAKE_SOURCE_DIR}/cases/sand-sqp-heat-mean-temperature-constraint-2d.json")
  set(_sand_heat_constraint_directory
    "${CMAKE_BINARY_DIR}/case-runs/sand-sqp-heat-mean-temperature-constraint-serial")
  set(_sand_heat_constraint_prefix
    "${_sand_heat_constraint_directory}/sand-sqp-heat-mean-temperature-constraint-2d-fixed-budget")
  add_test(NAME sand_sqp_heat_mean_temperature_constraint_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_sand_heat_constraint_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sand_heat_constraint_directory}")
  add_test(NAME sand_sqp_heat_mean_temperature_constraint_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sand_sqp_constraint_outputs.py"
      "${_sand_heat_constraint_prefix}")
  set_tests_properties(sand_sqp_heat_mean_temperature_constraint_outputs_serial
    PROPERTIES DEPENDS sand_sqp_heat_mean_temperature_constraint_run_serial)
  set_tests_properties(sand_sqp_heat_mean_temperature_constraint_run_serial
    sand_sqp_heat_mean_temperature_constraint_outputs_serial PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  set(_sand_heat_long_case_file
    "${CMAKE_SOURCE_DIR}/cases/sand-sqp-heat-2d-2000iter.json")
  set(_sand_heat_long_directory
    "${CMAKE_BINARY_DIR}/case-runs/sand-sqp-heat-2d-converged-serial")
  set(_sand_heat_long_prefix
    "${_sand_heat_long_directory}/sand-sqp-heat-2d-2000iter")
  add_test(NAME sand_sqp_heat_converged_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_sand_heat_long_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sand_heat_long_directory}")
  add_test(NAME sand_sqp_heat_converged_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sand_sqp_converged_outputs.py"
      "${_sand_heat_long_prefix}")
  set_tests_properties(sand_sqp_heat_converged_case_outputs_serial PROPERTIES
    DEPENDS sand_sqp_heat_converged_case_run_serial)
  set(_sand_heat_cost_case_file
    "${CMAKE_SOURCE_DIR}/cases/sand-sqp-heat-8x8-cost-probe.json")
  set(_sand_heat_cost_directory
    "${CMAKE_BINARY_DIR}/case-runs/sand-sqp-heat-8x8-cost-probe-serial")
  set(_sand_heat_cost_prefix
    "${_sand_heat_cost_directory}/sand-sqp-heat-8x8-5update-cost-probe")
  add_test(NAME sand_sqp_heat_8x8_cost_probe_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_sand_heat_cost_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sand_heat_cost_directory}")
  add_test(NAME sand_sqp_heat_8x8_cost_probe_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sand_sqp_heat_cost_probe.py"
      "${_sand_heat_cost_prefix}")
  set_tests_properties(sand_sqp_heat_8x8_cost_probe_run_serial
    sand_sqp_heat_8x8_cost_probe_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  set_tests_properties(sand_sqp_heat_8x8_cost_probe_outputs_serial PROPERTIES
    DEPENDS sand_sqp_heat_8x8_cost_probe_run_serial)
  set(_nand_heat_sand_reference_case
    "${CMAKE_SOURCE_DIR}/cases/nand-heat-oc-sand-reference-2d.json")
  set(_nand_heat_sand_reference_directory
    "${CMAKE_BINARY_DIR}/case-runs/nand-heat-oc-sand-reference-serial")
  set(_nand_heat_sand_reference_prefix
    "${_nand_heat_sand_reference_directory}/nand-heat-oc-sand-reference-2d")
  add_test(NAME nand_heat_sand_reference_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_nand_heat_sand_reference_case}"
      --executable "$<TARGET_FILE:topd2>" --backend serial
      --output-dir "${_nand_heat_sand_reference_directory}")
  add_test(NAME nand_heat_sand_reference_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_nand_heat_sand_reference.py"
      "${_nand_heat_sand_reference_prefix}")
  set_tests_properties(nand_heat_sand_reference_case_outputs_serial PROPERTIES
    DEPENDS nand_heat_sand_reference_case_run_serial)
  set_tests_properties(
    sand_sqp_heat_converged_case_run_serial
    sand_sqp_heat_converged_case_outputs_serial
    nand_heat_sand_reference_case_run_serial
    nand_heat_sand_reference_case_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    set(_gcmma_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/gcmma-cantilever-2d-cuda")
    set(_gcmma_cuda_prefix "${_gcmma_cuda_directory}/gcmma-cantilever-2d")
    add_test(NAME gcmma_cantilever_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_gcmma_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_gcmma_cuda_directory}")
    add_test(NAME gcmma_cantilever_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_gcmma_cuda_prefix}")
    add_test(NAME gcmma_cantilever_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_gcmma_serial_prefix}.csv" "${_gcmma_cuda_prefix}.csv")
    set_tests_properties(gcmma_cantilever_case_outputs_cuda PROPERTIES
      DEPENDS gcmma_cantilever_case_run_cuda)
    set_tests_properties(gcmma_cantilever_backend_parity PROPERTIES
      DEPENDS
        "gcmma_cantilever_case_run_serial;gcmma_cantilever_case_run_cuda")
    set_tests_properties(gcmma_cantilever_case_run_cuda
      gcmma_cantilever_case_outputs_cuda gcmma_cantilever_backend_parity
      PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
    set_tests_properties(gcmma_cantilever_case_run_serial
      gcmma_cantilever_case_outputs_serial gcmma_cantilever_case_run_cuda
      gcmma_cantilever_case_outputs_cuda gcmma_cantilever_backend_parity
      PROPERTIES ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_gcmma_heat_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/gcmma-heat-2d-cuda")
    set(_gcmma_heat_cuda_prefix
      "${_gcmma_heat_cuda_directory}/gcmma-heat-2d")
    add_test(NAME gcmma_heat_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_gcmma_heat_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_gcmma_heat_cuda_directory}")
    add_test(NAME gcmma_heat_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_gcmma_heat_cuda_prefix}")
    add_test(NAME gcmma_heat_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_gcmma_heat_serial_prefix}.csv" "${_gcmma_heat_cuda_prefix}.csv")
    set_tests_properties(gcmma_heat_case_outputs_cuda PROPERTIES
      DEPENDS gcmma_heat_case_run_cuda)
    set_tests_properties(gcmma_heat_backend_parity PROPERTIES
      DEPENDS "gcmma_heat_case_run_serial;gcmma_heat_case_run_cuda")
    set_tests_properties(gcmma_heat_case_run_serial gcmma_heat_case_outputs_serial
      gcmma_heat_case_run_cuda gcmma_heat_case_outputs_cuda
      gcmma_heat_backend_parity PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
    set_tests_properties(gcmma_heat_case_run_serial gcmma_heat_case_outputs_serial
      gcmma_heat_case_run_cuda gcmma_heat_case_outputs_cuda
      gcmma_heat_backend_parity PROPERTIES ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(gcmma_heat_case_run_cuda gcmma_heat_case_outputs_cuda
      gcmma_heat_backend_parity PROPERTIES ENVIRONMENT
        "CUDA_VISIBLE_DEVICES=0;OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  endif()
  macro(add_fixed_density_reference_suite backend)
    foreach(_physics heat elasticity)
      set(_fixed_case_names
        "fixed-density-${_physics}-direct"
        "fixed-density-${_physics}-iterative-assembled"
        "fixed-density-${_physics}-iterative-matrix-free"
        "fixed-density-${_physics}-optimization-evaluation"
        "fixed-density-${_physics}-iterative-cg"
        "fixed-density-${_physics}-iterative-ssor")
      set(_fixed_run_tests)
      set(_fixed_prefixes)
      foreach(_kind IN LISTS _fixed_case_names)
        set(_fixed_case_file "${CMAKE_SOURCE_DIR}/cases/${_kind}.json")
        set(_fixed_directory
          "${CMAKE_BINARY_DIR}/case-runs/${_kind}-${backend}")
        set(_fixed_prefix "${_fixed_directory}/${_kind}")
        set(_fixed_test "${_kind}_run_${backend}")
        add_test(NAME "${_fixed_test}"
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
            run "${_fixed_case_file}" --executable "$<TARGET_FILE:topd2>"
            --backend "${backend}" --output-dir "${_fixed_directory}")
        list(APPEND _fixed_run_tests "${_fixed_test}")
        list(APPEND _fixed_prefixes "${_fixed_prefix}")
      endforeach()
      list(GET _fixed_prefixes 0 _fixed_direct_prefix)
      list(GET _fixed_prefixes 1 _fixed_iterative_assembled_prefix)
      list(GET _fixed_prefixes 2 _fixed_iterative_matrix_free_prefix)
      list(GET _fixed_prefixes 3 _fixed_optimization_prefix)
      list(GET _fixed_prefixes 4 _fixed_iterative_cg_prefix)
      list(GET _fixed_prefixes 5 _fixed_iterative_ssor_prefix)
      set(_fixed_compare_test "fixed_density_${_physics}_compare_${backend}")
      add_test(NAME "${_fixed_compare_test}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_fixed_density_reference.py"
          "${_physics}" "${_fixed_direct_prefix}"
          "${_fixed_optimization_prefix}"
          "${_fixed_iterative_assembled_prefix}"
          "${_fixed_iterative_matrix_free_prefix}"
          "${_fixed_iterative_cg_prefix}"
          "${_fixed_iterative_ssor_prefix}" "1e-4")
      set_tests_properties("${_fixed_compare_test}" PROPERTIES
        DEPENDS "${_fixed_run_tests}")
      list(APPEND _fixed_run_tests "${_fixed_compare_test}")
      set_tests_properties(${_fixed_run_tests} PROPERTIES RUN_SERIAL TRUE
        ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
    endforeach()
  endmacro()
  add_fixed_density_reference_suite(serial)
  add_test(NAME optimizer_capability_contract
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tools/generate_optimizer_capabilities.py" --check)
  add_test(NAME solid_load_patch
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_solid_load_patch.py" "$<TARGET_FILE:topd2>")
  set_tests_properties(solid_load_patch PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    set_tests_properties(solid_load_patch PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()
  add_test(NAME compiled_mesh_budget_preflight
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_app_mesh_budget.py" "$<TARGET_FILE:topd2>")
  add_test(NAME case_schema
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_case_config.py")
  add_test(NAME backend_parity_script
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_backend_parity.py")
  add_test(NAME case_runner
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_topd2_runner.py")
  add_test(NAME c3_manifest_coverage
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_c3_coverage.py")
  add_test(NAME portable_switch_matrix_inventory
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_portable_matrix_inventory.py")
  add_test(NAME portable_case_profile
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_portable_case_profile.py")
  add_test(NAME density_memory_realization
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_density_memory.py" "$<TARGET_FILE:topd2>")
  set_tests_properties(density_memory_realization PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_test(NAME checkpoint_realization
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_checkpoint_realization.py" "$<TARGET_FILE:topd2>")
  add_test(NAME source_bracket_design_checkpoint
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_rutsch_source_checkpoint.py")
  add_test(NAME source_bracket_projection_linearization
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_rutsch_source_linearization.py")
  set_tests_properties(source_bracket_projection_linearization PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")
  set_tests_properties(checkpoint_realization PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_test(NAME heat_design_output
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_design_output.py" "$<TARGET_FILE:topd2>")
  set_tests_properties(heat_design_output PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  add_test(NAME optimization_restart_checkpoint
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_restart_checkpoint.py"
      "${CMAKE_SOURCE_DIR}/cases/restart-checkpoint-cantilever-2d.json"
      "$<TARGET_FILE:topd2>"
      "${CMAKE_BINARY_DIR}/restart-checkpoint-test")
  set_tests_properties(optimization_restart_checkpoint PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  add_test(NAME projected_optimization_restart_checkpoint
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_restart_checkpoint.py"
      "${CMAKE_SOURCE_DIR}/cases/restart-checkpoint-projected-cantilever-2d.json"
      "$<TARGET_FILE:topd2>"
      "${CMAKE_BINARY_DIR}/projected-restart-checkpoint-test")
  set_tests_properties(projected_optimization_restart_checkpoint PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  if(Kokkos_ENABLE_CUDA)
    add_test(NAME optimization_restart_checkpoint_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/test_restart_checkpoint.py"
        "${CMAKE_SOURCE_DIR}/cases/restart-checkpoint-cantilever-2d.json"
        "$<TARGET_FILE:topd2>"
        "${CMAKE_BINARY_DIR}/restart-checkpoint-cuda-test" cuda)
    set_tests_properties(optimization_restart_checkpoint_cuda PROPERTIES
      RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
    add_test(NAME projected_optimization_restart_checkpoint_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/test_restart_checkpoint.py"
        "${CMAKE_SOURCE_DIR}/cases/restart-checkpoint-projected-cantilever-2d.json"
        "$<TARGET_FILE:topd2>"
        "${CMAKE_BINARY_DIR}/projected-restart-checkpoint-cuda-test" cuda)
    set_tests_properties(projected_optimization_restart_checkpoint_cuda PROPERTIES
      RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1")
  endif()
  add_test(NAME realization_pipeline
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_realization_pipeline.py")
  add_test(NAME realization_profile
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_realization_profile.py")
  add_test(NAME realization_acceptance
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_realization_acceptance.py")
  add_test(NAME realization_record
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_realization_record.py")
  add_test(NAME boundary_attachments_2d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_boundary_attachments.py")
  add_test(NAME scale_manifest_parser
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_scale_runner.py")
  add_test(NAME gallery_renderer
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_render_gallery.py")
  add_test(NAME voxel_surface_realization
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_voxel_surface.py")
  add_test(NAME voxel_realization_record
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_voxel_realization.py")
  add_test(NAME boundary_attachments_3d
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_boundary_attachments_3d.py")
  add_test(NAME case_validate_3d_realization
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      validate "${CMAKE_SOURCE_DIR}/cases/elasticity-cantilever-16x16x32-realization.json")

  set(_case_file "${CMAKE_SOURCE_DIR}/cases/minimal.json")
  set(_serial_directory "${CMAKE_BINARY_DIR}/case-runs/serial")
  set(_serial_prefix "${_serial_directory}/minimal-elasticity")
  add_test(NAME case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_serial_directory}")
  add_test(NAME case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_serial_prefix}")
  set_tests_properties(case_outputs_serial PROPERTIES DEPENDS case_run_serial)

  set(_zero_load_case_file
    "${CMAKE_SOURCE_DIR}/cases/zero-load-cantilever-2d.json")
  set(_zero_load_directory "${CMAKE_BINARY_DIR}/case-runs/zero-load-oc")
  set(_zero_load_prefix "${_zero_load_directory}/zero-load-cantilever-2d")
  add_test(NAME zero_load_oc_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_zero_load_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_zero_load_directory}" --no-realization)
  add_test(NAME zero_load_oc_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_zero_load_oc.py" "${_zero_load_prefix}")
  set_tests_properties(zero_load_oc_case_outputs_serial PROPERTIES
    DEPENDS zero_load_oc_case_run_serial RUN_SERIAL TRUE)
  set_tests_properties(zero_load_oc_case_run_serial
    zero_load_oc_case_outputs_serial PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_zero_load_3d_case_file
    "${CMAKE_SOURCE_DIR}/cases/zero-load-cantilever-3d.json")
  set(_zero_load_3d_directory "${CMAKE_BINARY_DIR}/case-runs/zero-load-oc-3d")
  set(_zero_load_3d_prefix "${_zero_load_3d_directory}/zero-load-cantilever-3d")
  add_test(NAME zero_load_oc_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_zero_load_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_zero_load_3d_directory}" --no-realization)
  add_test(NAME zero_load_oc_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_zero_load_oc.py" "${_zero_load_3d_prefix}")
  set_tests_properties(zero_load_oc_3d_case_outputs_serial PROPERTIES
    DEPENDS zero_load_oc_3d_case_run_serial RUN_SERIAL TRUE)
  set_tests_properties(zero_load_oc_3d_case_run_serial
    zero_load_oc_3d_case_outputs_serial PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_operator_parity_assembled_case
    "${CMAKE_SOURCE_DIR}/cases/minimal-elasticity-assembled-cg-jacobi.json")
  set(_operator_parity_matrix_free_case
    "${CMAKE_SOURCE_DIR}/cases/minimal-elasticity-matrixfree-cpu.json")
  set(_operator_parity_assembled_directory
    "${CMAKE_BINARY_DIR}/case-runs/operator-parity-assembled")
  set(_operator_parity_matrix_free_directory
    "${CMAKE_BINARY_DIR}/case-runs/operator-parity-matrix-free-cpu")
  set(_operator_parity_assembled_prefix
    "${_operator_parity_assembled_directory}/minimal-elasticity-assembled-cg-jacobi")
  set(_operator_parity_matrix_free_prefix
    "${_operator_parity_matrix_free_directory}/minimal-elasticity-matrixfree-cpu")
  add_test(NAME matrix_free_cpu_assembled_reference_run
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_operator_parity_assembled_case}"
      --executable "$<TARGET_FILE:topd2>" --backend serial
      --output-dir "${_operator_parity_assembled_directory}" --no-realization)
  add_test(NAME matrix_free_cpu_native_run
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_operator_parity_matrix_free_case}"
      --executable "$<TARGET_FILE:topd2>" --backend serial
      --output-dir "${_operator_parity_matrix_free_directory}" --no-realization)
  set(_operator_parity_matrix_free_mg_case
    "${CMAKE_SOURCE_DIR}/cases/minimal-elasticity-matrixfree-cpu-mg.json")
  set(_operator_parity_matrix_free_mg_directory
    "${CMAKE_BINARY_DIR}/case-runs/operator-parity-matrix-free-cpu-mg")
  set(_operator_parity_matrix_free_mg_prefix
    "${_operator_parity_matrix_free_mg_directory}/minimal-elasticity-matrixfree-cpu-mg")
  add_test(NAME matrix_free_cpu_mg_run
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_operator_parity_matrix_free_mg_case}"
      --executable "$<TARGET_FILE:topd2>" --backend serial
      --output-dir "${_operator_parity_matrix_free_mg_directory}" --no-realization)
  add_test(NAME matrix_free_cpu_mg_operator_parity
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/compare_operator_runs.py"
      "${_operator_parity_assembled_prefix}"
      "${_operator_parity_matrix_free_mg_prefix}")
  set_tests_properties(matrix_free_cpu_mg_operator_parity PROPERTIES
    DEPENDS "matrix_free_cpu_assembled_reference_run;matrix_free_cpu_mg_run")
  add_test(NAME matrix_free_cpu_operator_parity
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/compare_operator_runs.py"
      "${_operator_parity_assembled_prefix}"
      "${_operator_parity_matrix_free_prefix}")
  set_tests_properties(matrix_free_cpu_operator_parity PROPERTIES
    DEPENDS "matrix_free_cpu_assembled_reference_run;matrix_free_cpu_native_run")
  set_tests_properties(matrix_free_cpu_assembled_reference_run
    matrix_free_cpu_native_run matrix_free_cpu_mg_run PROPERTIES
    RESOURCE_LOCK matrix_free_cpu_parity
    ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_density_none_directory "${CMAKE_BINARY_DIR}/case-runs/density-none-serial")
  set(_density_none_prefix "${_density_none_directory}/minimal-elasticity")
  add_test(NAME density_output_none_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_density_none_directory}"
      --density-output none)
  add_test(NAME density_output_none_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_density_none_prefix}")
  set_tests_properties(density_output_none_case_outputs_serial PROPERTIES
    DEPENDS density_output_none_case_run_serial)
  set_tests_properties(density_output_none_case_run_serial
    density_output_none_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_sensitivity_filter_case_file
    "${CMAKE_SOURCE_DIR}/cases/minimal-elasticity-sensitivity.json")
  set(_sensitivity_filter_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/sensitivity-filter-serial")
  set(_sensitivity_filter_serial_prefix
    "${_sensitivity_filter_serial_directory}/minimal-elasticity-sensitivity")
  add_test(NAME sensitivity_filter_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sensitivity_filter_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sensitivity_filter_serial_directory}")
  add_test(NAME sensitivity_filter_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_sensitivity_filter_serial_prefix}")
  set_tests_properties(sensitivity_filter_case_outputs_serial
    PROPERTIES DEPENDS sensitivity_filter_case_run_serial)
  set_tests_properties(sensitivity_filter_case_run_serial
    sensitivity_filter_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_projection_case_file
    "${CMAKE_SOURCE_DIR}/cases/projection-elasticity-2d.json")
  set(_projection_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/projection-elasticity-serial")
  set(_projection_serial_prefix
    "${_projection_serial_directory}/projection-elasticity-2d")
  add_test(NAME projection_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_projection_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_projection_serial_directory}")
  add_test(NAME projection_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_projection_serial_prefix}")
  set_tests_properties(projection_case_outputs_serial
    PROPERTIES DEPENDS projection_case_run_serial)
  set_tests_properties(projection_case_run_serial projection_case_outputs_serial
    PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  add_test(NAME projection_solve_reuse_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_projection_solve_reuse.py" "$<TARGET_FILE:topd2>")
  set_tests_properties(projection_solve_reuse_serial
    PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set_tests_properties(case_schema case_run_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_mvp_solid_case_file
    "${CMAKE_SOURCE_DIR}/cases/mvp-cantilever-solid.json")
  set(_mvp_solid_directory "${CMAKE_BINARY_DIR}/case-runs/mvp-cantilever-solid")
  set(_mvp_solid_prefix "${_mvp_solid_directory}/mvp-cantilever-solid")
  add_test(NAME mvp_solid_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mvp_solid_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_mvp_solid_directory}")
  add_test(NAME mvp_solid_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_realization_outputs.py"
      "${_mvp_solid_prefix}" "${_mvp_solid_case_file}")
  set_tests_properties(mvp_solid_case_outputs_serial
    PROPERTIES DEPENDS mvp_solid_case_run_serial)
  if(Kokkos_ENABLE_CUDA)
    find_package(CUDAToolkit REQUIRED)
    set_tests_properties(mvp_solid_case_run_serial mvp_solid_case_outputs_serial
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  else()
    set_tests_properties(mvp_solid_case_run_serial mvp_solid_case_outputs_serial
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()
  set_tests_properties(mvp_solid_case_run_serial mvp_solid_case_outputs_serial
    PROPERTIES ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1")

  set(_matrix_free_elasticity_case_file "${CMAKE_SOURCE_DIR}/cases/minimal-elasticity-matrix-free.json")
  set(_matrix_free_elasticity_serial_directory "${CMAKE_BINARY_DIR}/case-runs/matrix-free-elasticity-serial")
  set(_matrix_free_elasticity_serial_prefix "${_matrix_free_elasticity_serial_directory}/minimal-elasticity-matrix-free")
  add_test(NAME matrix_free_elasticity_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_matrix_free_elasticity_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_matrix_free_elasticity_serial_directory}")
  add_test(NAME matrix_free_elasticity_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_matrix_free_elasticity_serial_prefix}")
  set_tests_properties(matrix_free_elasticity_case_outputs_serial PROPERTIES DEPENDS matrix_free_elasticity_case_run_serial)
  set_tests_properties(matrix_free_elasticity_case_run_serial matrix_free_elasticity_case_outputs_serial
    PROPERTIES ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME elasticity_2d_operator_parity_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
      "${_serial_prefix}.csv" "${_matrix_free_elasticity_serial_prefix}.csv")
  set_tests_properties(elasticity_2d_operator_parity_serial PROPERTIES DEPENDS "case_run_serial;matrix_free_elasticity_case_run_serial")

  set(_mma_elasticity_case_file "${CMAKE_SOURCE_DIR}/cases/mma-elasticity-2d.json")
  set(_mma_elasticity_serial_directory "${CMAKE_BINARY_DIR}/case-runs/mma-elasticity-2d-serial")
  set(_mma_elasticity_serial_prefix "${_mma_elasticity_serial_directory}/mma-elasticity-2d")
  add_test(NAME mma_elasticity_case_run_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
    run "${_mma_elasticity_case_file}" --executable "$<TARGET_FILE:topd2>" --backend serial --output-dir "${_mma_elasticity_serial_directory}")
  add_test(NAME mma_elasticity_case_outputs_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_elasticity_serial_prefix}")
  set_tests_properties(mma_elasticity_case_outputs_serial PROPERTIES DEPENDS mma_elasticity_case_run_serial)
  set_tests_properties(mma_elasticity_case_run_serial mma_elasticity_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_mma_heat_3d_case_file "${CMAKE_SOURCE_DIR}/cases/mma-heat-3d.json")
  set(_mma_heat_3d_serial_directory "${CMAKE_BINARY_DIR}/case-runs/mma-heat-3d-serial")
  set(_mma_heat_3d_serial_prefix "${_mma_heat_3d_serial_directory}/mma-heat-3d")
  add_test(NAME mma_heat_3d_case_run_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
    run "${_mma_heat_3d_case_file}" --executable "$<TARGET_FILE:topd2>" --backend serial --output-dir "${_mma_heat_3d_serial_directory}")
  add_test(NAME mma_heat_3d_case_outputs_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_heat_3d_serial_prefix}")
  set_tests_properties(mma_heat_3d_case_outputs_serial PROPERTIES DEPENDS mma_heat_3d_case_run_serial)
  set_tests_properties(mma_heat_3d_case_run_serial mma_heat_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_mma_heat_2d_case_file "${CMAKE_SOURCE_DIR}/cases/mma-heat-2d.json")
  set(_mma_heat_2d_serial_directory "${CMAKE_BINARY_DIR}/case-runs/mma-heat-2d-serial")
  set(_mma_heat_2d_serial_prefix "${_mma_heat_2d_serial_directory}/mma-heat-2d")
  add_test(NAME mma_heat_2d_case_run_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
    run "${_mma_heat_2d_case_file}" --executable "$<TARGET_FILE:topd2>" --backend serial --output-dir "${_mma_heat_2d_serial_directory}")
  add_test(NAME mma_heat_2d_case_outputs_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_heat_2d_serial_prefix}")
  set_tests_properties(mma_heat_2d_case_outputs_serial PROPERTIES DEPENDS mma_heat_2d_case_run_serial)
  set_tests_properties(mma_heat_2d_case_run_serial mma_heat_2d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_mma_elasticity_3d_case_file "${CMAKE_SOURCE_DIR}/cases/mma-elasticity-3d.json")
  set(_mma_elasticity_3d_serial_directory "${CMAKE_BINARY_DIR}/case-runs/mma-elasticity-3d-serial")
  set(_mma_elasticity_3d_serial_prefix "${_mma_elasticity_3d_serial_directory}/mma-elasticity-3d")
  add_test(NAME mma_elasticity_3d_case_run_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
    run "${_mma_elasticity_3d_case_file}" --executable "$<TARGET_FILE:topd2>" --backend serial --output-dir "${_mma_elasticity_3d_serial_directory}")
  add_test(NAME mma_elasticity_3d_case_outputs_serial COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_elasticity_3d_serial_prefix}")
  set_tests_properties(mma_elasticity_3d_case_outputs_serial PROPERTIES DEPENDS mma_elasticity_3d_case_run_serial)
  set_tests_properties(mma_elasticity_3d_case_run_serial mma_elasticity_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_heat_case_file "${CMAKE_SOURCE_DIR}/cases/minimal-heat.json")
  set(_heat_serial_directory "${CMAKE_BINARY_DIR}/case-runs/heat-serial")
  set(_heat_serial_prefix "${_heat_serial_directory}/minimal-heat")
  add_test(NAME heat_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_heat_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_serial_directory}")
  add_test(NAME heat_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_heat_serial_prefix}")
  set_tests_properties(heat_case_outputs_serial PROPERTIES DEPENDS heat_case_run_serial)
  set_tests_properties(heat_case_run_serial heat_case_outputs_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_heat_center_sink_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-uniform-square-center-sink.json")
  set(_heat_center_sink_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-uniform-square-center-sink-serial")
  set(_heat_center_sink_serial_prefix
    "${_heat_center_sink_serial_directory}/heat-uniform-square-center-sink")
  add_test(NAME heat_uniform_square_center_sink_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_heat_center_sink_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_center_sink_serial_directory}")
  add_test(NAME heat_uniform_square_center_sink_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_heat_center_sink_serial_prefix}")
  set_tests_properties(heat_uniform_square_center_sink_case_outputs_serial
    PROPERTIES DEPENDS heat_uniform_square_center_sink_case_run_serial)
  set_tests_properties(heat_uniform_square_center_sink_case_run_serial
    heat_uniform_square_center_sink_case_outputs_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_heat_3d_case_file "${CMAKE_SOURCE_DIR}/cases/minimal-heat-3d.json")
  set(_heat_3d_serial_directory "${CMAKE_BINARY_DIR}/case-runs/heat-3d-serial")
  set(_heat_3d_serial_prefix "${_heat_3d_serial_directory}/minimal-heat-3d")
  add_test(NAME heat_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_heat_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_3d_serial_directory}")
  add_test(NAME heat_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_heat_3d_serial_prefix}")
  set_tests_properties(heat_3d_case_outputs_serial PROPERTIES
    DEPENDS heat_3d_case_run_serial)
  set_tests_properties(heat_3d_case_run_serial heat_3d_case_outputs_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_heat_mean_temperature_3d_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-mean-temperature-3d.json")
  set(_heat_mean_temperature_3d_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-mean-temperature-3d")
  set(_heat_mean_temperature_3d_prefix
    "${_heat_mean_temperature_3d_directory}/heat-mean-temperature-3d")
  add_test(NAME heat_mean_temperature_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_heat_mean_temperature_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_mean_temperature_3d_directory}")
  add_test(NAME heat_mean_temperature_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_heat_mean_temperature_3d_prefix}")
  set_tests_properties(heat_mean_temperature_3d_case_outputs_serial PROPERTIES
    DEPENDS heat_mean_temperature_3d_case_run_serial)
  set_tests_properties(heat_mean_temperature_3d_case_run_serial
    heat_mean_temperature_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  foreach(_heat_constraint_dimension IN ITEMS 2d 3d)
    set(_heat_constraint_case_file
      "${CMAKE_SOURCE_DIR}/cases/heat-mean-temperature-constraint-${_heat_constraint_dimension}.json")
    set(_heat_constraint_serial_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-mean-temperature-constraint-${_heat_constraint_dimension}-serial")
    set(_heat_constraint_serial_prefix
      "${_heat_constraint_serial_directory}/heat-mean-temperature-constraint-${_heat_constraint_dimension}")
    set("_heat_constraint_${_heat_constraint_dimension}_serial_prefix"
      "${_heat_constraint_serial_prefix}")
    add_test(NAME heat_response_constraint_${_heat_constraint_dimension}_case_run_serial
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_constraint_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend serial --output-dir "${_heat_constraint_serial_directory}")
    add_test(NAME heat_response_constraint_${_heat_constraint_dimension}_case_outputs_serial
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_response_constraint.py"
        "${_heat_constraint_serial_prefix}")
    set_tests_properties(
      heat_response_constraint_${_heat_constraint_dimension}_case_outputs_serial
      PROPERTIES DEPENDS
        heat_response_constraint_${_heat_constraint_dimension}_case_run_serial)
    set_tests_properties(
      heat_response_constraint_${_heat_constraint_dimension}_case_run_serial
      heat_response_constraint_${_heat_constraint_dimension}_case_outputs_serial
      PROPERTIES ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endforeach()

  set(_heat_constraint_fixed_region_case
    "${CMAKE_SOURCE_DIR}/cases/heat-mean-temperature-constraint-3d-fixed-region.json")
  set(_heat_constraint_fixed_region_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-mean-temperature-constraint-3d-fixed-region-serial")
  set(_heat_constraint_fixed_region_serial_prefix
    "${_heat_constraint_fixed_region_serial_directory}/heat-mean-temperature-constraint-3d-fixed-region")
  add_test(NAME heat_response_constraint_3d_fixed_region_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_heat_constraint_fixed_region_case}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_constraint_fixed_region_serial_directory}")
  add_test(NAME heat_response_constraint_3d_fixed_region_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_response_constraint_fixed_region_3d.py"
      "${_heat_constraint_fixed_region_serial_prefix}")
  set_tests_properties(heat_response_constraint_3d_fixed_region_outputs_serial
    PROPERTIES DEPENDS heat_response_constraint_3d_fixed_region_run_serial)
  set_tests_properties(heat_response_constraint_3d_fixed_region_run_serial
    heat_response_constraint_3d_fixed_region_outputs_serial PROPERTIES RUN_SERIAL TRUE
    ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  if(Kokkos_ENABLE_CUDA)
    set(_heat_constraint_fixed_region_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-mean-temperature-constraint-3d-fixed-region-cuda")
    set(_heat_constraint_fixed_region_cuda_prefix
      "${_heat_constraint_fixed_region_cuda_directory}/heat-mean-temperature-constraint-3d-fixed-region")
    add_test(NAME heat_response_constraint_3d_fixed_region_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_heat_constraint_fixed_region_case}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_constraint_fixed_region_cuda_directory}")
    add_test(NAME heat_response_constraint_3d_fixed_region_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_response_constraint_fixed_region_3d.py"
        "${_heat_constraint_fixed_region_cuda_prefix}")
    add_test(NAME heat_response_constraint_3d_fixed_region_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_response_constraint.py"
        "${_heat_constraint_fixed_region_serial_prefix}"
        "${_heat_constraint_fixed_region_cuda_prefix}"
        --allow-initial-feasible)
    set_tests_properties(heat_response_constraint_3d_fixed_region_outputs_cuda
      heat_response_constraint_3d_fixed_region_backend_parity PROPERTIES
      DEPENDS "heat_response_constraint_3d_fixed_region_run_serial;heat_response_constraint_3d_fixed_region_run_cuda")
    set_tests_properties(heat_response_constraint_3d_fixed_region_run_cuda
      heat_response_constraint_3d_fixed_region_outputs_cuda
      heat_response_constraint_3d_fixed_region_backend_parity PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  # A frozen optimized 3D Q1 cantilever field is conservatively coarsened to
  # Q2 for an independent response check. SciPy is an optional reference
  # dependency, so always run the application CPU/CUDA checks and add the
  # independent solve when the selected Python has NumPy and SciPy installed.
  set(_q2_optimized_field_case
    "${CMAKE_SOURCE_DIR}/cases/elasticity-cantilever-q2-optimized-field-8x8x16.json")
  set(_q2_optimized_field_design
    "${CMAKE_SOURCE_DIR}/cases/elasticity-cantilever-q2-optimized-field-8x8x16-density.json")
  set(_q2_optimized_field_backends serial)
  if(Kokkos_ENABLE_CUDA)
    list(APPEND _q2_optimized_field_backends cuda)
  endif()
  foreach(_q2_backend IN LISTS _q2_optimized_field_backends)
    set(_q2_optimized_field_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-cantilever-q2-optimized-field-8x8x16-${_q2_backend}")
    set(_q2_optimized_field_prefix
      "${_q2_optimized_field_directory}/elasticity-cantilever-q2-optimized-field-8x8x16")
    add_test(NAME "elasticity_q2_optimized_field_run_${_q2_backend}"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_q2_optimized_field_case}" --executable "$<TARGET_FILE:topd2>"
        --backend "${_q2_backend}" --output-dir "${_q2_optimized_field_directory}"
        --no-realization)
    add_test(NAME "elasticity_q2_optimized_field_outputs_${_q2_backend}"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_elasticity_q2_optimized_field.py"
        "${_q2_optimized_field_prefix}" "${_q2_optimized_field_design}" - 2e-6)
    set_tests_properties("elasticity_q2_optimized_field_outputs_${_q2_backend}"
      PROPERTIES DEPENDS "elasticity_q2_optimized_field_run_${_q2_backend}")
    set_tests_properties("elasticity_q2_optimized_field_run_${_q2_backend}"
      "elasticity_q2_optimized_field_outputs_${_q2_backend}"
      PROPERTIES RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
    if(Kokkos_ENABLE_CUDA)
      set_tests_properties("elasticity_q2_optimized_field_run_${_q2_backend}"
        "elasticity_q2_optimized_field_outputs_${_q2_backend}"
        PROPERTIES ENVIRONMENT_MODIFICATION
          "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    else()
      set_tests_properties("elasticity_q2_optimized_field_run_${_q2_backend}"
        "elasticity_q2_optimized_field_outputs_${_q2_backend}"
        PROPERTIES ENVIRONMENT_MODIFICATION
          "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    endif()
  endforeach()
  set(_q2_optimized_field_serial_prefix
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-cantilever-q2-optimized-field-8x8x16-serial/elasticity-cantilever-q2-optimized-field-8x8x16")
  if(Kokkos_ENABLE_CUDA)
    set(_q2_optimized_field_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-cantilever-q2-optimized-field-8x8x16-cuda/elasticity-cantilever-q2-optimized-field-8x8x16")
    add_test(NAME elasticity_q2_optimized_field_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_q2_optimized_field_serial_prefix}.csv"
        "${_q2_optimized_field_cuda_prefix}.csv")
    set_tests_properties(elasticity_q2_optimized_field_backend_parity
      PROPERTIES DEPENDS
        "elasticity_q2_optimized_field_run_serial;elasticity_q2_optimized_field_run_cuda"
        RUN_SERIAL TRUE)
  endif()

  set(TO_D2_REFERENCE_PYTHON "${Python3_EXECUTABLE}" CACHE FILEPATH
    "Python with NumPy and SciPy for independent reference checks")
  execute_process(COMMAND "${TO_D2_REFERENCE_PYTHON}" -c "import numpy, scipy"
    RESULT_VARIABLE _q2_reference_python_status
    OUTPUT_QUIET ERROR_QUIET)
  if(_q2_reference_python_status EQUAL 0)
    set(_q2_reference_json
      "${CMAKE_BINARY_DIR}/references/elasticity-cantilever-q2-optimized-field-8x8x16.json")
    add_test(NAME elasticity_q2_optimized_field_independent_reference
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${TO_D2_REFERENCE_PYTHON}"
        "${CMAKE_SOURCE_DIR}/tools/independent_q2_3d_cantilever.py"
        "${CMAKE_SOURCE_DIR}/cases/elasticity-cantilever-16x16x32-realization.json"
        "${CMAKE_SOURCE_DIR}/docs/assets/data/elasticity-cantilever-16x16x32-realization/density.vtu"
        --target-q2-case "${_q2_optimized_field_case}"
        --application-summary "${_q2_optimized_field_serial_prefix}.optimization.json"
        --output "${_q2_reference_json}")
    set_tests_properties(elasticity_q2_optimized_field_independent_reference
      PROPERTIES DEPENDS elasticity_q2_optimized_field_run_serial RUN_SERIAL TRUE
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    foreach(_q2_backend IN LISTS _q2_optimized_field_backends)
      set(_q2_optimized_field_prefix
        "${CMAKE_BINARY_DIR}/case-runs/elasticity-cantilever-q2-optimized-field-8x8x16-${_q2_backend}/elasticity-cantilever-q2-optimized-field-8x8x16")
      add_test(NAME "elasticity_q2_optimized_field_reference_check_${_q2_backend}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_elasticity_q2_optimized_field.py"
          "${_q2_optimized_field_prefix}" "${_q2_optimized_field_design}"
          "${_q2_reference_json}" 2e-6)
      set_tests_properties(
        "elasticity_q2_optimized_field_reference_check_${_q2_backend}"
        PROPERTIES DEPENDS
          "elasticity_q2_optimized_field_run_${_q2_backend};elasticity_q2_optimized_field_independent_reference"
          RUN_SERIAL TRUE)
    endforeach()
  else()
    message(STATUS
      "SciPy not found in TO_D2_REFERENCE_PYTHON; independent Q2 reference CTest is disabled")
  endif()

  set(_elasticity_displacement_case_file
    "${CMAKE_SOURCE_DIR}/cases/elasticity-displacement-constraint-2d.json")
  set(_elasticity_displacement_backends serial)
  if(Kokkos_ENABLE_CUDA)
    list(APPEND _elasticity_displacement_backends cuda)
  endif()
  foreach(_elasticity_displacement_backend IN LISTS
      _elasticity_displacement_backends)
    set(_elasticity_displacement_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-displacement-constraint-2d-${_elasticity_displacement_backend}")
    set(_elasticity_displacement_prefix
      "${_elasticity_displacement_directory}/elasticity-displacement-constraint-2d")
    add_test(NAME "elasticity_displacement_constraint_${_elasticity_displacement_backend}_run"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_elasticity_displacement_case_file}"
        --executable "$<TARGET_FILE:topd2>"
        --backend "${_elasticity_displacement_backend}"
        --output-dir "${_elasticity_displacement_directory}" --no-realization)
    add_test(NAME "elasticity_displacement_constraint_${_elasticity_displacement_backend}_outputs"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_elasticity_displacement_constraint.py"
        "${_elasticity_displacement_prefix}")
    set_tests_properties(
      "elasticity_displacement_constraint_${_elasticity_displacement_backend}_outputs"
      PROPERTIES DEPENDS
        "elasticity_displacement_constraint_${_elasticity_displacement_backend}_run")
    set_tests_properties(
      "elasticity_displacement_constraint_${_elasticity_displacement_backend}_run"
      "elasticity_displacement_constraint_${_elasticity_displacement_backend}_outputs"
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  endforeach()
  if(Kokkos_ENABLE_CUDA)
    set(_elasticity_displacement_serial_prefix
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-displacement-constraint-2d-serial/elasticity-displacement-constraint-2d")
    set(_elasticity_displacement_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-displacement-constraint-2d-cuda/elasticity-displacement-constraint-2d")
    add_test(NAME elasticity_displacement_constraint_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_elasticity_displacement_serial_prefix}.csv"
        "${_elasticity_displacement_cuda_prefix}.csv")
    set_tests_properties(elasticity_displacement_constraint_backend_parity
      PROPERTIES DEPENDS
        "elasticity_displacement_constraint_serial_run;elasticity_displacement_constraint_cuda_run"
        RUN_SERIAL TRUE)
  endif()

  set(_mbb_full_refined_case
    "${CMAKE_SOURCE_DIR}/cases/mbb-full-center-load-refined-120x40.json")
  set(_mbb_full_refined_backends serial)
  if(Kokkos_ENABLE_CUDA)
    list(APPEND _mbb_full_refined_backends cuda)
  endif()
  foreach(_mbb_full_refined_backend IN LISTS _mbb_full_refined_backends)
    set(_mbb_full_refined_directory
      "${CMAKE_BINARY_DIR}/case-runs/mbb-full-center-load-refined-120x40-${_mbb_full_refined_backend}")
    set(_mbb_full_refined_prefix
      "${_mbb_full_refined_directory}/mbb-full-center-load-refined-120x40")
    add_test(NAME "mbb_full_refined_120x40_${_mbb_full_refined_backend}_run"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_mbb_full_refined_case}" --executable "$<TARGET_FILE:topd2>"
        --backend "${_mbb_full_refined_backend}"
        --output-dir "${_mbb_full_refined_directory}" --no-realization)
    add_test(NAME "mbb_full_refined_120x40_${_mbb_full_refined_backend}_outputs"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_mbb_full_refined_run.py"
        "${_mbb_full_refined_prefix}")
    set_tests_properties(
      "mbb_full_refined_120x40_${_mbb_full_refined_backend}_outputs"
      PROPERTIES DEPENDS "mbb_full_refined_120x40_${_mbb_full_refined_backend}_run")
    set_tests_properties(
      "mbb_full_refined_120x40_${_mbb_full_refined_backend}_run"
      "mbb_full_refined_120x40_${_mbb_full_refined_backend}_outputs"
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  endforeach()
  if(Kokkos_ENABLE_CUDA)
    set(_mbb_full_refined_serial_prefix
      "${CMAKE_BINARY_DIR}/case-runs/mbb-full-center-load-refined-120x40-serial/mbb-full-center-load-refined-120x40")
    set(_mbb_full_refined_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/mbb-full-center-load-refined-120x40-cuda/mbb-full-center-load-refined-120x40")
    add_test(NAME mbb_full_refined_120x40_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_mbb_full_refined_run.py"
        "${_mbb_full_refined_serial_prefix}"
        "${_mbb_full_refined_cuda_prefix}")
    set_tests_properties(mbb_full_refined_120x40_backend_parity PROPERTIES
      DEPENDS
        "mbb_full_refined_120x40_serial_run;mbb_full_refined_120x40_cuda_run"
        RUN_SERIAL TRUE)
  endif()

  set(_mbb_full_refined_60x20_case
    "${CMAKE_SOURCE_DIR}/cases/mbb-full-center-load-refined-60x20.json")
  set(_mbb_full_refined_60x20_backends serial)
  if(Kokkos_ENABLE_CUDA)
    list(APPEND _mbb_full_refined_60x20_backends cuda)
  endif()
  foreach(_mbb_full_refined_60x20_backend IN LISTS
      _mbb_full_refined_60x20_backends)
    set(_mbb_full_refined_60x20_directory
      "${CMAKE_BINARY_DIR}/case-runs/mbb-full-center-load-refined-60x20-${_mbb_full_refined_60x20_backend}")
    set(_mbb_full_refined_60x20_prefix
      "${_mbb_full_refined_60x20_directory}/mbb-full-center-load-refined-60x20")
    add_test(NAME "mbb_full_refined_60x20_${_mbb_full_refined_60x20_backend}_run"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_mbb_full_refined_60x20_case}"
        --executable "$<TARGET_FILE:topd2>"
        --backend "${_mbb_full_refined_60x20_backend}"
        --output-dir "${_mbb_full_refined_60x20_directory}")
    add_test(NAME "mbb_full_refined_60x20_${_mbb_full_refined_60x20_backend}_outputs"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_mbb_full_refined_run.py"
        "${_mbb_full_refined_60x20_prefix}")
    set_tests_properties(
      "mbb_full_refined_60x20_${_mbb_full_refined_60x20_backend}_outputs"
      PROPERTIES DEPENDS
        "mbb_full_refined_60x20_${_mbb_full_refined_60x20_backend}_run")
    set_tests_properties(
      "mbb_full_refined_60x20_${_mbb_full_refined_60x20_backend}_run"
      "mbb_full_refined_60x20_${_mbb_full_refined_60x20_backend}_outputs"
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  endforeach()
  if(Kokkos_ENABLE_CUDA)
    set(_mbb_full_refined_60x20_serial_prefix
      "${CMAKE_BINARY_DIR}/case-runs/mbb-full-center-load-refined-60x20-serial/mbb-full-center-load-refined-60x20")
    set(_mbb_full_refined_60x20_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/mbb-full-center-load-refined-60x20-cuda/mbb-full-center-load-refined-60x20")
    add_test(NAME mbb_full_refined_60x20_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_mbb_full_refined_run.py"
        "${_mbb_full_refined_60x20_serial_prefix}"
        "${_mbb_full_refined_60x20_cuda_prefix}")
    set_tests_properties(mbb_full_refined_60x20_backend_parity PROPERTIES
      DEPENDS
        "mbb_full_refined_60x20_serial_run;mbb_full_refined_60x20_cuda_run"
        RUN_SERIAL TRUE)
  endif()

  set(_heat_gmsh_refined_case
    "${CMAKE_SOURCE_DIR}/cases/heat-gmsh-domain-regions-refined-2d.json")
  set(_heat_gmsh_refined_backends serial)
  if(Kokkos_ENABLE_CUDA)
    list(APPEND _heat_gmsh_refined_backends cuda)
  endif()
  foreach(_heat_gmsh_refined_backend IN LISTS _heat_gmsh_refined_backends)
    set(_heat_gmsh_refined_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-gmsh-domain-regions-refined-2d-${_heat_gmsh_refined_backend}")
    set(_heat_gmsh_refined_prefix
      "${_heat_gmsh_refined_directory}/heat-gmsh-domain-regions-refined-2d")
    add_test(NAME "heat_gmsh_refined_${_heat_gmsh_refined_backend}_run"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_gmsh_refined_case}" --executable "$<TARGET_FILE:topd2>"
        --backend "${_heat_gmsh_refined_backend}"
        --output-dir "${_heat_gmsh_refined_directory}")
    add_test(NAME "heat_gmsh_refined_${_heat_gmsh_refined_backend}_outputs"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_gmsh_refined.py"
        "${_heat_gmsh_refined_prefix}")
    set_tests_properties(
      "heat_gmsh_refined_${_heat_gmsh_refined_backend}_outputs"
      PROPERTIES DEPENDS "heat_gmsh_refined_${_heat_gmsh_refined_backend}_run")
    set_tests_properties(
      "heat_gmsh_refined_${_heat_gmsh_refined_backend}_run"
      "heat_gmsh_refined_${_heat_gmsh_refined_backend}_outputs"
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  endforeach()
  if(Kokkos_ENABLE_CUDA)
    set(_heat_gmsh_refined_serial_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-gmsh-domain-regions-refined-2d-serial/heat-gmsh-domain-regions-refined-2d")
    set(_heat_gmsh_refined_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-gmsh-domain-regions-refined-2d-cuda/heat-gmsh-domain-regions-refined-2d")
    add_test(NAME heat_gmsh_refined_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_gmsh_refined.py"
        "${_heat_gmsh_refined_serial_prefix}"
        "${_heat_gmsh_refined_cuda_prefix}")
    set_tests_properties(heat_gmsh_refined_backend_parity PROPERTIES
      DEPENDS "heat_gmsh_refined_serial_run;heat_gmsh_refined_cuda_run"
      RUN_SERIAL TRUE)
  endif()

  set(_l_shaped_heat_case
    "${CMAKE_SOURCE_DIR}/cases/heat-l-shaped-32x32.json")
  set(_l_shaped_heat_backends serial)
  if(Kokkos_ENABLE_CUDA)
    list(APPEND _l_shaped_heat_backends cuda)
  endif()
  foreach(_l_shaped_heat_backend IN LISTS _l_shaped_heat_backends)
    set(_l_shaped_heat_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-l-shaped-32x32-${_l_shaped_heat_backend}")
    set(_l_shaped_heat_prefix
      "${_l_shaped_heat_directory}/heat-l-shaped-32x32")
    add_test(NAME "l_shaped_heat_${_l_shaped_heat_backend}_run"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 4096 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_l_shaped_heat_case}" --executable "$<TARGET_FILE:topd2>"
        --backend "${_l_shaped_heat_backend}"
        --output-dir "${_l_shaped_heat_directory}" --no-realization)
    add_test(NAME "l_shaped_heat_${_l_shaped_heat_backend}_outputs"
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_l_shaped.py"
        "${_l_shaped_heat_prefix}")
    set_tests_properties("l_shaped_heat_${_l_shaped_heat_backend}_outputs"
      PROPERTIES DEPENDS "l_shaped_heat_${_l_shaped_heat_backend}_run")
    set_tests_properties("l_shaped_heat_${_l_shaped_heat_backend}_run"
      "l_shaped_heat_${_l_shaped_heat_backend}_outputs"
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
  endforeach()
  if(Kokkos_ENABLE_CUDA)
    set(_l_shaped_heat_serial_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-l-shaped-32x32-serial/heat-l-shaped-32x32")
    set(_l_shaped_heat_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-l-shaped-32x32-cuda/heat-l-shaped-32x32")
    add_test(NAME l_shaped_heat_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_l_shaped.py"
        "${_l_shaped_heat_serial_prefix}" "${_l_shaped_heat_cuda_prefix}")
    set_tests_properties(l_shaped_heat_backend_parity PROPERTIES
      DEPENDS "l_shaped_heat_serial_run;l_shaped_heat_cuda_run"
      RUN_SERIAL TRUE)
    set_tests_properties(l_shaped_heat_cuda_run l_shaped_heat_cuda_outputs
      l_shaped_heat_backend_parity PROPERTIES ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  set(_matrix_free_heat_3d_case_file
    "${CMAKE_SOURCE_DIR}/cases/minimal-heat-3d-matrix-free.json")
  set(_matrix_free_heat_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/matrix-free-heat-3d-serial")
  set(_matrix_free_heat_3d_serial_prefix
    "${_matrix_free_heat_3d_serial_directory}/minimal-heat-3d-matrix-free")
  add_test(NAME matrix_free_heat_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_matrix_free_heat_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_matrix_free_heat_3d_serial_directory}")
  add_test(NAME matrix_free_heat_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_matrix_free_heat_3d_serial_prefix}")
  set_tests_properties(matrix_free_heat_3d_case_outputs_serial PROPERTIES
    DEPENDS matrix_free_heat_3d_case_run_serial)
  set_tests_properties(matrix_free_heat_3d_case_run_serial
    matrix_free_heat_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME heat_3d_operator_parity_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
      "${_heat_3d_serial_prefix}.csv"
      "${_matrix_free_heat_3d_serial_prefix}.csv")
  set_tests_properties(heat_3d_operator_parity_serial PROPERTIES
    DEPENDS "heat_3d_case_run_serial;matrix_free_heat_3d_case_run_serial")

  set(_heat_3d_realization_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-volume-to-sink-3d-realization.json")
  set(_heat_3d_realization_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-volume-to-sink-3d-realization")
  set(_heat_3d_realization_prefix
    "${_heat_3d_realization_directory}/heat-volume-to-sink-3d-realization")
  add_test(NAME heat_3d_realization_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_heat_3d_realization_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_3d_realization_directory}")
  add_test(NAME heat_3d_realization_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_realization_outputs.py"
      "${_heat_3d_realization_prefix}")
  set_tests_properties(heat_3d_realization_case_outputs_serial PROPERTIES
    DEPENDS heat_3d_realization_case_run_serial)
  set_tests_properties(heat_3d_realization_case_run_serial
    heat_3d_realization_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_heat_2d_realization_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-uniform-square-center-sink-80x80-realization.json")
  set(_heat_2d_realization_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-uniform-square-center-sink-80x80-realization")
  set(_heat_2d_realization_prefix
    "${_heat_2d_realization_directory}/heat-uniform-square-center-sink-80x80-realization")
  add_test(NAME heat_2d_realization_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_heat_2d_realization_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_2d_realization_directory}")
  add_test(NAME heat_2d_realization_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_realization_2d_outputs.py"
      "${_heat_2d_realization_prefix}")
  set_tests_properties(heat_2d_realization_case_outputs_serial PROPERTIES
    DEPENDS heat_2d_realization_case_run_serial)
  set_tests_properties(heat_2d_realization_case_run_serial
    heat_2d_realization_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  # Translated and anisotropic generated rectangles exercise geometry from
  # case input through optimization, VTU/profile realization, and solid solve.
  set(_geometry_case_names
    elasticity-cantilever-geometry-2d
    heat-volume-to-sink-geometry-2d
    mbb-half-geometry-2d
    heat-center-sink-geometry-2d)
  set(_geometry_backends serial)
  if(Kokkos_ENABLE_CUDA)
    list(APPEND _geometry_backends cuda)
  endif()
  foreach(_geometry_backend IN LISTS _geometry_backends)
    foreach(_box_physics elasticity heat)
      add_test(NAME geometry_${_box_physics}_box_3d_${_geometry_backend}
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_box_geometry.py"
          --executable "$<TARGET_FILE:topd2>" --backend "${_geometry_backend}"
          --physics "${_box_physics}")
      set_tests_properties(geometry_${_box_physics}_box_3d_${_geometry_backend}
        PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
    endforeach()
  endforeach()
  foreach(_geometry_case_name IN LISTS _geometry_case_names)
    set(_geometry_case_file
      "${CMAKE_SOURCE_DIR}/cases/${_geometry_case_name}.json")
    foreach(_geometry_backend IN LISTS _geometry_backends)
      set(_geometry_run_directory
        "${CMAKE_BINARY_DIR}/case-runs/${_geometry_case_name}-${_geometry_backend}")
      set(_geometry_prefix
        "${_geometry_run_directory}/${_geometry_case_name}")
      set(_geometry_run_test
        "geometry_${_geometry_case_name}_${_geometry_backend}_run")
      set(_geometry_output_test
        "geometry_${_geometry_case_name}_${_geometry_backend}_outputs")
      add_test(NAME "${_geometry_run_test}"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_geometry_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend "${_geometry_backend}"
          --output-dir "${_geometry_run_directory}")
      add_test(NAME "${_geometry_output_test}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_geometry_outputs.py"
          "${_geometry_prefix}" "${_geometry_case_file}")
      set_tests_properties("${_geometry_output_test}" PROPERTIES
        DEPENDS "${_geometry_run_test}")
      set_tests_properties("${_geometry_run_test}" "${_geometry_output_test}"
        PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
    endforeach()
    if(Kokkos_ENABLE_CUDA)
      set(_geometry_serial_directory
        "${CMAKE_BINARY_DIR}/case-runs/${_geometry_case_name}-serial")
      set(_geometry_cuda_directory
        "${CMAKE_BINARY_DIR}/case-runs/${_geometry_case_name}-cuda")
      set(_geometry_serial_prefix
        "${_geometry_serial_directory}/${_geometry_case_name}")
      set(_geometry_cuda_prefix
        "${_geometry_cuda_directory}/${_geometry_case_name}")
      set(_geometry_serial_run_test
        "geometry_${_geometry_case_name}_serial_run")
      set(_geometry_cuda_run_test
        "geometry_${_geometry_case_name}_cuda_run")
      set(_geometry_serial_output_test
        "geometry_${_geometry_case_name}_serial_outputs")
      set(_geometry_cuda_output_test
        "geometry_${_geometry_case_name}_cuda_outputs")
      set(_geometry_history_parity_test
        "geometry_${_geometry_case_name}_history_parity")
      set(_geometry_artifact_parity_test
        "geometry_${_geometry_case_name}_artifact_parity")
      add_test(NAME "${_geometry_history_parity_test}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
          "${_geometry_serial_prefix}.csv" "${_geometry_cuda_prefix}.csv")
      add_test(NAME "${_geometry_artifact_parity_test}"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_geometry_backend_parity.py"
          "${_geometry_serial_prefix}" "${_geometry_cuda_prefix}")
      set_tests_properties("${_geometry_history_parity_test}"
        PROPERTIES DEPENDS "${_geometry_serial_run_test};${_geometry_cuda_run_test}")
      set_tests_properties("${_geometry_artifact_parity_test}"
        PROPERTIES DEPENDS
        "${_geometry_serial_output_test};${_geometry_cuda_output_test}")
      set_tests_properties("${_geometry_history_parity_test}"
        "${_geometry_artifact_parity_test}" PROPERTIES RUN_SERIAL TRUE
        ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
    endif()
  endforeach()

  foreach(_localized_sink_dimension IN ITEMS 2 3)
    set(_localized_sink_case_file
      "${CMAKE_SOURCE_DIR}/cases/heat-local-sink-${_localized_sink_dimension}d-realization.json")
    set(_localized_sink_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-local-sink-${_localized_sink_dimension}d-serial")
    set(_localized_sink_prefix
      "${_localized_sink_directory}/heat-local-sink-${_localized_sink_dimension}d-realization")
    add_test(NAME heat_local_sink_${_localized_sink_dimension}d_case_run_serial
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_localized_sink_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend serial --output-dir "${_localized_sink_directory}")
    add_test(NAME heat_local_sink_${_localized_sink_dimension}d_case_outputs_serial
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_sink_outputs.py"
        "${_localized_sink_dimension}" "${_localized_sink_prefix}")
    set_tests_properties(
      heat_local_sink_${_localized_sink_dimension}d_case_run_serial
      heat_local_sink_${_localized_sink_dimension}d_case_outputs_serial
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(
      heat_local_sink_${_localized_sink_dimension}d_case_outputs_serial
      PROPERTIES DEPENDS
      heat_local_sink_${_localized_sink_dimension}d_case_run_serial)
  endforeach()

  add_test(NAME two_sink_reference_sparse_agreement
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/test_two_sink_reference_sparse.py")
  set(_two_sinks_case_file "${CMAKE_SOURCE_DIR}/cases/heat-two-sinks-2d.json")
  set(_two_sinks_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-two-sinks-2d-serial")
  set(_two_sinks_prefix
    "${_two_sinks_directory}/heat-two-sinks-2d-internal-adaptation")
  add_test(NAME heat_two_sinks_2d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_two_sinks_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_two_sinks_directory}")
  add_test(NAME heat_two_sinks_2d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_two_sinks.py"
      "${_two_sinks_prefix}")
  set_tests_properties(heat_two_sinks_2d_case_outputs_serial PROPERTIES
    DEPENDS heat_two_sinks_2d_case_run_serial)
  set_tests_properties(
    heat_two_sinks_2d_case_run_serial heat_two_sinks_2d_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  if(Kokkos_ENABLE_CUDA)
    set(_two_sinks_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-two-sinks-2d-cuda")
    set(_two_sinks_cuda_prefix
      "${_two_sinks_cuda_directory}/heat-two-sinks-2d-internal-adaptation")
    add_test(NAME heat_two_sinks_2d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_two_sinks_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_two_sinks_cuda_directory}")
    add_test(NAME heat_two_sinks_2d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_two_sinks.py"
        "${_two_sinks_cuda_prefix}")
    add_test(NAME heat_two_sinks_2d_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_two_sinks_prefix}.csv" "${_two_sinks_cuda_prefix}.csv")
    set_tests_properties(heat_two_sinks_2d_case_outputs_cuda PROPERTIES
      DEPENDS heat_two_sinks_2d_case_run_cuda)
    set_tests_properties(heat_two_sinks_2d_backend_parity PROPERTIES
      DEPENDS
        "heat_two_sinks_2d_case_run_serial;heat_two_sinks_2d_case_run_cuda")
    set_tests_properties(
      heat_two_sinks_2d_case_run_cuda
      heat_two_sinks_2d_case_outputs_cuda
      heat_two_sinks_2d_backend_parity
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  # Full-density two-hotspot heat case: compare both execution backends and
  # the thresholded solid reanalysis against an independent Q1 reference.
  set(_heat_hotspots_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-two-hotspots-2d-reference.json")
  set(_heat_hotspots_reference_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-reference")
  set(_heat_hotspots_reference_json
    "${_heat_hotspots_reference_directory}/reference.json")
  set(_heat_hotspots_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-reference-serial")
  set(_heat_hotspots_serial_prefix
    "${_heat_hotspots_serial_directory}/heat-two-hotspots-2d-full-density-reference")
  add_test(NAME heat_two_hotspots_2d_reference_generate
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/benchmarks/heat-two-hotspot-reference.py"
      "${_heat_hotspots_case_file}" "${_heat_hotspots_reference_json}")
  add_test(NAME heat_two_hotspots_2d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_heat_hotspots_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_hotspots_serial_directory}")
  add_test(NAME heat_two_hotspots_2d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_two_hotspots_reference.py"
      "${_heat_hotspots_case_file}" "${_heat_hotspots_reference_json}"
      "${_heat_hotspots_serial_prefix}")
  set_tests_properties(heat_two_hotspots_2d_case_outputs_serial PROPERTIES
    DEPENDS "heat_two_hotspots_2d_reference_generate;heat_two_hotspots_2d_case_run_serial")
  set_tests_properties(
    heat_two_hotspots_2d_reference_generate
    heat_two_hotspots_2d_case_run_serial
    heat_two_hotspots_2d_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0"
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  if(Kokkos_ENABLE_CUDA)
    set(_heat_hotspots_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-reference-cuda")
    set(_heat_hotspots_cuda_prefix
      "${_heat_hotspots_cuda_directory}/heat-two-hotspots-2d-full-density-reference")
    add_test(NAME heat_two_hotspots_2d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_heat_hotspots_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_hotspots_cuda_directory}")
    add_test(NAME heat_two_hotspots_2d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_two_hotspots_reference.py"
        "${_heat_hotspots_case_file}" "${_heat_hotspots_reference_json}"
        "${_heat_hotspots_cuda_prefix}")
    add_test(NAME heat_two_hotspots_2d_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_hotspots_serial_prefix}.csv"
        "${_heat_hotspots_cuda_prefix}.csv")
    set_tests_properties(heat_two_hotspots_2d_case_outputs_cuda PROPERTIES
      DEPENDS "heat_two_hotspots_2d_reference_generate;heat_two_hotspots_2d_case_run_cuda")
    set_tests_properties(heat_two_hotspots_2d_backend_parity PROPERTIES
      DEPENDS "heat_two_hotspots_2d_case_run_serial;heat_two_hotspots_2d_case_run_cuda")
    set_tests_properties(
      heat_two_hotspots_2d_case_run_cuda
      heat_two_hotspots_2d_case_outputs_cuda
      heat_two_hotspots_2d_backend_parity
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  # One uniform refinement of the simultaneous two-hotspot reference.
  set(_heat_hotspots_refined_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-two-hotspots-2d-refined-reference.json")
  set(_heat_hotspots_refined_reference_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-refined-reference")
  set(_heat_hotspots_refined_reference_json
    "${_heat_hotspots_refined_reference_directory}/reference.json")
  set(_heat_hotspots_refined_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-refined-serial")
  set(_heat_hotspots_refined_serial_prefix
    "${_heat_hotspots_refined_serial_directory}/heat-two-hotspots-2d-refined-full-density-reference")
  add_test(NAME heat_two_hotspots_2d_refined_reference_generate
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/benchmarks/heat-two-hotspot-reference.py"
      "${_heat_hotspots_refined_case_file}"
      "${_heat_hotspots_refined_reference_json}")
  add_test(NAME heat_two_hotspots_2d_refined_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_heat_hotspots_refined_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_hotspots_refined_serial_directory}")
  add_test(NAME heat_two_hotspots_2d_refined_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_two_hotspots_reference.py"
      "${_heat_hotspots_refined_case_file}"
      "${_heat_hotspots_refined_reference_json}"
      "${_heat_hotspots_refined_serial_prefix}")
  set_tests_properties(heat_two_hotspots_2d_refined_case_outputs_serial
    PROPERTIES DEPENDS
      "heat_two_hotspots_2d_refined_reference_generate;heat_two_hotspots_2d_refined_case_run_serial")
  set_tests_properties(
    heat_two_hotspots_2d_refined_reference_generate
    heat_two_hotspots_2d_refined_case_run_serial
    heat_two_hotspots_2d_refined_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0"
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  if(Kokkos_ENABLE_CUDA)
    set(_heat_hotspots_refined_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-refined-cuda")
    set(_heat_hotspots_refined_cuda_prefix
      "${_heat_hotspots_refined_cuda_directory}/heat-two-hotspots-2d-refined-full-density-reference")
    add_test(NAME heat_two_hotspots_2d_refined_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_heat_hotspots_refined_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_hotspots_refined_cuda_directory}")
    add_test(NAME heat_two_hotspots_2d_refined_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_two_hotspots_reference.py"
        "${_heat_hotspots_refined_case_file}"
        "${_heat_hotspots_refined_reference_json}"
        "${_heat_hotspots_refined_cuda_prefix}")
    add_test(NAME heat_two_hotspots_2d_refined_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_hotspots_refined_serial_prefix}.csv"
        "${_heat_hotspots_refined_cuda_prefix}.csv")
    set_tests_properties(heat_two_hotspots_2d_refined_case_outputs_cuda
      PROPERTIES DEPENDS
        "heat_two_hotspots_2d_refined_reference_generate;heat_two_hotspots_2d_refined_case_run_cuda")
    set_tests_properties(heat_two_hotspots_2d_refined_backend_parity
      PROPERTIES DEPENDS
        "heat_two_hotspots_2d_refined_case_run_serial;heat_two_hotspots_2d_refined_case_run_cuda")
    set_tests_properties(
      heat_two_hotspots_2d_refined_case_run_cuda
      heat_two_hotspots_2d_refined_case_outputs_cuda
      heat_two_hotspots_2d_refined_backend_parity
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  # A second refinement shows the response trend without claiming convergence.
  set(_heat_hotspots_fine_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-two-hotspots-2d-fine-reference.json")
  set(_heat_hotspots_fine_reference_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-fine-reference")
  set(_heat_hotspots_fine_reference_json
    "${_heat_hotspots_fine_reference_directory}/reference.json")
  set(_heat_hotspots_fine_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-fine-serial")
  set(_heat_hotspots_fine_serial_prefix
    "${_heat_hotspots_fine_serial_directory}/heat-two-hotspots-2d-fine-full-density-reference")
  add_test(NAME heat_two_hotspots_2d_fine_reference_generate
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/benchmarks/heat-two-hotspot-reference.py"
      "${_heat_hotspots_fine_case_file}"
      "${_heat_hotspots_fine_reference_json}")
  add_test(NAME heat_two_hotspots_2d_fine_case_run_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
      "${_heat_hotspots_fine_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_heat_hotspots_fine_serial_directory}")
  add_test(NAME heat_two_hotspots_2d_fine_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_heat_two_hotspots_reference.py"
      "${_heat_hotspots_fine_case_file}"
      "${_heat_hotspots_fine_reference_json}"
      "${_heat_hotspots_fine_serial_prefix}")
  set_tests_properties(heat_two_hotspots_2d_fine_case_outputs_serial
    PROPERTIES DEPENDS
      "heat_two_hotspots_2d_fine_reference_generate;heat_two_hotspots_2d_fine_case_run_serial")
  set_tests_properties(
    heat_two_hotspots_2d_fine_reference_generate
    heat_two_hotspots_2d_fine_case_run_serial
    heat_two_hotspots_2d_fine_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0"
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  if(Kokkos_ENABLE_CUDA)
    set(_heat_hotspots_fine_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-two-hotspots-2d-fine-cuda")
    set(_heat_hotspots_fine_cuda_prefix
      "${_heat_hotspots_fine_cuda_directory}/heat-two-hotspots-2d-fine-full-density-reference")
    add_test(NAME heat_two_hotspots_2d_fine_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
        "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py" run
        "${_heat_hotspots_fine_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_hotspots_fine_cuda_directory}")
    add_test(NAME heat_two_hotspots_2d_fine_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_two_hotspots_reference.py"
        "${_heat_hotspots_fine_case_file}"
        "${_heat_hotspots_fine_reference_json}"
        "${_heat_hotspots_fine_cuda_prefix}")
    add_test(NAME heat_two_hotspots_2d_fine_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_hotspots_fine_serial_prefix}.csv"
        "${_heat_hotspots_fine_cuda_prefix}.csv")
    set_tests_properties(heat_two_hotspots_2d_fine_case_outputs_cuda
      PROPERTIES DEPENDS
        "heat_two_hotspots_2d_fine_reference_generate;heat_two_hotspots_2d_fine_case_run_cuda")
    set_tests_properties(heat_two_hotspots_2d_fine_backend_parity
      PROPERTIES DEPENDS
        "heat_two_hotspots_2d_fine_case_run_serial;heat_two_hotspots_2d_fine_case_run_cuda")
    set_tests_properties(
      heat_two_hotspots_2d_fine_case_run_cuda
      heat_two_hotspots_2d_fine_case_outputs_cuda
      heat_two_hotspots_2d_fine_backend_parity
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()

  foreach(_source_region_dimension IN ITEMS 2 3)
    set(_source_region_case_file
      "${CMAKE_SOURCE_DIR}/cases/heat-source-region-${_source_region_dimension}d-realization.json")
    set(_source_region_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-source-region-${_source_region_dimension}d-serial")
    set(_source_region_prefix
      "${_source_region_directory}/heat-source-region-${_source_region_dimension}d-realization")
    add_test(NAME heat_source_region_${_source_region_dimension}d_case_run_serial
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_source_region_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend serial --output-dir "${_source_region_directory}")
    add_test(NAME heat_source_region_${_source_region_dimension}d_case_outputs_serial
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_source_region_outputs.py"
        "${_source_region_dimension}" "${_source_region_prefix}")
    set_tests_properties(
      heat_source_region_${_source_region_dimension}d_case_run_serial
      heat_source_region_${_source_region_dimension}d_case_outputs_serial
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(
      heat_source_region_${_source_region_dimension}d_case_outputs_serial
      PROPERTIES DEPENDS
      heat_source_region_${_source_region_dimension}d_case_run_serial)
  endforeach()

  set(_sampled_heat_source_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-sampled-source-2d.json")
  set(_sampled_heat_source_baseline_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-sampled-source-2d-baseline.json")
  set(_sampled_heat_source_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-2d-serial")
  set(_sampled_heat_source_serial_prefix
    "${_sampled_heat_source_serial_directory}/heat-sampled-source-2d")
  set(_sampled_heat_source_baseline_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-2d-baseline-serial")
  set(_sampled_heat_source_baseline_serial_prefix
    "${_sampled_heat_source_baseline_serial_directory}/heat-sampled-source-2d-baseline")
  add_test(NAME heat_sampled_source_2d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sampled_heat_source_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sampled_heat_source_serial_directory}")
  add_test(NAME heat_sampled_source_2d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_source_outputs.py"
      "${_sampled_heat_source_serial_prefix}"
      "${_sampled_heat_source_baseline_serial_prefix}")
  add_test(NAME heat_sampled_source_2d_baseline_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sampled_heat_source_baseline_case_file}"
      --executable "$<TARGET_FILE:topd2>" --backend serial
      --output-dir "${_sampled_heat_source_baseline_serial_directory}")
  set_tests_properties(
    heat_sampled_source_2d_case_run_serial
    heat_sampled_source_2d_baseline_case_run_serial
    heat_sampled_source_2d_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  set_tests_properties(heat_sampled_source_2d_case_outputs_serial
    PROPERTIES DEPENDS
    "heat_sampled_source_2d_case_run_serial;heat_sampled_source_2d_baseline_case_run_serial")

  set(_sampled_heat_source_3d_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-sampled-source-3d.json")
  set(_sampled_heat_source_3d_baseline_case_file
    "${CMAKE_SOURCE_DIR}/cases/heat-sampled-source-3d-baseline.json")
  set(_sampled_heat_source_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-3d-serial")
  set(_sampled_heat_source_3d_serial_prefix
    "${_sampled_heat_source_3d_serial_directory}/heat-sampled-source-3d")
  set(_sampled_heat_source_3d_baseline_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-3d-baseline-serial")
  set(_sampled_heat_source_3d_baseline_serial_prefix
    "${_sampled_heat_source_3d_baseline_serial_directory}/heat-sampled-source-3d-baseline")
  add_test(NAME heat_sampled_source_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
      --memory-mib 8192 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sampled_heat_source_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sampled_heat_source_3d_serial_directory}")
  add_test(NAME heat_sampled_source_3d_baseline_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
      --memory-mib 8192 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sampled_heat_source_3d_baseline_case_file}"
      --executable "$<TARGET_FILE:topd2>" --backend serial
      --output-dir "${_sampled_heat_source_3d_baseline_serial_directory}")
  add_test(NAME heat_sampled_source_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_source_3d_outputs.py"
      "${_sampled_heat_source_3d_serial_prefix}"
      "${_sampled_heat_source_3d_baseline_serial_prefix}")
  set_tests_properties(
    heat_sampled_source_3d_case_run_serial
    heat_sampled_source_3d_baseline_case_run_serial
    heat_sampled_source_3d_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  set_tests_properties(heat_sampled_source_3d_case_outputs_serial
    PROPERTIES DEPENDS
    "heat_sampled_source_3d_case_run_serial;heat_sampled_source_3d_baseline_case_run_serial")

  set(_sampled_heat_load_cases_2d_file
    "${CMAKE_SOURCE_DIR}/cases/heat-sampled-load-cases-2d.json")
  set(_sampled_heat_load_cases_2d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-load-cases-2d-serial")
  set(_sampled_heat_load_cases_2d_serial_prefix
    "${_sampled_heat_load_cases_2d_serial_directory}/heat-sampled-load-cases-2d")
  add_test(NAME heat_sampled_load_cases_2d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
      --memory-mib 4096 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sampled_heat_load_cases_2d_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sampled_heat_load_cases_2d_serial_directory}")
  add_test(NAME heat_sampled_load_cases_2d_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_load_cases.py"
      "${_sampled_heat_load_cases_2d_file}"
      "${_sampled_heat_load_cases_2d_serial_prefix}")
  set_tests_properties(
    heat_sampled_load_cases_2d_case_run_serial
    heat_sampled_load_cases_2d_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  set_tests_properties(heat_sampled_load_cases_2d_outputs_serial PROPERTIES
    DEPENDS heat_sampled_load_cases_2d_case_run_serial)

  set(_sampled_heat_load_cases_3d_file
    "${CMAKE_SOURCE_DIR}/cases/heat-sampled-load-cases-3d.json")
  set(_sampled_heat_load_cases_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-load-cases-3d-serial")
  set(_sampled_heat_load_cases_3d_serial_prefix
    "${_sampled_heat_load_cases_3d_serial_directory}/heat-sampled-load-cases-3d")
  add_test(NAME heat_sampled_load_cases_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
      --memory-mib 4096 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_sampled_heat_load_cases_3d_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_sampled_heat_load_cases_3d_serial_directory}")
  add_test(NAME heat_sampled_load_cases_3d_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_load_cases.py"
      "${_sampled_heat_load_cases_3d_file}"
      "${_sampled_heat_load_cases_3d_serial_prefix}")
  set_tests_properties(
    heat_sampled_load_cases_3d_case_run_serial
    heat_sampled_load_cases_3d_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  set_tests_properties(heat_sampled_load_cases_3d_outputs_serial PROPERTIES
    DEPENDS heat_sampled_load_cases_3d_case_run_serial)

  set(_multi_load_single_case_file
    "${CMAKE_SOURCE_DIR}/cases/elasticity-single-load-cantilever-reference-2d.json")
  set(_multi_load_case_file
    "${CMAKE_SOURCE_DIR}/cases/elasticity-two-load-cantilever-2d.json")
  set(_multi_load_single_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-single-load-reference-2d")
  set(_multi_load_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-two-load-2d-serial")
  set(_multi_load_single_prefix
    "${_multi_load_single_directory}/elasticity-single-load-cantilever-reference-2d")
  set(_multi_load_serial_prefix
    "${_multi_load_serial_directory}/elasticity-two-load-cantilever-2d")
  add_test(NAME elasticity_single_load_reference_2d_case_run
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_multi_load_single_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_multi_load_single_directory}")
  add_test(NAME elasticity_two_load_2d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_multi_load_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_multi_load_serial_directory}")
  add_test(NAME elasticity_two_load_2d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_multi_load_outputs.py"
      "${_multi_load_single_prefix}" "${_multi_load_serial_prefix}")
  set_tests_properties(
    elasticity_single_load_reference_2d_case_run
    elasticity_two_load_2d_case_run_serial
    elasticity_two_load_2d_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  set_tests_properties(elasticity_two_load_2d_case_outputs_serial PROPERTIES
    DEPENDS "elasticity_single_load_reference_2d_case_run;elasticity_two_load_2d_case_run_serial")

  set(_multi_load_3d_single_case_file
    "${CMAKE_SOURCE_DIR}/cases/elasticity-single-load-cantilever-reference-3d.json")
  set(_multi_load_3d_case_file
    "${CMAKE_SOURCE_DIR}/cases/elasticity-two-load-cantilever-3d.json")
  set(_multi_load_3d_single_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-single-load-reference-3d")
  set(_multi_load_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-two-load-3d-serial")
  set(_multi_load_3d_single_prefix
    "${_multi_load_3d_single_directory}/elasticity-single-load-cantilever-reference-3d")
  set(_multi_load_3d_serial_prefix
    "${_multi_load_3d_serial_directory}/elasticity-two-load-cantilever-3d")
  add_test(NAME elasticity_single_load_reference_3d_case_run
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_multi_load_3d_single_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_multi_load_3d_single_directory}")
  add_test(NAME elasticity_two_load_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_multi_load_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_multi_load_3d_serial_directory}")
  add_test(NAME elasticity_two_load_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/check_multi_load_outputs.py"
      "${_multi_load_3d_single_prefix}" "${_multi_load_3d_serial_prefix}")
  set_tests_properties(
    elasticity_single_load_reference_3d_case_run
    elasticity_two_load_3d_case_run_serial
    elasticity_two_load_3d_case_outputs_serial
    PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
    "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  set_tests_properties(elasticity_two_load_3d_case_outputs_serial PROPERTIES
    DEPENDS "elasticity_single_load_reference_3d_case_run;elasticity_two_load_3d_case_run_serial")

  foreach(_heat_load_dimension IN ITEMS 2 3)
    set(_heat_load_single_case_file
      "${CMAKE_SOURCE_DIR}/cases/heat-single-source-reference-${_heat_load_dimension}d.json")
    set(_heat_load_multi_case_file
      "${CMAKE_SOURCE_DIR}/cases/heat-two-source-cases-${_heat_load_dimension}d.json")
    set(_heat_load_single_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-single-source-reference-${_heat_load_dimension}d")
    set(_heat_load_serial_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-two-source-cases-${_heat_load_dimension}d-serial")
    set(_heat_load_single_prefix
      "${_heat_load_single_directory}/heat-single-source-reference-${_heat_load_dimension}d")
    set(_heat_load_serial_prefix
      "${_heat_load_serial_directory}/heat-two-source-cases-${_heat_load_dimension}d")
    add_test(NAME heat_single_source_reference_${_heat_load_dimension}d_case_run
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_load_single_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend serial --output-dir "${_heat_load_single_directory}")
    add_test(NAME heat_two_source_cases_${_heat_load_dimension}d_case_run_serial
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_load_multi_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend serial --output-dir "${_heat_load_serial_directory}")
    add_test(NAME heat_two_source_cases_${_heat_load_dimension}d_outputs_serial
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_load_cases.py"
        "${_heat_load_single_prefix}" "${_heat_load_serial_prefix}"
        weighted_sum)
    set_tests_properties(
      heat_single_source_reference_${_heat_load_dimension}d_case_run
      heat_two_source_cases_${_heat_load_dimension}d_case_run_serial
      heat_two_source_cases_${_heat_load_dimension}d_outputs_serial
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(
      heat_two_source_cases_${_heat_load_dimension}d_outputs_serial PROPERTIES
      DEPENDS "heat_single_source_reference_${_heat_load_dimension}d_case_run;heat_two_source_cases_${_heat_load_dimension}d_case_run_serial")

    set(_heat_worst_case_file
      "${CMAKE_SOURCE_DIR}/cases/heat-worst-case-sources-${_heat_load_dimension}d.json")
    set(_heat_worst_serial_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-worst-case-sources-${_heat_load_dimension}d-serial")
    set(_heat_worst_serial_prefix
      "${_heat_worst_serial_directory}/heat-worst-case-sources-${_heat_load_dimension}d")
    add_test(NAME heat_worst_case_sources_${_heat_load_dimension}d_case_run_serial
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_worst_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend serial --output-dir "${_heat_worst_serial_directory}")
    add_test(NAME heat_worst_case_sources_${_heat_load_dimension}d_outputs_serial
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_load_cases.py"
        "${_heat_load_single_prefix}" "${_heat_worst_serial_prefix}" worst_case)
    set_tests_properties(
      heat_worst_case_sources_${_heat_load_dimension}d_case_run_serial
      heat_worst_case_sources_${_heat_load_dimension}d_outputs_serial
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(
      heat_worst_case_sources_${_heat_load_dimension}d_outputs_serial PROPERTIES
      DEPENDS "heat_single_source_reference_${_heat_load_dimension}d_case_run;heat_worst_case_sources_${_heat_load_dimension}d_case_run_serial")
  endforeach()

  set(_elasticity_3d_case_file
    "${CMAKE_SOURCE_DIR}/cases/minimal-elasticity-3d.json")
  set(_elasticity_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-3d-serial")
  set(_elasticity_3d_serial_prefix
    "${_elasticity_3d_serial_directory}/minimal-elasticity-3d")
  add_test(NAME elasticity_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_elasticity_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_elasticity_3d_serial_directory}")
  add_test(NAME elasticity_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_elasticity_3d_serial_prefix}")
  set_tests_properties(elasticity_3d_case_outputs_serial PROPERTIES
    DEPENDS elasticity_3d_case_run_serial)
  set_tests_properties(elasticity_3d_case_run_serial
    elasticity_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_matrix_free_elasticity_3d_case_file
    "${CMAKE_SOURCE_DIR}/cases/minimal-elasticity-3d-matrix-free.json")
  set(_matrix_free_elasticity_3d_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/matrix-free-elasticity-3d-serial")
  set(_matrix_free_elasticity_3d_serial_prefix
    "${_matrix_free_elasticity_3d_serial_directory}/minimal-elasticity-3d-matrix-free")
  add_test(NAME matrix_free_elasticity_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_matrix_free_elasticity_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_matrix_free_elasticity_3d_serial_directory}")
  add_test(NAME matrix_free_elasticity_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_matrix_free_elasticity_3d_serial_prefix}")
  set_tests_properties(matrix_free_elasticity_3d_case_outputs_serial
    PROPERTIES DEPENDS matrix_free_elasticity_3d_case_run_serial)
  set_tests_properties(matrix_free_elasticity_3d_case_run_serial
    matrix_free_elasticity_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_refined_cantilever_case_file
    "${CMAKE_SOURCE_DIR}/cases/elasticity-cantilever-16x16x32.json")
  set(_refined_cantilever_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/elasticity-cantilever-16x16x32-serial")
  set(_refined_cantilever_serial_prefix
    "${_refined_cantilever_serial_directory}/elasticity-cantilever-16x16x32")
  add_test(NAME refined_cantilever_3d_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_refined_cantilever_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_refined_cantilever_serial_directory}")
  add_test(NAME refined_cantilever_3d_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_refined_cantilever_serial_prefix}")
  set_tests_properties(refined_cantilever_3d_case_outputs_serial
    PROPERTIES DEPENDS refined_cantilever_3d_case_run_serial)
  set_tests_properties(refined_cantilever_3d_case_run_serial
    refined_cantilever_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME elasticity_3d_operator_parity_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
      "${_elasticity_3d_serial_prefix}.csv"
      "${_matrix_free_elasticity_3d_serial_prefix}.csv")
  set_tests_properties(elasticity_3d_operator_parity_serial PROPERTIES
    DEPENDS "elasticity_3d_case_run_serial;matrix_free_elasticity_3d_case_run_serial")

  set(_mbb_case_file "${CMAKE_SOURCE_DIR}/cases/mbb-smoke.json")
  set(_mbb_serial_directory "${CMAKE_BINARY_DIR}/case-runs/mbb-serial")
  set(_mbb_serial_prefix "${_mbb_serial_directory}/mbb-smoke")
  add_test(NAME mbb_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mbb_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_mbb_serial_directory}")
  add_test(NAME mbb_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_mbb_serial_prefix}")
  set_tests_properties(mbb_case_outputs_serial PROPERTIES DEPENDS mbb_case_run_serial)
  set_tests_properties(mbb_case_run_serial mbb_case_outputs_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_mbb_reference_case_file "${CMAKE_SOURCE_DIR}/cases/mbb-reference.json")
  set(_mbb_reference_directory "${CMAKE_BINARY_DIR}/case-runs/mbb-reference")
  set(_mbb_reference_prefix "${_mbb_reference_directory}/mbb-reference")
  add_test(NAME mbb_reference_run
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mbb_reference_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_mbb_reference_directory}")
  add_test(NAME mbb_reference_outputs
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_mbb_reference_prefix}")
  add_test(NAME mbb_reference_comparison
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_mbb_reference.py"
      "${_mbb_reference_prefix}"
      "${CMAKE_SOURCE_DIR}/benchmarks/mbb-half-reference.json")
  set_tests_properties(mbb_reference_outputs mbb_reference_comparison
    PROPERTIES DEPENDS mbb_reference_run)
  set_tests_properties(mbb_reference_run mbb_reference_outputs mbb_reference_comparison PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_mbb_reference_120x40_case_file
    "${CMAKE_SOURCE_DIR}/cases/mbb-reference-120x40.json")
  set(_mbb_reference_120x40_directory
    "${CMAKE_BINARY_DIR}/case-runs/mbb-reference-120x40")
  set(_mbb_reference_120x40_prefix
    "${_mbb_reference_120x40_directory}/mbb-reference-120x40")
  add_test(NAME mbb_reference_120x40_run
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mbb_reference_120x40_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_mbb_reference_120x40_directory}")
  add_test(NAME mbb_reference_120x40_outputs
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_mbb_reference_120x40_prefix}")
  add_test(NAME mbb_reference_120x40_comparison
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_mbb_reference.py"
      "${_mbb_reference_120x40_prefix}"
      "${CMAKE_SOURCE_DIR}/benchmarks/mbb-half-reference-120x40.json")
  set_tests_properties(mbb_reference_120x40_outputs mbb_reference_120x40_comparison
    PROPERTIES DEPENDS mbb_reference_120x40_run)
  set_tests_properties(mbb_reference_120x40_run mbb_reference_120x40_outputs
    mbb_reference_120x40_comparison PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  add_test(NAME mbb_q2_independent_reference
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_mbb_q2_reference.py")
  set_tests_properties(mbb_q2_independent_reference PROPERTIES
    RUN_SERIAL TRUE TIMEOUT 60
    ENVIRONMENT "OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;OMP_NUM_THREADS=1")

  add_test(NAME mbb_q2_independent_optimizer
    COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py" --memory-mib 8192 --
      "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/test_mbb_q2_oc_reference.py")
  set_tests_properties(mbb_q2_independent_optimizer PROPERTIES
    RUN_SERIAL TRUE TIMEOUT 60
    ENVIRONMENT "OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;OMP_NUM_THREADS=1")

  set(_cg_case_file "${CMAKE_SOURCE_DIR}/cases/minimal-cg.json")
  set(_cg_serial_directory "${CMAKE_BINARY_DIR}/case-runs/cg-serial")
  set(_cg_serial_prefix "${_cg_serial_directory}/minimal-cg-elasticity")
  add_test(NAME cg_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_cg_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_cg_serial_directory}")
  add_test(NAME cg_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_cg_serial_prefix}")
  set_tests_properties(cg_case_outputs_serial PROPERTIES DEPENDS cg_case_run_serial)
  set_tests_properties(cg_case_run_serial cg_case_outputs_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  set(_matrix_free_heat_case_file
    "${CMAKE_SOURCE_DIR}/cases/minimal-heat-matrix-free.json")
  set(_matrix_free_heat_serial_directory
    "${CMAKE_BINARY_DIR}/case-runs/matrix-free-heat-serial")
  set(_matrix_free_heat_serial_prefix
    "${_matrix_free_heat_serial_directory}/minimal-heat-matrix-free")
  add_test(NAME matrix_free_heat_case_run_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_matrix_free_heat_case_file}" --executable "$<TARGET_FILE:topd2>"
      --backend serial --output-dir "${_matrix_free_heat_serial_directory}")
  add_test(NAME matrix_free_heat_case_outputs_serial
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
      "${_matrix_free_heat_serial_prefix}")
  set_tests_properties(matrix_free_heat_case_outputs_serial
    PROPERTIES DEPENDS matrix_free_heat_case_run_serial)
  set_tests_properties(matrix_free_heat_case_run_serial
    matrix_free_heat_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

  if(Kokkos_ENABLE_CUDA)
    find_package(CUDAToolkit REQUIRED)
    set_tests_properties(density_output_none_case_run_serial
      density_output_none_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_heat_2d_realization_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-uniform-square-center-sink-80x80-realization-cuda")
    set(_heat_2d_realization_cuda_prefix
      "${_heat_2d_realization_cuda_directory}/heat-uniform-square-center-sink-80x80-realization")
    add_test(NAME heat_2d_realization_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_2d_realization_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_2d_realization_cuda_directory}")
    add_test(NAME heat_2d_realization_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_heat_realization_2d_outputs.py"
        "${_heat_2d_realization_cuda_prefix}")
    set_tests_properties(heat_2d_realization_case_outputs_cuda PROPERTIES
      DEPENDS heat_2d_realization_case_run_cuda)
    add_test(NAME heat_2d_realization_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_2d_realization_prefix}.csv"
        "${_heat_2d_realization_cuda_prefix}.csv")
    set_tests_properties(heat_2d_realization_backend_parity PROPERTIES
      DEPENDS "heat_2d_realization_case_run_serial;heat_2d_realization_case_run_cuda")
    set_tests_properties(heat_2d_realization_case_run_cuda
      heat_2d_realization_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    foreach(_localized_sink_dimension IN ITEMS 2 3)
      set(_localized_sink_case_file
        "${CMAKE_SOURCE_DIR}/cases/heat-local-sink-${_localized_sink_dimension}d-realization.json")
      set(_localized_sink_directory
        "${CMAKE_BINARY_DIR}/case-runs/heat-local-sink-${_localized_sink_dimension}d-cuda")
      set(_localized_sink_prefix
        "${_localized_sink_directory}/heat-local-sink-${_localized_sink_dimension}d-realization")
      add_test(NAME heat_local_sink_${_localized_sink_dimension}d_case_run_cuda
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_localized_sink_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend cuda --output-dir "${_localized_sink_directory}")
      add_test(NAME heat_local_sink_${_localized_sink_dimension}d_case_outputs_cuda
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_heat_sink_outputs.py"
          "${_localized_sink_dimension}" "${_localized_sink_prefix}")
      set_tests_properties(
        heat_local_sink_${_localized_sink_dimension}d_case_run_cuda
        heat_local_sink_${_localized_sink_dimension}d_case_outputs_cuda
        PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
      set_tests_properties(
        heat_local_sink_${_localized_sink_dimension}d_case_outputs_cuda
        PROPERTIES DEPENDS
        heat_local_sink_${_localized_sink_dimension}d_case_run_cuda)
      set(_localized_sink_serial_prefix
        "${CMAKE_BINARY_DIR}/case-runs/heat-local-sink-${_localized_sink_dimension}d-serial/heat-local-sink-${_localized_sink_dimension}d-realization")
      add_test(NAME heat_local_sink_${_localized_sink_dimension}d_backend_parity
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
          "${_localized_sink_serial_prefix}.csv"
          "${_localized_sink_prefix}.csv")
      set_tests_properties(
        heat_local_sink_${_localized_sink_dimension}d_backend_parity
        PROPERTIES RUN_SERIAL TRUE DEPENDS
        "heat_local_sink_${_localized_sink_dimension}d_case_run_serial;heat_local_sink_${_localized_sink_dimension}d_case_run_cuda")
    endforeach()
    set(_multi_load_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-two-load-2d-cuda")
    set(_multi_load_cuda_prefix
      "${_multi_load_cuda_directory}/elasticity-two-load-cantilever-2d")
    add_test(NAME elasticity_two_load_2d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_multi_load_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_multi_load_cuda_directory}")
    add_test(NAME elasticity_two_load_2d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_multi_load_outputs.py"
        "${_multi_load_single_prefix}" "${_multi_load_serial_prefix}"
        "${_multi_load_cuda_prefix}")
    set_tests_properties(
      elasticity_two_load_2d_case_run_cuda
      elasticity_two_load_2d_case_outputs_cuda
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(elasticity_two_load_2d_case_outputs_cuda PROPERTIES
      DEPENDS "elasticity_single_load_reference_2d_case_run;elasticity_two_load_2d_case_run_serial;elasticity_two_load_2d_case_run_cuda")
    set(_multi_load_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-two-load-3d-cuda")
    set(_multi_load_3d_cuda_prefix
      "${_multi_load_3d_cuda_directory}/elasticity-two-load-cantilever-3d")
    add_test(NAME elasticity_two_load_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_multi_load_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_multi_load_3d_cuda_directory}")
    add_test(NAME elasticity_two_load_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_multi_load_outputs.py"
        "${_multi_load_3d_single_prefix}" "${_multi_load_3d_serial_prefix}"
        "${_multi_load_3d_cuda_prefix}")
    set_tests_properties(
      elasticity_two_load_3d_case_run_cuda
      elasticity_two_load_3d_case_outputs_cuda
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(elasticity_two_load_3d_case_outputs_cuda PROPERTIES
      DEPENDS "elasticity_single_load_reference_3d_case_run;elasticity_two_load_3d_case_run_serial;elasticity_two_load_3d_case_run_cuda")
    foreach(_heat_load_dimension IN ITEMS 2 3)
      set(_heat_load_case_file
        "${CMAKE_SOURCE_DIR}/cases/heat-two-source-cases-${_heat_load_dimension}d.json")
      set(_heat_load_cuda_directory
        "${CMAKE_BINARY_DIR}/case-runs/heat-two-source-cases-${_heat_load_dimension}d-cuda")
      set(_heat_load_cuda_prefix
        "${_heat_load_cuda_directory}/heat-two-source-cases-${_heat_load_dimension}d")
      set(_heat_load_single_prefix
        "${CMAKE_BINARY_DIR}/case-runs/heat-single-source-reference-${_heat_load_dimension}d/heat-single-source-reference-${_heat_load_dimension}d")
      set(_heat_load_serial_prefix
        "${CMAKE_BINARY_DIR}/case-runs/heat-two-source-cases-${_heat_load_dimension}d-serial/heat-two-source-cases-${_heat_load_dimension}d")
      add_test(NAME heat_two_source_cases_${_heat_load_dimension}d_case_run_cuda
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_heat_load_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend cuda --output-dir "${_heat_load_cuda_directory}")
      add_test(NAME heat_two_source_cases_${_heat_load_dimension}d_outputs_cuda
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_heat_load_cases.py"
          "${_heat_load_single_prefix}" "${_heat_load_serial_prefix}"
          weighted_sum "${_heat_load_cuda_prefix}")
      set_tests_properties(
        heat_two_source_cases_${_heat_load_dimension}d_case_run_cuda
        heat_two_source_cases_${_heat_load_dimension}d_outputs_cuda
        PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
      set_tests_properties(heat_two_source_cases_${_heat_load_dimension}d_outputs_cuda
        PROPERTIES DEPENDS
        "heat_single_source_reference_${_heat_load_dimension}d_case_run;heat_two_source_cases_${_heat_load_dimension}d_case_run_serial;heat_two_source_cases_${_heat_load_dimension}d_case_run_cuda")

      set(_heat_worst_case_file
        "${CMAKE_SOURCE_DIR}/cases/heat-worst-case-sources-${_heat_load_dimension}d.json")
      set(_heat_worst_cuda_directory
        "${CMAKE_BINARY_DIR}/case-runs/heat-worst-case-sources-${_heat_load_dimension}d-cuda")
      set(_heat_worst_cuda_prefix
        "${_heat_worst_cuda_directory}/heat-worst-case-sources-${_heat_load_dimension}d")
      set(_heat_worst_serial_prefix
        "${CMAKE_BINARY_DIR}/case-runs/heat-worst-case-sources-${_heat_load_dimension}d-serial/heat-worst-case-sources-${_heat_load_dimension}d")
      add_test(NAME heat_worst_case_sources_${_heat_load_dimension}d_case_run_cuda
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_heat_worst_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend cuda --output-dir "${_heat_worst_cuda_directory}")
      add_test(NAME heat_worst_case_sources_${_heat_load_dimension}d_outputs_cuda
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_heat_load_cases.py"
          "${_heat_load_single_prefix}" "${_heat_worst_serial_prefix}"
          worst_case "${_heat_worst_cuda_prefix}")
      set_tests_properties(
        heat_worst_case_sources_${_heat_load_dimension}d_case_run_cuda
        heat_worst_case_sources_${_heat_load_dimension}d_outputs_cuda
        PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
      set_tests_properties(heat_worst_case_sources_${_heat_load_dimension}d_outputs_cuda
        PROPERTIES DEPENDS
        "heat_single_source_reference_${_heat_load_dimension}d_case_run;heat_worst_case_sources_${_heat_load_dimension}d_case_run_serial;heat_worst_case_sources_${_heat_load_dimension}d_case_run_cuda")
    endforeach()

    set(_sampled_heat_load_cases_2d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-load-cases-2d-cuda")
    set(_sampled_heat_load_cases_2d_cuda_prefix
      "${_sampled_heat_load_cases_2d_cuda_directory}/heat-sampled-load-cases-2d")
    add_test(NAME heat_sampled_load_cases_2d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
        --memory-mib 4096 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_sampled_heat_load_cases_2d_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_sampled_heat_load_cases_2d_cuda_directory}")
    add_test(NAME heat_sampled_load_cases_2d_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_load_cases.py"
        "${_sampled_heat_load_cases_2d_file}"
        "${_sampled_heat_load_cases_2d_serial_prefix}"
        "${_sampled_heat_load_cases_2d_cuda_prefix}")
    set_tests_properties(
      heat_sampled_load_cases_2d_case_run_cuda
      heat_sampled_load_cases_2d_backend_parity
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(heat_sampled_load_cases_2d_backend_parity PROPERTIES
      DEPENDS
      "heat_sampled_load_cases_2d_case_run_serial;heat_sampled_load_cases_2d_case_run_cuda")

    set(_sampled_heat_load_cases_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-load-cases-3d-cuda")
    set(_sampled_heat_load_cases_3d_cuda_prefix
      "${_sampled_heat_load_cases_3d_cuda_directory}/heat-sampled-load-cases-3d")
    add_test(NAME heat_sampled_load_cases_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
        --memory-mib 4096 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_sampled_heat_load_cases_3d_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_sampled_heat_load_cases_3d_cuda_directory}")
    add_test(NAME heat_sampled_load_cases_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_load_cases.py"
        "${_sampled_heat_load_cases_3d_file}"
        "${_sampled_heat_load_cases_3d_serial_prefix}"
        "${_sampled_heat_load_cases_3d_cuda_prefix}")
    set_tests_properties(
      heat_sampled_load_cases_3d_case_run_cuda
      heat_sampled_load_cases_3d_backend_parity
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;KOKKOS_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(heat_sampled_load_cases_3d_backend_parity PROPERTIES
      DEPENDS
      "heat_sampled_load_cases_3d_case_run_serial;heat_sampled_load_cases_3d_case_run_cuda")

    foreach(_source_region_dimension IN ITEMS 2 3)
      set(_source_region_case_file
        "${CMAKE_SOURCE_DIR}/cases/heat-source-region-${_source_region_dimension}d-realization.json")
      set(_source_region_directory
        "${CMAKE_BINARY_DIR}/case-runs/heat-source-region-${_source_region_dimension}d-cuda")
      set(_source_region_prefix
        "${_source_region_directory}/heat-source-region-${_source_region_dimension}d-realization")
      add_test(NAME heat_source_region_${_source_region_dimension}d_case_run_cuda
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_source_region_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend cuda --output-dir "${_source_region_directory}")
      add_test(NAME heat_source_region_${_source_region_dimension}d_case_outputs_cuda
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_heat_source_region_outputs.py"
          "${_source_region_dimension}" "${_source_region_prefix}")
      set_tests_properties(
        heat_source_region_${_source_region_dimension}d_case_run_cuda
        heat_source_region_${_source_region_dimension}d_case_outputs_cuda
        PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1" ENVIRONMENT_MODIFICATION
        "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
      set_tests_properties(
        heat_source_region_${_source_region_dimension}d_case_outputs_cuda
        PROPERTIES DEPENDS
        heat_source_region_${_source_region_dimension}d_case_run_cuda)
    endforeach()
    set(_source_region_2d_serial_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-source-region-2d-serial/heat-source-region-2d-realization")
    set(_source_region_2d_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-source-region-2d-cuda/heat-source-region-2d-realization")
    add_test(NAME heat_source_region_2d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_source_region_2d_serial_prefix}.csv"
        "${_source_region_2d_cuda_prefix}.csv")
    set_tests_properties(heat_source_region_2d_backend_parity PROPERTIES
      RUN_SERIAL TRUE DEPENDS
      "heat_source_region_2d_case_run_serial;heat_source_region_2d_case_run_cuda")
    set(_source_region_3d_serial_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-source-region-3d-serial/heat-source-region-3d-realization")
    set(_source_region_3d_cuda_prefix
      "${CMAKE_BINARY_DIR}/case-runs/heat-source-region-3d-cuda/heat-source-region-3d-realization")
    add_test(NAME heat_source_region_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_source_region_3d_serial_prefix}.csv"
        "${_source_region_3d_cuda_prefix}.csv")
    set_tests_properties(heat_source_region_3d_backend_parity PROPERTIES
      RUN_SERIAL TRUE DEPENDS
      "heat_source_region_3d_case_run_serial;heat_source_region_3d_case_run_cuda")
    set(_sampled_heat_source_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-2d-cuda")
    set(_sampled_heat_source_cuda_prefix
      "${_sampled_heat_source_cuda_directory}/heat-sampled-source-2d")
    set(_sampled_heat_source_baseline_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-2d-baseline-cuda")
    set(_sampled_heat_source_baseline_cuda_prefix
      "${_sampled_heat_source_baseline_cuda_directory}/heat-sampled-source-2d-baseline")
    add_test(NAME heat_sampled_source_2d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_sampled_heat_source_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_sampled_heat_source_cuda_directory}")
    add_test(NAME heat_sampled_source_2d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_source_outputs.py"
        "${_sampled_heat_source_cuda_prefix}"
        "${_sampled_heat_source_baseline_cuda_prefix}")
    add_test(NAME heat_sampled_source_2d_baseline_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_sampled_heat_source_baseline_case_file}"
        --executable "$<TARGET_FILE:topd2>" --backend cuda
        --output-dir "${_sampled_heat_source_baseline_cuda_directory}")
    set_tests_properties(
      heat_sampled_source_2d_case_run_cuda
      heat_sampled_source_2d_baseline_case_run_cuda
      heat_sampled_source_2d_case_outputs_cuda
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(heat_sampled_source_2d_case_outputs_cuda
      PROPERTIES DEPENDS
      "heat_sampled_source_2d_case_run_cuda;heat_sampled_source_2d_baseline_case_run_cuda")
    set(_sampled_heat_source_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-3d-cuda")
    set(_sampled_heat_source_3d_cuda_prefix
      "${_sampled_heat_source_3d_cuda_directory}/heat-sampled-source-3d")
    set(_sampled_heat_source_3d_baseline_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-sampled-source-3d-baseline-cuda")
    set(_sampled_heat_source_3d_baseline_cuda_prefix
      "${_sampled_heat_source_3d_baseline_cuda_directory}/heat-sampled-source-3d-baseline")
    add_test(NAME heat_sampled_source_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
        --memory-mib 8192 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_sampled_heat_source_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_sampled_heat_source_3d_cuda_directory}")
    add_test(NAME heat_sampled_source_3d_baseline_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/run_with_memory_limit.py"
        --memory-mib 8192 -- "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_sampled_heat_source_3d_baseline_case_file}"
        --executable "$<TARGET_FILE:topd2>" --backend cuda
        --output-dir "${_sampled_heat_source_3d_baseline_cuda_directory}")
    add_test(NAME heat_sampled_source_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_sampled_heat_source_3d_outputs.py"
        "${_sampled_heat_source_3d_cuda_prefix}"
        "${_sampled_heat_source_3d_baseline_cuda_prefix}")
    add_test(NAME heat_sampled_source_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_sampled_heat_source_3d_serial_prefix}.csv"
        "${_sampled_heat_source_3d_cuda_prefix}.csv")
    set_tests_properties(
      heat_sampled_source_3d_case_run_cuda
      heat_sampled_source_3d_baseline_case_run_cuda
      heat_sampled_source_3d_case_outputs_cuda
      heat_sampled_source_3d_backend_parity
      PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1"
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(heat_sampled_source_3d_case_outputs_cuda
      PROPERTIES DEPENDS
      "heat_sampled_source_3d_case_run_cuda;heat_sampled_source_3d_baseline_case_run_cuda")
    set_tests_properties(heat_sampled_source_3d_backend_parity
      PROPERTIES DEPENDS
      "heat_sampled_source_3d_case_run_serial;heat_sampled_source_3d_case_run_cuda")
    set_tests_properties(
      heat_sampled_source_2d_case_run_serial
      heat_sampled_source_2d_baseline_case_run_serial
      heat_sampled_source_2d_case_outputs_serial
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME heat_sampled_source_2d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_sampled_heat_source_serial_prefix}.csv"
        "${_sampled_heat_source_cuda_prefix}.csv")
    set_tests_properties(heat_sampled_source_2d_backend_parity PROPERTIES
      RUN_SERIAL TRUE DEPENDS
      "heat_sampled_source_2d_case_run_serial;heat_sampled_source_2d_case_run_cuda")
    add_test(NAME heat_sampled_source_2d_baseline_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_sampled_heat_source_baseline_serial_prefix}.csv"
        "${_sampled_heat_source_baseline_cuda_prefix}.csv")
    set_tests_properties(heat_sampled_source_2d_baseline_backend_parity
      PROPERTIES RUN_SERIAL TRUE DEPENDS
      "heat_sampled_source_2d_baseline_case_run_serial;heat_sampled_source_2d_baseline_case_run_cuda")
    set(_mvp_solid_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/mvp-cantilever-solid-cuda")
    set(_mvp_solid_cuda_prefix
      "${_mvp_solid_cuda_directory}/mvp-cantilever-solid")
    add_test(NAME mvp_solid_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_mvp_solid_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_mvp_solid_cuda_directory}")
    add_test(NAME mvp_solid_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/check_realization_outputs.py"
        "${_mvp_solid_cuda_prefix}" "${_mvp_solid_case_file}")
    set_tests_properties(mvp_solid_case_outputs_cuda
      PROPERTIES DEPENDS mvp_solid_case_run_cuda)
    set_tests_properties(mvp_solid_case_run_cuda mvp_solid_case_outputs_cuda
      PROPERTIES ENVIRONMENT
      "CUDA_VISIBLE_DEVICES=0;DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1")
    set_tests_properties(mvp_solid_case_run_cuda mvp_solid_case_outputs_cuda
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(refined_cantilever_3d_case_run_serial
      refined_cantilever_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(sensitivity_filter_case_run_serial
      sensitivity_filter_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_sensitivity_filter_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/sensitivity-filter-cuda")
    set(_sensitivity_filter_cuda_prefix
      "${_sensitivity_filter_cuda_directory}/minimal-elasticity-sensitivity")
    add_test(NAME sensitivity_filter_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_sensitivity_filter_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_sensitivity_filter_cuda_directory}")
    add_test(NAME sensitivity_filter_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_sensitivity_filter_cuda_prefix}")
    set_tests_properties(sensitivity_filter_case_outputs_cuda
      PROPERTIES DEPENDS sensitivity_filter_case_run_cuda)
    set_tests_properties(sensitivity_filter_case_run_cuda
      sensitivity_filter_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_projection_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/projection-elasticity-cuda")
    set(_projection_cuda_prefix
      "${_projection_cuda_directory}/projection-elasticity-2d")
    add_test(NAME projection_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_projection_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_projection_cuda_directory}")
    add_test(NAME projection_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_projection_cuda_prefix}")
    set_tests_properties(projection_case_outputs_cuda
      PROPERTIES DEPENDS projection_case_run_cuda)
    set_tests_properties(projection_case_run_cuda projection_case_outputs_cuda
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME robust_projection_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_projection_serial_prefix}.csv" "${_projection_cuda_prefix}.csv")
    set_tests_properties(robust_projection_backend_parity PROPERTIES
      DEPENDS "projection_case_run_serial;projection_case_run_cuda")
    set_tests_properties(heat_mean_temperature_3d_case_run_serial
      heat_mean_temperature_3d_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_heat_mean_temperature_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/heat-mean-temperature-3d-cuda")
    set(_heat_mean_temperature_3d_cuda_prefix
      "${_heat_mean_temperature_3d_cuda_directory}/heat-mean-temperature-3d")
    add_test(NAME heat_mean_temperature_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_mean_temperature_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_mean_temperature_3d_cuda_directory}")
    add_test(NAME heat_mean_temperature_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_heat_mean_temperature_3d_cuda_prefix}")
    set_tests_properties(heat_mean_temperature_3d_case_outputs_cuda PROPERTIES
      DEPENDS heat_mean_temperature_3d_case_run_cuda)
    set_tests_properties(heat_mean_temperature_3d_case_run_cuda
      heat_mean_temperature_3d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

    foreach(_heat_constraint_dimension IN ITEMS 2d 3d)
      set(_heat_constraint_case_file
        "${CMAKE_SOURCE_DIR}/cases/heat-mean-temperature-constraint-${_heat_constraint_dimension}.json")
      set(_heat_constraint_cuda_directory
        "${CMAKE_BINARY_DIR}/case-runs/heat-mean-temperature-constraint-${_heat_constraint_dimension}-cuda")
      set(_heat_constraint_cuda_prefix
        "${_heat_constraint_cuda_directory}/heat-mean-temperature-constraint-${_heat_constraint_dimension}")
      set("_heat_constraint_${_heat_constraint_dimension}_cuda_prefix"
        "${_heat_constraint_cuda_prefix}")
      add_test(NAME heat_response_constraint_${_heat_constraint_dimension}_case_run_cuda
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_heat_constraint_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend cuda --output-dir "${_heat_constraint_cuda_directory}")
      add_test(NAME heat_response_constraint_${_heat_constraint_dimension}_case_outputs_cuda
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_heat_response_constraint.py"
          "${_heat_constraint_cuda_prefix}")
      set_tests_properties(
        heat_response_constraint_${_heat_constraint_dimension}_case_outputs_cuda
        PROPERTIES DEPENDS
          heat_response_constraint_${_heat_constraint_dimension}_case_run_cuda)
      set_tests_properties(
        heat_response_constraint_${_heat_constraint_dimension}_case_run_cuda
        heat_response_constraint_${_heat_constraint_dimension}_case_outputs_cuda
        PROPERTIES ENVIRONMENT_MODIFICATION
          "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
      add_test(NAME heat_response_constraint_${_heat_constraint_dimension}_backend_parity
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/check_heat_response_constraint.py"
          "${_heat_constraint_${_heat_constraint_dimension}_serial_prefix}"
          "${_heat_constraint_cuda_prefix}")
      set_tests_properties(
        heat_response_constraint_${_heat_constraint_dimension}_backend_parity
        PROPERTIES DEPENDS
          "heat_response_constraint_${_heat_constraint_dimension}_case_run_serial;heat_response_constraint_${_heat_constraint_dimension}_case_run_cuda")
    endforeach()
    set(_mma_elasticity_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/mma-elasticity-2d-cuda")
    set(_mma_elasticity_cuda_prefix "${_mma_elasticity_cuda_directory}/mma-elasticity-2d")
    add_test(NAME mma_elasticity_case_run_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mma_elasticity_case_file}" --executable "$<TARGET_FILE:topd2>" --backend cuda --output-dir "${_mma_elasticity_cuda_directory}")
    add_test(NAME mma_elasticity_case_outputs_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_elasticity_cuda_prefix}")
    set_tests_properties(mma_elasticity_case_outputs_cuda PROPERTIES DEPENDS mma_elasticity_case_run_cuda)
    set_tests_properties(mma_elasticity_case_run_cuda mma_elasticity_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME mma_elasticity_backend_parity COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
      "${_mma_elasticity_serial_prefix}.csv" "${_mma_elasticity_cuda_prefix}.csv")
    set_tests_properties(mma_elasticity_backend_parity PROPERTIES DEPENDS "mma_elasticity_case_run_serial;mma_elasticity_case_run_cuda")

    set(_mma_heat_3d_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/mma-heat-3d-cuda")
    set(_mma_heat_3d_cuda_prefix "${_mma_heat_3d_cuda_directory}/mma-heat-3d")
    add_test(NAME mma_heat_3d_case_run_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mma_heat_3d_case_file}" --executable "$<TARGET_FILE:topd2>" --backend cuda --output-dir "${_mma_heat_3d_cuda_directory}")
    add_test(NAME mma_heat_3d_case_outputs_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_heat_3d_cuda_prefix}")
    set_tests_properties(mma_heat_3d_case_outputs_cuda PROPERTIES DEPENDS mma_heat_3d_case_run_cuda)
    set_tests_properties(mma_heat_3d_case_run_cuda mma_heat_3d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME mma_heat_3d_backend_parity COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
      "${_mma_heat_3d_serial_prefix}.csv" "${_mma_heat_3d_cuda_prefix}.csv")
    set_tests_properties(mma_heat_3d_backend_parity PROPERTIES DEPENDS "mma_heat_3d_case_run_serial;mma_heat_3d_case_run_cuda")

    set(_mma_heat_2d_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/mma-heat-2d-cuda")
    set(_mma_heat_2d_cuda_prefix "${_mma_heat_2d_cuda_directory}/mma-heat-2d")
    add_test(NAME mma_heat_2d_case_run_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mma_heat_2d_case_file}" --executable "$<TARGET_FILE:topd2>" --backend cuda --output-dir "${_mma_heat_2d_cuda_directory}")
    add_test(NAME mma_heat_2d_case_outputs_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_heat_2d_cuda_prefix}")
    set_tests_properties(mma_heat_2d_case_outputs_cuda PROPERTIES DEPENDS mma_heat_2d_case_run_cuda)
    set_tests_properties(mma_heat_2d_case_run_cuda mma_heat_2d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME mma_heat_2d_backend_parity COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
      "${_mma_heat_2d_serial_prefix}.csv" "${_mma_heat_2d_cuda_prefix}.csv")
    set_tests_properties(mma_heat_2d_backend_parity PROPERTIES DEPENDS "mma_heat_2d_case_run_serial;mma_heat_2d_case_run_cuda")

    set(_mma_elasticity_3d_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/mma-elasticity-3d-cuda")
    set(_mma_elasticity_3d_cuda_prefix "${_mma_elasticity_3d_cuda_directory}/mma-elasticity-3d")
    add_test(NAME mma_elasticity_3d_case_run_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
      run "${_mma_elasticity_3d_case_file}" --executable "$<TARGET_FILE:topd2>" --backend cuda --output-dir "${_mma_elasticity_3d_cuda_directory}")
    add_test(NAME mma_elasticity_3d_case_outputs_cuda COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py" "${_mma_elasticity_3d_cuda_prefix}")
    set_tests_properties(mma_elasticity_3d_case_outputs_cuda PROPERTIES DEPENDS mma_elasticity_3d_case_run_cuda)
    set_tests_properties(mma_elasticity_3d_case_run_cuda mma_elasticity_3d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME mma_elasticity_3d_backend_parity COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
      "${_mma_elasticity_3d_serial_prefix}.csv" "${_mma_elasticity_3d_cuda_prefix}.csv")
    set_tests_properties(mma_elasticity_3d_backend_parity PROPERTIES DEPENDS "mma_elasticity_3d_case_run_serial;mma_elasticity_3d_case_run_cuda")
    set(_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/cuda")
    set(_cuda_prefix "${_cuda_directory}/minimal-elasticity")
    add_test(NAME case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_cuda_directory}")
    add_test(NAME case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_cuda_prefix}")
    set_tests_properties(case_outputs_cuda PROPERTIES DEPENDS case_run_cuda)
    set_tests_properties(case_run_serial case_outputs_serial case_run_cuda case_outputs_cuda
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_matrix_free_elasticity_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/matrix-free-elasticity-cuda")
    set(_matrix_free_elasticity_cuda_prefix "${_matrix_free_elasticity_cuda_directory}/minimal-elasticity-matrix-free")
    add_test(NAME matrix_free_elasticity_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_matrix_free_elasticity_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_matrix_free_elasticity_cuda_directory}")
    add_test(NAME matrix_free_elasticity_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_matrix_free_elasticity_cuda_prefix}")
    set_tests_properties(matrix_free_elasticity_case_outputs_cuda PROPERTIES DEPENDS matrix_free_elasticity_case_run_cuda)
    set_tests_properties(matrix_free_elasticity_case_run_cuda matrix_free_elasticity_case_outputs_cuda
      PROPERTIES ENVIRONMENT_MODIFICATION "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME elasticity_2d_operator_parity_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_cuda_prefix}.csv" "${_matrix_free_elasticity_cuda_prefix}.csv")
    set_tests_properties(elasticity_2d_operator_parity_cuda PROPERTIES DEPENDS "case_run_cuda;matrix_free_elasticity_case_run_cuda")
    add_test(NAME matrix_free_elasticity_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_matrix_free_elasticity_serial_prefix}.csv" "${_matrix_free_elasticity_cuda_prefix}.csv")
    set_tests_properties(matrix_free_elasticity_backend_parity PROPERTIES DEPENDS "matrix_free_elasticity_case_run_serial;matrix_free_elasticity_case_run_cuda")
    set_tests_properties(heat_case_run_serial heat_case_outputs_serial
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(mbb_case_run_serial mbb_case_outputs_serial
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(mbb_reference_run mbb_reference_outputs mbb_reference_comparison
      PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_heat_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/heat-cuda")
    set(_heat_cuda_prefix "${_heat_cuda_directory}/minimal-heat")
    add_test(NAME heat_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_cuda_directory}")
    add_test(NAME heat_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_heat_cuda_prefix}")
    set_tests_properties(heat_case_outputs_cuda PROPERTIES DEPENDS heat_case_run_cuda)
    set_tests_properties(heat_case_run_cuda heat_case_outputs_cuda PROPERTIES
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_heat_3d_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/heat-3d-cuda")
    set(_heat_3d_cuda_prefix "${_heat_3d_cuda_directory}/minimal-heat-3d")
    add_test(NAME heat_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_heat_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_heat_3d_cuda_directory}")
    add_test(NAME heat_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_heat_3d_cuda_prefix}")
    set_tests_properties(heat_3d_case_outputs_cuda PROPERTIES
      DEPENDS heat_3d_case_run_cuda)
    set_tests_properties(heat_3d_case_run_cuda heat_3d_case_outputs_cuda PROPERTIES
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_matrix_free_heat_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/matrix-free-heat-3d-cuda")
    set(_matrix_free_heat_3d_cuda_prefix
      "${_matrix_free_heat_3d_cuda_directory}/minimal-heat-3d-matrix-free")
    add_test(NAME matrix_free_heat_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_matrix_free_heat_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_matrix_free_heat_3d_cuda_directory}")
    add_test(NAME matrix_free_heat_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_matrix_free_heat_3d_cuda_prefix}")
    set_tests_properties(matrix_free_heat_3d_case_outputs_cuda PROPERTIES
      DEPENDS matrix_free_heat_3d_case_run_cuda)
    set_tests_properties(matrix_free_heat_3d_case_run_cuda
      matrix_free_heat_3d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME heat_3d_operator_parity_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_3d_cuda_prefix}.csv"
        "${_matrix_free_heat_3d_cuda_prefix}.csv")
    set_tests_properties(heat_3d_operator_parity_cuda PROPERTIES
      DEPENDS "heat_3d_case_run_cuda;matrix_free_heat_3d_case_run_cuda")
    add_test(NAME matrix_free_heat_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_matrix_free_heat_3d_serial_prefix}.csv"
        "${_matrix_free_heat_3d_cuda_prefix}.csv")
    set_tests_properties(matrix_free_heat_3d_backend_parity PROPERTIES
      DEPENDS "matrix_free_heat_3d_case_run_serial;matrix_free_heat_3d_case_run_cuda")
    add_test(NAME heat_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_heat_3d_serial_prefix}.csv" "${_heat_3d_cuda_prefix}.csv")
    set_tests_properties(heat_3d_backend_parity PROPERTIES
      DEPENDS "heat_3d_case_run_serial;heat_3d_case_run_cuda")
    set(_elasticity_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-3d-cuda")
    set(_elasticity_3d_cuda_prefix
      "${_elasticity_3d_cuda_directory}/minimal-elasticity-3d")
    add_test(NAME elasticity_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_elasticity_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_elasticity_3d_cuda_directory}")
    add_test(NAME elasticity_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_elasticity_3d_cuda_prefix}")
    set_tests_properties(elasticity_3d_case_outputs_cuda PROPERTIES
      DEPENDS elasticity_3d_case_run_cuda)
    set_tests_properties(elasticity_3d_case_run_cuda
      elasticity_3d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_matrix_free_elasticity_3d_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/matrix-free-elasticity-3d-cuda")
    set(_matrix_free_elasticity_3d_cuda_prefix
      "${_matrix_free_elasticity_3d_cuda_directory}/minimal-elasticity-3d-matrix-free")
    add_test(NAME matrix_free_elasticity_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_matrix_free_elasticity_3d_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_matrix_free_elasticity_3d_cuda_directory}")
    add_test(NAME matrix_free_elasticity_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_matrix_free_elasticity_3d_cuda_prefix}")
    set_tests_properties(matrix_free_elasticity_3d_case_outputs_cuda
      PROPERTIES DEPENDS matrix_free_elasticity_3d_case_run_cuda)
    set_tests_properties(matrix_free_elasticity_3d_case_run_cuda
      matrix_free_elasticity_3d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_refined_cantilever_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/elasticity-cantilever-16x16x32-cuda")
    set(_refined_cantilever_cuda_prefix
      "${_refined_cantilever_cuda_directory}/elasticity-cantilever-16x16x32")
    add_test(NAME refined_cantilever_3d_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_refined_cantilever_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_refined_cantilever_cuda_directory}")
    add_test(NAME refined_cantilever_3d_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_refined_cantilever_cuda_prefix}")
    set_tests_properties(refined_cantilever_3d_case_outputs_cuda
      PROPERTIES DEPENDS refined_cantilever_3d_case_run_cuda)
    set_tests_properties(refined_cantilever_3d_case_run_cuda
      refined_cantilever_3d_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME refined_cantilever_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_refined_cantilever_serial_prefix}.csv"
        "${_refined_cantilever_cuda_prefix}.csv")
    set_tests_properties(refined_cantilever_3d_backend_parity PROPERTIES
      DEPENDS "refined_cantilever_3d_case_run_serial;refined_cantilever_3d_case_run_cuda")
    add_test(NAME elasticity_3d_operator_parity_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_elasticity_3d_cuda_prefix}.csv"
        "${_matrix_free_elasticity_3d_cuda_prefix}.csv")
    set_tests_properties(elasticity_3d_operator_parity_cuda PROPERTIES
      DEPENDS "elasticity_3d_case_run_cuda;matrix_free_elasticity_3d_case_run_cuda")
    add_test(NAME matrix_free_elasticity_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_matrix_free_elasticity_3d_serial_prefix}.csv"
        "${_matrix_free_elasticity_3d_cuda_prefix}.csv")
    set_tests_properties(matrix_free_elasticity_3d_backend_parity PROPERTIES
      DEPENDS "matrix_free_elasticity_3d_case_run_serial;matrix_free_elasticity_3d_case_run_cuda")
    add_test(NAME elasticity_3d_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_elasticity_3d_serial_prefix}.csv" "${_elasticity_3d_cuda_prefix}.csv")
    set_tests_properties(elasticity_3d_backend_parity PROPERTIES
      DEPENDS "elasticity_3d_case_run_serial;elasticity_3d_case_run_cuda")
    set(_mbb_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/mbb-cuda")
    set(_mbb_cuda_prefix "${_mbb_cuda_directory}/mbb-smoke")
    add_test(NAME mbb_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_mbb_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_mbb_cuda_directory}")
    add_test(NAME mbb_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_mbb_cuda_prefix}")
    set_tests_properties(mbb_case_outputs_cuda PROPERTIES DEPENDS mbb_case_run_cuda)
    set_tests_properties(mbb_case_run_cuda mbb_case_outputs_cuda PROPERTIES
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")

    set(_cg_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/cg-cuda")
    set(_cg_cuda_prefix "${_cg_cuda_directory}/minimal-cg-elasticity")
    add_test(NAME cg_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_cg_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_cg_cuda_directory}")
    add_test(NAME cg_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_cg_cuda_prefix}")
    set_tests_properties(cg_case_outputs_cuda PROPERTIES DEPENDS cg_case_run_cuda)
    set_tests_properties(cg_case_run_cuda cg_case_outputs_cuda PROPERTIES
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set(_matrix_free_heat_cuda_directory
      "${CMAKE_BINARY_DIR}/case-runs/matrix-free-heat-cuda")
    set(_matrix_free_heat_cuda_prefix
      "${_matrix_free_heat_cuda_directory}/minimal-heat-matrix-free")
    add_test(NAME matrix_free_heat_case_run_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
        run "${_matrix_free_heat_case_file}" --executable "$<TARGET_FILE:topd2>"
        --backend cuda --output-dir "${_matrix_free_heat_cuda_directory}")
    add_test(NAME matrix_free_heat_case_outputs_cuda
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
        "${_matrix_free_heat_cuda_prefix}")
    set_tests_properties(matrix_free_heat_case_outputs_cuda
      PROPERTIES DEPENDS matrix_free_heat_case_run_cuda)
    set_tests_properties(matrix_free_heat_case_run_cuda
      matrix_free_heat_case_outputs_cuda PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    set_tests_properties(matrix_free_heat_case_run_serial
      matrix_free_heat_case_outputs_serial PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_test(NAME matrix_free_heat_backend_parity
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
        "${_matrix_free_heat_serial_prefix}.csv"
        "${_matrix_free_heat_cuda_prefix}.csv")
    set_tests_properties(matrix_free_heat_backend_parity PROPERTIES
      DEPENDS "matrix_free_heat_case_run_serial;matrix_free_heat_case_run_cuda")
    set_tests_properties(cg_case_run_serial cg_case_outputs_serial PROPERTIES
      ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
    add_fixed_density_reference_suite(cuda)
  endif()

  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(_h_refinement_cases
      heat-h-refinement-2d heat-h-refinement-3d
      elasticity-h-refinement-2d elasticity-h-refinement-3d)
    foreach(_case_name IN LISTS _h_refinement_cases)
      set(_case_file "${CMAKE_SOURCE_DIR}/cases/${_case_name}.json")
      set(_serial_directory "${CMAKE_BINARY_DIR}/case-runs/${_case_name}-serial")
      set(_serial_prefix "${_serial_directory}/${_case_name}")
      add_test(NAME "${_case_name}_run_serial"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend serial --output-dir "${_serial_directory}" --no-realization)
      add_test(NAME "${_case_name}_outputs_serial"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
          "${_serial_prefix}")
      set_tests_properties("${_case_name}_outputs_serial" PROPERTIES
        DEPENDS "${_case_name}_run_serial")
      set_tests_properties("${_case_name}_run_serial" "${_case_name}_outputs_serial"
        PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
        "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1")

      if(Kokkos_ENABLE_CUDA)
        set(_cuda_directory "${CMAKE_BINARY_DIR}/case-runs/${_case_name}-cuda")
        set(_cuda_prefix "${_cuda_directory}/${_case_name}")
        add_test(NAME "${_case_name}_run_cuda"
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
            run "${_case_file}" --executable "$<TARGET_FILE:topd2>"
            --backend cuda --output-dir "${_cuda_directory}" --no-realization)
        add_test(NAME "${_case_name}_outputs_cuda"
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
            "${_cuda_prefix}")
        set_tests_properties("${_case_name}_outputs_cuda" PROPERTIES
          DEPENDS "${_case_name}_run_cuda")
        add_test(NAME "${_case_name}_backend_parity"
          COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
            "${_serial_prefix}.csv" "${_cuda_prefix}.csv")
        set_tests_properties("${_case_name}_backend_parity" PROPERTIES
          DEPENDS "${_case_name}_run_serial;${_case_name}_run_cuda")
        set_tests_properties("${_case_name}_run_cuda" "${_case_name}_outputs_cuda"
          "${_case_name}_backend_parity" PROPERTIES RUN_SERIAL TRUE ENVIRONMENT
          "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
      endif()
    endforeach()

    set(_q2_heat_cases
      heat-q2-assembled-2d
      heat-q2-assembled-3d
      heat-q2-matrix-free-2d
      heat-q2-matrix-free-3d)
    foreach(_q2_case_name IN LISTS _q2_heat_cases)
      set(_q2_case_file "${CMAKE_SOURCE_DIR}/cases/${_q2_case_name}.json")
      set(_q2_serial_directory
        "${CMAKE_BINARY_DIR}/case-runs/${_q2_case_name}-serial")
      set(_q2_serial_prefix "${_q2_serial_directory}/${_q2_case_name}")
      add_test(NAME "${_q2_case_name}_run_serial"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_q2_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend serial --output-dir "${_q2_serial_directory}" --no-realization)
      add_test(NAME "${_q2_case_name}_outputs_serial"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
          "${_q2_serial_prefix}")
      set_tests_properties("${_q2_case_name}_outputs_serial" PROPERTIES
        DEPENDS "${_q2_case_name}_run_serial")
      set_tests_properties("${_q2_case_name}_run_serial"
        "${_q2_case_name}_outputs_serial" PROPERTIES RUN_SERIAL TRUE
        ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1")
      if(Kokkos_ENABLE_CUDA)
        set(_q2_cuda_directory
          "${CMAKE_BINARY_DIR}/case-runs/${_q2_case_name}-cuda")
        set(_q2_cuda_prefix "${_q2_cuda_directory}/${_q2_case_name}")
        add_test(NAME "${_q2_case_name}_run_cuda"
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
            run "${_q2_case_file}" --executable "$<TARGET_FILE:topd2>"
            --backend cuda --output-dir "${_q2_cuda_directory}" --no-realization)
        add_test(NAME "${_q2_case_name}_outputs_cuda"
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
            "${_q2_cuda_prefix}")
        set_tests_properties("${_q2_case_name}_outputs_cuda" PROPERTIES
          DEPENDS "${_q2_case_name}_run_cuda")
        add_test(NAME "${_q2_case_name}_backend_parity"
          COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
            "${_q2_serial_prefix}.csv" "${_q2_cuda_prefix}.csv")
        set_tests_properties("${_q2_case_name}_backend_parity" PROPERTIES
          DEPENDS "${_q2_case_name}_run_serial;${_q2_case_name}_run_cuda")
        set_tests_properties("${_q2_case_name}_run_cuda"
          "${_q2_case_name}_outputs_cuda" "${_q2_case_name}_backend_parity"
          PROPERTIES RUN_SERIAL TRUE
          ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
      endif()
    endforeach()

    set(_q2_elasticity_cases
      elasticity-q2-assembled-2d
      elasticity-q2-mbb-assembled-2d
      elasticity-q2-assembled-3d
      elasticity-q2-matrix-free-2d
      elasticity-q2-matrix-free-3d)
    foreach(_q2_case_name IN LISTS _q2_elasticity_cases)
      set(_q2_case_file "${CMAKE_SOURCE_DIR}/cases/${_q2_case_name}.json")
      set(_q2_serial_directory
        "${CMAKE_BINARY_DIR}/case-runs/${_q2_case_name}-serial")
      set(_q2_serial_prefix "${_q2_serial_directory}/${_q2_case_name}")
      add_test(NAME "${_q2_case_name}_run_serial"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
          run "${_q2_case_file}" --executable "$<TARGET_FILE:topd2>"
          --backend serial --output-dir "${_q2_serial_directory}" --no-realization)
      add_test(NAME "${_q2_case_name}_outputs_serial"
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
          "${_q2_serial_prefix}")
      set_tests_properties("${_q2_case_name}_outputs_serial" PROPERTIES
        DEPENDS "${_q2_case_name}_run_serial")
      set_tests_properties("${_q2_case_name}_run_serial"
        "${_q2_case_name}_outputs_serial" PROPERTIES RUN_SERIAL TRUE
        ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1")
      if(Kokkos_ENABLE_CUDA)
        set(_q2_cuda_directory
          "${CMAKE_BINARY_DIR}/case-runs/${_q2_case_name}-cuda")
        set(_q2_cuda_prefix "${_q2_cuda_directory}/${_q2_case_name}")
        add_test(NAME "${_q2_case_name}_run_cuda"
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tools/topd2.py"
            run "${_q2_case_file}" --executable "$<TARGET_FILE:topd2>"
            --backend cuda --output-dir "${_q2_cuda_directory}" --no-realization)
        add_test(NAME "${_q2_case_name}_outputs_cuda"
          COMMAND "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/tests/check_case_outputs.py"
            "${_q2_cuda_prefix}")
        set_tests_properties("${_q2_case_name}_outputs_cuda" PROPERTIES
          DEPENDS "${_q2_case_name}_run_cuda")
        add_test(NAME "${_q2_case_name}_backend_parity"
          COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_SOURCE_DIR}/tests/check_backend_parity.py"
            "${_q2_serial_prefix}.csv" "${_q2_cuda_prefix}.csv")
        set_tests_properties("${_q2_case_name}_backend_parity" PROPERTIES
          DEPENDS "${_q2_case_name}_run_serial;${_q2_case_name}_run_cuda")
        set_tests_properties("${_q2_case_name}_run_cuda"
          "${_q2_case_name}_outputs_cuda" "${_q2_case_name}_backend_parity"
          PROPERTIES RUN_SERIAL TRUE
          ENVIRONMENT "DEAL_II_NUM_THREADS=1;OMP_NUM_THREADS=1;CUDA_VISIBLE_DEVICES=0")
      endif()
    endforeach()

    foreach(_q2_operator_pair IN ITEMS
        "heat-q2-assembled-2d;heat-q2-matrix-free-2d"
        "heat-q2-assembled-3d;heat-q2-matrix-free-3d"
        "elasticity-q2-assembled-2d;elasticity-q2-matrix-free-2d"
        "elasticity-q2-assembled-3d;elasticity-q2-matrix-free-3d")
      list(GET _q2_operator_pair 0 _q2_assembled_case)
      list(GET _q2_operator_pair 1 _q2_matrix_free_case)
      set(_q2_assembled_prefix
        "${CMAKE_BINARY_DIR}/case-runs/${_q2_assembled_case}-serial/${_q2_assembled_case}")
      set(_q2_matrix_free_prefix
        "${CMAKE_BINARY_DIR}/case-runs/${_q2_matrix_free_case}-serial/${_q2_matrix_free_case}")
      add_test(NAME "${_q2_matrix_free_case}_operator_parity"
        COMMAND "${Python3_EXECUTABLE}"
          "${CMAKE_SOURCE_DIR}/tests/compare_operator_runs.py"
          "${_q2_assembled_prefix}" "${_q2_matrix_free_prefix}")
      set_tests_properties("${_q2_matrix_free_case}_operator_parity" PROPERTIES
        DEPENDS "${_q2_assembled_case}_run_serial;${_q2_matrix_free_case}_run_serial")
    endforeach()

    set(_case_matrix_backends serial)
    if(Kokkos_ENABLE_CUDA)
      list(APPEND _case_matrix_backends cuda)
    endif()
    add_test(NAME optimization_case_option_matrix
      COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_SOURCE_DIR}/tests/run_case_option_matrix.py"
        --executable "$<TARGET_FILE:topd2>"
        --output-dir "${CMAKE_BINARY_DIR}/case-runs/optimization-case-option-matrix"
        --backends ${_case_matrix_backends}
        --summary-json "${CMAKE_BINARY_DIR}/case-runs/optimization-case-option-matrix/summary.json")
    set_tests_properties(optimization_case_option_matrix PROPERTIES RUN_SERIAL TRUE)
  endif()

  # The executable links the CUDA-enabled Kokkos runtime even for Serial runs.
  # Give every test process the same dependency search path so a test does not
  # depend on which case-specific property happened to be set above.
  get_property(_topd2_tests DIRECTORY PROPERTY TESTS)
  if(Kokkos_ENABLE_CUDA)
    set_tests_properties(${_topd2_tests} PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  else()
    set_tests_properties(${_topd2_tests} PROPERTIES ENVIRONMENT_MODIFICATION
      "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  endif()
endif()
