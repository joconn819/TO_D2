cmake_minimum_required(VERSION 3.18)
include("${CMAKE_CURRENT_LIST_DIR}/../cmake/TO_D2Cuda.cmake")
project(TO_D2BackendSmoke LANGUAGES CXX)

find_package(deal.II 9.9.0 REQUIRED
  HINTS "${DEAL_II_DIR}" "$ENV{DEAL_II_DIR}")
find_package(Kokkos CONFIG REQUIRED)
deal_ii_initialize_cached_variables()
to_d2_configure_cuda_build_environment()
to_d2_remove_duplicate_cuda_optimization_flags()

add_executable(backend_smoke backend_smoke.cc)
deal_ii_setup_target(backend_smoke)
add_executable(elasticity_patch
  test_elasticity_patch.cc
  ../Models/Elasticity.cc)
deal_ii_setup_target(elasticity_patch)
add_executable(elasticity_cantilever
  test_elasticity_cantilever.cc
  ../Models/Elasticity.cc)
deal_ii_setup_target(elasticity_cantilever)
target_compile_definitions(elasticity_cantilever PRIVATE
  TO_D2_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_executable(elasticity_gmsh_optimization
  test_elasticity_gmsh_optimization.cc
  ../Models/ElasticityGmshOptimization.cc
  ../Models/PortableElasticityGmsh.cc)
deal_ii_setup_target(elasticity_gmsh_optimization)
target_compile_definitions(elasticity_gmsh_optimization PRIVATE
  TO_D2_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_executable(elasticity_gmsh_solid_reanalysis
  test_elasticity_gmsh_solid_reanalysis.cc
  ../Models/Elasticity.cc
  ../Models/ElasticityGmshSolidReanalysis.cc
  ../Models/ElasticityGmshOptimization.cc
  ../Models/PortableElasticityGmsh.cc)
deal_ii_setup_target(elasticity_gmsh_solid_reanalysis)
target_compile_definitions(elasticity_gmsh_solid_reanalysis PRIVATE
  TO_D2_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_executable(elasticity_solid_reanalysis
  test_elasticity_solid_reanalysis.cc
  ../Models/Elasticity.cc)
deal_ii_setup_target(elasticity_solid_reanalysis)
add_executable(elasticity_mbb
  test_elasticity_mbb.cc
  ../Models/Elasticity.cc)
deal_ii_setup_target(elasticity_mbb)
add_executable(elasticity_3d
  test_elasticity_3d.cc
  ../Models/Elasticity3D.cc)
deal_ii_setup_target(elasticity_3d)
add_executable(simp_material test_simp_material.cc)
deal_ii_setup_target(simp_material)
add_executable(density_projection test_density_projection.cc)
deal_ii_setup_target(density_projection)
add_executable(density_regularization test_density_regularization.cc)
deal_ii_setup_target(density_regularization)
add_executable(density_filter test_density_filter.cc)
deal_ii_setup_target(density_filter)
add_executable(density_filter_3d test_density_filter_3d.cc)
deal_ii_setup_target(density_filter_3d)
add_executable(optimality_criteria test_optimality_criteria.cc)
deal_ii_setup_target(optimality_criteria)
add_executable(mma test_mma.cc)
deal_ii_setup_target(mma)
add_executable(restart_checkpoint test_restart_checkpoint.cc)
deal_ii_setup_target(restart_checkpoint)
add_executable(mma_constraints test_mma_constraints.cc)
deal_ii_setup_target(mma_constraints)
add_executable(eso test_eso.cc)
deal_ii_setup_target(eso)
add_executable(beso test_beso.cc)
deal_ii_setup_target(beso)
add_executable(beso_connected test_beso_connected.cc)
deal_ii_setup_target(beso_connected)
add_executable(elasticity_optimization
  test_elasticity_optimization.cc
  ../Models/Elasticity.cc)
deal_ii_setup_target(elasticity_optimization)
add_executable(elasticity_gradient
  test_elasticity_gradient.cc
  ../Models/Elasticity.cc)
deal_ii_setup_target(elasticity_gradient)
add_executable(linear_solver test_linear_solver.cc)
deal_ii_setup_target(linear_solver)
add_executable(matrix_free_solver test_matrix_free_solver.cc)
deal_ii_setup_target(matrix_free_solver)
add_executable(solver_selection
  test_solver_selection.cc
  ../Models/Elasticity.cc
  ../Models/Heat.cc)
deal_ii_setup_target(solver_selection)

enable_testing()
add_test(NAME backend_serial COMMAND backend_smoke serial)
add_test(NAME elasticity_affine_patch COMMAND elasticity_patch)
add_test(NAME elasticity_cantilever COMMAND elasticity_cantilever)
add_test(NAME elasticity_gmsh_optimization_serial
  COMMAND elasticity_gmsh_optimization serial)
add_test(NAME elasticity_gmsh_solid_reanalysis
  COMMAND elasticity_gmsh_solid_reanalysis)
set_tests_properties(elasticity_gmsh_solid_reanalysis PROPERTIES RUN_SERIAL TRUE
  ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
set_tests_properties(elasticity_gmsh_optimization_serial PROPERTIES
  RUN_SERIAL TRUE
  ENVIRONMENT "OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
if(Kokkos_ENABLE_CUDA)
  set_tests_properties(elasticity_gmsh_optimization_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
else()
  set_tests_properties(elasticity_gmsh_optimization_serial PROPERTIES
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
endif()
if(Kokkos_ENABLE_CUDA)
  add_test(NAME elasticity_gmsh_optimization_cuda
    COMMAND elasticity_gmsh_optimization cuda)
  set_tests_properties(elasticity_gmsh_optimization_cuda PROPERTIES
    RUN_SERIAL TRUE
    ENVIRONMENT "CUDA_VISIBLE_DEVICES=0;OMP_NUM_THREADS=1;DEAL_II_NUM_THREADS=1;KOKKOS_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
    ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
endif()
add_test(NAME elasticity_solid_reanalysis COMMAND elasticity_solid_reanalysis)
add_test(NAME elasticity_mbb_serial COMMAND elasticity_mbb serial)
add_test(NAME elasticity_3d_serial COMMAND elasticity_3d serial)
add_test(NAME simp_material_serial COMMAND simp_material serial)
add_test(NAME density_projection_serial COMMAND density_projection serial)
add_test(NAME density_regularization_serial COMMAND density_regularization serial)
add_test(NAME density_filter_serial COMMAND density_filter serial)
add_test(NAME density_filter_3d_serial COMMAND density_filter_3d serial)
add_test(NAME optimality_criteria_serial COMMAND optimality_criteria serial)
add_test(NAME mma_serial COMMAND mma serial)
add_test(NAME restart_checkpoint_serial COMMAND restart_checkpoint)
add_test(NAME mma_constraints_serial COMMAND mma_constraints serial)
add_test(NAME eso_serial COMMAND eso serial)
add_test(NAME beso_serial COMMAND beso serial)
add_test(NAME beso_connected_serial COMMAND beso_connected serial)
add_test(NAME elasticity_optimization_serial COMMAND elasticity_optimization serial)
add_test(NAME elasticity_gradient_serial COMMAND elasticity_gradient serial)
add_test(NAME linear_solver_parity COMMAND linear_solver)
add_test(NAME matrix_free_solver COMMAND matrix_free_solver)
add_test(NAME solver_selection COMMAND solver_selection)
set_tests_properties(backend_serial elasticity_affine_patch elasticity_cantilever
  elasticity_solid_reanalysis
  elasticity_mbb_serial
  elasticity_3d_serial
  simp_material_serial density_projection_serial density_regularization_serial
  density_filter_serial optimality_criteria_serial
  mma_serial
  mma_constraints_serial
  eso_serial beso_serial
  beso_connected_serial
  density_filter_3d_serial
  elasticity_optimization_serial
  elasticity_gradient_serial
  linear_solver_parity
  matrix_free_solver
  solver_selection
  PROPERTIES ENVIRONMENT_MODIFICATION
  "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
if(Kokkos_ENABLE_CUDA)
  find_package(CUDAToolkit REQUIRED)
  add_test(NAME backend_cuda COMMAND backend_smoke cuda)
  add_test(NAME elasticity_mbb_cuda COMMAND elasticity_mbb cuda)
  add_test(NAME elasticity_3d_cuda COMMAND elasticity_3d cuda)
  add_test(NAME simp_material_cuda COMMAND simp_material cuda)
  add_test(NAME density_projection_cuda COMMAND density_projection cuda)
  add_test(NAME density_regularization_cuda COMMAND density_regularization cuda)
  add_test(NAME density_filter_cuda COMMAND density_filter cuda)
  add_test(NAME density_filter_3d_cuda COMMAND density_filter_3d cuda)
  add_test(NAME optimality_criteria_cuda COMMAND optimality_criteria cuda)
  add_test(NAME mma_cuda COMMAND mma cuda)
  add_test(NAME mma_constraints_cuda COMMAND mma_constraints cuda)
  add_test(NAME eso_cuda COMMAND eso cuda)
  add_test(NAME beso_cuda COMMAND beso cuda)
  add_test(NAME beso_connected_cuda COMMAND beso_connected cuda)
  add_test(NAME elasticity_optimization_cuda COMMAND elasticity_optimization cuda)
  add_test(NAME elasticity_gradient_cuda COMMAND elasticity_gradient cuda)
  set_tests_properties(backend_cuda PROPERTIES ENVIRONMENT "CUDA_VISIBLE_DEVICES=0")
  set_tests_properties(backend_serial backend_cuda elasticity_affine_patch
    elasticity_cantilever elasticity_solid_reanalysis elasticity_mbb_serial elasticity_mbb_cuda
    elasticity_3d_serial elasticity_3d_cuda simp_material_serial simp_material_cuda density_projection_serial density_projection_cuda density_filter_serial
    density_regularization_serial density_regularization_cuda
    density_filter_cuda density_filter_3d_serial density_filter_3d_cuda
    optimality_criteria_serial optimality_criteria_cuda
    mma_serial mma_cuda
    mma_constraints_serial mma_constraints_cuda
    eso_serial eso_cuda beso_serial beso_cuda
    beso_connected_serial beso_connected_cuda
    elasticity_optimization_serial elasticity_optimization_cuda
    elasticity_gradient_serial elasticity_gradient_cuda
    linear_solver_parity
    matrix_free_solver
    solver_selection
    PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
endif()
add_executable(heat_manufactured
  test_heat_manufactured.cc
  ../Models/Heat.cc)
deal_ii_setup_target(heat_manufactured)
target_compile_definitions(heat_manufactured PRIVATE
  TO_D2_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME heat_manufactured COMMAND heat_manufactured)
set_tests_properties(heat_manufactured PROPERTIES ENVIRONMENT_MODIFICATION
  "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
add_executable(heat_solid_reanalysis_2d
  test_heat_solid_reanalysis_2d.cc
  ../Models/Heat.cc)
deal_ii_setup_target(heat_solid_reanalysis_2d)
add_test(NAME heat_solid_reanalysis_2d COMMAND heat_solid_reanalysis_2d)
set_tests_properties(heat_solid_reanalysis_2d PROPERTIES ENVIRONMENT_MODIFICATION
  "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
add_executable(heat_3d
  test_heat_3d.cc
  ../Models/Heat3D.cc)
deal_ii_setup_target(heat_3d)
add_executable(heat_optimization
  test_heat_optimization.cc
  ../Models/Heat.cc)
deal_ii_setup_target(heat_optimization)
add_test(NAME heat_3d_serial COMMAND heat_3d serial)
add_test(NAME heat_optimization_serial COMMAND heat_optimization serial)
set_tests_properties(heat_manufactured PROPERTIES ENVIRONMENT_MODIFICATION
  "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
set_tests_properties(heat_3d_serial PROPERTIES ENVIRONMENT_MODIFICATION
  "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
set_tests_properties(heat_optimization_serial PROPERTIES ENVIRONMENT_MODIFICATION
  "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
if(Kokkos_ENABLE_CUDA)
  set_tests_properties(heat_solid_reanalysis_2d PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  set_tests_properties(heat_manufactured PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME heat_3d_cuda COMMAND heat_3d cuda)
  set_tests_properties(heat_3d_serial heat_3d_cuda PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
  add_test(NAME heat_optimization_cuda COMMAND heat_optimization cuda)
  set_tests_properties(heat_optimization_serial heat_optimization_cuda
    PROPERTIES ENVIRONMENT_MODIFICATION
    "LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:CUDA::cudart>;LD_LIBRARY_PATH=path_list_prepend:$<TARGET_FILE_DIR:dealii::dealii_release>")
endif()
