#include "../Models/Elasticity.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

int run_case(const std::string &backend)
{
  const topd2::ElasticityLoadPatch3D full_face_patch{
    0.5, 0.5, 1.0, 1.0};
  const auto direct = topd2::solve_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0);
  const auto iterative = topd2::solve_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::cg_jacobi);
  const auto matrix_free = topd2::solve_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::cg_jacobi, {},
    topd2::LinearOperatorRepresentation::matrix_free);
  const auto full_face_direct = topd2::solve_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled, full_face_patch);
  if (direct.dofs == 0 || !(direct.compliance > 0.0) ||
      std::abs(direct.compliance - iterative.compliance) >
        1e-8 * std::max(1.0, direct.compliance) ||
      std::abs(direct.compliance - matrix_free.compliance) >
        1e-8 * std::max(1.0, direct.compliance) ||
      std::abs(direct.compliance - full_face_direct.compliance) <
        1e-8 * std::max(1.0, direct.compliance))
    {
      std::cerr << "3D elasticity direct/CG parity or localized-load check failed\n";
      return EXIT_FAILURE;
    }

  const auto optimized = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 3, 0.8, 0.15,
    backend == "cuda");
  const auto matrix_free_optimized = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 3, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::cg_jacobi, {},
    topd2::LinearOperatorRepresentation::matrix_free);
  const auto sensitivity_optimized = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 3, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, true);
  const auto alternate_simp = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 1, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 2.0);
  const auto continued_simp = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 2, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 1.0, 2.0, 2);
  const auto ramp_result = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 2, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::ramp, 0.4, 2.4, 2);
  topd2::SmoothProjectionOptions projection;
  projection.enabled = true;
  projection.threshold = 0.5;
  projection.beta = 1.0;
  projection.beta_final = 5.0;
  projection.continuation_iterations = 2;
  projection.robust = true;
  projection.threshold_offset = 0.1;
  const auto projected_result = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 8, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection);
  topd2::DensityRegularizationOptions regularization;
  regularization.type = topd2::DensityRegularizationType::double_well;
  regularization.weight = 0.08;
  regularization.length_scale = 0.25;
  const auto regularized_result = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 2, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection,
    regularization);
  const double robust_reported_volume = std::accumulate(
    projected_result.final_density.begin(), projected_result.final_density.end(),
    0.0) / projected_result.final_density.size();
  if (optimized.final_density.size() != 16 || optimized.history.size() != 4 ||
      !std::isfinite(optimized.optimization_loop_seconds) ||
      !(optimized.optimization_loop_seconds > 0.0) ||
      std::abs(optimized.final_volume_fraction - 0.4) > 1e-7 ||
      !(optimized.final_compliance < optimized.initial_compliance) ||
      matrix_free_optimized.final_density.size() != 16 ||
      sensitivity_optimized.final_density.size() != 16 ||
      !(sensitivity_optimized.final_compliance <
        sensitivity_optimized.initial_compliance) ||
      std::abs(sensitivity_optimized.final_volume_fraction - 0.4) > 1e-7 ||
      std::abs(matrix_free_optimized.final_volume_fraction - 0.4) > 1e-7 ||
      std::abs(matrix_free_optimized.final_compliance - optimized.final_compliance) >
        1e-8 * std::max(1.0, optimized.final_compliance) ||
      std::abs(alternate_simp.initial_compliance - optimized.initial_compliance) <
        1e-8 * std::max(1.0, optimized.initial_compliance) ||
      continued_simp.history.size() != 3 ||
      std::abs(continued_simp.history[0].material_parameter - 1.0) > 1e-12 ||
      std::abs(continued_simp.history[1].material_parameter - 1.5) > 1e-12 ||
      std::abs(continued_simp.history[2].material_parameter - 2.0) > 1e-12 ||
      ramp_result.history.size() != 3 ||
      ramp_result.history.front().material_interpolation != "RAMP" ||
      std::abs(ramp_result.history[0].material_parameter - 0.4) > 1e-12 ||
      std::abs(ramp_result.history[1].material_parameter - 1.4) > 1e-12 ||
      std::abs(ramp_result.history[2].material_parameter - 2.4) > 1e-12 ||
      projected_result.history.size() != 9 ||
      std::abs(projected_result.history[0].projection_beta - 1.0) > 1e-12 ||
      std::abs(projected_result.history[1].projection_beta - 3.0) > 1e-12 ||
      std::abs(projected_result.history[2].projection_beta - 5.0) > 1e-12 ||
      std::abs(projected_result.final_volume_fraction - 0.4) > 1e-7 ||
      robust_reported_volume >= 0.4 - 1e-5 ||
      std::abs(regularized_result.final_compliance -
               projected_result.final_compliance) < 1e-8 ||
      std::abs(regularized_result.final_volume_fraction - 0.4) > 1e-7)
    {
      std::cerr << "3D elasticity optimization failed on " << backend
                << ": history=" << projected_result.history.size()
                << " volume=" << projected_result.final_volume_fraction;
      for (const auto &record : projected_result.history)
        std::cerr << " [beta=" << record.projection_beta
                  << ", volume=" << record.volume_fraction << ']';
      std::cerr << '\n';
      return EXIT_FAILURE;
    }

  const auto output_path = std::filesystem::temp_directory_path() /
    ("topd2_elasticity_3d_" + backend + ".vtu");
  topd2::write_elasticity_density_vtu_3d(
    4, 2, 2, optimized.final_density, output_path.string());
  std::ifstream stream(output_path);
  const std::string output((std::istreambuf_iterator<char>(stream)),
                           std::istreambuf_iterator<char>());
  std::filesystem::remove(output_path);
  if (output.find("<VTKFile") == std::string::npos ||
      output.find("NumberOfCells=\"16\"") == std::string::npos ||
      output.find("Name=\"density\"") == std::string::npos)
    {
      std::cerr << "3D elasticity VTU output failed on " << backend << '\n';
      return EXIT_FAILURE;
    }
  std::cout << "3D elasticity state and optimization passed on " << backend << '\n';
  return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: elasticity_3d serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = run_case("serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = run_case("cuda");
#endif
    else
      std::cerr << "requested elasticity backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
