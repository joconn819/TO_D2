#include "../Models/Elasticity.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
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

  constexpr unsigned int solid_nx = 4;
  constexpr unsigned int solid_ny = 2;
  constexpr unsigned int solid_nz = 2;
  std::vector<unsigned char> full_solid_mask(
    solid_nx * solid_ny * solid_nz, 1);
  const auto solid_direct = topd2::solve_elasticity_solid_mask_3d(
    solid_nx, solid_ny, solid_nz, full_solid_mask, 1.0, 0.3, -1.0);
  const auto solid_iterative = topd2::solve_elasticity_solid_mask_3d(
    solid_nx, solid_ny, solid_nz, full_solid_mask, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::cg_jacobi);
  if (solid_direct.dofs != direct.dofs ||
      solid_direct.retained_cells != full_solid_mask.size() ||
      std::abs(solid_direct.compliance - direct.compliance) >
        1e-10 * std::max(1.0, direct.compliance) ||
      std::abs(solid_direct.compliance - solid_iterative.compliance) >
        1e-8 * std::max(1.0, solid_direct.compliance) ||
      std::abs(solid_direct.applied_vertical_force + 0.04) > 1e-14 ||
      std::abs(solid_iterative.applied_vertical_force + 0.04) > 1e-14 ||
      solid_direct.maximum_displacement <= 0.0 ||
      solid_direct.relative_free_residual > 1e-8 ||
      solid_direct.relative_vertical_force_imbalance > 1e-6 ||
      std::abs(solid_direct.vertical_support_reaction +
               solid_direct.applied_vertical_force) > 1e-6)
    {
      std::cerr << "3D solid reanalysis direct/iterative checks failed: "
                << solid_direct.compliance << " vs " << direct.compliance
                << ", residual=" << solid_direct.relative_free_residual
                << ", force imbalance="
                << solid_direct.relative_vertical_force_imbalance << '\n';
      return EXIT_FAILURE;
    }

  std::vector<unsigned char> perforated_mask = full_solid_mask;
  perforated_mask[1] = 0; // One interior void, still face-connected.
  const auto perforated_solid = topd2::solve_elasticity_solid_mask_3d(
    solid_nx, solid_ny, solid_nz, perforated_mask, 1.0, 0.3, -1.0);
  if (perforated_solid.retained_cells != full_solid_mask.size() - 1 ||
      perforated_solid.compliance <= 0.0 ||
      perforated_solid.relative_free_residual > 1e-8 ||
      perforated_solid.relative_vertical_force_imbalance > 1e-6)
    {
      std::cerr << "3D perforated solid reanalysis failed\n";
      return EXIT_FAILURE;
    }

  const auto rejects_mask = [&](const std::vector<unsigned char> &mask) {
    try
      {
        (void)topd2::solve_elasticity_solid_mask_3d(
          solid_nx, solid_ny, solid_nz, mask, 1.0, 0.3, -1.0);
      }
    catch (const std::invalid_argument &)
      {
        return true;
      }
    return false;
  };
  std::vector<unsigned char> empty_solid_mask(full_solid_mask.size(), 0);
  std::vector<unsigned char> invalid_solid_mask = full_solid_mask;
  invalid_solid_mask[0] = 2;
  std::vector<unsigned char> disconnected_solid_mask(full_solid_mask.size(), 0);
  disconnected_solid_mask[0] = 1;
  disconnected_solid_mask[13] = 1; // Point contact only.
  std::vector<unsigned char> support_missing_mask(full_solid_mask.size(), 0);
  support_missing_mask[solid_nx * solid_ny + solid_nx + solid_nx - 1] = 1;
  std::vector<unsigned char> load_missing_mask(full_solid_mask.size(), 0);
  for (unsigned int z = 0; z < solid_nz; ++z)
    for (unsigned int y = 0; y < solid_ny; ++y)
      load_missing_mask[(z * solid_ny + y) * solid_nx] = 1;
  if (!rejects_mask(empty_solid_mask) || !rejects_mask(invalid_solid_mask) ||
      !rejects_mask(disconnected_solid_mask) ||
      !rejects_mask(support_missing_mask) ||
      !rejects_mask(load_missing_mask))
    {
      std::cerr << "3D solid reanalysis accepted an invalid mask\n";
      return EXIT_FAILURE;
    }

  const auto optimized = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, -1.0, 0.4, 3, 0.8, 0.15,
    backend == "cuda");
  const std::vector<topd2::ElasticityLoadCase3D> weighted_loads{
    {"upper", 0.5, -1.0, {0.75, 0.5, 0.25, 0.5}},
    {"lower", 0.5, -1.0, {0.25, 0.5, 0.25, 0.5}},
  };
  std::vector<double> derivative_design(4 * 4 * 3, 0.58);
  std::vector<double> direction(derivative_design.size());
  double direction_norm = 0.0;
  for (std::size_t i = 0; i < direction.size(); ++i)
    {
      direction[i] = std::sin(0.71 * static_cast<double>(i + 1));
      direction_norm += direction[i] * direction[i];
    }
  direction_norm = std::sqrt(direction_norm);
  for (double &value : direction)
    value /= direction_norm;
  const auto multi_load_base =
    topd2::evaluate_elasticity_cantilever_compliance_multi_3d(
      4, 4, 3, 1.0, 0.3, weighted_loads, derivative_design, 0.6,
      backend == "cuda");
  constexpr double derivative_step = 1e-6;
  auto derivative_plus_design = derivative_design;
  auto derivative_minus_design = derivative_design;
  double predicted_directional_derivative = 0.0;
  for (std::size_t i = 0; i < direction.size(); ++i)
    {
      derivative_plus_design[i] += derivative_step * direction[i];
      derivative_minus_design[i] -= derivative_step * direction[i];
      predicted_directional_derivative +=
        multi_load_base.design_sensitivities[i] * direction[i];
    }
  const auto multi_load_plus =
    topd2::evaluate_elasticity_cantilever_compliance_multi_3d(
      4, 4, 3, 1.0, 0.3, weighted_loads, derivative_plus_design, 0.6,
      backend == "cuda");
  const auto multi_load_minus =
    topd2::evaluate_elasticity_cantilever_compliance_multi_3d(
      4, 4, 3, 1.0, 0.3, weighted_loads, derivative_minus_design, 0.6,
      backend == "cuda");
  const double finite_difference_directional_derivative =
    (multi_load_plus.compliance - multi_load_minus.compliance) /
    (2.0 * derivative_step);
  const double multi_load_gradient_error = std::abs(
    finite_difference_directional_derivative - predicted_directional_derivative) /
    std::max(1.0, std::abs(finite_difference_directional_derivative));
  std::vector<double> q2_design(2 * 2 * 2, 0.58);
  std::vector<double> q2_direction(q2_design.size());
  double q2_direction_norm = 0.0;
  for (std::size_t i = 0; i < q2_direction.size(); ++i)
    {
      q2_direction[i] = std::sin(0.53 * static_cast<double>(i + 2));
      q2_direction_norm += q2_direction[i] * q2_direction[i];
    }
  q2_direction_norm = std::sqrt(q2_direction_norm);
  for (double &value : q2_direction)
    value /= q2_direction_norm;
  const auto q2_multi_load_base =
    topd2::evaluate_elasticity_cantilever_compliance_multi_3d(
      2, 2, 2, 1.0, 0.3, weighted_loads, q2_design, 0.0,
      backend == "cuda", 2);
  auto q2_design_plus = q2_design;
  auto q2_design_minus = q2_design;
  double q2_predicted_derivative = 0.0;
  for (std::size_t i = 0; i < q2_design.size(); ++i)
    {
      q2_design_plus[i] += derivative_step * q2_direction[i];
      q2_design_minus[i] -= derivative_step * q2_direction[i];
      q2_predicted_derivative +=
        q2_multi_load_base.design_sensitivities[i] * q2_direction[i];
    }
  const auto q2_multi_load_plus =
    topd2::evaluate_elasticity_cantilever_compliance_multi_3d(
      2, 2, 2, 1.0, 0.3, weighted_loads, q2_design_plus, 0.0,
      backend == "cuda", 2);
  const auto q2_multi_load_minus =
    topd2::evaluate_elasticity_cantilever_compliance_multi_3d(
      2, 2, 2, 1.0, 0.3, weighted_loads, q2_design_minus, 0.0,
      backend == "cuda", 2);
  const double q2_fd_derivative =
    (q2_multi_load_plus.compliance - q2_multi_load_minus.compliance) /
    (2.0 * derivative_step);
  const double q2_gradient_error = std::abs(
    q2_fd_derivative - q2_predicted_derivative) /
    std::max(1.0, std::abs(q2_fd_derivative));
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
  const auto zero_load_stopped = topd2::optimize_elasticity_cantilever_3d(
    4, 2, 2, 1.0, 0.3, 0.0, 0.4, 8, 0.8, 0.15,
    backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 1e-12);
  const auto run_floor_case = [&](const double stiffness_ratio) {
    return topd2::optimize_elasticity_cantilever_3d(
      4, 2, 2, 1.0, 0.3, -1.0, 0.4, 1, 0.8, 0.15,
      backend == "cuda", topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.0,
      stiffness_ratio, 0.05);
  };
  const auto default_stiffness_floor = run_floor_case(1e-3);
  const auto elevated_stiffness_floor = run_floor_case(0.02);
  const bool density_floor_respected = std::all_of(
    elevated_stiffness_floor.final_density.begin(),
    elevated_stiffness_floor.final_density.end(),
    [](const double density) { return density >= 0.05 - 1e-12; });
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
      zero_load_stopped.iterations != 1 ||
      zero_load_stopped.stop_reason != "change_tolerance" ||
      zero_load_stopped.history.size() != 2 ||
      zero_load_stopped.initial_compliance != 0.0 ||
      zero_load_stopped.final_compliance != 0.0 ||
      !density_floor_respected ||
      std::abs(default_stiffness_floor.initial_compliance -
               elevated_stiffness_floor.initial_compliance) < 1e-8 ||
      std::abs(zero_load_stopped.final_volume_fraction - 0.4) > 1e-7 ||
      !std::all_of(zero_load_stopped.final_density.begin(),
                   zero_load_stopped.final_density.end(),
                   [](const double density) {
                     return std::abs(density - 0.4) <= 1e-12;
                   }) ||
      std::abs(projected_result.history[0].projection_beta - 1.0) > 1e-12 ||
      std::abs(projected_result.history[1].projection_beta - 3.0) > 1e-12 ||
      std::abs(projected_result.history[2].projection_beta - 5.0) > 1e-12 ||
      std::abs(projected_result.final_volume_fraction - 0.4) > 1e-7 ||
      robust_reported_volume >= 0.4 - 1e-5 ||
      std::abs(regularized_result.final_compliance -
               projected_result.final_compliance) < 1e-8 ||
      std::abs(regularized_result.final_volume_fraction - 0.4) > 1e-7 ||
      multi_load_base.design_sensitivities.size() != derivative_design.size() ||
      multi_load_gradient_error > 3e-5 || q2_gradient_error > 3e-5)
    {
      std::cerr << "3D elasticity optimization failed on " << backend
                << ": history=" << projected_result.history.size()
                << " volume=" << projected_result.final_volume_fraction
                << " multi-load gradient error=" << multi_load_gradient_error
                << " Q2 gradient error=" << q2_gradient_error;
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
  std::cout << "3D elasticity state and optimization passed on " << backend
            << "; Q2 directional-gradient relative error="
            << q2_gradient_error << '\n';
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
