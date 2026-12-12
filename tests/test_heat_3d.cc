#include "../Models/Heat.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/base/point.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace
{
  template <typename Evaluate>
  double directional_gradient_error(Evaluate &&evaluate,
                                    const std::vector<double> &density,
                                    const std::vector<double> &direction,
                                    const double epsilon)
  {
    const auto base = evaluate(density);
    double predicted = 0.0;
    auto plus = density;
    auto minus = density;
    for (std::size_t i = 0; i < density.size(); ++i)
      {
        predicted += base.second[i] * direction[i];
        plus[i] += epsilon * direction[i];
        minus[i] -= epsilon * direction[i];
      }
    const double finite_difference =
      (evaluate(plus).first - evaluate(minus).first) / (2.0 * epsilon);
    return std::abs(finite_difference - predicted) /
      std::max({1e-12, std::abs(finite_difference), std::abs(predicted)});
  }
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int exit_code = EXIT_SUCCESS;
  {
  const bool use_cuda = argc == 2 && std::string(argv[1]) == "cuda";
  if (argc != 2 || (!use_cuda && std::string(argv[1]) != "serial"))
    {
      std::cerr << "usage: heat_3d serial|cuda\n";
      exit_code = EXIT_FAILURE;
    }
  if (exit_code != EXIT_SUCCESS)
    {
      Kokkos::finalize();
      return exit_code;
    }
  topd2::HeatProblem3D problem;
  problem.subdivisions_x = 4;
  problem.subdivisions_y = 3;
  problem.subdivisions_z = 2;
  problem.source = [](const dealii::Point<3> &) { return 1.0; };
  problem.boundaries = {
    {0, topd2::HeatBoundaryType::dirichlet,
     [](const dealii::Point<3> &) { return 0.0; }},
    {1, topd2::HeatBoundaryType::insulated, {}},
    {2, topd2::HeatBoundaryType::insulated, {}},
    {3, topd2::HeatBoundaryType::insulated, {}},
    {4, topd2::HeatBoundaryType::insulated, {}},
    {5, topd2::HeatBoundaryType::insulated, {}}};
  problem.mean_temperature_region = {
    "interior-hotspot", 0.25, 0.75, 0.0, 1.0, 0.0, 1.0};
  const auto direct = topd2::solve_heat_3d(problem);
  std::vector<unsigned char> full_solid(24, 1);
  const auto solid_direct = topd2::solve_heat_solid_mask_3d(
    4, 3, 2, full_solid, 1.0, 1.0,
    topd2::LinearSolverType::sparse_direct);
  const auto solid_iterative = topd2::solve_heat_solid_mask_3d(
    4, 3, 2, full_solid, 1.0, 1.0,
    topd2::LinearSolverType::cg_jacobi);
  std::vector<unsigned char> perforated_solid = full_solid;
  perforated_solid[(1 * 3 + 1) * 4 + 2] = 0;
  const auto solid_perforated = topd2::solve_heat_solid_mask_3d(
    4, 3, 2, perforated_solid, 1.0, 1.0,
    topd2::LinearSolverType::cg_jacobi);
  auto disconnected_solid = std::vector<unsigned char>(24, 0);
  for (unsigned int z = 0; z < 2; ++z)
    for (unsigned int y = 0; y < 3; ++y)
      disconnected_solid[(z * 3 + y) * 4] = 1;
  disconnected_solid[(1 * 3 + 2) * 4 + 3] = 1;
  bool rejects_disconnected_solid = false;
  try
    {
      (void)topd2::solve_heat_solid_mask_3d(
        4, 3, 2, disconnected_solid, 1.0, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_disconnected_solid = true;
    }
  auto incomplete_sink_solid = full_solid;
  incomplete_sink_solid[0] = 0;
  bool rejects_incomplete_sink = false;
  try
    {
      (void)topd2::solve_heat_solid_mask_3d(
        4, 3, 2, incomplete_sink_solid, 1.0, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_incomplete_sink = true;
    }
  bool rejects_empty_solid = false;
  try
    {
      (void)topd2::solve_heat_solid_mask_3d(
        4, 3, 2, std::vector<unsigned char>(24, 0), 1.0, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_empty_solid = true;
    }
  auto nonbinary_solid = full_solid;
  nonbinary_solid[0] = 2;
  bool rejects_nonbinary_solid = false;
  try
    {
      (void)topd2::solve_heat_solid_mask_3d(
        4, 3, 2, nonbinary_solid, 1.0, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_nonbinary_solid = true;
    }
  problem.linear_solver = topd2::LinearSolverType::cg_jacobi;
  const auto iterative = topd2::solve_heat_3d(problem);
  problem.operator_representation =
    topd2::LinearOperatorRepresentation::matrix_free;
  const auto matrix_free = topd2::solve_heat_3d(problem);
  problem.linear_solver = topd2::LinearSolverType::sparse_direct;
  bool rejects_matrix_free_direct = false;
  try
    {
      (void)topd2::solve_heat_3d(problem);
    }
  catch (const std::invalid_argument &)
    {
      rejects_matrix_free_direct = true;
    }
  problem.linear_solver = topd2::LinearSolverType::cg_jacobi;
  problem.boundaries[0].value = [](const dealii::Point<3> &) { return 1.0; };
  bool rejects_inhomogeneous_dirichlet = false;
  try
    {
      (void)topd2::solve_heat_3d(problem);
    }
  catch (const std::invalid_argument &)
    {
      rejects_inhomogeneous_dirichlet = true;
    }
  const double objective_error = std::abs(direct.compliance - iterative.compliance);
  const double matrix_free_objective_error =
    std::abs(direct.compliance - matrix_free.compliance);
  const double response_error =
    std::abs(direct.mean_temperature - iterative.mean_temperature);
  const double matrix_free_response_error =
    std::abs(direct.mean_temperature - matrix_free.mean_temperature);
  bool sensitivities_match = direct.cell_gradient_energy.size() == 24 &&
    iterative.cell_gradient_energy.size() == 24 &&
    matrix_free.cell_gradient_energy.size() == 24;
  bool response_sensitivities_match =
    direct.cell_conductivity_sensitivities.size() == 24 &&
    iterative.cell_conductivity_sensitivities.size() == 24 &&
    matrix_free.cell_conductivity_sensitivities.size() == 24;
  for (std::size_t i = 0; sensitivities_match && i < 24; ++i)
    sensitivities_match = std::isfinite(direct.cell_gradient_energy[i]) &&
      direct.cell_gradient_energy[i] >= 0.0 &&
      std::abs(direct.cell_gradient_energy[i] - iterative.cell_gradient_energy[i]) <
        1e-9 * std::max(1.0, direct.cell_gradient_energy[i]);
  for (std::size_t i = 0; sensitivities_match && i < 24; ++i)
    sensitivities_match = std::isfinite(matrix_free.cell_gradient_energy[i]) &&
      std::abs(direct.cell_gradient_energy[i] - matrix_free.cell_gradient_energy[i]) <
        1e-9 * std::max(1.0, direct.cell_gradient_energy[i]);
  for (std::size_t i = 0; response_sensitivities_match && i < 24; ++i)
    response_sensitivities_match =
      std::isfinite(direct.cell_conductivity_sensitivities[i]) &&
      std::abs(direct.cell_conductivity_sensitivities[i] -
               iterative.cell_conductivity_sensitivities[i]) <
        1e-9 * std::max(1.0,
                        std::abs(direct.cell_conductivity_sensitivities[i])) &&
      std::abs(direct.cell_conductivity_sensitivities[i] -
               matrix_free.cell_conductivity_sensitivities[i]) <
        1e-9 * std::max(1.0,
                        std::abs(direct.cell_conductivity_sensitivities[i]));
  if (direct.dofs == 0 || !(direct.compliance > 0.0) ||
      solid_direct.dofs != direct.dofs ||
      std::abs(solid_direct.thermal_compliance - direct.compliance) > 1e-9 ||
      std::abs(solid_iterative.thermal_compliance - direct.compliance) > 1e-9 ||
      std::abs(solid_direct.thermal_compliance -
               solid_iterative.thermal_compliance) > 1e-9 ||
      std::abs(solid_direct.generated_heat - 1.0) > 1e-12 ||
      std::abs(solid_direct.sink_heat_rate - 1.0) > 1e-9 ||
      solid_direct.relative_free_residual > 1e-9 ||
      solid_direct.relative_heat_imbalance > 1e-9 ||
      solid_perforated.retained_cells != 23 ||
      solid_perforated.relative_heat_imbalance > 1e-9 ||
      !rejects_disconnected_solid || !rejects_incomplete_sink ||
      !rejects_empty_solid || !rejects_nonbinary_solid ||
      objective_error > 1e-9 * std::max(1.0, direct.compliance) ||
      matrix_free_objective_error > 1e-9 * std::max(1.0, direct.compliance) ||
      !(direct.mean_temperature > 0.0) || response_error > 1e-9 ||
      matrix_free_response_error > 1e-9 || !response_sensitivities_match ||
      !sensitivities_match || !rejects_matrix_free_direct ||
      !rejects_inhomogeneous_dirichlet)
    {
      std::cerr << "3D heat solve mismatch: direct=" << direct.compliance
                << ", solid=" << solid_direct.thermal_compliance
                << ", solid iterative=" << solid_iterative.thermal_compliance
                << ", iterative=" << iterative.compliance
                << ", matrix-free=" << matrix_free.compliance
                << ", mean temperature=" << direct.mean_temperature << "/"
                << iterative.mean_temperature << "/"
                << matrix_free.mean_temperature
                << ", sensitivities match=" << sensitivities_match
                << ", response sensitivities match="
                << response_sensitivities_match
                << ", rejects unsupported combinations="
                << (rejects_matrix_free_direct && rejects_inhomogeneous_dirichlet)
                << '\n';
      exit_code = EXIT_FAILURE;
    }
  const auto optimized = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, use_cuda);
  std::vector<double> initial_heat_design_3d(4 * 3 * 2);
  for (std::size_t i = 0; i < initial_heat_design_3d.size(); ++i)
    initial_heat_design_3d[i] = 0.3 + 0.003 * static_cast<double>(i);
  const auto warm_started_3d = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 0, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.0,
    1e-3, 1e-3, {}, {}, {}, topd2::HeatLoadCaseAggregation::weighted_sum,
    {}, 1, false, {}, initial_heat_design_3d);
  if (warm_started_3d.final_design.size() != initial_heat_design_3d.size() ||
      !std::equal(warm_started_3d.final_design.begin(),
                  warm_started_3d.final_design.end(),
                  initial_heat_design_3d.begin(),
                  [](double actual, double expected) {
                    return std::abs(actual - expected) < 1e-14;
                  }))
    {
      std::cerr << "3D heat design warm-start round trip failed on "
                << (use_cuda ? "CUDA" : "Serial") << '\n';
      exit_code = EXIT_FAILURE;
    }
  const auto early_stopped = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.9);
  const auto raised_floor = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 2, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.0, 0.2);
  const auto explicit_default_floor = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {},
    0.0, 1e-3, 1e-3);
  const auto raised_conductivity_ratio = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 1, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {},
    0.0, 1e-3, 0.05);
  const auto matrix_free_optimized = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::cg_jacobi, {},
    topd2::LinearOperatorRepresentation::matrix_free);
  const auto sensitivity_optimized = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15,
    use_cuda, topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, true);
  const auto continued_simp = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 2, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 1.0, 2.0, 2);
  const auto ramp_result = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 2, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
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
  const auto projected_result = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 8, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection);
  topd2::DensityRegularizationOptions regularization;
  regularization.type = topd2::DensityRegularizationType::phase_field;
  regularization.weight = 0.08;
  regularization.length_scale = 0.25;
  const auto regularized_result = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 8, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection,
    regularization);
  const double robust_reported_volume = std::accumulate(
    projected_result.final_density.begin(), projected_result.final_density.end(),
    0.0) / projected_result.final_density.size();
  if (optimized.final_density.size() != 24 || optimized.history.size() != 4 ||
      optimized.stop_reason != "iteration_limit" ||
      early_stopped.iterations != 1 || early_stopped.history.size() != 2 ||
      early_stopped.stop_reason != "change_tolerance" ||
      !std::equal(optimized.final_density.begin(), optimized.final_density.end(),
                  explicit_default_floor.final_density.begin(),
                  [](const double lhs, const double rhs) {
                    return std::abs(lhs - rhs) <= 1e-12;
                  }) ||
      *std::min_element(optimized.final_density.begin(),
                        optimized.final_density.end()) < 1e-3 - 1e-12 ||
      *std::min_element(raised_floor.final_density.begin(),
                        raised_floor.final_density.end()) < 0.2 - 1e-12 ||
      std::abs(optimized.initial_objective -
               explicit_default_floor.initial_objective) > 1e-12 ||
      std::abs(optimized.initial_objective -
               raised_conductivity_ratio.initial_objective) <=
        1e-8 * std::max(1.0, std::abs(optimized.initial_objective)) ||
      !std::isfinite(optimized.optimization_loop_seconds) ||
      !(optimized.optimization_loop_seconds > 0.0) ||
      std::abs(optimized.final_volume_fraction - 0.4) > 1e-8 ||
      !(optimized.final_objective < optimized.initial_objective) ||
      matrix_free_optimized.final_density.size() != 24 ||
      sensitivity_optimized.final_density.size() != 24 ||
      !(sensitivity_optimized.final_objective <
        sensitivity_optimized.initial_objective) ||
      std::abs(sensitivity_optimized.final_volume_fraction - 0.4) > 1e-8 ||
      std::abs(matrix_free_optimized.final_volume_fraction - 0.4) > 1e-8 ||
      std::abs(matrix_free_optimized.final_objective - optimized.final_objective) >
        1e-8 * std::max(1.0, optimized.final_objective) ||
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
      std::abs(projected_result.final_volume_fraction - 0.4) > 1e-8 ||
      robust_reported_volume >= 0.4 - 1e-5 ||
      std::abs(regularized_result.final_objective -
               projected_result.final_objective) < 1e-8 ||
      std::abs(regularized_result.final_volume_fraction - 0.4) > 1e-8)
    {
      std::cerr << "3D heat optimization check failed on "
                << (use_cuda ? "CUDA" : "Serial")
                << ": history=" << projected_result.history.size()
                << " volume=" << projected_result.final_volume_fraction;
      for (const auto &record : projected_result.history)
        std::cerr << " [beta=" << record.projection_beta
                  << ", volume=" << record.volume_fraction << ']';
      std::cerr << '\n';
      exit_code = EXIT_FAILURE;
    }

  std::vector<double> design(24);
  std::vector<double> direction(24);
  double directional_derivative = 0.0;
  for (std::size_t i = 0; i < design.size(); ++i)
    {
      design[i] = 0.4 + 0.05 * std::cos(0.37 * (i + 1));
      direction[i] = std::sin(0.61 * (i + 1));
    }
  const topd2::HeatRegion3D region{
    "interior-hotspot", 0.25, 0.75, 0.0, 1.0, 0.0, 1.0};
  const auto response = topd2::evaluate_heat_mean_temperature_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, region, use_cuda);
  for (std::size_t i = 0; i < design.size(); ++i)
    directional_derivative += response.design_sensitivities[i] * direction[i];
  constexpr double epsilon = 1e-6;
  auto plus = design;
  auto minus = design;
  for (std::size_t i = 0; i < design.size(); ++i)
    {
      plus[i] += epsilon * direction[i];
      minus[i] -= epsilon * direction[i];
    }
  const double finite_difference =
    (topd2::evaluate_heat_mean_temperature_3d(
       4, 3, 2, 1.0, 1.0, plus, 1.1, region, use_cuda).mean_temperature -
     topd2::evaluate_heat_mean_temperature_3d(
       4, 3, 2, 1.0, 1.0, minus, 1.1, region, use_cuda).mean_temperature) /
    (2.0 * epsilon);
  const double gradient_error = std::abs(finite_difference - directional_derivative) /
    std::max({1e-12, std::abs(finite_difference),
              std::abs(directional_derivative)});
  auto ks_region = region;
  ks_region.response_type = "ks_maximum_temperature";
  ks_region.ks_parameter = 2.0;
  const auto ks_response = topd2::evaluate_heat_mean_temperature_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, ks_region, use_cuda);
  double ks_directional_derivative = 0.0;
  for (std::size_t i = 0; i < design.size(); ++i)
    ks_directional_derivative +=
      ks_response.design_sensitivities[i] * direction[i];
  const double ks_finite_difference =
    (topd2::evaluate_heat_mean_temperature_3d(
       4, 3, 2, 1.0, 1.0, plus, 1.1, ks_region, use_cuda)
         .ks_maximum_temperature -
     topd2::evaluate_heat_mean_temperature_3d(
       4, 3, 2, 1.0, 1.0, minus, 1.1, ks_region, use_cuda)
         .ks_maximum_temperature) /
    (2.0 * epsilon);
  const double ks_gradient_error =
    std::abs(ks_finite_difference - ks_directional_derivative) /
    std::max({1e-12, std::abs(ks_finite_difference),
              std::abs(ks_directional_derivative)});
  bool raised_floor_gradients_valid = true;
  for (const double conductivity_ratio : {0.025, 0.2, 0.8})
    {
      const auto raised = topd2::evaluate_heat_mean_temperature_3d(
        4, 3, 2, 1.0, 1.0, design, 1.1, region, use_cuda,
        conductivity_ratio);
      double raised_directional_derivative = 0.0;
      for (std::size_t i = 0; i < design.size(); ++i)
        raised_directional_derivative +=
          raised.design_sensitivities[i] * direction[i];
      const double raised_fd =
        (topd2::evaluate_heat_mean_temperature_3d(
           4, 3, 2, 1.0, 1.0, plus, 1.1, region, use_cuda,
           conductivity_ratio).mean_temperature -
         topd2::evaluate_heat_mean_temperature_3d(
           4, 3, 2, 1.0, 1.0, minus, 1.1, region, use_cuda,
           conductivity_ratio).mean_temperature) /
        (2.0 * epsilon);
      const double raised_error =
        std::abs(raised_fd - raised_directional_derivative) /
        std::max({1e-12, std::abs(raised_fd),
                  std::abs(raised_directional_derivative)});
      raised_floor_gradients_valid = raised_floor_gradients_valid &&
        raised_error <= 4e-5 &&
        std::abs(raised.mean_temperature - response.mean_temperature) > 1e-8;
      if (raised_error > 4e-5)
        std::cerr << "3D raised conductivity-floor gradient error at ratio "
                  << conductivity_ratio << " on "
                  << (use_cuda ? "CUDA" : "Serial") << ": "
                  << raised_error << '\n';
    }
  const auto sink_compliance = topd2::evaluate_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda);
  bool sink_floor_gradients_valid = true;
  for (const double conductivity_ratio : {0.025, 0.2, 0.8})
    {
      const auto raised = topd2::evaluate_heat_volume_to_sink_3d(
        4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda, conductivity_ratio);
      double raised_directional_derivative = 0.0;
      for (std::size_t i = 0; i < design.size(); ++i)
        raised_directional_derivative +=
          raised.design_sensitivities[i] * direction[i];
      const double raised_fd =
        (topd2::evaluate_heat_volume_to_sink_3d(
           4, 3, 2, 1.0, 1.0, plus, 1.1, use_cuda,
           conductivity_ratio).compliance -
         topd2::evaluate_heat_volume_to_sink_3d(
           4, 3, 2, 1.0, 1.0, minus, 1.1, use_cuda,
           conductivity_ratio).compliance) /
        (2.0 * epsilon);
      const double raised_error =
        std::abs(raised_fd - raised_directional_derivative) /
        std::max({1e-12, std::abs(raised_fd),
                  std::abs(raised_directional_derivative)});
      sink_floor_gradients_valid = sink_floor_gradients_valid &&
        raised_error <= 4e-5 &&
        std::abs(raised.compliance - sink_compliance.compliance) > 1e-8;
      if (raised_error > 4e-5)
        std::cerr << "3D volume-to-sink conductivity-floor gradient error at "
                  << "ratio " << conductivity_ratio << " on "
                  << (use_cuda ? "CUDA" : "Serial") << ": "
                  << raised_error << '\n';
    }
  const auto simp_sink_025 = topd2::evaluate_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda, 0.025);
  const auto simp_mean_025 = topd2::evaluate_heat_mean_temperature_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, region, use_cuda, 0.025);
  const std::vector<topd2::HeatLoadCase> weighted_heat_cases{
    {"upper-source", 0.4, 1.0,
     {{"upper", {{0.5, 0.5, 0.0}}, {{1.0, 1.0, 1.0}}, 2.0}}},
    {"lower-source", 0.6, 1.0,
     {{"lower", {{0.5, 0.0, 0.0}}, {{1.0, 0.5, 1.0}}, 2.0}}}};
  const auto weighted_sink_evaluator = [&](const std::vector<double> &field) {
    const auto result = topd2::evaluate_heat_volume_to_sink_3d(
      4, 3, 2, 1.0, 1.0, field, 1.1, use_cuda, 1e-3,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
      weighted_heat_cases);
    return std::make_pair(result.compliance, result.design_sensitivities);
  };
  const double weighted_sink_error = directional_gradient_error(
    weighted_sink_evaluator, design, direction, epsilon);
  if (weighted_sink_error > 4e-5)
    {
      std::cerr << "3D weighted heat-source gradient check failed on "
                << (use_cuda ? "CUDA" : "Serial") << ": relative error "
                << weighted_sink_error << '\n';
      return EXIT_FAILURE;
    }
  auto case_sink_heat_cases = weighted_heat_cases;
  case_sink_heat_cases[0].has_sink_patch = true;
  case_sink_heat_cases[0].sink_bounds = {{0.1, 0.45, 0.1, 0.5}};
  case_sink_heat_cases[1].has_sink_patch = true;
  case_sink_heat_cases[1].sink_bounds = {{0.55, 0.9, 0.5, 0.9}};
  const auto case_sink_evaluator = [&](const std::vector<double> &field) {
    const auto result = topd2::evaluate_heat_volume_to_sink_3d(
      4, 3, 2, 1.0, 1.0, field, 1.1, use_cuda, 1e-3,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
      case_sink_heat_cases);
    return std::make_pair(result.compliance, result.design_sensitivities);
  };
  const double case_sink_gradient_error = directional_gradient_error(
    case_sink_evaluator, design, direction, epsilon);
  auto shared_sink_heat_cases = case_sink_heat_cases;
  for (auto &load_case : shared_sink_heat_cases)
    load_case.has_sink_patch = false;
  const auto shared_sink_result = topd2::evaluate_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda, 1e-3,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
    shared_sink_heat_cases);
  const double case_sink_response_change = std::abs(
    case_sink_evaluator(design).first - shared_sink_result.compliance);
  if (case_sink_gradient_error > 4e-5 || case_sink_response_change < 1e-6)
    {
      std::cerr << "3D case-specific sink heat gradient check failed on "
                << (use_cuda ? "CUDA" : "Serial") << ": relative error "
                << case_sink_gradient_error << ", response change vs shared sink "
                << case_sink_response_change << '\n';
      return EXIT_FAILURE;
    }
  auto worst_case_heat_cases = weighted_heat_cases;
  worst_case_heat_cases[0].source_regions[0].additional_intensity = 20.0;
  const auto worst_case_sink_evaluator = [&](const std::vector<double> &field) {
    const auto result = topd2::evaluate_heat_volume_to_sink_3d(
      4, 3, 2, 1.0, 1.0, field, 1.1, use_cuda, 1e-3,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
      worst_case_heat_cases, topd2::HeatLoadCaseAggregation::worst_case);
    return std::make_pair(result.compliance, result.design_sensitivities);
  };
  const double worst_case_sink_error = directional_gradient_error(
    worst_case_sink_evaluator, design, direction, epsilon);
  if (worst_case_sink_error > 4e-5)
    {
      std::cerr << "3D worst-case heat-source gradient check failed on "
                << (use_cuda ? "CUDA" : "Serial") << ": relative error "
                << worst_case_sink_error << '\n';
      return EXIT_FAILURE;
    }
  auto tied_heat_cases = worst_case_heat_cases;
  tied_heat_cases[1] = tied_heat_cases[0];
  tied_heat_cases[1].name = "identical-second-source";
  tied_heat_cases[1].weight = 1.0 - tied_heat_cases[0].weight;
  const auto tied_worst_sink = topd2::evaluate_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda, 1e-3,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {}, tied_heat_cases,
    topd2::HeatLoadCaseAggregation::worst_case);
  const auto first_tied_sink = topd2::evaluate_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda, 1e-3,
    topd2::MaterialInterpolation::simp, 3.0, 3.0,
    tied_heat_cases[0].source_regions);
  double tied_sink_gradient_difference = 0.0;
  for (std::size_t i = 0; i < design.size(); ++i)
    tied_sink_gradient_difference = std::max(
      tied_sink_gradient_difference,
      std::abs(tied_worst_sink.design_sensitivities[i] -
               first_tied_sink.design_sensitivities[i]));
  if (std::abs(tied_worst_sink.compliance - first_tied_sink.compliance) > 1e-12 ||
      tied_sink_gradient_difference > 1e-12)
    {
      std::cerr << "3D worst-case exact tie did not select the first declared "
                << "heat case on " << (use_cuda ? "CUDA" : "Serial") << '\n';
      return EXIT_FAILURE;
    }
  bool ramp_floor_gradients_valid = true;
  for (const double ramp_parameter : {0.0, 2.4})
    for (const double conductivity_ratio : {0.025, 0.2, 0.8})
    {
      const auto sink_evaluator = [&](const std::vector<double> &field) {
        const auto result = topd2::evaluate_heat_volume_to_sink_3d(
          4, 3, 2, 1.0, 1.0, field, 1.1, use_cuda, conductivity_ratio,
          topd2::MaterialInterpolation::ramp, 3.0, ramp_parameter);
        return std::make_pair(result.compliance,
                              result.design_sensitivities);
      };
      const auto mean_evaluator = [&](const std::vector<double> &field) {
        const auto result = topd2::evaluate_heat_mean_temperature_3d(
          4, 3, 2, 1.0, 1.0, field, 1.1, region, use_cuda,
          conductivity_ratio, topd2::MaterialInterpolation::ramp, 3.0,
          ramp_parameter);
        return std::make_pair(result.mean_temperature,
                              result.design_sensitivities);
      };
      const double sink_error = directional_gradient_error(
        sink_evaluator, design, direction, epsilon);
      const double mean_error = directional_gradient_error(
        mean_evaluator, design, direction, epsilon);
      const auto ramp_sink = topd2::evaluate_heat_volume_to_sink_3d(
        4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda, conductivity_ratio,
        topd2::MaterialInterpolation::ramp, 3.0, ramp_parameter);
      const auto ramp_mean = topd2::evaluate_heat_mean_temperature_3d(
        4, 3, 2, 1.0, 1.0, design, 1.1, region, use_cuda,
        conductivity_ratio, topd2::MaterialInterpolation::ramp, 3.0,
        ramp_parameter);
      ramp_floor_gradients_valid = ramp_floor_gradients_valid &&
        sink_error <= 4e-5 && mean_error <= 4e-5;
      if (conductivity_ratio == 0.025 && ramp_parameter == 2.4)
        ramp_floor_gradients_valid = ramp_floor_gradients_valid &&
          std::abs(ramp_sink.compliance - simp_sink_025.compliance) > 1e-8 &&
          std::abs(ramp_mean.mean_temperature -
                   simp_mean_025.mean_temperature) > 1e-8;
      if (sink_error > 4e-5 || mean_error > 4e-5)
        std::cerr << "3D RAMP sensitivity check failed at ratio "
                  << conductivity_ratio << " and q=" << ramp_parameter
                  << " on "
                  << (use_cuda ? "CUDA" : "Serial") << ": compliance="
                  << sink_error << ", mean temperature=" << mean_error << '\n';
    }
  const auto mean_temperature_optimization =
    topd2::optimize_heat_mean_temperature_3d(
      4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, region, use_cuda,
      topd2::LinearSolverType::cg_jacobi, {},
      topd2::LinearOperatorRepresentation::matrix_free,
      topd2::OptimizerType::moving_asymptotes);
  const auto ks_temperature_optimization =
    topd2::optimize_heat_mean_temperature_3d(
      4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, ks_region, use_cuda,
      topd2::LinearSolverType::cg_jacobi, {},
      topd2::LinearOperatorRepresentation::matrix_free,
      topd2::OptimizerType::moving_asymptotes);
  const std::vector<double> uniform_initial_design(4 * 3 * 2, 0.4);
  const double initial_mean_temperature =
    topd2::evaluate_heat_mean_temperature_3d(
      4, 3, 2, 1.0, 1.0, uniform_initial_design, 1.1, region, use_cuda)
      .mean_temperature;
  const double initial_ks_temperature =
    topd2::evaluate_heat_mean_temperature_3d(
      4, 3, 2, 1.0, 1.0, uniform_initial_design, 1.1, ks_region, use_cuda)
      .ks_maximum_temperature;
  topd2::HeatResponseConstraint temperature_cap;
  temperature_cap.name = region.name;
  temperature_cap.lower = {{region.x_min, region.y_min, region.z_min}};
  temperature_cap.upper = {{region.x_max, region.y_max, region.z_max}};
  temperature_cap.upper_bound = 0.99 * initial_mean_temperature;
  temperature_cap.scale = initial_mean_temperature;
  const auto constrained_heat = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 8, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::moving_asymptotes, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.0,
    1e-3, 1e-3, {}, {}, {},
    topd2::HeatLoadCaseAggregation::weighted_sum, {temperature_cap});
  if (constrained_heat.initial_response_constraint_residuals.size() != 1 ||
      constrained_heat.final_response_constraint_residuals.size() != 1 ||
      constrained_heat.initial_response_constraint_residuals.front() <= 0.0 ||
      constrained_heat.final_response_constraint_residuals.front() > 3e-3 ||
      std::abs(constrained_heat.final_volume_fraction - 0.4) > 2e-3)
    {
      std::cerr << "3D MMA response constraint failed: residual "
                << (constrained_heat.final_response_constraint_residuals.empty() ?
                      std::numeric_limits<double>::infinity() :
                      constrained_heat.final_response_constraint_residuals.front())
                << ", volume " << constrained_heat.final_volume_fraction
                << '\n';
      exit_code = EXIT_FAILURE;
    }
  topd2::HeatResponseConstraint ks_temperature_cap = temperature_cap;
  ks_temperature_cap.type = "ks_maximum_temperature";
  ks_temperature_cap.ks_parameter = ks_region.ks_parameter;
  ks_temperature_cap.upper_bound = 0.99 * initial_ks_temperature;
  ks_temperature_cap.scale = initial_ks_temperature;
  const auto ks_constrained_heat = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 8, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::moving_asymptotes, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.0,
    1e-3, 1e-3, {}, {}, {},
    topd2::HeatLoadCaseAggregation::weighted_sum, {ks_temperature_cap});
  if (ks_constrained_heat.initial_response_constraint_residuals.size() != 1 ||
      ks_constrained_heat.final_response_constraint_residuals.size() != 1 ||
      ks_constrained_heat.initial_response_constraint_residuals.front() <= 0.0 ||
      ks_constrained_heat.final_response_constraint_residuals.front() > 3e-3 ||
      std::abs(ks_constrained_heat.final_volume_fraction - 0.4) > 2e-3)
    {
      std::cerr << "3D MMA KS temperature constraint failed: residual "
                << (ks_constrained_heat.final_response_constraint_residuals.empty() ?
                      std::numeric_limits<double>::infinity() :
                      ks_constrained_heat.final_response_constraint_residuals.front())
                << ", volume " << ks_constrained_heat.final_volume_fraction
                << '\n';
      exit_code = EXIT_FAILURE;
    }
  bool rejects_invalid_region = false;
  try
    {
      auto invalid_region = region;
      invalid_region.z_max = 1.1;
      (void)topd2::evaluate_heat_mean_temperature_3d(
        4, 3, 2, 1.0, 1.0, design, 1.1, invalid_region, use_cuda);
    }
  catch (const std::invalid_argument &)
    {
      rejects_invalid_region = true;
    }
  bool rejects_invalid_conductivity_ratio = false;
  try
    {
      (void)topd2::evaluate_heat_mean_temperature_3d(
        4, 3, 2, 1.0, 1.0, design, 1.1, region, use_cuda, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_invalid_conductivity_ratio = true;
    }
  bool rejects_invalid_sink_conductivity_ratio = false;
  try
    {
      (void)topd2::evaluate_heat_volume_to_sink_3d(
        4, 3, 2, 1.0, 1.0, design, 1.1, use_cuda, 0.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_invalid_sink_conductivity_ratio = true;
    }
  bool rejects_overflowing_grid = false;
  try
    {
      const auto huge = std::numeric_limits<unsigned int>::max();
      (void)topd2::evaluate_heat_volume_to_sink_3d(
        huge, huge, huge, 1.0, 1.0, {}, 1.1, use_cuda);
    }
  catch (const std::invalid_argument &)
    {
      rejects_overflowing_grid = true;
    }
  if (response.name != region.name || !(response.mean_temperature > 0.0) ||
      response.design_sensitivities.size() != design.size() ||
      gradient_error > 4e-5 || ks_response.name != ks_region.name ||
      !(ks_response.ks_maximum_temperature > response.mean_temperature) ||
      ks_gradient_error > 4e-5 || !raised_floor_gradients_valid ||
      !sink_floor_gradients_valid || !ramp_floor_gradients_valid ||
      !rejects_invalid_region || !rejects_invalid_conductivity_ratio ||
      !rejects_invalid_sink_conductivity_ratio || !rejects_overflowing_grid ||
      !(mean_temperature_optimization.final_objective <
        mean_temperature_optimization.initial_objective) ||
      !(ks_temperature_optimization.final_objective <
        ks_temperature_optimization.initial_objective) ||
      std::abs(mean_temperature_optimization.final_volume_fraction - 0.4) > 1e-8 ||
      mean_temperature_optimization.iterations != 3 ||
      !std::isfinite(mean_temperature_optimization.optimization_loop_seconds) ||
      !(mean_temperature_optimization.optimization_loop_seconds > 0.0) ||
      !(direct.mean_temperature > 0.0) ||
      direct.cell_conductivity_sensitivities.size() != 24)
    {
      std::cerr << "3D mean-temperature response/gradient failed on "
                << (use_cuda ? "CUDA" : "Serial") << ": FD="
                << finite_difference << ", adjoint=" << directional_derivative
                << ", relative error=" << gradient_error
                << "; KS FD=" << ks_finite_difference
                << ", adjoint=" << ks_directional_derivative
                << ", relative error=" << ks_gradient_error << '\n';
      exit_code = EXIT_FAILURE;
    }
  if (exit_code == EXIT_SUCCESS)
    std::cout << "3D heat state, sensitivity, and optimization passed on "
              << (use_cuda ? "CUDA" : "Serial") << '\n';
  }
  Kokkos::finalize();
  return exit_code;
}
