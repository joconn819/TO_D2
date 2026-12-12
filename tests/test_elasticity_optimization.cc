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
#include <vector>

int run_case(const std::string &backend)
{
  const std::vector<double> uniform_density(8 * 4, 0.4);
  const topd2::ElasticityLoadPatch2D full_edge_patch{0.5, 1.0};
  const auto center_load = topd2::evaluate_elasticity_cantilever_compliance(
    8, 4, 1.0, 0.3, -1.0, uniform_density, 0.35, backend == "cuda");
  const auto full_edge_load = topd2::evaluate_elasticity_cantilever_compliance(
    8, 4, 1.0, 0.3, -1.0, uniform_density, 0.35, backend == "cuda",
    full_edge_patch);
  if (std::abs(center_load.compliance - full_edge_load.compliance) < 1e-8)
    {
      std::cerr << "centered 2D load patch matches the full-edge load on "
                << backend << '\n';
      return 1;
    }

  const auto result = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 8, 0.35, 0.2, backend == "cuda");
  const topd2::DomainRegions2D domain_regions{
    {"fixed_core", topd2::DomainRegionRole::nondesign_solid,
     {{0.5, 0.25}}, {{1.0, 0.75}}},
    {"keepout", topd2::DomainRegionRole::nondesign_void,
     {{1.0, 0.25}}, {{1.5, 0.5}}}};
  const auto run_regional_optimizer = [&](const topd2::OptimizerType optimizer) {
    return topd2::optimize_elasticity_cantilever(
      8, 4, 1.0, 0.3, -1.0, 0.4, 2, 0.35, 0.2, backend == "cuda",
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      optimizer, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.0, {},
      1e-3, 1e-3, {}, 1, {0.0, 0.0, 2.0, 1.0}, false, {}, {},
      domain_regions);
  };
  const auto regional_result =
    run_regional_optimizer(topd2::OptimizerType::optimality_criteria);
  const auto regional_mma_result =
    run_regional_optimizer(topd2::OptimizerType::moving_asymptotes);
  const auto regional_gcmma_result =
    run_regional_optimizer(topd2::OptimizerType::gcmma);
  bool rejects_passive_load_attachment = false;
  try
    {
      const topd2::DomainRegions2D invalid_regions{
        {"load_keepout", topd2::DomainRegionRole::nondesign_void,
         {{1.75, 0.25}}, {{2.0, 0.5}}}};
      (void)topd2::optimize_elasticity_cantilever(
        8, 4, 1.0, 0.3, -1.0, 0.4, 1, 0.35, 0.2, backend == "cuda",
        topd2::LinearSolverType::sparse_direct, {},
        topd2::LinearOperatorRepresentation::assembled,
        topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
        topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.0, {},
        1e-3, 1e-3, {}, 1, {0.0, 0.0, 2.0, 1.0}, false, {}, {},
        invalid_regions);
    }
  catch (const std::invalid_argument &)
    {
      rejects_passive_load_attachment = true;
    }
  const auto regional_densities_are_valid = [](const auto &regional) {
    if (regional.final_density.size() != 32)
      return false;
    for (unsigned int y = 0; y < 4; ++y)
      for (unsigned int x = 0; x < 8; ++x)
        {
          const double density = regional.final_density[y * 8 + x];
          if (x >= 2 && x < 4 && y >= 1 && y < 3)
            {
              if (std::abs(density - 1.0) >= 1e-12)
                return false;
            }
          else if (x >= 4 && x < 6 && y == 1)
            {
              if (std::abs(density - 1e-3) >= 1e-12)
                return false;
            }
          else if (!(density >= 1e-3 && density <= 1.0))
            return false;
        }
    return true;
  };
  const bool regional_densities_valid =
    regional_densities_are_valid(regional_result) &&
    regional_densities_are_valid(regional_mma_result) &&
    regional_densities_are_valid(regional_gcmma_result);
  const std::vector<topd2::ElasticityLoadCase2D> two_load_cases{
    {"upper", 0.5, -1.0, {0.75, 0.2}},
    {"lower", 0.5, -1.0, {0.25, 0.2}}};
  const auto two_load_result = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 4, 0.35, 0.2, backend == "cuda",
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, 0.0, {},
    1e-3, 1e-3, two_load_cases);
  double weighted_initial_compliance = 0.0;
  double weighted_final_compliance = 0.0;
  for (std::size_t i = 0; i < two_load_cases.size(); ++i)
    {
      weighted_initial_compliance += two_load_cases[i].weight *
        two_load_result.initial_load_case_responses[i].compliance;
      weighted_final_compliance += two_load_cases[i].weight *
        two_load_result.final_load_case_responses[i].compliance;
    }
  const auto matrix_free_result = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 8, 0.35, 0.2, backend == "cuda",
    topd2::LinearSolverType::cg_jacobi, {},
    topd2::LinearOperatorRepresentation::matrix_free);
  const auto sensitivity_result = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 8, 0.35, 0.2, backend == "cuda",
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, true);
  const auto continued_simp = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 2, 0.35, 0.2, backend == "cuda",
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 1.0, 2.0, 2);
  const auto ramp_result = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 2, 0.35, 0.2, backend == "cuda",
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
  const auto projected_result = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 2, 0.35, 0.2, backend == "cuda",
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection);
  topd2::DensityRegularizationOptions regularization;
  regularization.type = topd2::DensityRegularizationType::phase_field;
  regularization.weight = 0.08;
  regularization.length_scale = 0.25;
  const auto regularized_result = topd2::optimize_elasticity_cantilever(
    8, 4, 1.0, 0.3, -1.0, 0.4, 2, 0.35, 0.2, backend == "cuda",
    topd2::LinearSolverType::sparse_direct, {},
    topd2::LinearOperatorRepresentation::assembled,
    topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
    topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection,
    regularization);
  const auto run_floor_case = [&](const double stiffness_ratio) {
    return topd2::optimize_elasticity_cantilever(
      8, 4, 1.0, 0.3, -1.0, 0.4, 1, 0.35, 0.2, backend == "cuda",
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, {}, {}, 0.0, {},
      stiffness_ratio, 0.05);
  };
  const auto default_stiffness_floor = run_floor_case(1e-3);
  const auto elevated_stiffness_floor = run_floor_case(0.02);
  const bool density_floor_respected = std::all_of(
    elevated_stiffness_floor.final_density.begin(),
    elevated_stiffness_floor.final_density.end(),
    [](const double density) { return density >= 0.05 - 1e-12; });
  const auto run_stopping_case = [&](const double tolerance) {
    return topd2::optimize_elasticity_cantilever(
      8, 4, 1.0, 0.3, -1.0, 0.4, 8, 0.35, 0.005,
      backend == "cuda", topd2::LinearSolverType::cg_jacobi, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false,
      3.0, 3.0, 0, topd2::MaterialInterpolation::simp,
      3.0, 3.0, 0, {}, {}, tolerance);
  };
  const auto tolerance_stopped_result = run_stopping_case(0.01);
  const auto iteration_capped_result = run_stopping_case(0.0);
  unsigned int first_tolerance_iteration = 0;
  for (const auto &record : tolerance_stopped_result.history)
    if (record.iteration > 0 && record.max_design_change <= 0.01)
      {
        first_tolerance_iteration = record.iteration;
        break;
      }
  bool final_density_valid = result.final_density.size() == 32;
  for (const double density : result.final_density)
    final_density_valid = final_density_valid && std::isfinite(density) &&
                          density >= 0.001 && density <= 1.0;
  double robust_reported_volume = 0.0;
  for (const double density : projected_result.final_density)
    robust_reported_volume += density / projected_result.final_density.size();
  bool history_valid = result.history.size() == result.iterations + 1;
  if (history_valid)
    {
      history_valid = result.history.front().iteration == 0 &&
                      result.history.back().iteration == result.iterations &&
                      std::abs(result.history.front().compliance -
                               result.initial_compliance) < 1e-12 &&
                      std::abs(result.history.back().compliance -
                               result.final_compliance) < 1e-12;
      for (const auto &record : result.history)
        history_valid = history_valid &&
                        std::abs(record.volume_fraction - 0.4) < 1e-6 &&
                        std::isfinite(record.compliance) &&
                        std::isfinite(record.max_design_change) &&
                        record.max_design_change >= 0.0 &&
                        record.material_interpolation == "SIMP" &&
                        std::isfinite(record.material_parameter) &&
                        record.material_parameter > 0.0 &&
                        record.gray_fraction >= 0.0 &&
                        record.gray_fraction <= 1.0;
      history_valid = history_valid &&
                      result.history.front().max_design_change == 0.0 &&
                      result.history.back().max_design_change > 0.0;
    }

  const auto csv_path = std::filesystem::temp_directory_path() /
                        ("topd2_history_" + backend + ".csv");
  topd2::write_elasticity_optimization_history_csv(result, csv_path.string());
  std::ifstream csv(csv_path);
  std::string line;
  unsigned int lines = 0;
  bool csv_header_valid = false;
  while (std::getline(csv, line))
    {
      if (lines == 0)
        csv_header_valid =
          line == "iteration,compliance,volume_fraction,max_design_change,material_interpolation,material_parameter,projection_beta,gray_fraction,beso_local_volume_multiplier_before_update,beso_local_volume_ks_violation,beso_local_volume_max_local_fraction,displacement_projection,displacement_constraint_residual";
      ++lines;
    }
  csv.close();
  std::filesystem::remove(csv_path);
  const auto vtu_path = std::filesystem::temp_directory_path() /
                        ("topd2_density_" + backend + ".vtu");
  topd2::write_elasticity_density_vtu(8, 4, result.final_density, vtu_path.string());
  std::ifstream vtu(vtu_path);
  const std::string vtu_data((std::istreambuf_iterator<char>(vtu)),
                             std::istreambuf_iterator<char>());
  vtu.close();
  std::filesystem::remove(vtu_path);
  const bool vtu_valid = vtu_data.find("<VTKFile") != std::string::npos &&
                         vtu_data.find("Name=\"density\"") != std::string::npos;
  if (!(result.final_compliance < result.initial_compliance) ||
      std::abs(result.final_volume_fraction - 0.4) > 1e-6 ||
      result.iterations != 8 || !history_valid || !csv_header_valid ||
      !std::isfinite(result.optimization_loop_seconds) ||
      !(result.optimization_loop_seconds > 0.0) ||
      lines != result.iterations + 2 || !final_density_valid || !vtu_valid ||
      std::abs(matrix_free_result.final_compliance - result.final_compliance) >
        1e-8 * std::max(1.0, result.final_compliance) ||
      matrix_free_result.final_density.size() != result.final_density.size() ||
      sensitivity_result.final_density.size() != result.final_density.size() ||
      continued_simp.history.size() != 3 ||
      std::abs(continued_simp.history[0].material_parameter - 1.0) > 1e-12 ||
      std::abs(continued_simp.history[1].material_parameter - 1.5) > 1e-12 ||
      std::abs(continued_simp.history[2].material_parameter - 2.0) > 1e-12 ||
      ramp_result.history.size() != 3 ||
      ramp_result.history.front().material_interpolation != "RAMP" ||
      std::abs(ramp_result.history[0].material_parameter - 0.4) > 1e-12 ||
      std::abs(ramp_result.history[1].material_parameter - 1.4) > 1e-12 ||
      std::abs(ramp_result.history[2].material_parameter - 2.4) > 1e-12 ||
      projected_result.history.size() != 3 ||
      std::abs(projected_result.history[0].projection_beta - 1.0) > 1e-12 ||
      std::abs(projected_result.history[1].projection_beta - 3.0) > 1e-12 ||
      std::abs(projected_result.history[2].projection_beta - 5.0) > 1e-12 ||
      std::abs(regularized_result.final_compliance -
               projected_result.final_compliance) < 1e-8 ||
      std::abs(regularized_result.final_volume_fraction - 0.4) > 1e-6 ||
      !density_floor_respected ||
      !regional_densities_valid ||
      !rejects_passive_load_attachment ||
      std::abs(regional_result.final_volume_fraction - 0.4) > 1e-6 ||
      std::abs(regional_mma_result.final_volume_fraction - 0.4) > 1e-6 ||
      std::abs(regional_gcmma_result.final_volume_fraction - 0.4) > 1e-6 ||
      std::abs(default_stiffness_floor.initial_compliance -
               elevated_stiffness_floor.initial_compliance) < 1e-8 ||
  robust_reported_volume >= 0.4 - 1e-5 ||
      !(sensitivity_result.final_compliance <
        sensitivity_result.initial_compliance) ||
      two_load_result.initial_load_case_responses.size() != 2 ||
      two_load_result.final_load_case_responses.size() != 2 ||
      std::abs(weighted_initial_compliance -
               two_load_result.initial_compliance) > 1e-8 ||
      std::abs(weighted_final_compliance -
               two_load_result.final_compliance) > 1e-8 ||
      std::abs(sensitivity_result.final_volume_fraction - 0.4) > 1e-6 ||
      std::abs(matrix_free_result.final_volume_fraction - 0.4) > 1e-6 ||
      first_tolerance_iteration != 1 ||
      tolerance_stopped_result.iterations != first_tolerance_iteration ||
      tolerance_stopped_result.history.size() != 2 ||
      tolerance_stopped_result.history.back().max_design_change <= 0.0 ||
      tolerance_stopped_result.history.back().max_design_change > 0.01 ||
      iteration_capped_result.iterations != 8 ||
      iteration_capped_result.history.size() != 9)
    {
      std::cerr << "elasticity optimization check failed on " << backend
                << ": compliance " << result.initial_compliance << " -> "
                << result.final_compliance << ", volume fraction "
                << result.final_volume_fraction << "; regional volume "
                << regional_result.final_volume_fraction << ", regional densities valid "
                << regional_densities_valid << ", regional iterations "
                << regional_result.iterations << ", history " << history_valid
                << ", csv " << csv_header_valid << ", matrix-free delta "
                << std::abs(matrix_free_result.final_compliance - result.final_compliance)
                << ", sensitivity decrease "
                << (sensitivity_result.final_compliance < sensitivity_result.initial_compliance)
                << ", projected/reg delta "
                << std::abs(regularized_result.final_compliance - projected_result.final_compliance)
                << ", robust volume " << robust_reported_volume
                << ", floors " << density_floor_respected
                << ", two-load counts "
                << two_load_result.initial_load_case_responses.size() << "/"
                << two_load_result.final_load_case_responses.size()
                << ", stop/cap iterations " << tolerance_stopped_result.iterations
                << "/" << iteration_capped_result.iterations
                << ", first tolerance " << first_tolerance_iteration << '\n';
      return EXIT_FAILURE;
    }
  return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: elasticity_optimization serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = run_case("serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = run_case("cuda");
#endif
    else
      std::cerr << "requested elasticity optimization backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
