#include "../Models/Elasticity.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int status = 0;
  try
    {
      const bool use_cuda = argc > 1 && std::string(argv[1]) == "cuda";
      topd2::ElasticityGmshOptimizationProblem problem;
      problem.mesh_file = std::string(TO_D2_TEST_SOURCE_DIR) +
        "/../cases/meshes/l-bracket-40x40.msh";
      problem.clamp_boundary_physical_id = 1;
      problem.load_boundary_physical_id = 2;
      problem.young_modulus = 70e9;
      problem.poisson_ratio = 0.25;
      problem.vertical_resultant = -200e3;
      problem.volume_fraction = 0.4;
      problem.filter_radius = 0.036;
      problem.maximum_iterations = 2;
      problem.solver = topd2::LinearSolverType::sparse_direct;

      const auto result =
        topd2::optimize_elasticity_gmsh_l_bracket(problem, use_cuda);
      if (result.dofs != 2210 || result.active_cells != 1024 ||
          std::abs(result.active_domain_measure - 0.64) > 1e-12 ||
          result.filter_neighbor_count <= result.active_cells ||
          std::abs(result.applied_vertical_resultant + 200e3) > 1e-8 ||
          result.history.size() != 3 || result.iterations != 2 ||
          result.final_density_active_cell_order.size() != 1024 ||
          !std::isfinite(result.initial_compliance) ||
          !std::isfinite(result.final_compliance) ||
          !(result.final_compliance < result.initial_compliance) ||
          std::any_of(result.history.begin(), result.history.end(),
                      [&](const auto &row) {
                        return !(std::abs(row.active_volume_fraction -
                                          problem.volume_fraction) <= 1e-9);
                      }) ||
          result.relative_solve_residual > 1e-9)
        {
          std::cerr << "imported L-bracket optimization failed: dofs "
                    << result.dofs << ", cells " << result.active_cells
                    << ", area " << result.active_domain_measure
                    << ", load " << result.applied_vertical_resultant
                    << ", compliance " << result.initial_compliance << " -> "
                    << result.final_compliance << ", volume "
                    << result.final_active_volume_fraction << ", residual "
                    << result.relative_solve_residual << '\n';
          status = 1;
        }

      // Check both the SIMP compliance derivative and the filtered active-
      // domain volume derivative against central differences in design space.
      auto sensitivity_problem = problem;
      sensitivity_problem.maximum_iterations = 0;
      const auto sensitivity =
        topd2::optimize_elasticity_gmsh_l_bracket(
          sensitivity_problem, use_cuda);
      constexpr double step = 1e-5;
      std::vector<double> direction(result.active_cells);
      sensitivity_problem.initial_design_active_cell_order.resize(
        result.active_cells);
      auto plus_problem = sensitivity_problem;
      auto minus_problem = sensitivity_problem;
      plus_problem.initial_design_active_cell_order.resize(result.active_cells);
      minus_problem.initial_design_active_cell_order.resize(result.active_cells);
      double objective_directional_derivative = 0.0;
      double volume_directional_derivative = 0.0;
      for (unsigned int i = 0; i < result.active_cells; ++i)
        {
          sensitivity_problem.initial_design_active_cell_order[i] = 0.4;
          direction[i] = std::sin(0.37 * (i + 1));
          plus_problem.initial_design_active_cell_order[i] =
            0.4 + step * direction[i];
          minus_problem.initial_design_active_cell_order[i] =
            0.4 - step * direction[i];
          objective_directional_derivative +=
            sensitivity.initial_design_objective_gradient[i] * direction[i];
          volume_directional_derivative +=
            sensitivity.initial_design_volume_gradient[i] * direction[i];
        }
      const auto plus = topd2::optimize_elasticity_gmsh_l_bracket(
        plus_problem, use_cuda);
      const auto minus = topd2::optimize_elasticity_gmsh_l_bracket(
        minus_problem, use_cuda);
      const double finite_difference_objective =
        (plus.initial_compliance - minus.initial_compliance) / (2.0 * step);
      const double finite_difference_volume =
        (plus.history.front().active_volume_fraction -
         minus.history.front().active_volume_fraction) *
        sensitivity.active_domain_measure / (2.0 * step);
      const double objective_derivative_error =
        std::abs(finite_difference_objective -
                 objective_directional_derivative) /
        std::max(1.0, std::abs(finite_difference_objective));
      const double volume_derivative_error =
        std::abs(finite_difference_volume - volume_directional_derivative) /
        std::max(1.0, std::abs(finite_difference_volume));
      std::cout << std::setprecision(12)
                << (use_cuda ? "CUDA" : "Serial")
                << " L-bracket 40x40: active_cells=" << result.active_cells
                << " dofs=" << result.dofs
                << " area=" << result.active_domain_measure
                << " force=" << result.applied_vertical_resultant
                << " filter_neighbors=" << result.filter_neighbor_count
                << " compliance=" << result.initial_compliance << " -> "
                << result.final_compliance
                << " volume=" << result.final_active_volume_fraction
                << " residual=" << result.relative_solve_residual
                << " gradient_relative_error=" << objective_derivative_error
                << " volume_derivative_error=" << volume_derivative_error
                << '\n';
      if (objective_derivative_error > 2e-5 ||
          volume_derivative_error > 1e-9)
        {
          std::cerr << "L-bracket design-space derivative check failed: objective "
                    << objective_derivative_error << ", volume "
                    << volume_derivative_error << '\n';
          status = 1;
        }

      if (use_cuda)
        {
          const auto serial_result =
            topd2::optimize_elasticity_gmsh_l_bracket(problem, false);
          double maximum_density_difference = 0.0;
          for (unsigned int i = 0; i < result.active_cells; ++i)
            maximum_density_difference = std::max(
              maximum_density_difference,
              std::abs(result.final_density_active_cell_order[i] -
                       serial_result.final_density_active_cell_order[i]));
          if (maximum_density_difference > 1e-9 ||
              std::abs(result.final_compliance -
                       serial_result.final_compliance) >
                1e-9 * std::max(1.0, std::abs(serial_result.final_compliance)))
            {
              std::cerr << "CPU/CUDA L-bracket designs disagree: density "
                        << maximum_density_difference << ", compliance "
                        << result.final_compliance << " vs "
                        << serial_result.final_compliance << '\n';
              status = 1;
            }
        }
    }
  catch (const std::exception &error)
    {
      std::cerr << "imported L-bracket optimization threw: "
                << error.what() << '\n';
      status = 1;
    }
  Kokkos::finalize();
  return status;
}
