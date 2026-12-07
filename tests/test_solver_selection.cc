#include "../Models/Elasticity.hpp"
#include "../Models/Heat.hpp"
#include "../Solvers/LinearSolver.hpp"

#include <deal.II/base/point.h>

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace
{
  bool close(const double reference, const double value, const double tolerance)
  {
    return std::abs(reference - value) <=
      tolerance * std::max(1.0, std::abs(reference));
  }
}

int main()
{
  const topd2::LinearSolverOptions options{1e-11, 1000};
  const auto elasticity_direct = topd2::solve_elasticity_cantilever(
    12, 6, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::sparse_direct, options);
  const auto elasticity_cg = topd2::solve_elasticity_cantilever(
    12, 6, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::cg_jacobi, options);
  const auto elasticity_matrix_free = topd2::solve_elasticity_cantilever(
    12, 6, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::cg_jacobi,
    options,
    topd2::LinearOperatorRepresentation::matrix_free);
  if (!close(elasticity_direct.compliance, elasticity_cg.compliance, 1e-9))
    {
      std::cerr << "elasticity direct/CG mismatch: "
                << elasticity_direct.compliance << " vs "
                << elasticity_cg.compliance << '\n';
      return EXIT_FAILURE;
    }
  if (!close(elasticity_direct.compliance,
             elasticity_matrix_free.compliance,
             1e-9))
    {
      std::cerr << "elasticity direct/matrix-free CG mismatch: "
                << elasticity_direct.compliance << " vs "
                << elasticity_matrix_free.compliance << '\n';
      return EXIT_FAILURE;
    }

  topd2::HeatProblem heat_problem;
  heat_problem.subdivisions_x = 12;
  heat_problem.subdivisions_y = 8;
  heat_problem.source = [](const dealii::Point<2> &) { return 1.0; };
  heat_problem.boundaries = {
    {0, topd2::HeatBoundaryType::dirichlet,
     [](const dealii::Point<2> &) { return 0.0; }},
    {1, topd2::HeatBoundaryType::dirichlet,
     [](const dealii::Point<2> &) { return 0.0; }},
    {2, topd2::HeatBoundaryType::insulated, {}},
    {3, topd2::HeatBoundaryType::insulated, {}}};
  heat_problem.linear_solver_options = options;
  const auto heat_direct = topd2::solve_heat(heat_problem);
  heat_problem.linear_solver = topd2::LinearSolverType::cg_ssor;
  const auto heat_ssor = topd2::solve_heat(heat_problem);
  if (!close(heat_direct.compliance, heat_ssor.compliance, 1e-9) ||
      !close(heat_direct.heat_balance_error, heat_ssor.heat_balance_error, 1e-9))
    {
      std::cerr << "heat direct/CG-SSOR mismatch: " << heat_direct.compliance
                << " vs " << heat_ssor.compliance << '\n';
      return EXIT_FAILURE;
    }

  auto heat_matrix_free_problem = heat_problem;
  heat_matrix_free_problem.linear_solver = topd2::LinearSolverType::cg_jacobi;
  heat_matrix_free_problem.operator_representation =
    topd2::LinearOperatorRepresentation::matrix_free;
  const auto heat_matrix_free = topd2::solve_heat(heat_matrix_free_problem);
  if (!close(heat_direct.compliance, heat_matrix_free.compliance, 1e-9) ||
      !close(heat_direct.heat_balance_error,
            heat_matrix_free.heat_balance_error,
            1e-9))
    {
      std::cerr << "heat direct/matrix-free CG mismatch: "
                << heat_direct.compliance << " vs "
                << heat_matrix_free.compliance << '\n';
      return EXIT_FAILURE;
    }

  auto mean_heat_direct_problem = heat_problem;
  mean_heat_direct_problem.mean_temperature_region =
    {"top-right", 0.5, 1.0, 0.5, 1.0};
  const auto mean_heat_direct = topd2::solve_heat(mean_heat_direct_problem);
  auto mean_heat_matrix_free_problem = mean_heat_direct_problem;
  mean_heat_matrix_free_problem.linear_solver =
    topd2::LinearSolverType::cg_jacobi;
  mean_heat_matrix_free_problem.operator_representation =
    topd2::LinearOperatorRepresentation::matrix_free;
  const auto mean_heat_matrix_free =
    topd2::solve_heat(mean_heat_matrix_free_problem);
  if (!close(mean_heat_direct.mean_temperature,
             mean_heat_matrix_free.mean_temperature,
             1e-9) ||
      mean_heat_direct.cell_conductivity_sensitivities.size() !=
        mean_heat_matrix_free.cell_conductivity_sensitivities.size())
    {
      std::cerr << "mean-temperature matrix-free state/adjoint mismatch\n";
      return EXIT_FAILURE;
    }
  for (unsigned int i = 0;
       i < mean_heat_direct.cell_conductivity_sensitivities.size();
       ++i)
    if (!close(mean_heat_direct.cell_conductivity_sensitivities[i],
               mean_heat_matrix_free.cell_conductivity_sensitivities[i],
               1e-8))
      {
        std::cerr << "mean-temperature matrix-free sensitivity mismatch at cell "
                  << i << '\n';
        return EXIT_FAILURE;
      }

  std::cout << "matrix-free elasticity and heat state/adjoint solves match direct\n";
  return EXIT_SUCCESS;
}
