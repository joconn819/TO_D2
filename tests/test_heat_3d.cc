#include "../Models/Heat.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/base/point.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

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
  const auto direct = topd2::solve_heat_3d(problem);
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
  bool sensitivities_match = direct.cell_gradient_energy.size() == 24 &&
    iterative.cell_gradient_energy.size() == 24 &&
    matrix_free.cell_gradient_energy.size() == 24;
  for (std::size_t i = 0; sensitivities_match && i < 24; ++i)
    sensitivities_match = std::isfinite(direct.cell_gradient_energy[i]) &&
      direct.cell_gradient_energy[i] >= 0.0 &&
      std::abs(direct.cell_gradient_energy[i] - iterative.cell_gradient_energy[i]) <
        1e-9 * std::max(1.0, direct.cell_gradient_energy[i]);
  for (std::size_t i = 0; sensitivities_match && i < 24; ++i)
    sensitivities_match = std::isfinite(matrix_free.cell_gradient_energy[i]) &&
      std::abs(direct.cell_gradient_energy[i] - matrix_free.cell_gradient_energy[i]) <
        1e-9 * std::max(1.0, direct.cell_gradient_energy[i]);
  if (direct.dofs == 0 || !(direct.compliance > 0.0) ||
      objective_error > 1e-9 * std::max(1.0, direct.compliance) ||
      matrix_free_objective_error > 1e-9 * std::max(1.0, direct.compliance) ||
      !sensitivities_match || !rejects_matrix_free_direct ||
      !rejects_inhomogeneous_dirichlet)
    {
      std::cerr << "3D heat solve mismatch: direct=" << direct.compliance
                << ", iterative=" << iterative.compliance
                << ", matrix-free=" << matrix_free.compliance
                << ", sensitivities match=" << sensitivities_match
                << ", rejects unsupported combinations="
                << (rejects_matrix_free_direct && rejects_inhomogeneous_dirichlet)
                << '\n';
      exit_code = EXIT_FAILURE;
    }
  const auto optimized = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, use_cuda);
  const auto matrix_free_optimized = topd2::optimize_heat_volume_to_sink_3d(
    4, 3, 2, 1.0, 1.0, 0.4, 3, 1.1, 0.15, use_cuda,
    topd2::LinearSolverType::cg_jacobi, {},
    topd2::LinearOperatorRepresentation::matrix_free);
  if (optimized.final_density.size() != 24 || optimized.history.size() != 4 ||
      std::abs(optimized.final_volume_fraction - 0.4) > 1e-8 ||
      !(optimized.final_objective < optimized.initial_objective) ||
      matrix_free_optimized.final_density.size() != 24 ||
      std::abs(matrix_free_optimized.final_volume_fraction - 0.4) > 1e-8 ||
      std::abs(matrix_free_optimized.final_objective - optimized.final_objective) >
        1e-8 * std::max(1.0, optimized.final_objective))
    {
      std::cerr << "3D heat optimization check failed on "
                << (use_cuda ? "CUDA" : "Serial") << '\n';
      exit_code = EXIT_FAILURE;
    }
  if (exit_code == EXIT_SUCCESS)
    std::cout << "3D heat state, sensitivity, and optimization passed on "
              << (use_cuda ? "CUDA" : "Serial") << '\n';
  }
  Kokkos::finalize();
  return exit_code;
}
