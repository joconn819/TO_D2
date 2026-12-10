#include "../Models/HeatSAND.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace
{
  double dot(const std::vector<double> &left,
             const std::vector<double> &right)
  {
    double result = 0.0;
    for (std::size_t i = 0; i < left.size(); ++i)
      result += left[i] * right[i];
    return result;
  }

  double max_abs_difference(const std::vector<double> &left,
                            const std::vector<double> &right)
  {
    double result = 0.0;
    for (std::size_t i = 0; i < left.size(); ++i)
      result = std::max(result, std::abs(left[i] - right[i]));
    return result;
  }

  bool check_nand_equilibrium(const unsigned int degree,
                             const std::vector<double> &density)
  {
    constexpr double solid_conductivity = 2.0;
    constexpr double minimum_conductivity_ratio = 1e-3;
    constexpr double penalty = 2.0;
    topd2::HeatProblem nand_problem;
    nand_problem.subdivisions_x = 2;
    nand_problem.subdivisions_y = 2;
    nand_problem.polynomial_degree = degree;
    nand_problem.conductivity = solid_conductivity;
    nand_problem.source = [](const dealii::Point<2> &point) {
      return 1.0 + point[0] + 0.5 * point[1];
    };
    nand_problem.boundaries = {
      {0, topd2::HeatBoundaryType::dirichlet,
       [](const dealii::Point<2> &) { return 0.0; }},
      {1, topd2::HeatBoundaryType::flux,
       [](const dealii::Point<2> &) { return 0.25; }},
      {2, topd2::HeatBoundaryType::insulated, {}},
      {3, topd2::HeatBoundaryType::insulated, {}}};

    // Use full material density for the independent equilibrium check. The
    // separate directional checks below exercise nonuniform interpolated rho.
    const std::vector<double> solid_density(density.size(), 1.0);

    const auto default_result = topd2::solve_heat(nand_problem);
    if (!default_result.state_solution.empty())
      {
        std::cerr << "NAND heat solve retained a state when not requested\n";
        return false;
      }

    nand_problem.return_state_solution = true;
    const auto nand = topd2::solve_heat(nand_problem);
    if (nand.state_solution.size() != nand.dofs)
      {
        std::cerr << "NAND heat solve did not return its requested state\n";
        return false;
      }

    auto sand_problem = nand_problem;
    sand_problem.cell_conductivity.clear();
    const topd2::HeatSANDOperator2D sand(
      sand_problem, topd2::MaterialInterpolation::simp, penalty, 0.0,
      minimum_conductivity_ratio);
    const auto residual = sand.residual(nand.state_solution, solid_density);
    const double max_residual = max_abs_difference(
      residual, std::vector<double>(residual.size(), 0.0));
    if (max_residual > 1e-8)
      {
        std::cerr << "Q" << degree << " SAND heat residual at NAND state is "
                  << max_residual << '\n';
        return false;
      }
    std::cout << "Q" << degree << " NAND state gives SAND residual "
              << max_residual << '\n';
    return true;
  }
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    topd2::HeatProblem problem;
    problem.subdivisions_x = 2;
    problem.subdivisions_y = 2;
    problem.conductivity = 2.0;
    problem.source = [](const dealii::Point<2> &point) {
      return 1.0 + point[0] + 0.5 * point[1];
    };
    problem.boundaries = {
      {0, topd2::HeatBoundaryType::dirichlet,
       [](const dealii::Point<2> &) { return 0.0; }},
      {1, topd2::HeatBoundaryType::flux,
       [](const dealii::Point<2> &) { return 0.25; }},
      {2, topd2::HeatBoundaryType::insulated, {}},
      {3, topd2::HeatBoundaryType::insulated, {}}};

    const topd2::HeatSANDOperator2D op(
      problem, topd2::MaterialInterpolation::simp, 2.0, 0.0, 1e-3);
    std::vector<double> temperature(op.n_dofs());
    std::vector<double> state_direction(op.n_dofs());
    std::vector<double> residual_direction(op.n_dofs());
    for (std::size_t i = 0; i < temperature.size(); ++i)
      {
        temperature[i] = 0.2 + 0.03 * i;
        state_direction[i] = -0.3 + 0.017 * i;
        residual_direction[i] = 0.11 - 0.009 * i;
      }
    std::vector<double> density{0.55, 0.72, 0.83, 0.64};
    const std::vector<double> design_direction{0.2, -0.15, 0.1, -0.12};

    const bool equilibrium_checks_pass =
      check_nand_equilibrium(1, density) &&
      check_nand_equilibrium(2, density);

    const auto state_product =
      op.apply_state_jacobian(state_direction, density);
    const auto state_transpose =
      op.apply_state_jacobian_transpose(residual_direction, density);
    const double state_scale = std::max(
      1.0, std::max(std::abs(dot(residual_direction, state_product)),
                    std::abs(dot(state_transpose, state_direction))));
    const double state_transpose_error = std::abs(
      dot(residual_direction, state_product) -
      dot(state_transpose, state_direction)) / state_scale;

    const auto design_product = op.apply_design_jacobian(
      temperature, density, design_direction);
    const auto design_transpose = op.apply_design_jacobian_transpose(
      temperature, density, residual_direction);
    const double design_scale = std::max(
      1.0, std::max(std::abs(dot(residual_direction, design_product)),
                    std::abs(dot(design_transpose, design_direction))));
    const double design_transpose_error = std::abs(
      dot(residual_direction, design_product) -
      dot(design_transpose, design_direction)) / design_scale;

    constexpr double epsilon = 1e-7;
    auto perturbed_temperature = temperature;
    for (std::size_t i = 0; i < temperature.size(); ++i)
      perturbed_temperature[i] += epsilon * state_direction[i];
    const auto residual = op.residual(temperature, density);
    const auto perturbed_state_residual =
      op.residual(perturbed_temperature, density);
    std::vector<double> state_difference(residual.size());
    for (std::size_t i = 0; i < residual.size(); ++i)
      state_difference[i] =
        (perturbed_state_residual[i] - residual[i]) / epsilon;

    auto perturbed_density = density;
    for (std::size_t i = 0; i < density.size(); ++i)
      perturbed_density[i] += epsilon * design_direction[i];
    const auto perturbed_design_residual =
      op.residual(temperature, perturbed_density);
    std::vector<double> design_difference(residual.size());
    for (std::size_t i = 0; i < residual.size(); ++i)
      design_difference[i] =
        (perturbed_design_residual[i] - residual[i]) / epsilon;

    const double state_fd_error =
      max_abs_difference(state_product, state_difference) /
      std::max(1.0, max_abs_difference(state_difference,
                                       std::vector<double>(state_difference.size(), 0.0)));
    const double design_fd_error =
      max_abs_difference(design_product, design_difference) /
      std::max(1.0, max_abs_difference(design_difference,
                                       std::vector<double>(design_difference.size(), 0.0)));

    if (!equilibrium_checks_pass || state_transpose_error > 1e-11 ||
        design_transpose_error > 1e-11 || state_fd_error > 1e-8 ||
        design_fd_error > 1e-6)
      std::cerr << "SAND derivative check failed: state transpose="
                << state_transpose_error << ", design transpose="
                << design_transpose_error << ", state FD=" << state_fd_error
                << ", design FD=" << design_fd_error << '\n';
    else
      {
        std::cout << "2D heat SAND residual Jacobian actions passed\n";
        result = EXIT_SUCCESS;
      }
  }
  Kokkos::finalize();
  return result;
}
