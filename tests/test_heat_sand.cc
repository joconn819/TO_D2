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
    nand_problem.boundaries.push_back(
      {4, topd2::HeatBoundaryType::dirichlet,
       [](const dealii::Point<2> &) { return 0.0; }});
    nand_problem.boundary_id_selector =
      [](const dealii::Point<2> &point, const unsigned int geometric_id) {
        return geometric_id == 0 && point[1] >= 0.25 && point[1] <= 0.75 ?
          4u : geometric_id;
      };
    nand_problem.mean_temperature_region = {
      "hot-half", 0.25, 0.875, 0.2, 0.8};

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
    topd2::HeatResponseConstraint mean_temperature_constraint;
    mean_temperature_constraint.name = "hot-half";
    mean_temperature_constraint.lower = {0.25, 0.2, 0.0};
    mean_temperature_constraint.upper = {0.875, 0.8, 1.0};
    mean_temperature_constraint.upper_bound = 0.75 * nand.mean_temperature;
    mean_temperature_constraint.scale = nand.mean_temperature;
    const auto response = sand.evaluate_compliance_and_volume(
      nand.state_solution, solid_density, 0.4,
      &mean_temperature_constraint);
    if (std::abs(response.thermal_compliance - nand.compliance) >
          1e-10 * std::max(1.0, std::abs(nand.compliance)) ||
        std::abs(response.volume_constraint_residual - 0.6) > 1e-14 ||
        response.thermal_compliance_temperature_gradient.size() !=
          nand.state_solution.size() ||
        response.volume_density_gradient.size() != solid_density.size() ||
        std::abs(response.mean_temperature - nand.mean_temperature) > 1e-10 ||
        response.mean_temperature_temperature_gradient.size() !=
          nand.state_solution.size() ||
        response.mean_temperature_density_gradient.size() != solid_density.size())
      {
        std::cerr << "Q" << degree
                  << " SAND objective/volume responses disagree with NAND\n";
        return false;
      }
    std::vector<double> state_direction(nand.state_solution.size(), 0.0);
    for (std::size_t i = 0; i < state_direction.size(); ++i)
      state_direction[i] = 0.13 - 0.007 * i;
    constexpr double epsilon = 1e-7;
    auto temperature_plus = nand.state_solution;
    auto temperature_minus = nand.state_solution;
    for (std::size_t i = 0; i < state_direction.size(); ++i)
      {
        temperature_plus[i] += epsilon * state_direction[i];
        temperature_minus[i] -= epsilon * state_direction[i];
      }
    const auto response_temperature_plus =
      sand.evaluate_compliance_and_volume(
        temperature_plus, solid_density, 0.4,
        &mean_temperature_constraint);
    const auto response_temperature_minus =
      sand.evaluate_compliance_and_volume(
        temperature_minus, solid_density, 0.4,
        &mean_temperature_constraint);
    const double objective_state_fd =
      (response_temperature_plus.thermal_compliance -
       response_temperature_minus.thermal_compliance) / (2.0 * epsilon);
    const double mean_temperature_state_fd =
      (response_temperature_plus.mean_temperature_constraint_residual -
       response_temperature_minus.mean_temperature_constraint_residual) /
      (2.0 * epsilon);
    std::vector<double> density_direction{0.2, -0.15, 0.1, -0.12};
    auto density_plus = density;
    auto density_minus = density;
    for (std::size_t i = 0; i < density.size(); ++i)
      {
        density_plus[i] += epsilon * density_direction[i];
        density_minus[i] -= epsilon * density_direction[i];
      }
    const auto response_density_plus = sand.evaluate_compliance_and_volume(
      nand.state_solution, density_plus, 0.4,
      &mean_temperature_constraint);
    const auto response_density_minus = sand.evaluate_compliance_and_volume(
      nand.state_solution, density_minus, 0.4,
      &mean_temperature_constraint);
    const double objective_density_fd =
      (response_density_plus.thermal_compliance -
       response_density_minus.thermal_compliance) / (2.0 * epsilon);
    const double volume_density_fd =
      (response_density_plus.volume_constraint_residual -
       response_density_minus.volume_constraint_residual) / (2.0 * epsilon);
    const double mean_temperature_density_fd =
      (response_density_plus.mean_temperature_constraint_residual -
       response_density_minus.mean_temperature_constraint_residual) /
      (2.0 * epsilon);
    if (std::abs(objective_state_fd - dot(
          response.thermal_compliance_temperature_gradient,
          state_direction)) > 1e-8 ||
        std::abs(mean_temperature_state_fd - dot(
          response.mean_temperature_temperature_gradient,
          state_direction)) > 1e-8 ||
        std::abs(mean_temperature_density_fd - dot(
          response.mean_temperature_density_gradient,
          density_direction)) > 1e-12 ||
        std::abs(dot(response.volume_temperature_gradient, state_direction)) >
          1e-14 || std::abs(objective_density_fd - dot(
            response.thermal_compliance_density_gradient,
            density_direction)) > 1e-10 ||
        std::abs(volume_density_fd - dot(
          response.volume_density_gradient, density_direction)) > 1e-9)
      {
        std::cerr << "Q" << degree
                  << " SAND objective/volume partial check failed\n";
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
    problem.boundaries.push_back(
      {4, topd2::HeatBoundaryType::dirichlet,
       [](const dealii::Point<2> &) { return 0.0; }});
    problem.boundary_id_selector =
      [](const dealii::Point<2> &point, const unsigned int geometric_id) {
        return geometric_id == 0 && point[1] >= 0.25 && point[1] <= 0.75 ?
          4u : geometric_id;
      };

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
