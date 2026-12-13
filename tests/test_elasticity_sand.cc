#include "../Models/ElasticitySAND.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
  using Vector = std::vector<double>;

  double dot(const Vector &left, const Vector &right)
  {
    if (left.size() != right.size())
      throw std::invalid_argument("dot-product vector size mismatch");
    double value = 0.0;
    for (std::size_t i = 0; i < left.size(); ++i)
      value += left[i] * right[i];
    return value;
  }

  double max_abs(const Vector &values)
  {
    double value = 0.0;
    for (const double item : values)
      value = std::max(value, std::abs(item));
    return value;
  }

  double relative_max_error(const Vector &actual, const Vector &expected)
  {
    if (actual.size() != expected.size())
      throw std::invalid_argument("comparison vector size mismatch");
    double error = 0.0;
    for (std::size_t i = 0; i < actual.size(); ++i)
      error = std::max(error, std::abs(actual[i] - expected[i]));
    return error / std::max(1.0, max_abs(expected));
  }

  Vector perturbed(const Vector &base,
                   const Vector &direction,
                   const double scale)
  {
    if (base.size() != direction.size())
      throw std::invalid_argument("perturbation vector size mismatch");
    Vector result(base.size());
    for (std::size_t i = 0; i < base.size(); ++i)
      result[i] = base[i] + scale * direction[i];
    return result;
  }

  bool check_case(const topd2::ElasticitySANDOptions2D &options,
                  const std::string &label)
  {
    const topd2::ElasticitySANDOperator2D model(options);
    const std::size_t dofs = model.n_dofs();
    const std::size_t cells = model.n_cells();
    Vector displacement(dofs), state_direction(dofs), residual_direction(dofs);
    Vector density(cells), design_direction(cells);
    for (std::size_t i = 0; i < dofs; ++i)
      {
        displacement[i] = 0.006 * std::sin(0.37 * (i + 1));
        state_direction[i] = std::cos(0.23 * (i + 2));
        residual_direction[i] = std::sin(0.19 * (i + 3));
      }
    for (std::size_t i = 0; i < cells; ++i)
      {
        density[i] = 0.43 + 0.035 * (i % 7);
        design_direction[i] = 0.11 * std::cos(0.41 * (i + 1));
      }

    constexpr double epsilon = 2e-6;
    const auto state_plus = model.residual(
      perturbed(displacement, state_direction, epsilon), density);
    const auto state_minus = model.residual(
      perturbed(displacement, state_direction, -epsilon), density);
    Vector state_fd(dofs);
    for (std::size_t i = 0; i < dofs; ++i)
      state_fd[i] = (state_plus[i] - state_minus[i]) / (2.0 * epsilon);
    const auto state_action = model.apply_state_jacobian(
      state_direction, density);
    const double state_fd_error = relative_max_error(state_fd, state_action);

    const auto density_plus = model.residual(
      displacement, perturbed(density, design_direction, epsilon));
    const auto density_minus = model.residual(
      displacement, perturbed(density, design_direction, -epsilon));
    Vector design_fd(dofs);
    for (std::size_t i = 0; i < dofs; ++i)
      design_fd[i] = (density_plus[i] - density_minus[i]) /
        (2.0 * epsilon);
    const auto design_action = model.apply_design_jacobian(
      displacement, density, design_direction);
    const double design_fd_error = relative_max_error(
      design_fd, design_action);

    const auto state_transpose_action =
      model.apply_state_jacobian_transpose(residual_direction, density);
    const double state_transpose_error = std::abs(
      dot(residual_direction, state_action) -
      dot(state_transpose_action, state_direction)) /
      std::max({1.0, std::abs(dot(residual_direction, state_action)),
                std::abs(dot(state_transpose_action, state_direction))});

    const auto design_transpose_action =
      model.apply_design_jacobian_transpose(
        displacement, density, residual_direction);
    const double design_transpose_error = std::abs(
      dot(residual_direction, design_action) -
      dot(design_transpose_action, design_direction)) /
      std::max({1.0, std::abs(dot(residual_direction, design_action)),
                std::abs(dot(design_transpose_action, design_direction))});

    constexpr double finite_difference_tolerance = 2e-8;
    constexpr double transpose_tolerance = 2e-12;
    std::cout << label << ": state FD=" << state_fd_error
              << " design FD=" << design_fd_error
              << " state transpose=" << state_transpose_error
              << " design transpose=" << design_transpose_error << '\n';
    if (state_fd_error > finite_difference_tolerance ||
        design_fd_error > finite_difference_tolerance ||
        state_transpose_error > transpose_tolerance ||
        design_transpose_error > transpose_tolerance)
      {
        std::cerr << label << " elasticity SAND derivative check failed\n";
        return false;
      }
    return true;
  }
}

int main()
{
  try
    {
      topd2::ElasticitySANDOptions2D first;
      first.subdivisions_x = 4;
      first.subdivisions_y = 3;
      first.young_modulus = 2.3;
      first.poisson_ratio = 0.28;
      first.simp_penalty = 2.7;
      first.minimum_stiffness_ratio = 2e-4;
      first.vertical_resultant = -1.4;
      first.load_patch_center_y = 0.5;
      first.load_patch_width_y = 0.31;

      topd2::ElasticitySANDOptions2D second;
      second.subdivisions_x = 3;
      second.subdivisions_y = 2;
      second.domain = {1.2, -0.4, 3.1, 1.3};
      second.young_modulus = 0.7;
      second.poisson_ratio = 0.22;
      second.simp_penalty = 3.0;
      second.minimum_stiffness_ratio = 1e-3;
      second.vertical_resultant = 0.85;
      second.load_patch_center_y = 0.37;
      second.load_patch_width_y = 0.42;

      if (!check_case(first, "4x3 centered clipped patch") ||
          !check_case(second, "3x2 shifted-domain off-center patch"))
        return 1;
      std::cout << "Elasticity SAND Jacobian and transpose checks passed\n";
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
