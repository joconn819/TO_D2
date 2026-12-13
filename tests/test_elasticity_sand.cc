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

  double relative_scalar_error(const double actual, const double expected)
  {
    return std::abs(actual - expected) /
      std::max({1e-12, std::abs(actual), std::abs(expected)});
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
                  const std::string &label,
                  const unsigned int state_variant)
  {
    const topd2::ElasticitySANDOperator2D model(options);
    const std::size_t dofs = model.n_dofs();
    const std::size_t cells = model.n_cells();
    Vector displacement(dofs), state_direction(dofs), residual_direction(dofs);
    Vector density(cells), design_direction(cells);
    for (std::size_t i = 0; i < dofs; ++i)
      {
        displacement[i] = (state_variant == 0 ? 0.006 : 0.009) *
          std::sin(0.37 * (i + 1 + 3 * state_variant)) +
          (state_variant == 0 ? 0.0 : 0.002 * std::cos(0.17 * (i + 1)));
        state_direction[i] = std::cos(0.23 * (i + 2 + state_variant));
        residual_direction[i] = std::sin(0.19 * (i + 3 + 2 * state_variant));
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

    constexpr double ks_parameter = 18.0;
    const auto stress = model.evaluate_ks_maximum_von_mises(
      displacement, density, ks_parameter);
    const auto stress_state_plus = model.evaluate_ks_maximum_von_mises(
      perturbed(displacement, state_direction, epsilon), density,
      ks_parameter);
    const auto stress_state_minus = model.evaluate_ks_maximum_von_mises(
      perturbed(displacement, state_direction, -epsilon), density,
      ks_parameter);
    const double stress_state_fd =
      (stress_state_plus.value - stress_state_minus.value) / (2.0 * epsilon);
    const double stress_state_directional =
      dot(stress.displacement_gradient, state_direction);
    const double stress_state_error = relative_scalar_error(
      stress_state_directional, stress_state_fd);

    const auto stress_design_plus = model.evaluate_ks_maximum_von_mises(
      displacement, perturbed(density, design_direction, epsilon),
      ks_parameter);
    const auto stress_design_minus = model.evaluate_ks_maximum_von_mises(
      displacement, perturbed(density, design_direction, -epsilon),
      ks_parameter);
    const double stress_design_fd =
      (stress_design_plus.value - stress_design_minus.value) /
      (2.0 * epsilon);
    const double stress_design_directional =
      dot(stress.density_gradient, design_direction);
    const double stress_design_error = relative_scalar_error(
      stress_design_directional, stress_design_fd);
    if (stress.quadrature_sample_count != 4 * cells)
      {
        std::cerr << label << " elasticity SAND stress sample count mismatch\n";
        return false;
      }

    constexpr double finite_difference_tolerance = 2e-8;
    constexpr double transpose_tolerance = 2e-12;
    std::cout << label << ": state FD=" << state_fd_error
              << " design FD=" << design_fd_error
              << " state transpose=" << state_transpose_error
              << " design transpose=" << design_transpose_error
              << " KS state FD=" << stress_state_error
              << " KS design FD=" << stress_design_error << '\n';
    if (state_fd_error > finite_difference_tolerance ||
        design_fd_error > finite_difference_tolerance ||
        state_transpose_error > transpose_tolerance ||
        design_transpose_error > transpose_tolerance ||
        stress_state_error > 2e-6 || stress_design_error > 2e-6)
      {
        std::cerr << label << " elasticity SAND derivative check failed\n";
        return false;
      }
    return true;
  }

  bool check_multiload_case()
  {
    topd2::ElasticitySANDOptions2D options;
    options.subdivisions_x = 4;
    options.subdivisions_y = 3;
    options.load_cases = {
      {"upper-down", 0.5, -1.3, 0.72, 0.24},
      {"lower-right", 0.5, 0.85, 0.28, 0.31}};
    const topd2::ElasticitySANDOperator2D model(options);
    const std::size_t dofs = model.n_dofs();
    const std::size_t cells = model.n_cells();
    Vector density(cells), design_direction(cells), state_direction(dofs),
      residual_direction(dofs);
    for (std::size_t i = 0; i < cells; ++i)
      {
        density[i] = 0.31 + 0.047 * (i % 6) + 0.013 * (i / 6);
        design_direction[i] = 0.12 * std::cos(0.37 * (i + 1));
      }
    for (std::size_t i = 0; i < dofs; ++i)
      {
        state_direction[i] = std::cos(0.21 * (i + 2));
        residual_direction[i] = std::sin(0.17 * (i + 4));
      }

    constexpr double epsilon = 2e-6;
    constexpr double finite_difference_tolerance = 2e-8;
    constexpr double transpose_tolerance = 2e-12;
    for (unsigned int load = 0; load < model.n_load_cases(); ++load)
      {
        Vector displacement(dofs);
        for (std::size_t i = 0; i < dofs; ++i)
          displacement[i] = load == 0 ?
            0.005 * std::sin(0.29 * (i + 1)) :
            0.011 * std::cos(0.33 * (i + 2)) +
              0.003 * std::sin(0.11 * (i + 5));

        const auto state_plus = model.residual(
          perturbed(displacement, state_direction, epsilon), density, load);
        const auto state_minus = model.residual(
          perturbed(displacement, state_direction, -epsilon), density, load);
        Vector state_fd(dofs);
        for (std::size_t i = 0; i < dofs; ++i)
          state_fd[i] = (state_plus[i] - state_minus[i]) / (2.0 * epsilon);
        const auto state_action = model.apply_state_jacobian(
          state_direction, density);
        const double state_fd_error = relative_max_error(state_fd, state_action);

        const auto design_plus = model.residual(
          displacement, perturbed(density, design_direction, epsilon), load);
        const auto design_minus = model.residual(
          displacement, perturbed(density, design_direction, -epsilon), load);
        Vector design_fd(dofs);
        for (std::size_t i = 0; i < dofs; ++i)
          design_fd[i] = (design_plus[i] - design_minus[i]) /
            (2.0 * epsilon);
        const auto design_action = model.apply_design_jacobian(
          displacement, density, design_direction);
        const double design_fd_error = relative_max_error(
          design_fd, design_action);

        const auto state_transpose = model.apply_state_jacobian_transpose(
          residual_direction, density);
        const double state_pairing = dot(residual_direction, state_action);
        const double state_transpose_pairing =
          dot(state_transpose, state_direction);
        const double state_transpose_error = std::abs(
          state_pairing - state_transpose_pairing) /
          std::max({1.0, std::abs(state_pairing),
                    std::abs(state_transpose_pairing)});

        const auto design_transpose = model.apply_design_jacobian_transpose(
          displacement, density, residual_direction);
        const double design_pairing = dot(residual_direction, design_action);
        const double design_transpose_pairing =
          dot(design_transpose, design_direction);
        const double design_transpose_error = std::abs(
          design_pairing - design_transpose_pairing) /
          std::max({1.0, std::abs(design_pairing),
                    std::abs(design_transpose_pairing)});

        std::cout << options.load_cases[load].name
                  << ": indexed state FD=" << state_fd_error
                  << " design FD=" << design_fd_error
                  << " state transpose=" << state_transpose_error
                  << " design transpose=" << design_transpose_error << '\n';
        if (state_fd_error > finite_difference_tolerance ||
            design_fd_error > finite_difference_tolerance ||
            state_transpose_error > transpose_tolerance ||
            design_transpose_error > transpose_tolerance)
          {
            std::cerr << options.load_cases[load].name
                      << " multi-load derivative check failed\n";
            return false;
          }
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

      if (!check_case(first, "4x3 centered clipped patch state A", 0) ||
          !check_case(first, "4x3 centered clipped patch state B", 1) ||
          !check_case(second, "3x2 shifted-domain off-center patch state A", 0) ||
          !check_case(second, "3x2 shifted-domain off-center patch state B", 1))
        return 1;
      if (!check_multiload_case())
        return 1;
      std::cout << "Elasticity SAND Jacobian, transpose, and KS stress checks passed\n";
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
