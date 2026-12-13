#include "../Models/ElasticitySANDOptimizationCallbacks.hpp"
#include "../Models/ElasticitySANDOptimization.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>

namespace
{
  using topd2::optimizers::DenseMatrix;
  using topd2::optimizers::DenseVector;

  DenseVector shifted(const DenseVector &x, const DenseVector &direction,
                      const double scale)
  {
    DenseVector result = x;
    for (std::size_t i = 0; i < x.size(); ++i)
      result[i] += scale * direction[i];
    return result;
  }

  double max_abs(const DenseVector &values)
  {
    double result = 0.0;
    for (const double value : values)
      result = std::max(result, std::abs(value));
    return result;
  }

  DenseVector matvec(const DenseMatrix &matrix, const DenseVector &x)
  {
    DenseVector result(matrix.size(), 0.0);
    for (std::size_t row = 0; row < matrix.size(); ++row)
      for (std::size_t column = 0; column < x.size(); ++column)
        result[row] += matrix[row][column] * x[column];
    return result;
  }

  double relative_error(const DenseVector &actual, const DenseVector &expected)
  {
    DenseVector difference(actual.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
      difference[i] = actual[i] - expected[i];
    return max_abs(difference) / std::max(1.0, max_abs(expected));
  }

  bool check_multiload_callbacks()
  {
    topd2::ElasticitySANDOptions2D options;
    options.subdivisions_x = 4;
    options.subdivisions_y = 3;
    options.load_cases = {
      {"upper", 0.27, -1.3, 0.72, 0.24},
      {"lower", 0.73, 0.85, 0.28, 0.31}};
    const topd2::ElasticitySANDOperator2D model(options);
    const std::size_t cells = model.n_cells();
    const std::size_t dofs = model.n_dofs();
    const std::size_t loads = model.n_load_cases();
    const std::size_t variables = cells + loads * dofs;
    const DenseVector scales{0.63, 1.41};
    const DenseVector weights{0.27, 0.73};
    const auto callbacks = topd2::internal::make_elasticity_sand_core_callbacks(
      model, scales, weights, 0.4);

    DenseVector x(variables), direction(variables);
    for (std::size_t i = 0; i < cells; ++i)
      {
        x[i] = 0.29 + 0.043 * (i % 5) + 0.017 * (i / 5);
        direction[i] = 0.11 * std::cos(0.31 * (i + 1));
      }
    for (std::size_t i = cells; i < variables; ++i)
      {
        x[i] = 0.014 * std::sin(0.19 * (i + 2));
        direction[i] = 0.13 * std::cos(0.23 * (i + 3));
      }

    constexpr double epsilon = 1e-6;
    const auto gradient = callbacks.objective_gradient(x);
    double directional_gradient = 0.0;
    for (std::size_t i = 0; i < variables; ++i)
      directional_gradient += gradient[i] * direction[i];
    const double objective_fd =
      (callbacks.objective(shifted(x, direction, epsilon)) -
       callbacks.objective(shifted(x, direction, -epsilon))) /
      (2.0 * epsilon);
    const double objective_error = std::abs(directional_gradient - objective_fd) /
      std::max({1.0, std::abs(directional_gradient), std::abs(objective_fd)});

    const auto jacobian = callbacks.equality_jacobian(x);
    const auto equality_action = matvec(jacobian, direction);
    double sparse_row_error = 0.0;
    DenseVector density(x.begin(), x.begin() + cells);
    for (std::size_t load = 0; load < loads; ++load)
      {
        DenseVector state(dofs), state_direction(dofs);
        for (std::size_t i = 0; i < dofs; ++i)
          {
            state[i] = scales[load] * x[cells + load * dofs + i];
            state_direction[i] = direction[cells + load * dofs + i];
          }
        const auto rows = model.assemble_residual_jacobian_rows(state, density);
        DenseVector row_action(dofs, 0.0);
        for (std::size_t row = 0; row < dofs; ++row)
          {
            unsigned int previous_column = 0;
            bool first = true;
            for (const auto &[column, value] : rows[row])
              {
                if (!first && column <= previous_column)
                  return false;
                first = false;
                previous_column = column;
                row_action[row] += value *
                  (column < cells ? direction[column] :
                   scales[load] * state_direction[column - cells]);
              }
          }
        const auto design_action = model.apply_design_jacobian(
          state, density, DenseVector(direction.begin(), direction.begin() + cells));
        const auto state_action = model.apply_state_jacobian(state_direction, density);
        for (std::size_t row = 0; row < dofs; ++row)
          sparse_row_error = std::max(sparse_row_error,
            std::abs(row_action[row] - design_action[row] -
                     scales[load] * state_action[row]));
      }
    const auto equality_plus = callbacks.equalities(shifted(x, direction, epsilon));
    const auto equality_minus = callbacks.equalities(shifted(x, direction, -epsilon));
    DenseVector equality_fd(equality_plus.size());
    for (std::size_t i = 0; i < equality_fd.size(); ++i)
      equality_fd[i] = (equality_plus[i] - equality_minus[i]) / (2.0 * epsilon);
    const double equality_error = relative_error(equality_action, equality_fd);

    double cross_state_max = 0.0;
    double shared_density_max[2] = {0.0, 0.0};
    for (std::size_t load = 0; load < loads; ++load)
      for (std::size_t row = 0; row < dofs; ++row)
        {
          const std::size_t packed_row = load * dofs + row;
          for (std::size_t other_load = 0; other_load < loads; ++other_load)
            if (other_load != load)
              for (std::size_t column = 0; column < dofs; ++column)
                cross_state_max = std::max(cross_state_max,
                  std::abs(jacobian[packed_row][cells + other_load * dofs + column]));
          for (std::size_t column = 0; column < cells; ++column)
            shared_density_max[load] = std::max(shared_density_max[load],
                                                 std::abs(jacobian[packed_row][column]));
        }
    const double objective_density_gradient_max = max_abs(
      DenseVector(gradient.begin(), gradient.begin() + cells));

    std::cout << "weighted objective directional error=" << objective_error
              << " stacked equality directional error=" << equality_error
              << " sparse row action error=" << sparse_row_error
              << " cross-state block max=" << cross_state_max
              << " shared-density block maxima=" << shared_density_max[0]
              << ", " << shared_density_max[1]
              << " objective density-gradient max=" << objective_density_gradient_max
              << '\n';
    if (objective_error > 2e-8 || equality_error > 2e-8 ||
        sparse_row_error > 2e-10 ||
        cross_state_max != 0.0 || shared_density_max[0] == 0.0 ||
        shared_density_max[1] == 0.0 || objective_density_gradient_max != 0.0)
      {
        std::cerr << "multi-load packed optimizer callback check failed\n";
        return false;
      }
    return true;
  }

  bool check_initial_density_options()
  {
    topd2::ElasticitySANDOptimizationOptions2D options;
    options.problem.subdivisions_x = 4;
    options.problem.subdivisions_y = 3;
    options.maximum_iterations = 1;
    options.maximum_volume_fraction = 0.4;
    const std::size_t cells = 12;
    options.initial_density.resize(cells);
    for (std::size_t i = 0; i < cells; ++i)
      options.initial_density[i] = 0.29 + 0.004 * (i % 4);

    const auto custom_start = topd2::optimize_elasticity_sand_2d(options);
    if (!std::isfinite(custom_start.initial_compliance) ||
        custom_start.initial_compliance <= 0.0 ||
        custom_start.final_pde_residual_inf > 1e-8)
      {
        std::cerr << "custom initial density was not accepted as a feasible SAND start\n";
        return false;
      }
    auto uniform_options = options;
    uniform_options.initial_density.clear();
    const auto uniform_start =
      topd2::optimize_elasticity_sand_2d(uniform_options);
    if (!(custom_start.initial_compliance >
          1.01 * uniform_start.initial_compliance))
      {
        std::cerr << "custom density did not change the SAND initial state\n";
        return false;
      }

    const auto rejects = [](topd2::ElasticitySANDOptimizationOptions2D bad) {
      try
        {
          (void)topd2::optimize_elasticity_sand_2d(bad);
        }
      catch (const std::invalid_argument &)
        {
          return true;
        }
      return false;
    };
    auto bad = options;
    bad.initial_density.pop_back();
    if (!rejects(bad))
      return false;
    bad = options;
    bad.initial_density[0] = bad.problem.minimum_density - 1e-4;
    if (!rejects(bad))
      return false;
    bad = options;
    bad.initial_density[0] = 1.01;
    if (!rejects(bad))
      return false;
    bad = options;
    bad.initial_density[0] = std::numeric_limits<double>::quiet_NaN();
    if (!rejects(bad))
      return false;
    bad = options;
    std::fill(bad.initial_density.begin(), bad.initial_density.end(), 0.5);
    if (!rejects(bad))
      return false;
    return true;
  }
}

int main()
{
  try
    {
      return check_multiload_callbacks() && check_initial_density_options() ?
        0 : 1;
    }
  catch (const std::exception &error)
    {
      std::cerr << "exception: " << error.what() << '\n';
      return 1;
    }
}
