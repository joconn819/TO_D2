#include "HeatSANDOptimization.hpp"

#include "Material.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace topd2
{
  namespace
  {
    std::vector<double> solve_dense_system(optimizers::DenseMatrix matrix,
                                           std::vector<double> rhs)
    {
      const std::size_t size = rhs.size();
      if (matrix.size() != size)
        throw std::invalid_argument("SAND state-restoration system is not square");
      for (const auto &row : matrix)
        if (row.size() != size)
          throw std::invalid_argument("SAND state-restoration system is not square");
      for (std::size_t pivot = 0; pivot < size; ++pivot)
        {
          std::size_t selected = pivot;
          for (std::size_t row = pivot + 1; row < size; ++row)
            if (std::abs(matrix[row][pivot]) >
                std::abs(matrix[selected][pivot]))
              selected = row;
          if (std::abs(matrix[selected][pivot]) < 1e-14)
            throw std::runtime_error(
              "SAND state-restoration Jacobian is singular");
          std::swap(matrix[pivot], matrix[selected]);
          std::swap(rhs[pivot], rhs[selected]);
          const double diagonal = matrix[pivot][pivot];
          for (std::size_t column = pivot; column < size; ++column)
            matrix[pivot][column] /= diagonal;
          rhs[pivot] /= diagonal;
          for (std::size_t row = 0; row < size; ++row)
            if (row != pivot)
              {
                const double factor = matrix[row][pivot];
                for (std::size_t column = pivot; column < size; ++column)
                  matrix[row][column] -= factor * matrix[pivot][column];
                rhs[row] -= factor * rhs[pivot];
              }
        }
      return rhs;
    }

    HeatProblem make_sand_heat_problem(
      const HeatSANDOptimizationOptions2D &options,
      const std::vector<double> &cell_conductivity)
    {
      HeatProblem problem;
      problem.subdivisions_x = options.subdivisions_x;
      problem.subdivisions_y = options.subdivisions_y;
      problem.polynomial_degree = 1;
      problem.domain = options.domain;
      problem.conductivity = options.conductivity;
      problem.source = [source = options.heat_source](const dealii::Point<2> &) {
        return source;
      };
      problem.cell_conductivity = cell_conductivity;
      problem.boundaries = {
        {0, HeatBoundaryType::insulated, {}},
        {1, HeatBoundaryType::insulated, {}},
        {2, HeatBoundaryType::insulated, {}},
        {3, HeatBoundaryType::insulated, {}},
        {4, HeatBoundaryType::dirichlet,
         [](const dealii::Point<2> &) { return 0.0; }}};

      const auto &domain = options.domain;
      std::vector<std::array<double, 2>> physical_intervals;
      std::vector<double> fallback_centers;
      for (const auto &interval : heat_sink_intervals_2d(options.sink_patch))
        {
          const double lower = domain.y(interval[0]);
          const double upper = domain.y(interval[1]);
          physical_intervals.push_back({{lower, upper}});
          bool has_selected_face = false;
          for (unsigned int j = 0; j < options.subdivisions_y; ++j)
            {
              const double y = domain.y((j + 0.5) / options.subdivisions_y);
              has_selected_face = has_selected_face ||
                (y >= lower && y <= upper);
            }
          if (!has_selected_face)
            {
              const unsigned int nearest = std::min(
                options.subdivisions_y - 1,
                static_cast<unsigned int>(std::max(
                  0.0, std::floor(0.5 * (interval[0] + interval[1]) *
                                  options.subdivisions_y))));
              fallback_centers.push_back(domain.y(
                (nearest + 0.5) / options.subdivisions_y));
            }
        }
      problem.boundary_id_selector = [physical_intervals = std::move(physical_intervals),
                                      fallback_centers = std::move(fallback_centers)](
        const dealii::Point<2> &point, const unsigned int geometric_id) {
        if (geometric_id != 0)
          return geometric_id;
        const bool inside = std::any_of(
          physical_intervals.begin(), physical_intervals.end(),
          [&point](const auto &interval) {
            return point[1] >= interval[0] && point[1] <= interval[1];
          });
        const bool nearest_fallback = std::any_of(
          fallback_centers.begin(), fallback_centers.end(),
          [&point](const double center) {
            return std::abs(point[1] - center) <= 1e-12;
          });
        return inside || nearest_fallback ? 4u : geometric_id;
      };
      return problem;
    }

    std::vector<double> physical_conductivity(
      const std::size_t count, const double rho,
      const HeatSANDOptimizationOptions2D &options)
    {
      const double void_k = options.minimum_conductivity_ratio * options.conductivity;
      const double value = material_stiffness(
        rho, options.conductivity, void_k, options.penalty,
        options.ramp_parameter, options.interpolation);
      return std::vector<double>(count, value);
    }
  }

  HeatSANDOptimizationResult2D optimize_heat_sand_volume_to_sink_2d(
    const HeatSANDOptimizationOptions2D &options)
  {
    const std::size_t cells = static_cast<std::size_t>(options.subdivisions_x) *
                              options.subdivisions_y;
    if (options.subdivisions_x == 0 || options.subdivisions_y == 0 || cells > 128)
      throw std::invalid_argument("heat SAND requires a positive mesh with at most 128 cells");
    validate_heat_sink_patch_2d(options.sink_patch);
    if (!(options.domain.is_valid() && std::isfinite(options.conductivity) &&
          options.conductivity > 0.0 && std::isfinite(options.heat_source) &&
          options.heat_source > 0.0 &&
          std::isfinite(options.maximum_volume_fraction) &&
          options.maximum_volume_fraction > options.minimum_density &&
          options.maximum_volume_fraction <= 1.0 &&
          std::isfinite(options.minimum_density) && options.minimum_density > 0.0 &&
          std::isfinite(options.minimum_conductivity_ratio) &&
          options.minimum_conductivity_ratio > 0.0 &&
          options.minimum_conductivity_ratio < 1.0 &&
          std::isfinite(options.penalty) && options.penalty > 0.0 &&
          std::isfinite(options.ramp_parameter) && options.ramp_parameter >= 0.0 &&
          options.maximum_iterations > 0))
      throw std::invalid_argument("invalid heat SAND volume-to-sink options");
    if (options.has_mean_temperature_constraint)
      {
        const auto &constraint = options.mean_temperature_constraint;
        if (constraint.type != "mean_temperature" ||
            constraint.name.empty() ||
            !(std::isfinite(constraint.upper_bound) &&
              std::isfinite(constraint.scale) && constraint.scale > 0.0))
          throw std::invalid_argument(
            "invalid heat SAND mean-temperature constraint");
        for (unsigned int axis = 0; axis < 2; ++axis)
          if (!(std::isfinite(constraint.lower[axis]) &&
                std::isfinite(constraint.upper[axis]) &&
                0.0 <= constraint.lower[axis] &&
                constraint.lower[axis] < constraint.upper[axis] &&
                constraint.upper[axis] <= 1.0))
            throw std::invalid_argument(
              "heat SAND mean-temperature region must be ordered inside [0, 1]");
      }

    // Start from the feasible uniform design. One NAND solve provides a
    // consistent state vector; no state solves occur in the SQP callbacks.
    const double initial_density = options.maximum_volume_fraction;
    auto initial_problem = make_sand_heat_problem(
      options, physical_conductivity(cells, initial_density, options));
    initial_problem.return_state_solution = true;
    HeatSANDOptimizationResult2D result;
    result.initial_analysis = solve_heat(initial_problem);

    HeatProblem sand_problem = make_sand_heat_problem(
      options, std::vector<double>(cells, options.conductivity));
    HeatSANDOperator2D sand(
      sand_problem, options.interpolation, options.penalty,
      options.ramp_parameter, options.minimum_conductivity_ratio);
    if (options.has_mean_temperature_constraint)
      {
        const auto initial_response = sand.evaluate_compliance_and_volume(
          result.initial_analysis.state_solution,
          std::vector<double>(cells, initial_density),
          options.maximum_volume_fraction,
          &options.mean_temperature_constraint);
        result.initial_mean_temperature_constraint_residual =
          initial_response.mean_temperature_constraint_residual;
      }
    const std::size_t dofs = sand.n_dofs();
    const std::size_t variables = cells + dofs;
    const std::size_t equalities = dofs;
    const auto infinity_norm = [](const std::vector<double> &values) {
      double norm = 0.0;
      for (const double value : values)
        norm = std::max(norm, std::abs(value));
      return norm;
    };
    // Normalize the acceptance gate by the applied thermal load scale. At a
    // zero state, free rows of the residual are exactly minus the assembled
    // source vector and prescribed rows are zero for this homogeneous sink.
    const auto zero_state_residual = sand.residual(
      std::vector<double>(dofs, 0.0),
      std::vector<double>(cells, options.maximum_volume_fraction));
    const double pde_residual_scale = std::max(
      1.0, infinity_norm(zero_state_residual));
    const double source_power = options.heat_source * options.domain.width *
                                options.domain.height;
    const double temperature_scale = std::abs(
      result.initial_analysis.compliance / source_power);
    if (!(std::isfinite(temperature_scale) && temperature_scale > 0.0))
      throw std::runtime_error(
        "heat SAND could not determine a finite temperature variable scale");
    result.temperature_variable_scale = temperature_scale;

    auto density_of = [cells](const std::vector<double> &x) {
      return std::vector<double>(x.begin(), x.begin() + cells);
    };
    // The physical temperatures are typically tens or hundreds of times
    // larger than densities. Optimize theta=T/Tref so the dense SQP sees
    // dimensionless variables with comparable scales.
    auto temperature_of = [cells, dofs, temperature_scale](
      const std::vector<double> &x) {
      std::vector<double> temperature(
        x.begin() + cells, x.begin() + cells + dofs);
      for (double &value : temperature)
        value *= temperature_scale;
      return temperature;
    };
    std::vector<double> initial(variables, initial_density);
    for (std::size_t i = 0; i < dofs; ++i)
      initial[cells + i] =
        result.initial_analysis.state_solution[i] / temperature_scale;

    optimizers::DenseEqualitySQPCallbacks callbacks;
    callbacks.objective = [&](const std::vector<double> &x) {
      return sand.evaluate_compliance_and_volume(
        temperature_of(x), density_of(x), options.maximum_volume_fraction,
        options.has_mean_temperature_constraint ?
          &options.mean_temperature_constraint : nullptr)
        .thermal_compliance;
    };
    callbacks.objective_gradient = [&](const std::vector<double> &x) {
      const auto response = sand.evaluate_compliance_and_volume(
        temperature_of(x), density_of(x), options.maximum_volume_fraction,
        options.has_mean_temperature_constraint ?
          &options.mean_temperature_constraint : nullptr);
      std::vector<double> gradient(variables, 0.0);
      std::copy(response.thermal_compliance_density_gradient.begin(),
                response.thermal_compliance_density_gradient.end(), gradient.begin());
      std::copy(response.thermal_compliance_temperature_gradient.begin(),
                response.thermal_compliance_temperature_gradient.end(),
                gradient.begin() + cells);
      for (std::size_t i = cells; i < variables; ++i)
        gradient[i] *= temperature_scale;
      return gradient;
    };
    callbacks.equalities = [&](const std::vector<double> &x) {
      return sand.residual(temperature_of(x), density_of(x));
    };
    callbacks.restore_feasibility = [&](
      const std::vector<double> &current, const std::vector<double> &trial) {
      std::vector<double> restored = trial;
      const auto current_density = density_of(current);
      const auto trial_density = density_of(trial);
      const double current_volume = std::accumulate(
        current_density.begin(), current_density.end(), 0.0) / cells;
      const double trial_volume = std::accumulate(
        trial_density.begin(), trial_density.end(), 0.0) / cells;
      if (current_volume <= options.maximum_volume_fraction &&
          trial_volume > options.maximum_volume_fraction +
            options.feasibility_tolerance)
        {
          // Interpolate along the proposed SQP segment to the volume boundary.
          // This preserves the optimizer's direction, unlike a uniform density
          // shift that could erase useful topology changes.
          const double fraction = std::max(0.0, std::min(1.0,
            (options.maximum_volume_fraction - current_volume) /
            (trial_volume - current_volume)));
          for (std::size_t i = 0; i < restored.size(); ++i)
            restored[i] = current[i] + fraction * (trial[i] - current[i]);
        }
      const auto rho = density_of(restored);
      const auto temperature = temperature_of(restored);
      const auto residual = sand.residual(temperature, rho);
      optimizers::DenseMatrix state_jacobian(
        dofs, std::vector<double>(dofs, 0.0));
      for (std::size_t column = 0; column < dofs; ++column)
        {
          std::vector<double> direction(dofs, 0.0);
          direction[column] = 1.0;
          const auto action = sand.apply_state_jacobian(direction, rho);
          for (std::size_t row = 0; row < dofs; ++row)
            state_jacobian[row][column] = action[row];
        }
      std::vector<double> rhs(residual.size());
      std::transform(residual.begin(), residual.end(), rhs.begin(),
                     [](const double value) { return -value; });
      const auto correction = solve_dense_system(std::move(state_jacobian),
                                                 std::move(rhs));
      for (std::size_t i = 0; i < dofs; ++i)
        restored[cells + i] += correction[i] / temperature_scale;
      return restored;
    };
    callbacks.equality_jacobian = [&](const std::vector<double> &x) {
      const auto rho = density_of(x);
      const auto temperature = temperature_of(x);
      optimizers::DenseMatrix jacobian(equalities,
                                       std::vector<double>(variables, 0.0));
      for (std::size_t column = 0; column < cells; ++column)
        {
          std::vector<double> direction(cells, 0.0);
          direction[column] = 1.0;
          const auto action = sand.apply_design_jacobian(
            temperature, rho, direction);
          for (std::size_t row = 0; row < equalities; ++row)
            jacobian[row][column] = action[row];
        }
      for (std::size_t column = 0; column < dofs; ++column)
        {
          std::vector<double> direction(dofs, 0.0);
          direction[column] = 1.0;
          const auto action = sand.apply_state_jacobian(direction, rho);
          for (std::size_t row = 0; row < equalities; ++row)
            jacobian[row][cells + column] =
              temperature_scale * action[row];
        }
      return jacobian;
    };
    callbacks.inequalities = [&](const std::vector<double> &x) {
      const auto response = sand.evaluate_compliance_and_volume(
        temperature_of(x), density_of(x), options.maximum_volume_fraction,
        options.has_mean_temperature_constraint ?
          &options.mean_temperature_constraint : nullptr);
      std::vector<double> values{response.volume_constraint_residual};
      if (options.has_mean_temperature_constraint)
        values.push_back(response.mean_temperature_constraint_residual);
      return values;
    };
    callbacks.inequality_jacobian = [&](const std::vector<double> &x) {
      const auto response = sand.evaluate_compliance_and_volume(
        temperature_of(x), density_of(x), options.maximum_volume_fraction,
        options.has_mean_temperature_constraint ?
          &options.mean_temperature_constraint : nullptr);
      std::vector<double> volume_row(variables, 0.0);
      std::copy(response.volume_density_gradient.begin(),
                response.volume_density_gradient.end(), volume_row.begin());
      optimizers::DenseMatrix rows{std::move(volume_row)};
      if (options.has_mean_temperature_constraint)
        {
          std::vector<double> temperature_row(variables, 0.0);
          std::copy(response.mean_temperature_temperature_gradient.begin(),
                    response.mean_temperature_temperature_gradient.end(),
                    temperature_row.begin() + cells);
          for (std::size_t i = cells; i < variables; ++i)
            temperature_row[i] *= temperature_scale;
          rows.push_back(std::move(temperature_row));
        }
      return rows;
    };

    optimizers::DenseEqualitySQPOptions sqp;
    sqp.max_iterations = options.maximum_iterations;
    // Density box bounds can require several active-set updates before the
    // QP direction is feasible. Two passes could leave an outward component,
    // forcing the line search to a zero feasible fraction at an active bound.
    sqp.max_active_set_steps = static_cast<unsigned int>(cells + 1);
    sqp.feasibility_tolerance = options.feasibility_tolerance;
    sqp.stationarity_tolerance = options.stationarity_tolerance;
    // The small dense first SAND case is deliberately conservative: the SQP
    // subproblem is only a local model of the nonlinear SIMP residual.
    sqp.maximum_step_norm = 0.05;
    // The state Jacobian restores each trial to the nonlinear equality
    // manifold, so no second-order residual growth needs to be tolerated.
    sqp.nonlinear_feasibility_allowance = 0.0;
    sqp.equality_scales.assign(equalities, 1.0);
    const auto initial_jacobian = callbacks.equality_jacobian(initial);
    for (std::size_t row = 0; row < equalities; ++row)
      {
        double row_norm = 0.0;
        for (const double value : initial_jacobian[row])
          row_norm = std::max(row_norm, std::abs(value));
        sqp.equality_scales[row] = std::max(row_norm, 1e-12);
      }
    sqp.inequality_scales.assign(
      options.has_mean_temperature_constraint ? 2 : 1, 1.0);
    std::vector<double> lower(variables, -std::numeric_limits<double>::infinity());
    std::vector<double> upper(variables, std::numeric_limits<double>::infinity());
    std::fill(lower.begin(), lower.begin() + cells, options.minimum_density);
    std::fill(upper.begin(), upper.begin() + cells, 1.0);
    const auto optimized = optimizers::minimize_dense_sand_sqp(
      std::move(initial), lower, upper, callbacks, sqp);
    result.optimizer = optimized.diagnostics;
    // Conservative numeric payload estimate: BFGS Hessian, original equality
    // Jacobian, active-constraint matrix, two KKT work matrices, and the
    // state-restoration Jacobian. DenseMatrix allocator overhead and vectors
    // are not included.
    const std::uint64_t doubles =
      static_cast<std::uint64_t>(variables) * variables +
      static_cast<std::uint64_t>(equalities) * variables +
      static_cast<std::uint64_t>(
        result.optimizer.maximum_kkt_dimension > variables ?
          result.optimizer.maximum_kkt_dimension - variables : 0) * variables +
      2ULL * result.optimizer.maximum_kkt_dimension *
        result.optimizer.maximum_kkt_dimension +
      static_cast<std::uint64_t>(dofs) * dofs;
    result.estimated_dense_numeric_bytes = doubles * sizeof(double);
    result.final_density = density_of(optimized.x);
    result.final_temperature = temperature_of(optimized.x);
    const auto final_residual = sand.residual(
      result.final_temperature, result.final_density);
    result.final_pde_residual_inf = infinity_norm(final_residual);
    result.final_volume_fraction = std::accumulate(
      result.final_density.begin(), result.final_density.end(), 0.0) /
      result.final_density.size();
    if (options.has_mean_temperature_constraint)
      {
        const auto response = sand.evaluate_compliance_and_volume(
          result.final_temperature, result.final_density,
          options.maximum_volume_fraction,
          &options.mean_temperature_constraint);
        result.final_mean_temperature = response.mean_temperature;
        result.final_mean_temperature_constraint_residual =
          response.mean_temperature_constraint_residual;
      }

    // Independent NAND verification at the final full-space density.
    auto final_problem = make_sand_heat_problem(
      options, std::vector<double>(cells, options.conductivity));
    if (options.has_mean_temperature_constraint)
      {
        const auto &constraint = options.mean_temperature_constraint;
        final_problem.mean_temperature_region = {
          constraint.name,
          options.domain.x(constraint.lower[0]),
          options.domain.x(constraint.upper[0]),
          options.domain.y(constraint.lower[1]),
          options.domain.y(constraint.upper[1])};
      }
    const double void_k = options.minimum_conductivity_ratio * options.conductivity;
    final_problem.cell_conductivity.resize(cells);
    for (std::size_t cell = 0; cell < cells; ++cell)
      final_problem.cell_conductivity[cell] = material_stiffness(
        result.final_density[cell], options.conductivity, void_k,
        options.penalty, options.ramp_parameter, options.interpolation);
    final_problem.return_state_solution = true;
    result.final_analysis = solve_heat(final_problem);
    if (result.final_analysis.state_solution.size() != result.final_temperature.size())
      throw std::runtime_error(
        "independent heat reanalysis returned a different state size");
    for (std::size_t i = 0; i < result.final_temperature.size(); ++i)
      result.final_state_reanalysis_gap_inf = std::max(
        result.final_state_reanalysis_gap_inf,
        std::abs(result.final_temperature[i] -
                 result.final_analysis.state_solution[i]));
    if (options.has_mean_temperature_constraint)
      {
        result.final_mean_temperature_reanalysis_gap = std::abs(
          result.final_mean_temperature -
          result.final_analysis.mean_temperature);
        const double tolerance = 1e-8 * std::max(
          1.0, std::abs(result.final_analysis.mean_temperature));
        if (result.final_mean_temperature_reanalysis_gap > tolerance)
          throw std::runtime_error(
            "SAND and independent NAND mean-temperature responses disagree");
        result.final_mean_temperature_constraint_residual =
          (result.final_analysis.mean_temperature -
           options.mean_temperature_constraint.upper_bound) /
          options.mean_temperature_constraint.scale;
      }

    // Dense SQP measures equality feasibility using fixed Jacobian row
    // scales. Keep its raw diagnostics, but only report convergence when the
    // original heat equations and design inequalities also pass in physical
    // units after independent NAND reanalysis.
    if (result.optimizer.converged)
      {
        const double relative_pde_residual =
          result.final_pde_residual_inf / pde_residual_scale;
        double final_state_scale = 1.0;
        for (const double value : result.final_temperature)
          final_state_scale = std::max(final_state_scale, std::abs(value));
        const double relative_state_reanalysis_gap =
          result.final_state_reanalysis_gap_inf / final_state_scale;
        const auto density_bounds = std::minmax_element(
          result.final_density.begin(), result.final_density.end());
        const bool density_is_finite = std::all_of(
          result.final_density.begin(), result.final_density.end(),
          [](const double value) { return std::isfinite(value); });
        const double density_bound_violation = density_is_finite ?
          std::max({0.0, options.minimum_density - *density_bounds.first,
                    *density_bounds.second - 1.0}) :
          std::numeric_limits<double>::infinity();

        const char *physical_stop_reason = nullptr;
        if (!(std::isfinite(relative_pde_residual) &&
              relative_pde_residual <= options.feasibility_tolerance))
          physical_stop_reason = "physical_pde_residual";
        else if (!(std::isfinite(relative_state_reanalysis_gap) &&
                   relative_state_reanalysis_gap <=
                     options.feasibility_tolerance))
          physical_stop_reason = "state_reanalysis_gap";
        else if (!(std::isfinite(result.final_volume_fraction) &&
                   result.final_volume_fraction <=
                     options.maximum_volume_fraction +
                       options.feasibility_tolerance))
          physical_stop_reason = "volume_constraint_violation";
        else if (density_bound_violation > options.feasibility_tolerance)
          physical_stop_reason = "design_bound_violation";
        else if (options.has_mean_temperature_constraint &&
                 !(std::isfinite(
                     result.final_mean_temperature_constraint_residual) &&
                   result.final_mean_temperature_constraint_residual <=
                     options.feasibility_tolerance))
          physical_stop_reason = "mean_temperature_constraint_violation";
        else if (!(std::isfinite(result.optimizer.projected_stationarity) &&
                   result.optimizer.projected_stationarity <=
                     options.stationarity_tolerance))
          physical_stop_reason = "stationarity_tolerance";

        if (physical_stop_reason != nullptr)
          {
            result.optimizer.converged = false;
            result.optimizer.stop_reason = physical_stop_reason;
          }
      }
    return result;
  }
}
