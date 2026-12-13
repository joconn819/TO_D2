#include "ElasticitySANDOptimization.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace topd2
{
  namespace
  {
    using DenseMatrix = optimizers::DenseMatrix;
    using DenseVector = optimizers::DenseVector;

    double infinity_norm(const DenseVector &values)
    {
      double result = 0.0;
      for (const double value : values)
        result = std::max(result, std::abs(value));
      return result;
    }

    DenseMatrix dense_state_jacobian(
      const ElasticitySANDOperator2D &model,
      const DenseVector &density)
    {
      const std::size_t dofs = model.n_dofs();
      DenseMatrix jacobian(dofs, DenseVector(dofs, 0.0));
      for (std::size_t column = 0; column < dofs; ++column)
        {
          DenseVector direction(dofs, 0.0);
          direction[column] = 1.0;
          const auto action = model.apply_state_jacobian(direction, density);
          for (std::size_t row = 0; row < dofs; ++row)
            jacobian[row][column] = action[row];
        }
      return jacobian;
    }

    DenseVector solve_dense_system(DenseMatrix matrix, DenseVector rhs)
    {
      const std::size_t size = rhs.size();
      if (matrix.size() != size)
        throw std::invalid_argument(
          "elasticity SAND state-restoration system is not square");
      double matrix_scale = 0.0;
      for (const auto &row : matrix)
        {
          if (row.size() != size)
            throw std::invalid_argument(
              "elasticity SAND state-restoration system is not square");
          for (const double value : row)
            matrix_scale = std::max(matrix_scale, std::abs(value));
        }
      if (!(std::isfinite(matrix_scale) && matrix_scale > 0.0))
        throw std::runtime_error(
          "elasticity SAND state-restoration matrix is singular");

      for (std::size_t pivot = 0; pivot < size; ++pivot)
        {
          std::size_t selected = pivot;
          for (std::size_t row = pivot + 1; row < size; ++row)
            if (std::abs(matrix[row][pivot]) >
                std::abs(matrix[selected][pivot]))
              selected = row;
          if (std::abs(matrix[selected][pivot]) < 1e-14 * matrix_scale)
            throw std::runtime_error(
              "elasticity SAND state-restoration matrix is singular");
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
  }

  ElasticitySANDOptimizationResult2D optimize_elasticity_sand_2d(
    const ElasticitySANDOptimizationOptions2D &options)
  {
    if (options.problem.subdivisions_x == 0 ||
        options.problem.subdivisions_y == 0)
      throw std::invalid_argument(
        "elasticity SAND requires positive mesh subdivisions");
    const std::size_t cells =
      static_cast<std::size_t>(options.problem.subdivisions_x) *
      options.problem.subdivisions_y;
    const std::size_t dofs = 2ULL *
      (options.problem.subdivisions_x + 1ULL) *
      (options.problem.subdivisions_y + 1ULL);
    if (cells > 32 || dofs > 128)
      throw std::invalid_argument(
        "dense elasticity SAND is limited to 32 cells and 128 state DoFs per load case");
    if (!options.problem.load_cases.empty() &&
        cells + options.problem.load_cases.size() * dofs > 768)
      throw std::invalid_argument(
        "dense multi-load elasticity SAND is limited to 768 variables");
    if (!(options.maximum_iterations > 0 &&
          std::isfinite(options.maximum_volume_fraction) &&
          options.maximum_volume_fraction > options.problem.minimum_density &&
          options.maximum_volume_fraction <= 1.0 &&
          std::isfinite(options.feasibility_tolerance) &&
          options.feasibility_tolerance > 0.0 &&
          std::isfinite(options.stationarity_tolerance) &&
          options.stationarity_tolerance > 0.0))
      throw std::invalid_argument("invalid dense elasticity SAND optimization settings");
    if (options.has_ks_stress_constraint &&
        !options.problem.load_cases.empty() &&
        options.problem.load_cases.size() > 1)
      throw std::invalid_argument(
        "multi-load elasticity SAND does not support stress constraints");
    if (options.has_ks_stress_constraint &&
        !(std::isfinite(options.ks_stress_constraint.upper_bound) &&
          options.ks_stress_constraint.upper_bound > 0.0 &&
          std::isfinite(options.ks_stress_constraint.scale) &&
          options.ks_stress_constraint.scale > 0.0 &&
          std::isfinite(options.ks_stress_constraint.ks_parameter) &&
          options.ks_stress_constraint.ks_parameter > 0.0))
      throw std::invalid_argument("invalid elasticity SAND KS stress constraint");

    const ElasticitySANDOperator2D model(options.problem);
    const std::size_t load_count = model.n_load_cases();
    if (cells + load_count * dofs > 768)
      throw std::invalid_argument(
        "dense multi-load elasticity SAND is limited to 768 variables");
    const std::size_t variables = cells + load_count * dofs;
    DenseVector initial_density(cells, options.maximum_volume_fraction);
    const DenseMatrix state_jacobian =
      dense_state_jacobian(model, initial_density);
    std::vector<DenseVector> initial_states(load_count);
    std::vector<double> state_scales(load_count, 1.0);
    std::vector<ElasticitySANDResponseEvaluation2D> initial_responses(load_count);
    double load_scale = 1.0;
    double initial_objective = 0.0;
    for (std::size_t k = 0; k < load_count; ++k)
      {
        const DenseVector zero(dofs, 0.0);
        const auto zero_residual = model.residual(zero, initial_density, k);
        DenseVector rhs(dofs);
        std::transform(zero_residual.begin(), zero_residual.end(), rhs.begin(),
                       [](const double value) { return -value; });
        initial_states[k] = solve_dense_system(state_jacobian, std::move(rhs));
        initial_responses[k] = model.evaluate_compliance_and_volume(
          initial_states[k], initial_density,
          options.maximum_volume_fraction, k);
        initial_objective += options.problem.load_cases.empty() ?
          initial_responses[k].compliance :
          options.problem.load_cases[k].weight * initial_responses[k].compliance;
        double force_l1 = 0.0;
        for (const double value : zero_residual)
          force_l1 += std::abs(value);
        state_scales[k] = std::abs(initial_responses[k].compliance) /
          std::max(force_l1, 1e-12);
        if (!(std::isfinite(state_scales[k]) && state_scales[k] > 0.0))
          throw std::runtime_error(
            "elasticity SAND could not determine finite displacement scales");
        load_scale = std::max(load_scale, infinity_norm(zero_residual));
      }
    const auto density_of = [cells](const DenseVector &x) {
      return DenseVector(x.begin(), x.begin() + cells);
    };
    const auto displacement_of = [cells, dofs, &state_scales](
      const DenseVector &x, const std::size_t k) {
      DenseVector u(x.begin() + cells + k * dofs,
                    x.begin() + cells + (k + 1) * dofs);
      for (double &value : u) value *= state_scales[k];
      return u;
    };
    DenseVector initial(variables, options.maximum_volume_fraction);
    for (std::size_t k = 0; k < load_count; ++k)
      for (std::size_t i = 0; i < dofs; ++i)
        initial[cells + k * dofs + i] = initial_states[k][i] / state_scales[k];

    optimizers::DenseEqualitySQPCallbacks callbacks;
    callbacks.objective = [&](const DenseVector &x) {
      const auto density = density_of(x);
      double value = 0.0;
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto response = model.evaluate_compliance_and_volume(
            displacement_of(x, k), density, options.maximum_volume_fraction, k);
          const double weight = options.problem.load_cases.empty() ? 1.0 :
            options.problem.load_cases[k].weight;
          value += weight * response.compliance;
        }
      return value;
    };
    callbacks.objective_gradient = [&](const DenseVector &x) {
      const auto density = density_of(x);
      DenseVector gradient(variables, 0.0);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto response = model.evaluate_compliance_and_volume(
            displacement_of(x, k), density, options.maximum_volume_fraction, k);
          const double weight = options.problem.load_cases.empty() ? 1.0 :
            options.problem.load_cases[k].weight;
          for (std::size_t i = 0; i < dofs; ++i)
            gradient[cells + k * dofs + i] = state_scales[k] * weight *
              response.compliance_displacement_gradient[i];
        }
      return gradient;
    };
    callbacks.equalities = [&](const DenseVector &x) {
      const auto density = density_of(x);
      DenseVector values(load_count * dofs);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto residual = model.residual(displacement_of(x, k), density, k);
          std::copy(residual.begin(), residual.end(), values.begin() + k * dofs);
        }
      return values;
    };
    callbacks.equality_jacobian = [&](const DenseVector &x) {
      const auto density = density_of(x);
      DenseMatrix jacobian(load_count * dofs, DenseVector(variables, 0.0));
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto displacement = displacement_of(x, k);
          for (std::size_t column = 0; column < cells; ++column)
            {
              DenseVector direction(cells, 0.0);
              direction[column] = 1.0;
              const auto action = model.apply_design_jacobian(
                displacement, density, direction);
              for (std::size_t row = 0; row < dofs; ++row)
                jacobian[k * dofs + row][column] = action[row];
            }
          for (std::size_t column = 0; column < dofs; ++column)
            {
              DenseVector direction(dofs, 0.0);
              direction[column] = 1.0;
              const auto action = model.apply_state_jacobian(direction, density);
              jacobian[k * dofs + column][cells + k * dofs + column] =
                state_scales[k] * action[column];
              for (std::size_t row = 0; row < dofs; ++row)
                jacobian[k * dofs + row][cells + k * dofs + column] =
                  state_scales[k] * action[row];
            }
        }
      return jacobian;
    };
    callbacks.restore_feasibility = [&](const DenseVector &current,
                                        const DenseVector &trial) {
      DenseVector restored = trial;
      const auto current_density = density_of(current);
      const auto trial_density = density_of(trial);
      const double current_volume = std::accumulate(current_density.begin(),
        current_density.end(), 0.0) / cells;
      const double trial_volume = std::accumulate(trial_density.begin(),
        trial_density.end(), 0.0) / cells;
      if (current_volume <= options.maximum_volume_fraction &&
          trial_volume > options.maximum_volume_fraction + options.feasibility_tolerance)
        {
          const double fraction = std::clamp(
            (options.maximum_volume_fraction - current_volume) /
            (trial_volume - current_volume), 0.0, 1.0);
          for (std::size_t i = 0; i < restored.size(); ++i)
            restored[i] = current[i] + fraction * (trial[i] - current[i]);
        }
      const auto density = density_of(restored);
      const auto restoration_jacobian = dense_state_jacobian(model, density);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto residual = model.residual(displacement_of(restored, k), density, k);
          DenseVector rhs(residual.size());
          std::transform(residual.begin(), residual.end(), rhs.begin(),
                         [](const double value) { return -value; });
          const auto correction = solve_dense_system(
            restoration_jacobian, std::move(rhs));
          for (std::size_t i = 0; i < dofs; ++i)
            restored[cells + k * dofs + i] += correction[i] / state_scales[k];
        }
      return restored;
    };
    callbacks.inequalities = [&](const DenseVector &x) {
      const auto response = model.evaluate_compliance_and_volume(
        displacement_of(x, 0), density_of(x), options.maximum_volume_fraction, 0);
      DenseVector inequalities{response.volume_constraint_residual};
      if (options.has_ks_stress_constraint)
        inequalities.push_back(model.evaluate_ks_maximum_von_mises(
          displacement_of(x, 0), density_of(x),
          options.ks_stress_constraint.ks_parameter).value -
          options.ks_stress_constraint.upper_bound);
      return inequalities;
    };
    callbacks.inequality_jacobian = [&](const DenseVector &x) {
      const auto response = model.evaluate_compliance_and_volume(
        displacement_of(x, 0), density_of(x), options.maximum_volume_fraction, 0);
      DenseVector volume_row(variables, 0.0);
      std::copy(response.volume_density_gradient.begin(),
                response.volume_density_gradient.end(), volume_row.begin());
      DenseMatrix rows{std::move(volume_row)};
      if (options.has_ks_stress_constraint)
        {
          const auto stress = model.evaluate_ks_maximum_von_mises(
            displacement_of(x, 0), density_of(x),
            options.ks_stress_constraint.ks_parameter);
          DenseVector stress_row(variables, 0.0);
          std::copy(stress.density_gradient.begin(), stress.density_gradient.end(),
                    stress_row.begin());
          for (std::size_t i = 0; i < dofs; ++i)
            stress_row[cells + i] = state_scales[0] * stress.displacement_gradient[i];
          rows.push_back(std::move(stress_row));
        }
      return rows;
    };

    optimizers::DenseEqualitySQPOptions sqp;
    sqp.max_iterations = options.maximum_iterations;
    sqp.max_active_set_steps = static_cast<unsigned int>(variables + 1);
    sqp.feasibility_tolerance = options.feasibility_tolerance;
    sqp.stationarity_tolerance = options.stationarity_tolerance;
    sqp.maximum_step_norm = 0.05;
    sqp.nonlinear_feasibility_allowance = 0.0;
    // The constrained 8x4 pilot showed a catastrophic early BFGS secant
    // transient above 1e16, while the settled Hessian stayed below 2.4e6.
    // Restart only after crossing a bound well above that settled range.
    if (options.has_ks_stress_constraint)
      sqp.maximum_hessian_abs_entry_before_reset = 1e8;
    sqp.equality_scales.resize(load_count * dofs, 1.0);
    const auto initial_jacobian = callbacks.equality_jacobian(initial);
    for (std::size_t row = 0; row < load_count * dofs; ++row)
      {
        double row_norm = 0.0;
        for (const double value : initial_jacobian[row])
          row_norm = std::max(row_norm, std::abs(value));
        sqp.equality_scales[row] = std::max(row_norm, 1e-12);
      }
    sqp.inequality_scales = options.has_ks_stress_constraint ?
      DenseVector{1.0, options.ks_stress_constraint.scale} : DenseVector{1.0};
    DenseVector lower(variables, -std::numeric_limits<double>::infinity());
    DenseVector upper(variables, std::numeric_limits<double>::infinity());
    std::fill(lower.begin(), lower.begin() + cells, options.problem.minimum_density);
    std::fill(upper.begin(), upper.begin() + cells, 1.0);
    const auto optimized = optimizers::minimize_dense_sand_sqp(
      std::move(initial), lower, upper, callbacks, sqp);

    ElasticitySANDOptimizationResult2D result;
    result.optimizer = optimized.diagnostics;
    result.final_density = density_of(optimized.x);
    result.final_displacements.resize(load_count);
    result.displacement_variable_scales = state_scales;
    result.initial_compliance = initial_objective;
    result.load_case_compliances.resize(load_count);
    result.initial_load_case_compliances.resize(load_count);
    result.load_case_pde_residual_inf.resize(load_count);
    result.final_pde_residual_inf = 0.0;
    double final_objective = 0.0;
    for (std::size_t k = 0; k < load_count; ++k)
      {
        result.final_displacements[k] = displacement_of(optimized.x, k);
        const auto response = model.evaluate_compliance_and_volume(
          result.final_displacements[k], result.final_density,
          options.maximum_volume_fraction, k);
        result.load_case_compliances[k] = response.compliance;
        result.initial_load_case_compliances[k] =
          initial_responses[k].compliance;
        const double weight = options.problem.load_cases.empty() ? 1.0 :
          options.problem.load_cases[k].weight;
        final_objective += weight * response.compliance;
        const double residual = infinity_norm(model.residual(
          result.final_displacements[k], result.final_density, k));
        result.load_case_pde_residual_inf[k] = residual;
        result.final_pde_residual_inf = std::max(result.final_pde_residual_inf, residual);
      }
    result.final_displacement = result.final_displacements.front();
    result.displacement_variable_scale = state_scales.front();
    result.final_compliance = final_objective;
    result.final_relative_pde_residual = result.final_pde_residual_inf / load_scale;
    result.final_volume_fraction = std::accumulate(
      result.final_density.begin(), result.final_density.end(), 0.0) / cells;
    if (options.has_ks_stress_constraint)
      {
        const auto initial_stress = model.evaluate_ks_maximum_von_mises(
          initial_states[0], initial_density,
          options.ks_stress_constraint.ks_parameter);
        const auto final_stress = model.evaluate_ks_maximum_von_mises(
          result.final_displacement, result.final_density,
          options.ks_stress_constraint.ks_parameter);
        result.initial_ks_stress = initial_stress.value;
        result.final_ks_stress = final_stress.value;
        result.initial_ks_stress_constraint_residual =
          (initial_stress.value - options.ks_stress_constraint.upper_bound) /
          options.ks_stress_constraint.scale;
        result.final_ks_stress_constraint_residual =
          (final_stress.value - options.ks_stress_constraint.upper_bound) /
          options.ks_stress_constraint.scale;
      }
    const std::uint64_t equality_count = load_count * dofs;
    const std::uint64_t kkt_count = result.optimizer.maximum_kkt_dimension;
    const std::uint64_t doubles = variables * variables +
      equality_count * variables + 2ULL * kkt_count * kkt_count +
      load_count * static_cast<std::uint64_t>(dofs) * dofs;
    result.estimated_dense_numeric_bytes = doubles * sizeof(double);
    if (result.optimizer.converged)
      {
        const auto bounds = std::minmax_element(result.final_density.begin(),
                                                 result.final_density.end());
        const double violation = std::max({0.0,
          options.problem.minimum_density - *bounds.first, *bounds.second - 1.0});
        const char *failure = nullptr;
        if (result.final_relative_pde_residual > options.feasibility_tolerance)
          failure = "physical_pde_residual";
        else if (result.final_volume_fraction > options.maximum_volume_fraction +
                 options.feasibility_tolerance)
          failure = "volume_constraint_violation";
        else if (options.has_ks_stress_constraint &&
                 result.final_ks_stress_constraint_residual > options.feasibility_tolerance)
          failure = "ks_stress_constraint_violation";
        else if (violation > options.feasibility_tolerance)
          failure = "design_bound_violation";
        else if (!(std::isfinite(result.optimizer.projected_stationarity) &&
                   result.optimizer.projected_stationarity <= options.stationarity_tolerance))
          failure = "stationarity_tolerance";
        if (failure) { result.optimizer.converged = false; result.optimizer.stop_reason = failure; }
      }
    return result;
  }

}
