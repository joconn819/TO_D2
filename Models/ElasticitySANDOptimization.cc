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
    if (options.problem.subdivisions_x > 32 ||
        options.problem.subdivisions_y > 32)
      throw std::invalid_argument(
        "dense elasticity SAND is limited to 32 cells and 128 state DoFs");
    const std::size_t cells =
      static_cast<std::size_t>(options.problem.subdivisions_x) *
      options.problem.subdivisions_y;
    const std::size_t state_dofs = 2ULL *
      (options.problem.subdivisions_x + 1ULL) *
      (options.problem.subdivisions_y + 1ULL);
    if (cells > 32 || state_dofs > 128)
      throw std::invalid_argument(
        "dense elasticity SAND is limited to 32 cells and 128 state DoFs");
    if (!(options.maximum_iterations > 0 &&
          std::isfinite(options.maximum_volume_fraction) &&
          options.maximum_volume_fraction > options.problem.minimum_density &&
          options.maximum_volume_fraction <= 1.0 &&
          std::isfinite(options.feasibility_tolerance) &&
          options.feasibility_tolerance > 0.0 &&
          std::isfinite(options.stationarity_tolerance) &&
          options.stationarity_tolerance > 0.0 &&
          std::isfinite(options.problem.vertical_resultant) &&
          options.problem.vertical_resultant != 0.0))
      throw std::invalid_argument(
        "invalid dense elasticity SAND optimization settings");
    if (options.has_ks_stress_constraint &&
        !(std::isfinite(options.ks_stress_constraint.upper_bound) &&
          options.ks_stress_constraint.upper_bound > 0.0 &&
          std::isfinite(options.ks_stress_constraint.scale) &&
          options.ks_stress_constraint.scale > 0.0 &&
          std::isfinite(options.ks_stress_constraint.ks_parameter) &&
          options.ks_stress_constraint.ks_parameter > 0.0))
      throw std::invalid_argument(
        "invalid elasticity SAND KS stress constraint");

    const ElasticitySANDOperator2D model(options.problem);
    const std::size_t dofs = model.n_dofs();
    const std::size_t variables = cells + dofs;
    DenseVector initial_density(cells, options.maximum_volume_fraction);
    const DenseVector zero_displacement(dofs, 0.0);
    const auto zero_residual = model.residual(zero_displacement, initial_density);
    DenseVector state_rhs(zero_residual.size());
    std::transform(zero_residual.begin(), zero_residual.end(), state_rhs.begin(),
                   [](const double value) { return -value; });
    const auto initial_state_jacobian =
      dense_state_jacobian(model, initial_density);
    DenseVector initial_displacement = solve_dense_system(
      initial_state_jacobian, std::move(state_rhs));
    const double load_scale = std::max(1.0, infinity_norm(
      DenseVector(zero_residual.begin(), zero_residual.end())));

    const auto initial_response = model.evaluate_compliance_and_volume(
      initial_displacement, initial_density,
      options.maximum_volume_fraction);
    ElasticitySANDStressEvaluation2D initial_stress;
    if (options.has_ks_stress_constraint)
      initial_stress = model.evaluate_ks_maximum_von_mises(
        initial_displacement, initial_density,
        options.ks_stress_constraint.ks_parameter);
    double force_l1 = 0.0;
    for (const double value : zero_residual)
      force_l1 += std::abs(value);
    const double displacement_scale = std::abs(initial_response.compliance) /
      std::max(force_l1, 1e-12);
    if (!(std::isfinite(displacement_scale) && displacement_scale > 0.0))
      throw std::runtime_error(
        "elasticity SAND could not determine a finite displacement scale");

    const auto density_of = [cells](const DenseVector &x) {
      return DenseVector(x.begin(), x.begin() + cells);
    };
    const auto displacement_of = [cells, dofs, displacement_scale](
      const DenseVector &x) {
      DenseVector displacement(x.begin() + cells, x.begin() + cells + dofs);
      for (double &value : displacement)
        value *= displacement_scale;
      return displacement;
    };
    DenseVector initial(variables, options.maximum_volume_fraction);
    for (std::size_t i = 0; i < dofs; ++i)
      initial[cells + i] = initial_displacement[i] / displacement_scale;

    optimizers::DenseEqualitySQPCallbacks callbacks;
    callbacks.objective = [&](const DenseVector &x) {
      return model.evaluate_compliance_and_volume(
        displacement_of(x), density_of(x),
        options.maximum_volume_fraction).compliance;
    };
    callbacks.objective_gradient = [&](const DenseVector &x) {
      const auto response = model.evaluate_compliance_and_volume(
        displacement_of(x), density_of(x),
        options.maximum_volume_fraction);
      DenseVector gradient(variables, 0.0);
      for (std::size_t i = 0; i < dofs; ++i)
        gradient[cells + i] = displacement_scale *
          response.compliance_displacement_gradient[i];
      return gradient;
    };
    callbacks.equalities = [&](const DenseVector &x) {
      return model.residual(displacement_of(x), density_of(x));
    };
    callbacks.equality_jacobian = [&](const DenseVector &x) {
      const auto density = density_of(x);
      const auto displacement = displacement_of(x);
      DenseMatrix jacobian(dofs, DenseVector(variables, 0.0));
      for (std::size_t column = 0; column < cells; ++column)
        {
          DenseVector direction(cells, 0.0);
          direction[column] = 1.0;
          const auto action = model.apply_design_jacobian(
            displacement, density, direction);
          for (std::size_t row = 0; row < dofs; ++row)
            jacobian[row][column] = action[row];
        }
      for (std::size_t column = 0; column < dofs; ++column)
        {
          DenseVector direction(dofs, 0.0);
          direction[column] = 1.0;
          const auto action = model.apply_state_jacobian(
            direction, density);
          for (std::size_t row = 0; row < dofs; ++row)
            jacobian[row][cells + column] =
              displacement_scale * action[row];
        }
      return jacobian;
    };
    callbacks.restore_feasibility = [&](const DenseVector &current,
                                        const DenseVector &trial) {
      DenseVector restored = trial;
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
          const double fraction = std::max(0.0, std::min(1.0,
            (options.maximum_volume_fraction - current_volume) /
            (trial_volume - current_volume)));
          for (std::size_t i = 0; i < restored.size(); ++i)
            restored[i] = current[i] + fraction * (trial[i] - current[i]);
        }
      const auto density = density_of(restored);
      const auto displacement = displacement_of(restored);
      const auto residual = model.residual(displacement, density);
      DenseVector rhs(residual.size());
      std::transform(residual.begin(), residual.end(), rhs.begin(),
                     [](const double value) { return -value; });
      auto state_jacobian = dense_state_jacobian(model, density);
      const auto correction = solve_dense_system(
        std::move(state_jacobian), std::move(rhs));
      for (std::size_t i = 0; i < dofs; ++i)
        restored[cells + i] += correction[i] / displacement_scale;
      return restored;
    };
    callbacks.inequalities = [&](const DenseVector &x) {
      const auto response = model.evaluate_compliance_and_volume(
        displacement_of(x), density_of(x),
        options.maximum_volume_fraction);
      DenseVector inequalities{response.volume_constraint_residual};
      if (options.has_ks_stress_constraint)
        {
          const auto stress = model.evaluate_ks_maximum_von_mises(
            displacement_of(x), density_of(x),
            options.ks_stress_constraint.ks_parameter);
          inequalities.push_back(
            stress.value - options.ks_stress_constraint.upper_bound);
        }
      return inequalities;
    };
    callbacks.inequality_jacobian = [&](const DenseVector &x) {
      const auto response = model.evaluate_compliance_and_volume(
        displacement_of(x), density_of(x),
        options.maximum_volume_fraction);
      DenseVector volume_row(variables, 0.0);
      std::copy(response.volume_density_gradient.begin(),
                response.volume_density_gradient.end(), volume_row.begin());
      DenseMatrix rows{std::move(volume_row)};
      if (options.has_ks_stress_constraint)
        {
          const auto stress = model.evaluate_ks_maximum_von_mises(
            displacement_of(x), density_of(x),
            options.ks_stress_constraint.ks_parameter);
          DenseVector stress_row(variables, 0.0);
          std::copy(stress.density_gradient.begin(),
                    stress.density_gradient.end(), stress_row.begin());
          for (std::size_t i = 0; i < dofs; ++i)
            stress_row[cells + i] = displacement_scale *
              stress.displacement_gradient[i];
          rows.push_back(std::move(stress_row));
        }
      return rows;
    };

    optimizers::DenseEqualitySQPOptions sqp;
    sqp.max_iterations = options.maximum_iterations;
    // The active set may need to bind many cell densities before the volume
    // row stabilizes; size the cap for the full bounded variable vector.
    sqp.max_active_set_steps = static_cast<unsigned int>(variables + 1);
    sqp.feasibility_tolerance = options.feasibility_tolerance;
    sqp.stationarity_tolerance = options.stationarity_tolerance;
    sqp.maximum_step_norm = 0.05;
    sqp.nonlinear_feasibility_allowance = 0.0;
    sqp.equality_scales.resize(dofs, 1.0);
    const auto initial_equality_jacobian =
      callbacks.equality_jacobian(initial);
    for (std::size_t row = 0; row < dofs; ++row)
      {
        double row_norm = 0.0;
        for (const double value : initial_equality_jacobian[row])
          row_norm = std::max(row_norm, std::abs(value));
        sqp.equality_scales[row] = std::max(row_norm, 1e-12);
      }
    sqp.inequality_scales = options.has_ks_stress_constraint ?
      DenseVector{1.0, options.ks_stress_constraint.scale} :
      DenseVector{1.0};

    DenseVector lower(variables, -std::numeric_limits<double>::infinity());
    DenseVector upper(variables, std::numeric_limits<double>::infinity());
    std::fill(lower.begin(), lower.begin() + cells,
              options.problem.minimum_density);
    std::fill(upper.begin(), upper.begin() + cells, 1.0);
    const auto optimized = optimizers::minimize_dense_sand_sqp(
      std::move(initial), lower, upper, callbacks, sqp);

    ElasticitySANDOptimizationResult2D result;
    result.optimizer = optimized.diagnostics;
    result.final_density = density_of(optimized.x);
    result.final_displacement = displacement_of(optimized.x);
    result.displacement_variable_scale = displacement_scale;
    result.initial_compliance = initial_response.compliance;
    const auto final_response = model.evaluate_compliance_and_volume(
      result.final_displacement, result.final_density,
      options.maximum_volume_fraction);
    result.final_compliance = final_response.compliance;
    result.final_volume_fraction = final_response.volume_fraction;
    if (options.has_ks_stress_constraint)
      {
        result.initial_ks_stress = initial_stress.value;
        const auto final_stress = model.evaluate_ks_maximum_von_mises(
          result.final_displacement, result.final_density,
          options.ks_stress_constraint.ks_parameter);
        result.final_ks_stress = final_stress.value;
        result.initial_ks_stress_constraint_residual =
          (result.initial_ks_stress -
           options.ks_stress_constraint.upper_bound) /
          options.ks_stress_constraint.scale;
        result.final_ks_stress_constraint_residual =
          (result.final_ks_stress -
           options.ks_stress_constraint.upper_bound) /
          options.ks_stress_constraint.scale;
      }
    const auto final_residual = model.residual(
      result.final_displacement, result.final_density);
    result.final_pde_residual_inf = infinity_norm(final_residual);
    result.final_relative_pde_residual =
      result.final_pde_residual_inf / load_scale;

    const std::uint64_t variable_count = variables;
    const std::uint64_t equality_count = dofs;
    const std::uint64_t kkt_count =
      result.optimizer.maximum_kkt_dimension;
    const std::uint64_t doubles =
      variable_count * variable_count + equality_count * variable_count +
      2ULL * kkt_count * kkt_count +
      static_cast<std::uint64_t>(dofs) * dofs;
    result.estimated_dense_numeric_bytes = doubles * sizeof(double);

    if (result.optimizer.converged)
      {
        const auto bounds = std::minmax_element(
          result.final_density.begin(), result.final_density.end());
        const double bound_violation = std::max({
          0.0, options.problem.minimum_density - *bounds.first,
          *bounds.second - 1.0});
        const char *failure = nullptr;
        if (!(std::isfinite(result.final_relative_pde_residual) &&
              result.final_relative_pde_residual <=
                options.feasibility_tolerance))
          failure = "physical_pde_residual";
        else if (!(std::isfinite(result.final_volume_fraction) &&
                   result.final_volume_fraction <=
                     options.maximum_volume_fraction +
                       options.feasibility_tolerance))
          failure = "volume_constraint_violation";
        else if (options.has_ks_stress_constraint &&
                 !(std::isfinite(result.final_ks_stress_constraint_residual) &&
                   result.final_ks_stress_constraint_residual <=
                     options.feasibility_tolerance))
          failure = "ks_stress_constraint_violation";
        else if (bound_violation > options.feasibility_tolerance)
          failure = "design_bound_violation";
        else if (!(std::isfinite(result.optimizer.projected_stationarity) &&
                   result.optimizer.projected_stationarity <=
                     options.stationarity_tolerance))
          failure = "stationarity_tolerance";
        if (failure != nullptr)
          {
            result.optimizer.converged = false;
            result.optimizer.stop_reason = failure;
          }
      }
    return result;
  }
}
