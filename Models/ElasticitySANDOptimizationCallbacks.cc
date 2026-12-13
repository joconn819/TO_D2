#include "ElasticitySANDOptimizationCallbacks.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace topd2::internal
{
  optimizers::DenseEqualitySQPCallbacks
  make_elasticity_sand_core_callbacks(
    const ElasticitySANDOperator2D &model,
    const optimizers::DenseVector &state_scales,
    const optimizers::DenseVector &objective_weights,
    const double maximum_volume_fraction)
  {
    using optimizers::DenseMatrix;
    using optimizers::DenseVector;

    const std::size_t cells = model.n_cells();
    const std::size_t dofs = model.n_dofs();
    const std::size_t load_count = model.n_load_cases();
    if (state_scales.size() != load_count || objective_weights.size() != load_count)
      throw std::invalid_argument(
        "elasticity SAND callback scale/weight count does not match load count");
    for (const double scale : state_scales)
      if (!(std::isfinite(scale) && scale > 0.0))
        throw std::invalid_argument(
          "elasticity SAND callback state scales must be finite and positive");
    for (const double weight : objective_weights)
      if (!(std::isfinite(weight) && weight > 0.0))
        throw std::invalid_argument(
          "elasticity SAND callback objective weights must be finite and positive");

    const std::size_t variables = cells + load_count * dofs;
    const auto density_of = [cells, variables](const DenseVector &x) {
      if (x.size() != variables)
        throw std::invalid_argument(
          "elasticity SAND callback received an invalid packed vector");
      return DenseVector(x.begin(), x.begin() + cells);
    };
    const auto physical_state = [model_ptr = &model, cells, dofs, load_count,
                                 variables, state_scales](const DenseVector &x,
                                               const std::size_t k) {
      if (x.size() != variables || k >= load_count)
        throw std::invalid_argument(
          "elasticity SAND callback received an invalid packed vector");
      DenseVector u(x.begin() + cells + k * dofs,
                    x.begin() + cells + (k + 1) * dofs);
      for (double &value : u)
        value *= state_scales[k];
      return u;
    };

    optimizers::DenseEqualitySQPCallbacks callbacks;
    callbacks.objective = [model_ptr = &model, density_of, physical_state,
                           objective_weights, maximum_volume_fraction, load_count](
                            const DenseVector &x) {
      const auto density = density_of(x);
      double value = 0.0;
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto response = model_ptr->evaluate_compliance_and_volume(
            physical_state(x, k), density, maximum_volume_fraction, k);
          value += objective_weights[k] * response.compliance;
        }
      return value;
    };
    callbacks.objective_gradient = [model_ptr = &model, density_of, physical_state,
                                    state_scales, objective_weights, cells, dofs, load_count,
                                    variables, maximum_volume_fraction](
                                     const DenseVector &x) {
      const auto density = density_of(x);
      DenseVector gradient(variables, 0.0);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto response = model_ptr->evaluate_compliance_and_volume(
            physical_state(x, k), density, maximum_volume_fraction, k);
          for (std::size_t i = 0; i < dofs; ++i)
            gradient[cells + k * dofs + i] = state_scales[k] * objective_weights[k] *
              response.compliance_displacement_gradient[i];
        }
      return gradient;
    };
    callbacks.equalities = [model_ptr = &model, density_of, physical_state,
                            load_count, dofs](const DenseVector &x) {
      const auto density = density_of(x);
      DenseVector values(load_count * dofs);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto residual = model_ptr->residual(physical_state(x, k), density, k);
          std::copy(residual.begin(), residual.end(), values.begin() + k * dofs);
        }
      return values;
    };
    callbacks.equality_jacobian_sparse = [model_ptr = &model, density_of,
                                   physical_state, state_scales, cells, dofs,
                                   load_count](const DenseVector &x) {
      const auto density = density_of(x);
      optimizers::SparseRows jacobian(load_count * dofs);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto rows = model_ptr->assemble_residual_jacobian_rows(
            physical_state(x, k), density);
          for (std::size_t row = 0; row < dofs; ++row)
            for (const auto &[column, value] : rows[row])
              {
                if (column < cells)
                  jacobian[k * dofs + row].emplace_back(column, value);
                else
                  jacobian[k * dofs + row].emplace_back(
                    cells + k * dofs + (column - cells),
                    state_scales[k] * value);
              }
        }
      return jacobian;
    };
    // Retain a dense view for diagnostics and compatibility callers. The SQP
    // prefers equality_jacobian_sparse and does not materialize this matrix.
    callbacks.equality_jacobian = [sparse = callbacks.equality_jacobian_sparse,
                                   variables](const DenseVector &x) {
      const auto rows = sparse(x);
      DenseMatrix jacobian(rows.size(), DenseVector(variables, 0.0));
      for (std::size_t r = 0; r < rows.size(); ++r)
        for (const auto &[column, value] : rows[r])
          jacobian[r][column] = value;
      return jacobian;
    };
    return callbacks;
  }
}
