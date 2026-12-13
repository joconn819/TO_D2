#include "ElasticitySANDOptimizationCallbacks.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace topd2::internal
{
  ElasticitySANDDensityFilter2D::ElasticitySANDDensityFilter2D(
    const std::size_t identity_size)
    : nx_(static_cast<unsigned int>(identity_size)), ny_(1)
  {
    if (identity_size == 0 ||
        identity_size > std::numeric_limits<unsigned int>::max())
      throw std::invalid_argument("invalid identity density-filter size");
  }

  ElasticitySANDDensityFilter2D::ElasticitySANDDensityFilter2D(
    const unsigned int nx,
    const unsigned int ny,
    const double width,
    const double height,
    const double radius)
    : nx_(nx), ny_(ny)
  {
    if (nx == 0 || ny == 0 ||
        !(std::isfinite(width) && width > 0.0 &&
          std::isfinite(height) && height > 0.0 &&
          std::isfinite(radius) && radius >= 0.0))
      throw std::invalid_argument("invalid elasticity SAND density filter grid or radius");
    if (radius == 0.0)
      return;

    identity_ = false;
    const double dx = width / nx;
    const double dy = height / ny;
    const auto bounded_reach = [](const unsigned int extent,
                                  const double radius_value,
                                  const double spacing) {
      const double cells = std::ceil(radius_value / spacing);
      return cells >= static_cast<double>(extent - 1) ?
        static_cast<int>(extent - 1) : static_cast<int>(cells);
    };
    const int reach_x = bounded_reach(nx, radius, dx);
    const int reach_y = bounded_reach(ny, radius, dy);
    const std::size_t cells = static_cast<std::size_t>(nx) * ny;
    row_offsets_.resize(cells + 1, 0);
    for (unsigned int y = 0; y < ny; ++y)
      for (unsigned int x = 0; x < nx; ++x)
        {
          const std::size_t row = static_cast<std::size_t>(y) * nx + x;
          const unsigned int first_y = y > static_cast<unsigned int>(reach_y) ?
            y - reach_y : 0;
          const unsigned int last_y = std::min<unsigned int>(
            ny - 1, y + static_cast<unsigned int>(reach_y));
          const unsigned int first_x = x > static_cast<unsigned int>(reach_x) ?
            x - reach_x : 0;
          const unsigned int last_x = std::min<unsigned int>(
            nx - 1, x + static_cast<unsigned int>(reach_x));
          double sum = 0.0;
          for (unsigned int yy = first_y; yy <= last_y; ++yy)
            for (unsigned int xx = first_x; xx <= last_x; ++xx)
              {
                const double distance = std::hypot(
                  (static_cast<double>(xx) - x) * dx,
                  (static_cast<double>(yy) - y) * dy);
                const double weight = radius - distance;
                if (weight > 0.0)
                  {
                    columns_.push_back(static_cast<std::size_t>(yy) * nx + xx);
                    weights_.push_back(weight);
                    sum += weight;
                  }
              }
          if (!(sum > 0.0 && std::isfinite(sum)))
            throw std::invalid_argument(
              "elasticity SAND density filter has an empty neighborhood");
          const std::size_t begin = row_offsets_[row];
          for (std::size_t entry = begin; entry < weights_.size(); ++entry)
            weights_[entry] /= sum;
          row_offsets_[row + 1] = weights_.size();
        }
  }

  std::vector<double> ElasticitySANDDensityFilter2D::apply(
    const std::vector<double> &design) const
  {
    if (design.size() != size())
      throw std::invalid_argument("elasticity SAND density filter vector size mismatch");
    if (identity_)
      return design;
    std::vector<double> physical(size(), 0.0);
    for (std::size_t row = 0; row < size(); ++row)
      for (std::size_t entry = row_offsets_[row];
           entry < row_offsets_[row + 1]; ++entry)
        physical[row] += weights_[entry] * design[columns_[entry]];
    return physical;
  }

  std::vector<double> ElasticitySANDDensityFilter2D::apply_transpose(
    const std::vector<double> &physical_gradient) const
  {
    if (physical_gradient.size() != size())
      throw std::invalid_argument("elasticity SAND density-filter gradient size mismatch");
    if (identity_)
      return physical_gradient;
    std::vector<double> design_gradient(size(), 0.0);
    for (std::size_t row = 0; row < size(); ++row)
      for (std::size_t entry = row_offsets_[row];
           entry < row_offsets_[row + 1]; ++entry)
        design_gradient[columns_[entry]] +=
          weights_[entry] * physical_gradient[row];
    return design_gradient;
  }

  void ElasticitySANDDensityFilter2D::for_each_in_row(
    const std::size_t physical_cell,
    const std::function<void(std::size_t, double)> &visitor) const
  {
    if (physical_cell >= size())
      throw std::out_of_range("elasticity SAND density-filter row out of range");
    if (identity_)
      {
        visitor(physical_cell, 1.0);
        return;
      }
    for (std::size_t entry = row_offsets_[physical_cell];
         entry < row_offsets_[physical_cell + 1]; ++entry)
      visitor(columns_[entry], weights_[entry]);
  }

  optimizers::DenseEqualitySQPCallbacks
  make_elasticity_sand_core_callbacks(
    const ElasticitySANDOperator2D &model,
    const optimizers::DenseVector &state_scales,
    const optimizers::DenseVector &objective_weights,
    const double maximum_volume_fraction,
    const ElasticitySANDDensityFilter2D &density_filter)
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
    if (density_filter.size() != cells)
      throw std::invalid_argument(
        "elasticity SAND density-filter size does not match model cells");
    const auto filter = std::make_shared<ElasticitySANDDensityFilter2D>(density_filter);
    const auto density_of = [cells, variables, filter](const DenseVector &x) {
      if (x.size() != variables)
        throw std::invalid_argument(
          "elasticity SAND callback received an invalid packed vector");
      return filter->apply(DenseVector(x.begin(), x.begin() + cells));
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
                                    variables, maximum_volume_fraction,
                                    filter](
                                     const DenseVector &x) {
      const auto density = density_of(x);
      DenseVector gradient(variables, 0.0);
      DenseVector physical_density_gradient(cells, 0.0);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto response = model_ptr->evaluate_compliance_and_volume(
            physical_state(x, k), density, maximum_volume_fraction, k);
          for (std::size_t i = 0; i < cells; ++i)
            physical_density_gradient[i] += objective_weights[k] *
              response.compliance_density_gradient[i];
          for (std::size_t i = 0; i < dofs; ++i)
            gradient[cells + k * dofs + i] = state_scales[k] * objective_weights[k] *
              response.compliance_displacement_gradient[i];
        }
      const auto design_density_gradient =
        filter->apply_transpose(physical_density_gradient);
      std::copy(design_density_gradient.begin(), design_density_gradient.end(),
                gradient.begin());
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
                                   load_count, filter](const DenseVector &x) {
      const auto density = density_of(x);
      optimizers::SparseRows jacobian(load_count * dofs);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto rows = model_ptr->assemble_residual_jacobian_rows(
            physical_state(x, k), density);
          for (std::size_t row = 0; row < dofs; ++row)
            {
              if (filter->is_identity())
                {
                  for (const auto &[column, value] : rows[row])
                    if (column < cells)
                      jacobian[k * dofs + row].emplace_back(column, value);
                    else
                      jacobian[k * dofs + row].emplace_back(
                        cells + k * dofs + (column - cells),
                        state_scales[k] * value);
                  continue;
                }
              std::map<std::size_t, double> accumulated;
              for (const auto &[column, value] : rows[row])
              {
                if (column < cells)
                  filter->for_each_in_row(column,
                    [&accumulated, value](const std::size_t design_cell,
                                          const double weight) {
                      accumulated[design_cell] += value * weight;
                    });
                else
                  accumulated[cells + k * dofs + (column - cells)] +=
                    state_scales[k] * value;
              }
              for (const auto &[column, value] : accumulated)
                if (value != 0.0)
                  jacobian[k * dofs + row].emplace_back(column, value);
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

  optimizers::DenseEqualitySQPCallbacks
  make_elasticity_sand_core_callbacks(
    const ElasticitySANDOperator2D &model,
    const optimizers::DenseVector &state_scales,
    const optimizers::DenseVector &objective_weights,
    const double maximum_volume_fraction)
  {
    const ElasticitySANDDensityFilter2D identity_filter(model.n_cells());
    return make_elasticity_sand_core_callbacks(
      model, state_scales, objective_weights, maximum_volume_fraction,
      identity_filter);
  }
}
