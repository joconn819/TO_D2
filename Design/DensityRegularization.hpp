#pragma once

#include <Kokkos_Core.hpp>

#include "DensityProjection.hpp"

#include <cmath>
#include <stdexcept>

namespace topd2
{
  enum class DensityRegularizationType
  {
    none,
    gradient,
    double_well,
    phase_field
  };

  struct DensityRegularizationOptions
  {
    DensityRegularizationType type = DensityRegularizationType::none;
    double weight = 0.0;
    double length_scale = 1.0;
    double weight_final = -1.0;
    unsigned int continuation_iterations = 0;
  };

  inline DensityRegularizationOptions regularization_at_iteration(
    const DensityRegularizationOptions &options, const unsigned int iteration)
  {
    auto current = options;
    if (options.continuation_iterations && options.weight_final >= 0.0)
      {
        const double fraction = static_cast<double>(
          iteration < options.continuation_iterations ? iteration :
                                                       options.continuation_iterations) /
          options.continuation_iterations;
        current.weight = options.weight + fraction * (options.weight_final - options.weight);
      }
    return current;
  }

  template <typename History>
  void record_regularization_weights(History &history,
                                     const DensityRegularizationOptions &options)
  {
    for (auto &record : history)
      record.regularization_weight = regularization_at_iteration(options, record.iteration).weight;
  }

  template <typename ExecutionSpace, typename DensityView, typename GradientView>
  double evaluate_density_regularization(
    const DensityView &density,
    const GradientView &gradient,
    const unsigned int nx,
    const unsigned int ny,
    const unsigned int nz,
    const double dx,
    const double dy,
    const double dz,
    const double cell_volume,
    const DensityRegularizationOptions &options)
  {
    const std::size_t n = static_cast<std::size_t>(nx) * ny * nz;
    if (nx == 0 || ny == 0 || nz == 0 || density.extent(0) != n ||
        gradient.extent(0) != n ||
        !(std::isfinite(dx) && dx > 0.0) ||
        !(std::isfinite(dy) && dy > 0.0) ||
        !(std::isfinite(dz) && dz > 0.0) ||
        !(std::isfinite(cell_volume) && cell_volume > 0.0))
      throw std::invalid_argument("invalid density regularization mesh inputs");
    if (options.type == DensityRegularizationType::none)
      {
        Kokkos::deep_copy(gradient, 0.0);
        return 0.0;
      }
    if (!(std::isfinite(options.weight) && options.weight > 0.0) ||
        !(std::isfinite(options.length_scale) && options.length_scale > 0.0))
      throw std::invalid_argument(
        "density regularization weight and length scale must be positive and finite");
    const bool use_gradient =
      options.type == DensityRegularizationType::gradient ||
      options.type == DensityRegularizationType::phase_field;
    const bool use_double_well =
      options.type == DensityRegularizationType::double_well ||
      options.type == DensityRegularizationType::phase_field;
    if (!(use_gradient || use_double_well))
      throw std::invalid_argument("unknown density regularization type");

    const double gradient_coefficient = options.weight * options.length_scale;
    const double potential_coefficient = options.weight / options.length_scale;
    double value = 0.0;
    Kokkos::parallel_reduce(
      "density_regularization_value",
      Kokkos::RangePolicy<ExecutionSpace>(0, n),
      KOKKOS_LAMBDA(const std::size_t i, double &sum) {
        const unsigned int x = static_cast<unsigned int>(i % nx);
        const unsigned int y = static_cast<unsigned int>((i / nx) % ny);
        const unsigned int z = static_cast<unsigned int>(i / (nx * ny));
        const double rho = density(i);
        if (use_double_well)
          {
            const double well = rho * rho * (1.0 - rho) * (1.0 - rho);
            sum += potential_coefficient * cell_volume * well;
          }
        if (use_gradient)
          {
            if (x + 1 < nx)
              {
                const double delta = density(i + 1) - rho;
                sum += 0.5 * gradient_coefficient * cell_volume *
                  delta * delta / (dx * dx);
              }
            if (y + 1 < ny)
              {
                const double delta = density(i + nx) - rho;
                sum += 0.5 * gradient_coefficient * cell_volume *
                  delta * delta / (dy * dy);
              }
            if (z + 1 < nz)
              {
                const double delta = density(i + nx * ny) - rho;
                sum += 0.5 * gradient_coefficient * cell_volume *
                  delta * delta / (dz * dz);
              }
          }
      },
      value);

    Kokkos::parallel_for(
      "density_regularization_gradient",
      Kokkos::RangePolicy<ExecutionSpace>(0, n),
      KOKKOS_LAMBDA(const std::size_t i) {
        const unsigned int x = static_cast<unsigned int>(i % nx);
        const unsigned int y = static_cast<unsigned int>((i / nx) % ny);
        const unsigned int z = static_cast<unsigned int>(i / (nx * ny));
        const double rho = density(i);
        double derivative = 0.0;
        if (use_double_well)
          derivative += potential_coefficient * cell_volume *
            2.0 * rho * (1.0 - rho) * (1.0 - 2.0 * rho);
        if (use_gradient)
          {
            if (x > 0)
              derivative += gradient_coefficient * cell_volume *
                (rho - density(i - 1)) / (dx * dx);
            if (x + 1 < nx)
              derivative += gradient_coefficient * cell_volume *
                (rho - density(i + 1)) / (dx * dx);
            if (y > 0)
              derivative += gradient_coefficient * cell_volume *
                (rho - density(i - nx)) / (dy * dy);
            if (y + 1 < ny)
              derivative += gradient_coefficient * cell_volume *
                (rho - density(i + nx)) / (dy * dy);
            if (z > 0)
              derivative += gradient_coefficient * cell_volume *
                (rho - density(i - nx * ny)) / (dz * dz);
            if (z + 1 < nz)
              derivative += gradient_coefficient * cell_volume *
                (rho - density(i + nx * ny)) / (dz * dz);
          }
        gradient(i) = derivative;
      });
    ExecutionSpace().fence();
    return value;
  }

  template <typename ExecutionSpace,
            typename Filter,
            typename FilteredView,
            typename PhysicalView,
            typename PhysicalGradientView,
            typename DesignGradientView>
  double evaluate_density_regularization_design_gradient(
    const Filter &filter,
    const FilteredView &filtered_density,
    const PhysicalView &physical_density,
    const PhysicalGradientView &physical_gradient,
    const DesignGradientView &design_gradient,
    const unsigned int nx,
    const unsigned int ny,
    const unsigned int nz,
    const double dx,
    const double dy,
    const double dz,
    const double cell_volume,
    const DensityRegularizationOptions &options,
    const bool sensitivity_filter,
    const bool projection_enabled,
    const double projection_beta,
    const double projection_threshold)
  {
    const double value = evaluate_density_regularization<ExecutionSpace>(
      physical_density, physical_gradient, nx, ny, nz, dx, dy, dz,
      cell_volume, options);
    if (projection_enabled)
      apply_smooth_heaviside_derivative<ExecutionSpace>(
        filtered_density, physical_gradient, projection_beta,
        projection_threshold);
    if (sensitivity_filter)
      Kokkos::deep_copy(design_gradient, physical_gradient);
    else
      filter.apply_transpose(physical_gradient, design_gradient);
    return value;
  }
}
