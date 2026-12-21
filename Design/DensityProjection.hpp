#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace topd2
{
  struct RobustProjectionThresholds
  {
    double eroded;
    double intermediate;
    double dilated;
  };

  inline RobustProjectionThresholds robust_projection_thresholds(
    const double intermediate_threshold,
    const double threshold_offset)
  {
    if (!(std::isfinite(intermediate_threshold) &&
          std::isfinite(threshold_offset) && threshold_offset > 0.0 &&
          intermediate_threshold - threshold_offset > 0.0 &&
          intermediate_threshold + threshold_offset < 1.0))
      throw std::invalid_argument(
        "robust projection thresholds must lie strictly between zero and one");
    return {intermediate_threshold + threshold_offset,
            intermediate_threshold,
            intermediate_threshold - threshold_offset};
  }

  enum class ProjectionField { eroded, intermediate, dilated };

  // Reporting changes neither the PDE field nor the volume constraint.
  template <typename Field>
  const Field &reported_projection_field(const ProjectionField selection,
                                         const Field &eroded,
                                         const Field &intermediate,
                                         const Field &dilated)
  {
    if (selection == ProjectionField::eroded)
      return eroded;
    if (selection == ProjectionField::dilated)
      return dilated;
    return intermediate;
  }

  struct SmoothProjectionOptions
  {
    bool enabled = false;
    bool robust = false;
    double threshold = 0.5;
    double threshold_offset = 0.05;
    double beta = 1.0;
    double beta_final = 1.0;
    unsigned int continuation_iterations = 0;
    ProjectionField output_field = ProjectionField::intermediate;
  };

  inline RobustProjectionThresholds projection_thresholds(
    const SmoothProjectionOptions &options)
  {
    if (options.robust)
      return robust_projection_thresholds(options.threshold,
                                          options.threshold_offset);
    return {options.threshold, options.threshold, options.threshold};
  }

  inline double projection_continuation_beta(
    const double initial_beta,
    const double final_beta,
    const unsigned int continuation_steps,
    const unsigned int completed_steps)
  {
    if (!(std::isfinite(initial_beta) && initial_beta > 0.0) ||
        !(std::isfinite(final_beta) && final_beta > 0.0))
      throw std::invalid_argument("projection beta values must be positive and finite");
    if (continuation_steps == 0)
      return initial_beta;
    const double fraction =
      static_cast<double>(completed_steps < continuation_steps ?
                            completed_steps : continuation_steps) /
      static_cast<double>(continuation_steps);
    return initial_beta + fraction * (final_beta - initial_beta);
  }

  template <typename ExecutionSpace, typename DesignView, typename GradientView>
  double projection_linearized_volume_target(const DesignView &design,
                                              const GradientView &volume_gradient,
                                              const double current_volume,
                                              const double target_volume)
  {
    if (design.extent(0) == 0 ||
        design.extent(0) != volume_gradient.extent(0) ||
        !std::isfinite(current_volume) || !std::isfinite(target_volume))
      throw std::invalid_argument("invalid projected-volume linearization inputs");
    double design_dot_gradient = 0.0;
    Kokkos::parallel_reduce(
      "projection_volume_linearization",
      Kokkos::RangePolicy<ExecutionSpace>(0, design.extent(0)),
      KOKKOS_LAMBDA(const std::size_t i, double &sum) {
        sum += design(i) * volume_gradient(i);
      },
      design_dot_gradient);
    ExecutionSpace().fence();
    return design_dot_gradient + target_volume - current_volume;
  }

  template <typename ExecutionSpace, typename InputView, typename OutputView>
  void apply_smooth_heaviside_projection(const InputView &filtered_density,
                                         const OutputView &physical_density,
                                         const double beta,
                                         const double threshold);

  template <typename ExecutionSpace,
            typename Filter,
            typename DesignView,
            typename DensityView,
            typename VolumeView>
  void correct_projected_design_volume(const Filter &filter,
                                       const DesignView &original_design,
                                       const DesignView &candidate_design,
                                       const DensityView &filtered_density,
                                       const DensityView &physical_density,
                                       const VolumeView &cell_volumes,
                                       const double target_volume,
                                       const double move_limit,
                                       const double minimum_density,
                                       const double maximum_density,
                                       const double beta,
                                       const double threshold)
  {
    const std::size_t n = candidate_design.extent(0);
    if (n == 0 || original_design.extent(0) != n ||
        filtered_density.extent(0) != n || physical_density.extent(0) != n ||
        cell_volumes.extent(0) != n || !(std::isfinite(target_volume)) ||
        !(std::isfinite(move_limit) && move_limit > 0.0) ||
        !(std::isfinite(minimum_density) && std::isfinite(maximum_density) &&
          minimum_density >= 0.0 && maximum_density > minimum_density) ||
        !(std::isfinite(beta) && beta > 0.0) ||
        !(std::isfinite(threshold) && threshold > 0.0 && threshold < 1.0))
      throw std::invalid_argument("invalid projected-volume correction inputs");

    using MemorySpace = typename DesignView::memory_space;
    Kokkos::View<double *, MemorySpace> base_design("projection_volume_base", n);
    Kokkos::View<double *, MemorySpace> lower_bounds("projection_volume_lower", n);
    Kokkos::View<double *, MemorySpace> upper_bounds("projection_volume_upper", n);
    const auto host_original = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), original_design);
    const auto host_candidate = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), candidate_design);
    auto host_base = Kokkos::create_mirror_view(base_design);
    auto host_lower = Kokkos::create_mirror_view(lower_bounds);
    auto host_upper = Kokkos::create_mirror_view(upper_bounds);
    for (std::size_t i = 0; i < n; ++i)
      {
        const double lower = std::max(minimum_density,
                                      host_original(i) - move_limit);
        const double upper = std::min(maximum_density,
                                      host_original(i) + move_limit);
        host_base(i) = host_candidate(i);
        host_lower(i) = lower;
        host_upper(i) = upper;
      }
    Kokkos::deep_copy(base_design, host_base);
    Kokkos::deep_copy(lower_bounds, host_lower);
    Kokkos::deep_copy(upper_bounds, host_upper);

    auto volume_at_shift = [&](const double shift) {
      Kokkos::parallel_for(
        "projected_volume_shift_design",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          candidate_design(i) = fmin(
            upper_bounds(i),
            fmax(lower_bounds(i), base_design(i) + shift));
        });
      ExecutionSpace().fence();
      filter.apply_density(candidate_design, filtered_density,
                           minimum_density, maximum_density);
      apply_smooth_heaviside_projection<ExecutionSpace>(
        filtered_density, physical_density, beta, threshold);
      double volume = 0.0;
      Kokkos::parallel_reduce(
        "projected_volume_shift_integral",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          sum += physical_density(i) * cell_volumes(i);
        },
        volume);
      ExecutionSpace().fence();
      return volume;
    };

    const double lower_shift = -2.0 * maximum_density;
    const double upper_shift = 2.0 * maximum_density;
    const double minimum_volume = volume_at_shift(lower_shift);
    const double maximum_volume = volume_at_shift(upper_shift);
    const double tolerance = 1e-12 * std::max(1.0, maximum_volume);
    if (target_volume < minimum_volume - tolerance ||
        target_volume > maximum_volume + tolerance)
      throw std::invalid_argument(
        "projected target volume is infeasible under move limits");
    double lower = lower_shift;
    double upper = upper_shift;
    for (unsigned int iteration = 0; iteration < 48; ++iteration)
      {
        const double midpoint = 0.5 * (lower + upper);
        if (volume_at_shift(midpoint) > target_volume)
          upper = midpoint;
        else
          lower = midpoint;
      }
    (void)volume_at_shift(0.5 * (lower + upper));
  }

  // Correct only active variables while retaining fixed values in the filter input.
  template <typename ExecutionSpace, typename Filter, typename DesignView,
            typename DensityView, typename VolumeView>
  void correct_regional_projected_design_volume(
    const Filter &filter, const DesignView &original, const DesignView &candidate,
    const DensityView &full_input, const DensityView &filtered,
    const DensityView &physical, const VolumeView &volumes,
    const std::vector<unsigned int> &active_cells,
    const std::vector<double> &fixed_input, const double target_volume,
    const double move_limit, const double minimum_density, const double beta,
    const double threshold)
  {
    const auto n = candidate.extent(0);
    if (n == 0 || original.extent(0) != n || active_cells.size() != n ||
        fixed_input.size() != full_input.extent(0) ||
        filtered.extent(0) != fixed_input.size() ||
        physical.extent(0) != fixed_input.size() ||
        volumes.extent(0) != fixed_input.size() ||
        !std::isfinite(target_volume) || !(move_limit > 0.0) ||
        !(minimum_density >= 0.0 && minimum_density < 1.0))
      throw std::invalid_argument("invalid regional projected-volume inputs");
    const auto base = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), candidate);
    const auto previous = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), original);
    std::vector<double> base_values(n), previous_values(n);
    for (std::size_t i = 0; i < n; ++i)
      {
        base_values[i] = base(i);
        previous_values[i] = previous(i);
      }
    auto trial = Kokkos::create_mirror(candidate);
    auto full = Kokkos::create_mirror_view(full_input);
    for (const auto cell : active_cells)
      if (cell >= fixed_input.size())
        throw std::invalid_argument("regional projected-volume cell out of bounds");
    auto volume_at_shift = [&](const double shift) {
      for (std::size_t i = 0; i < fixed_input.size(); ++i)
        full(i) = fixed_input[i];
      for (std::size_t i = 0; i < n; ++i)
        {
          trial(i) = std::clamp(base_values[i] + shift,
            std::max(minimum_density, previous_values[i] - move_limit),
            std::min(1.0, previous_values[i] + move_limit));
          full(active_cells[i]) = trial(i);
        }
      Kokkos::deep_copy(candidate, trial);
      Kokkos::deep_copy(full_input, full);
      filter.apply_density(full_input, filtered, minimum_density, 1.0);
      apply_smooth_heaviside_projection<ExecutionSpace>(
        filtered, physical, beta, threshold);
      double volume = 0.0;
      Kokkos::parallel_reduce("regional_projected_volume",
        Kokkos::RangePolicy<ExecutionSpace>(0, physical.extent(0)),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          sum += physical(i) * volumes(i);
        }, volume);
      ExecutionSpace().fence();
      return volume;
    };
    const double low_volume = volume_at_shift(-2.0);
    const double high_volume = volume_at_shift(2.0);
    const double tolerance = 1e-12 * std::max(1.0, high_volume);
    if (target_volume < low_volume - tolerance || target_volume > high_volume + tolerance)
      throw std::invalid_argument("regional projected target volume is infeasible under move limits");
    double lower = -2.0, upper = 2.0;
    for (unsigned int iteration = 0; iteration < 48; ++iteration)
      {
        const double midpoint = 0.5 * (lower + upper);
        if (volume_at_shift(midpoint) > target_volume)
          upper = midpoint;
        else
          lower = midpoint;
      }
    (void)volume_at_shift(0.5 * (lower + upper));
  }

  KOKKOS_INLINE_FUNCTION double smooth_heaviside_projection(
    const double density,
    const double beta,
    const double threshold)
  {
    const double denominator = Kokkos::tanh(beta * threshold) +
      Kokkos::tanh(beta * (1.0 - threshold));
    return (Kokkos::tanh(beta * threshold) +
            Kokkos::tanh(beta * (density - threshold))) /
           denominator;
  }

  KOKKOS_INLINE_FUNCTION double smooth_heaviside_projection_derivative(
    const double density,
    const double beta,
    const double threshold)
  {
    const double denominator = Kokkos::tanh(beta * threshold) +
      Kokkos::tanh(beta * (1.0 - threshold));
    const double tangent = Kokkos::tanh(beta * (density - threshold));
    return beta * (1.0 - tangent * tangent) / denominator;
  }

  template <typename ExecutionSpace, typename InputView, typename OutputView>
  void apply_smooth_heaviside_projection(const InputView &filtered_density,
                                         const OutputView &physical_density,
                                         const double beta,
                                         const double threshold)
  {
    if (filtered_density.extent(0) != physical_density.extent(0))
      throw std::invalid_argument("projection input and output sizes differ");
    Kokkos::parallel_for(
      "apply_smooth_heaviside_projection",
      Kokkos::RangePolicy<ExecutionSpace>(0, filtered_density.extent(0)),
      KOKKOS_LAMBDA(const std::size_t i) {
        physical_density(i) = smooth_heaviside_projection(
          filtered_density(i), beta, threshold);
      });
    ExecutionSpace().fence();
  }

  template <typename ExecutionSpace, typename DensityView, typename GradientView>
  void apply_smooth_heaviside_derivative(const DensityView &filtered_density,
                                         const GradientView &gradient,
                                         const double beta,
                                         const double threshold)
  {
    if (filtered_density.extent(0) != gradient.extent(0))
      throw std::invalid_argument("projection gradient sizes differ");
    Kokkos::parallel_for(
      "apply_smooth_heaviside_derivative",
      Kokkos::RangePolicy<ExecutionSpace>(0, filtered_density.extent(0)),
      KOKKOS_LAMBDA(const std::size_t i) {
        gradient(i) *= smooth_heaviside_projection_derivative(
          filtered_density(i), beta, threshold);
      });
    ExecutionSpace().fence();
  }

  template <typename ExecutionSpace, typename DensityView>
  void apply_density_floor(const DensityView &density,
                           const double minimum_density)
  {
    Kokkos::parallel_for(
      "apply_density_floor",
      Kokkos::RangePolicy<ExecutionSpace>(0, density.extent(0)),
      KOKKOS_LAMBDA(const std::size_t i) {
        density(i) = fmax(density(i), minimum_density);
      });
    ExecutionSpace().fence();
  }

  template <typename ExecutionSpace, typename DensityView>
  void apply_density_bounds(const DensityView &density,
                            const double minimum_density,
                            const double maximum_density)
  {
    if (!(std::isfinite(minimum_density) && std::isfinite(maximum_density) &&
          minimum_density >= 0.0 && maximum_density > minimum_density))
      throw std::invalid_argument("invalid density bounds");
    Kokkos::parallel_for(
      "apply_density_bounds",
      Kokkos::RangePolicy<ExecutionSpace>(0, density.extent(0)),
      KOKKOS_LAMBDA(const std::size_t i) {
        density(i) = fmin(maximum_density,
                          fmax(minimum_density, density(i)));
      });
    ExecutionSpace().fence();
  }

  template <typename ExecutionSpace,
            typename FilteredView,
            typename ProjectedView,
            typename GradientView>
  void apply_smooth_heaviside_derivative_with_floor(
    const FilteredView &filtered_density,
    const ProjectedView &projected_density,
    const GradientView &gradient,
    const double beta,
    const double threshold,
    const double minimum_density)
  {
    if (filtered_density.extent(0) != projected_density.extent(0) ||
        filtered_density.extent(0) != gradient.extent(0))
      throw std::invalid_argument("projection gradient sizes differ");
    Kokkos::parallel_for(
      "apply_smooth_heaviside_derivative_with_floor",
      Kokkos::RangePolicy<ExecutionSpace>(0, filtered_density.extent(0)),
      KOKKOS_LAMBDA(const std::size_t i) {
        gradient(i) = projected_density(i) > minimum_density ?
          gradient(i) * smooth_heaviside_projection_derivative(
                          filtered_density(i), beta, threshold) : 0.0;
      });
    ExecutionSpace().fence();
  }
}
