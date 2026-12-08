#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <stdexcept>

namespace topd2
{
  // Standard OC update for a single volume constraint and negative objective
  // sensitivities. The volume multiplier is found on the host; trial updates
  // and their weighted volume reductions run on the selected execution space.
  template <typename ExecutionSpace>
  class OptimalityCriteria
  {
  public:
    template <typename MemorySpace>
    void update(const Kokkos::View<const double *, MemorySpace> &design,
                const Kokkos::View<const double *, MemorySpace> &sensitivity,
                const Kokkos::View<const double *, MemorySpace> &cell_volume,
                const Kokkos::View<double *, MemorySpace> &updated,
                const double target_volume,
                const double move_limit,
                const double minimum_density = 0.001,
                const double maximum_density = 1.0) const
    {
      const std::size_t n = design.extent(0);
      if (n == 0 || sensitivity.extent(0) != n || cell_volume.extent(0) != n ||
          updated.extent(0) != n || move_limit <= 0.0 ||
          minimum_density < 0.0 || maximum_density <= minimum_density)
        throw std::invalid_argument("invalid OC update inputs");

      double feasible_minimum = 0.0;
      double feasible_maximum = 0.0;
      Kokkos::parallel_reduce(
        "oc_feasible_minimum",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          const double lo = fmax(minimum_density, design(i) - move_limit);
          sum += lo * cell_volume(i);
        },
        feasible_minimum);
      Kokkos::parallel_reduce(
        "oc_feasible_maximum",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          const double hi = fmin(maximum_density, design(i) + move_limit);
          sum += hi * cell_volume(i);
        },
        feasible_maximum);
      ExecutionSpace().fence();
      const double volume_tolerance = 1e-12 * fmax(1.0, feasible_maximum);
      if (!std::isfinite(target_volume) ||
          target_volume < feasible_minimum - volume_tolerance ||
          target_volume > feasible_maximum + volume_tolerance)
        throw std::invalid_argument("OC target volume is infeasible under move limits");

      double descent_measure = 0.0;
      double current_volume = 0.0;
      Kokkos::parallel_reduce(
        "oc_descent_measure",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          sum += fmax(-sensitivity(i), 0.0) * cell_volume(i);
        },
        descent_measure);
      Kokkos::parallel_reduce(
        "oc_current_volume",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          sum += design(i) * cell_volume(i);
        },
        current_volume);
      ExecutionSpace().fence();
      if (descent_measure == 0.0 &&
          std::abs(current_volume - target_volume) <= volume_tolerance)
        {
          Kokkos::deep_copy(updated, design);
          ExecutionSpace().fence();
          return;
        }

      auto trial_volume = [&](const double multiplier) {
        double volume = 0.0;
        Kokkos::parallel_reduce(
          "oc_trial_volume",
          Kokkos::RangePolicy<ExecutionSpace>(0, n),
          KOKKOS_LAMBDA(const std::size_t i, double &sum) {
            const double lo = fmax(minimum_density, design(i) - move_limit);
            const double hi = fmin(maximum_density, design(i) + move_limit);
            const double ratio = sqrt(fmax(-sensitivity(i), 1e-30) /
                                      (multiplier * cell_volume(i)));
            const double candidate = design(i) * ratio;
            sum += fmin(hi, fmax(lo, candidate)) * cell_volume(i);
          },
          volume);
        ExecutionSpace().fence();
        return volume;
      };

      double lower_multiplier = 0.0;
      double upper_multiplier = 1.0;
      while (trial_volume(upper_multiplier) > target_volume &&
             upper_multiplier < 1e30)
        upper_multiplier *= 2.0;
      for (unsigned int iteration = 0; iteration < 80; ++iteration)
        {
          const double multiplier =
            0.5 * (lower_multiplier + upper_multiplier);
          if (trial_volume(multiplier) > target_volume)
            lower_multiplier = multiplier;
          else
            upper_multiplier = multiplier;
        }

      const double multiplier = 0.5 * (lower_multiplier + upper_multiplier);
      Kokkos::parallel_for(
        "oc_update",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          const double lo = fmax(minimum_density, design(i) - move_limit);
          const double hi = fmin(maximum_density, design(i) + move_limit);
          const double ratio = sqrt(fmax(-sensitivity(i), 1e-30) /
                                    (multiplier * cell_volume(i)));
          updated(i) = fmin(hi, fmax(lo, design(i) * ratio));
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void update(const Kokkos::View<double *, MemorySpace> &design,
                const Kokkos::View<double *, MemorySpace> &sensitivity,
                const Kokkos::View<double *, MemorySpace> &cell_volume,
                const Kokkos::View<double *, MemorySpace> &updated,
                const double target_volume,
                const double move_limit,
                const double minimum_density = 0.001,
                const double maximum_density = 1.0) const
    {
      update(Kokkos::View<const double *, MemorySpace>(design),
             Kokkos::View<const double *, MemorySpace>(sensitivity),
             Kokkos::View<const double *, MemorySpace>(cell_volume),
             updated,
             target_volume,
             move_limit,
             minimum_density,
             maximum_density);
    }
  };
} // namespace topd2
