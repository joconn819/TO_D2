#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace topd2
{
  // A separable MMA subproblem for one linear inequality (the volume bound).
  // The asymptotes adapt from the last two designs; the scalar dual variable
  // is found by bisection, while all per-design work runs in ExecutionSpace.
  template <typename ExecutionSpace>
  class MovingAsymptotes
  {
  public:
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;

    void update(const View &design,
                const View &objective_gradient,
                const View &volume_gradient,
                const View &updated,
                const double maximum_volume,
                const double move_limit,
                const double lower_bound,
                const double upper_bound)
    {
      const std::size_t n = design.extent(0);
      const auto x = design;
      const auto dfdx = objective_gradient;
      const auto dvdx = volume_gradient;
      if (n == 0 || objective_gradient.extent(0) != n ||
          volume_gradient.extent(0) != n || updated.extent(0) != n ||
          design.data() == updated.data() ||
          !(std::isfinite(maximum_volume) && maximum_volume >= 0.0) ||
          !(std::isfinite(move_limit) && move_limit > 0.0) ||
          !(std::isfinite(lower_bound) && std::isfinite(upper_bound) &&
            lower_bound < upper_bound))
        throw std::invalid_argument("invalid MMA update inputs");

      int invalid_entries = 0;
      double minimum_reachable_volume = 0.0;
      Kokkos::parallel_reduce(
        "mma_validate_inputs",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, int &invalid) {
          if (!Kokkos::isfinite(x(i)) || !Kokkos::isfinite(dfdx(i)) ||
              !Kokkos::isfinite(dvdx(i)) ||
              x(i) < lower_bound || x(i) > upper_bound || dvdx(i) < 0.0)
            ++invalid;
        },
        invalid_entries);
      if (invalid_entries != 0)
        throw std::invalid_argument(
          "MMA requires finite inputs, bounded designs, and nonnegative volume gradients");
      Kokkos::parallel_reduce(
        "mma_check_reachable_volume",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          sum += dvdx(i) * fmax(lower_bound, x(i) - move_limit);
        },
        minimum_reachable_volume);
      if (minimum_reachable_volume >
          maximum_volume + 1e-12 * fmax(1.0, maximum_volume))
        throw std::invalid_argument(
          "MMA volume target is infeasible within variable bounds and move limits");

      if (!initialized_)
        {
          asymptote_lower_ = View("mma_asymptote_lower", n);
          asymptote_upper_ = View("mma_asymptote_upper", n);
          previous_design_ = View("mma_previous_design", n);
          older_design_ = View("mma_older_design", n);
          const auto x = design;
          const auto lo = asymptote_lower_;
          const auto up = asymptote_upper_;
          const auto prev = previous_design_;
          const auto older = older_design_;
          const double span = upper_bound - lower_bound;
          Kokkos::parallel_for(
            "mma_initialize_asymptotes",
            Kokkos::RangePolicy<ExecutionSpace>(0, n),
            KOKKOS_LAMBDA(const std::size_t i) {
              lo(i) = x(i) - 0.5 * span;
              up(i) = x(i) + 0.5 * span;
              prev(i) = x(i);
              older(i) = x(i);
            });
          initialized_ = true;
          size_ = n;
        }
      else if (size_ != n)
        throw std::invalid_argument("MMA design size cannot change during an optimization");

      const auto lo = asymptote_lower_;
      const auto up = asymptote_upper_;
      const auto prev = previous_design_;
      const auto older = older_design_;
      const double span = upper_bound - lower_bound;
      Kokkos::parallel_for(
        "mma_update_asymptotes",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          const double trend = (x(i) - prev(i)) * (prev(i) - older(i));
          const double factor = trend > 0.0 ? 1.2 : (trend < 0.0 ? 0.7 : 1.0);
          const double old_lower_distance = prev(i) - lo(i);
          const double old_upper_distance = up(i) - prev(i);
          lo(i) = x(i) - factor * old_lower_distance;
          up(i) = x(i) + factor * old_upper_distance;
          lo(i) = fmin(lo(i), x(i) - 0.01 * span);
          up(i) = fmax(up(i), x(i) + 0.01 * span);
        });

      View p0("mma_p0", n), q0("mma_q0", n), p1("mma_p1", n), q1("mma_q1", n);
      View variable_lower("mma_variable_lower", n);
      View variable_upper("mma_variable_upper", n);
      const double move = move_limit;
      Kokkos::parallel_for(
        "mma_build_approximations",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          const double distance_lower = fmax(x(i) - lo(i), 0.01 * span);
          const double distance_upper = fmax(up(i) - x(i), 0.01 * span);
          variable_lower(i) = fmax(lower_bound, x(i) - move);
          variable_upper(i) = fmin(upper_bound, x(i) + move);
          const double regularization = 1e-8 * span * span;
          p0(i) = fmax(dfdx(i), 0.0) * distance_upper * distance_upper + regularization;
          q0(i) = fmax(-dfdx(i), 0.0) * distance_lower * distance_lower + regularization;
          p1(i) = fmax(dvdx(i), 0.0) * distance_upper * distance_upper + regularization;
          q1(i) = fmax(-dvdx(i), 0.0) * distance_lower * distance_lower + regularization;
        });

      auto compute_volume = [&](const double multiplier) {
        double volume = 0.0;
        Kokkos::parallel_reduce(
          "mma_candidate_volume",
          Kokkos::RangePolicy<ExecutionSpace>(0, n),
          KOKKOS_LAMBDA(const std::size_t i, double &sum) {
            const double p = p0(i) + multiplier * p1(i);
            const double q = q0(i) + multiplier * q1(i);
            const double root_p = sqrt(p);
            const double root_q = sqrt(q);
            const double candidate = (root_p * lo(i) + root_q * up(i)) /
              (root_p + root_q);
            const double bounded = fmin(variable_upper(i),
                                        fmax(variable_lower(i), candidate));
            sum += dvdx(i) * bounded;
          },
          volume);
        return volume;
      };

      double upper_multiplier = 1.0;
      for (unsigned int expansion = 0;
           expansion < 80 && compute_volume(upper_multiplier) > maximum_volume;
           ++expansion)
        upper_multiplier *= 10.0;
      if (!std::isfinite(upper_multiplier) ||
          compute_volume(upper_multiplier) > maximum_volume +
            1e-10 * fmax(1.0, maximum_volume))
        throw std::runtime_error("MMA could not bracket the volume constraint multiplier");

      double lower_multiplier = 0.0;
      for (unsigned int iteration = 0; iteration < 64; ++iteration)
        {
          const double middle = 0.5 * (lower_multiplier + upper_multiplier);
          if (compute_volume(middle) > maximum_volume)
            lower_multiplier = middle;
          else
            upper_multiplier = middle;
        }
      const double multiplier = upper_multiplier;
      const auto result = updated;
      Kokkos::parallel_for(
        "mma_write_candidate",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          const double p = p0(i) + multiplier * p1(i);
          const double q = q0(i) + multiplier * q1(i);
          const double root_p = sqrt(p);
          const double root_q = sqrt(q);
          const double candidate = (root_p * lo(i) + root_q * up(i)) /
            (root_p + root_q);
          result(i) = fmin(variable_upper(i),
                           fmax(variable_lower(i), candidate));
          older(i) = prev(i);
          prev(i) = x(i);
        });
      ExecutionSpace().fence();
    }

  private:
    View asymptote_lower_;
    View asymptote_upper_;
    View previous_design_;
    View older_design_;
    std::size_t size_ = 0;
    bool initialized_ = false;
  };
}
