#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace topd2
{
  // A basic, removal-only evolutionary structural optimization (ESO) update.
  // Solid elements are ranked by benefit per unit volume (-df/dx / dv/dx),
  // and the least beneficial active elements are removed until either the
  // target volume is reached or the per-update removal budget is exhausted.
  // The update is intentionally monotone: ESO never adds an element back.
  // Required cells never enter the removal order. Return the exact active
  // count so termination does not depend on a floating-point volume sum.
  template <typename ExecutionSpace>
  class EvolutionaryStructuralOptimization
  {
  public:
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;

    std::size_t update(const View &design,
                const View &objective_gradient,
                const View &volume_gradient,
                const View &updated,
                const double target_volume,
                const double removal_rate,
                const std::vector<unsigned char> &required = {})
    {
      const std::size_t n = design.extent(0);
      if (n == 0 || objective_gradient.extent(0) != n ||
          volume_gradient.extent(0) != n || updated.extent(0) != n ||
          design.data() == updated.data() || objective_gradient.data() == updated.data() ||
          volume_gradient.data() == updated.data() ||
          (!required.empty() && required.size() != n) ||
          !(std::isfinite(target_volume) && target_volume >= 0.0) ||
          !(std::isfinite(removal_rate) && removal_rate > 0.0 &&
            removal_rate <= 1.0))
        throw std::invalid_argument("invalid ESO update inputs");

      const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
      const auto df = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), objective_gradient);
      const auto dv = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), volume_gradient);
      std::vector<double> score(n);
      std::vector<unsigned char> active(n);
      double cell_volume = 0.0;
      std::size_t active_count = 0;
      for (std::size_t i = 0; i < n; ++i)
        {
          if (!(std::isfinite(x(i)) && (x(i) == 0.0 || x(i) == 1.0) &&
                std::isfinite(df(i)) && std::isfinite(dv(i)) && dv(i) > 0.0))
            throw std::invalid_argument(
              "ESO requires finite sensitivities and a binary design");
          if (i == 0)
            cell_volume = dv(i);
          else if (std::abs(dv(i) - cell_volume) >
                   1e-10 * cell_volume)
            throw std::invalid_argument("ESO currently requires uniform cell volumes");
          active[i] = x(i) == 1.0 ? 1 : 0;
          if (!required.empty() && (required[i] > 1 || (required[i] && !active[i])))
            throw std::invalid_argument("invalid ESO required cell");
          active_count += active[i];
          score[i] = -df(i) / dv(i);
          if (!std::isfinite(score[i]))
            throw std::invalid_argument("nonfinite ESO ranking score");
        }

      const double cells = std::min(static_cast<double>(n), target_volume / cell_volume);
      const auto target_count = std::min(active_count, static_cast<std::size_t>(
        std::floor(cells + std::max(1e-12, 4 * std::numeric_limits<double>::epsilon() * cells))));
      const auto removal_budget = static_cast<std::size_t>(
        std::floor(removal_rate * n + 1e-12));
      if (!removal_budget && active_count > target_count)
        throw std::invalid_argument("ESO removal budget is smaller than one cell");
      const auto remove_count = std::min(active_count - target_count,
                                         removal_budget);
      std::vector<std::size_t> removal_order;
      removal_order.reserve(active_count);
      for (std::size_t i = 0; i < n; ++i)
        if (active[i] && (required.empty() || !required[i]))
          removal_order.push_back(i);
      if (removal_order.size() < active_count - target_count)
        throw std::invalid_argument("ESO target volume excludes required cells");
      std::stable_sort(removal_order.begin(), removal_order.end(),
                       [&](const auto a, const auto b) {
                         return score[a] == score[b] ? a < b : score[a] < score[b];
                       });
      for (std::size_t k = 0; k < remove_count; ++k)
        active[removal_order[k]] = 0;

      auto host_updated = Kokkos::create_mirror_view(updated);
      for (std::size_t i = 0; i < n; ++i)
        host_updated(i) = active[i] ? 1.0 : 0.0;
      Kokkos::deep_copy(updated, host_updated);
      ExecutionSpace().fence();
      return active_count - remove_count;
    }
  };
} // namespace topd2
