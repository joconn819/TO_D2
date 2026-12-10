#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace topd2
{
  inline double beso_next_target_volume(const double current_volume,
                                       const double final_volume,
                                       const double evolution_rate)
  {
    if (!(std::isfinite(current_volume) && current_volume >= 0.0 &&
          std::isfinite(final_volume) && final_volume >= 0.0 &&
          std::isfinite(evolution_rate) && evolution_rate >= 0.0 &&
          evolution_rate < 1.0))
      throw std::invalid_argument("invalid BESO target-volume evolution inputs");
    if (evolution_rate == 0.0 || current_volume <= final_volume)
      return final_volume;
    return std::max(final_volume, current_volume * (1.0 - evolution_rate));
  }

  inline std::size_t beso_maximum_additions(const std::size_t cells,
                                           const double maximum_addition_ratio)
  {
    if (cells == 0 || !(std::isfinite(maximum_addition_ratio) &&
                        maximum_addition_ratio > 0.0 &&
                        maximum_addition_ratio <= 1.0))
      throw std::invalid_argument("invalid BESO maximum-addition ratio");
    return std::max<std::size_t>(
      1, static_cast<std::size_t>(std::floor(
           maximum_addition_ratio * static_cast<double>(cells) + 1e-12)));
  }

  inline std::size_t beso_swap_budget(const std::size_t cells,
                                      const double move_limit,
                                      const double maximum_addition_ratio,
                                      const double swap_budget_ratio)
  {
    if (cells == 0 || !(std::isfinite(move_limit) && move_limit > 0.0 &&
                        move_limit <= 1.0) ||
        !(std::isfinite(maximum_addition_ratio) &&
          (maximum_addition_ratio == -1.0 ||
           (maximum_addition_ratio > 0.0 && maximum_addition_ratio <= 1.0))) ||
        !(std::isfinite(swap_budget_ratio) && swap_budget_ratio >= 0.0 &&
          swap_budget_ratio <= 1.0))
      throw std::invalid_argument("invalid BESO swap-budget inputs");
    const double discrete_rate = std::min(move_limit, 0.02);
    std::size_t swaps = swap_budget_ratio > 0.0 ?
      std::max<std::size_t>(1, static_cast<std::size_t>(std::floor(
        swap_budget_ratio * static_cast<double>(cells) + 1e-12))) :
      std::max<std::size_t>(1, static_cast<std::size_t>(std::floor(
        discrete_rate * static_cast<double>(cells) + 1e-12)) / 2);
    if (maximum_addition_ratio > 0.0)
      swaps = std::min(swaps, beso_maximum_additions(
        cells, maximum_addition_ratio));
    return swaps;
  }

  inline double beso_historical_average(const double current_raw,
                                        const double previous_raw,
                                        const bool has_previous)
  {
    return has_previous ? 0.5 * (current_raw + previous_raw) : current_raw;
  }

  inline double beso_evolutionary_rate(const double move_limit,
                                       const double final_rate,
                                       const unsigned int decay_iterations,
                                       const unsigned int zero_based_iteration)
  {
    const double initial_rate = std::min(move_limit, 0.02);
    if (decay_iterations == 0)
      return initial_rate;
    if (decay_iterations < 2 ||
        !(std::isfinite(initial_rate) && initial_rate > 0.0) ||
        !(std::isfinite(final_rate) && final_rate > 0.0 &&
          final_rate <= initial_rate))
      throw std::invalid_argument("invalid BESO evolutionary-rate schedule");
    const double progress = std::min(
      1.0,
      static_cast<double>(zero_based_iteration) / (decay_iterations - 1));
    return initial_rate + progress * (final_rate - initial_rate);
  }

  // A volume-controlled bidirectional evolutionary update for uniform-cell
  // meshes. Sensitivities are ranked per unit volume. Ties are resolved by
  // cell index so CPU and CUDA produce the same binary design.
  template <typename ExecutionSpace>
  class BidirectionalEvolution
  {
  public:
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;

    void update(const View &design,
                const View &objective_gradient,
                const View &volume_gradient,
                const View &updated,
                const double target_volume,
                const double move_limit,
                const double lower_bound,
                const double upper_bound,
                std::vector<double> *ranking_scores = nullptr,
                const double maximum_addition_ratio = -1.0,
                const double swap_budget_ratio = 0.0)
    {
      const std::size_t n = design.extent(0);
      if (n == 0 || objective_gradient.extent(0) != n ||
          volume_gradient.extent(0) != n || updated.extent(0) != n ||
          design.data() == updated.data() ||
          !(std::isfinite(target_volume) && target_volume >= 0.0) ||
          !(std::isfinite(move_limit) && move_limit > 0.0 && move_limit <= 1.0) ||
          lower_bound != 0.0 || upper_bound != 1.0 ||
          !(std::isfinite(maximum_addition_ratio) &&
            (maximum_addition_ratio == -1.0 ||
             (maximum_addition_ratio > 0.0 && maximum_addition_ratio <= 1.0))) ||
          !(std::isfinite(swap_budget_ratio) && swap_budget_ratio >= 0.0 &&
            swap_budget_ratio <= 1.0))
        throw std::invalid_argument("invalid BESO update inputs");

      const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
      const auto df = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), objective_gradient);
      const auto dv = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), volume_gradient);
      std::vector<double> score(n);
      std::vector<double> raw_score(n);
      std::vector<unsigned char> active(n);
      double cell_volume = 0.0;
      for (std::size_t i = 0; i < n; ++i)
        {
          if (!(std::isfinite(x(i)) && x(i) >= 0.0 && x(i) <= 1.0 &&
                std::isfinite(df(i)) && std::isfinite(dv(i)) && dv(i) > 0.0))
            throw std::invalid_argument("BESO requires finite sensitivities and positive cell volumes");
          if (i == 0)
            cell_volume = dv(i);
          else if (std::abs(dv(i) - cell_volume) >
                   1e-10 * std::max(1.0, cell_volume))
            throw std::invalid_argument("BESO currently requires uniform cell volumes");
          const double current_score = -df(i) / dv(i);
          raw_score[i] = current_score;
          score[i] = beso_historical_average(
            current_score,
            initialized_scores_ && previous_scores_.size() == n ?
              previous_scores_[i] : 0.0,
            initialized_scores_ && previous_scores_.size() == n);
          active[i] = x(i) >= 0.5 ? 1 : 0;
        }
      // BESO's history term averages the current and immediately previous
      // raw sensitivity numbers. Storing the smoothed score here would create
      // a recursive exponential average and add unintended multi-step lag.
      previous_scores_ = std::move(raw_score);
      initialized_scores_ = true;
      if (ranking_scores != nullptr)
        *ranking_scores = score;

      const std::size_t target_count = std::min(
        n, static_cast<std::size_t>(std::floor(target_volume / cell_volume + 1e-12)));
      // BESO's evolutionary rate is capped independently of the continuous
      // optimizer move limit. Large jumps from the fully solid initialization
      // produce poor designs, so retain the tested 2% per-update ceiling.
      const double discrete_rate = std::min(move_limit, 0.02);
      const std::size_t maximum_changes = std::max<std::size_t>(
        2, static_cast<std::size_t>(
             std::floor(discrete_rate * static_cast<double>(n) + 1e-12)));
      std::vector<std::size_t> by_score(n);
      for (std::size_t i = 0; i < n; ++i)
        by_score[i] = i;
      std::stable_sort(by_score.begin(), by_score.end(), [&](const auto a, const auto b) {
        return score[a] == score[b] ? a < b : score[a] > score[b];
      });

      std::vector<unsigned char> desired(n, 0);
      for (std::size_t rank = 0; rank < target_count; ++rank)
        desired[by_score[rank]] = 1;

      std::vector<std::size_t> add, remove;
      for (std::size_t i = 0; i < n; ++i)
        if (desired[i] && !active[i]) add.push_back(i);
        else if (!desired[i] && active[i]) remove.push_back(i);
      std::stable_sort(add.begin(), add.end(), [&](const auto a, const auto b) {
        return score[a] == score[b] ? a < b : score[a] > score[b];
      });
      std::stable_sort(remove.begin(), remove.end(), [&](const auto a, const auto b) {
        return score[a] == score[b] ? a < b : score[a] < score[b];
      });
      // The best-score target set is reached gradually, with the move budget
      // counted as changed cell volume. A swap consumes two cell changes.
      std::size_t budget = maximum_changes;
      const auto current_count = static_cast<std::size_t>(
        std::count(active.begin(), active.end(), static_cast<unsigned char>(1)));
      if (current_count < target_count)
        {
          const auto count = std::min({target_count - current_count, add.size(), budget});
          for (std::size_t k = 0; k < count; ++k) active[add[k]] = 1;
        }
      else if (current_count > target_count)
        {
          const auto count = std::min({current_count - target_count, remove.size(), budget});
          for (std::size_t k = 0; k < count; ++k) active[remove[k]] = 0;
        }
      else
        {
          auto swaps = std::min(
            add.size(), beso_swap_budget(n, move_limit,
                                          maximum_addition_ratio,
                                          swap_budget_ratio));
          for (std::size_t k = 0; k < swaps; ++k)
            if (score[add[k]] > score[remove[k]])
              {
                active[add[k]] = 1;
                active[remove[k]] = 0;
              }
        }

      auto host_updated = Kokkos::create_mirror_view(updated);
      for (std::size_t i = 0; i < n; ++i)
        host_updated(i) = active[i] ? 1.0 : 0.0;
      Kokkos::deep_copy(updated, host_updated);
      ExecutionSpace().fence();
    }

  private:
    std::vector<double> previous_scores_;
    bool initialized_scores_ = false;
  };
}
