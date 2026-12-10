#pragma once

#include "BidirectionalEvolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <queue>
#include <stdexcept>
#include <vector>

namespace topd2
{
  // Connectivity-constrained BESO for uniform 2D cantilever grids. It follows
  // the classic sensitivity-ranked proposal while admitting only connected
  // frontier additions and non-articulation deletions, preserving mandatory
  // attachments and the per-update flip budget. Local checkerboard edits are
  // rejected so the pixel boundary does not create non-manifold point contacts.
  template <typename ExecutionSpace>
  class ConnectedBidirectionalEvolution
  {
  public:
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;

    bool has_active_swap_tabu() const
    {
      return std::any_of(tabu_until_.begin(), tabu_until_.end(),
                         [&](const auto expiry) {
        return expiry >= update_index_ && expiry != 0;
      });
    }

    void update(const View &design,
                const View &objective_gradient,
                const View &volume_gradient,
                const View &updated,
                const double target_volume,
                const double move_limit,
                const double lower_bound,
                const double upper_bound,
                const unsigned int cells_x,
                const unsigned int cells_y,
                const double maximum_addition_ratio = -1.0,
                const double swap_budget_ratio = 0.0,
                const unsigned int swap_tabu_updates = 0)
    {
      const std::size_t n = design.extent(0);
      if (cells_x == 0 || cells_y == 0 ||
          static_cast<std::size_t>(cells_x) * cells_y != n)
        throw std::invalid_argument(
          "connected BESO requires positive 2D grid dimensions matching the design");

      std::vector<double> score;
      classic_.update(design, objective_gradient, volume_gradient, updated,
                      target_volume, move_limit, lower_bound, upper_bound,
                      &score, maximum_addition_ratio, swap_budget_ratio);

      const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
      const auto df = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), objective_gradient);
      const auto dv = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), volume_gradient);
      const auto proposal = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), updated);

      ++update_index_;
      if (tabu_until_.size() != n)
        tabu_until_.assign(n, 0);

      std::vector<unsigned char> required(n, 0);
      std::vector<unsigned char> active(n, 0);
      std::vector<unsigned char> desired(n, 0);
      std::size_t proposal_count = 0;
      std::vector<std::size_t> required_cells;
      for (std::size_t i = 0; i < n; ++i)
        {
          desired[i] = proposal(i) >= 0.5 ? 1 : 0;
          proposal_count += desired[i];
          active[i] = x(i) >= 0.5 ? 1 : 0;
          required[i] = df(i) <= -1e20 ? 1 : 0;
          if (required[i])
            {
              required_cells.push_back(i);
              active[i] = 1;
            }
          else
            {
              if (!(std::isfinite(df(i)) && std::isfinite(dv(i)) && dv(i) > 0.0))
                throw std::invalid_argument(
                  "connected BESO requires finite sensitivities and positive cell volumes");
            }
        }

      if (required_cells.empty())
        throw std::invalid_argument(
          "connected BESO requires mandatory support and load attachment cells");

      const double discrete_rate = std::min(move_limit, 0.02);
      const std::size_t maximum_changes = std::max<std::size_t>(
        2, static_cast<std::size_t>(
             std::floor(discrete_rate * static_cast<double>(n) + 1e-12)));
      std::size_t selected_count = static_cast<std::size_t>(
        std::count(active.begin(), active.end(), static_cast<unsigned char>(1)));
      std::vector<std::uint32_t> visited(n, 0);
      std::vector<std::size_t> bfs_queue(n, 0);
      std::uint32_t visit_id = 0;
      auto well_composed_after_change = [&](const std::size_t changed_cell,
                                            const bool new_value) {
        if (cells_x < 2 || cells_y < 2)
          return true;
        const auto old_value = active[changed_cell];
        active[changed_cell] = new_value ? 1 : 0;
        const unsigned int x =
          static_cast<unsigned int>(changed_cell % cells_x);
        const unsigned int y =
          static_cast<unsigned int>(changed_cell / cells_x);
        bool well_composed = true;
        const unsigned int first_x = x == 0 ? 0 : x - 1;
        const unsigned int last_x = std::min(x, cells_x - 2);
        const unsigned int first_y = y == 0 ? 0 : y - 1;
        const unsigned int last_y = std::min(y, cells_y - 2);
        for (unsigned int lower_y = first_y;
             lower_y <= last_y && well_composed; ++lower_y)
          for (unsigned int lower_x = first_x;
               lower_x <= last_x && well_composed; ++lower_x)
            {
              const auto lower_left =
                active[static_cast<std::size_t>(lower_y) * cells_x + lower_x];
              const auto lower_right =
                active[static_cast<std::size_t>(lower_y) * cells_x + lower_x + 1];
              const auto upper_left =
                active[(static_cast<std::size_t>(lower_y) + 1) * cells_x + lower_x];
              const auto upper_right =
                active[(static_cast<std::size_t>(lower_y) + 1) * cells_x + lower_x + 1];
              // A checkerboard 2×2 creates a point contact in the material
              // contour, which cannot be represented by a manifold STL.
              if (lower_left == upper_right && lower_right == upper_left &&
                  lower_left != lower_right)
                well_composed = false;
            }
        active[changed_cell] = old_value;
        return well_composed;
      };
      auto connected_without = [&](const std::size_t removed) {
        std::size_t seed = n;
        for (std::size_t i = 0; i < n; ++i)
          if (active[i] && i != removed)
            {
              seed = i;
              break;
            }
        if (seed == n)
          return false;
        if (++visit_id == 0)
          {
            std::fill(visited.begin(), visited.end(), 0);
            visit_id = 1;
          }
        std::size_t head = 0;
        std::size_t tail = 0;
        bfs_queue[tail++] = seed;
        visited[seed] = visit_id;
        while (head < tail)
          {
            const auto cell = bfs_queue[head++];
            for_each_neighbor(cell, cells_x, cells_y, [&](const std::size_t neighbor) {
              if (neighbor != removed && active[neighbor] &&
                  visited[neighbor] != visit_id)
                {
                  visited[neighbor] = visit_id;
                  bfs_queue[tail++] = neighbor;
                }
            });
          }
        return tail + 1 == selected_count;
      };
      std::vector<std::size_t> removal_order;
      for (std::size_t i = 0; i < n; ++i)
        if (active[i] && !required[i])
          removal_order.push_back(i);
      std::stable_sort(removal_order.begin(), removal_order.end(),
                       [&](const auto a, const auto b) {
        const bool a_wanted = desired[a] != 0;
        const bool b_wanted = desired[b] != 0;
        if (a_wanted != b_wanted)
          return !a_wanted;
        return score[a] == score[b] ? a < b : score[a] < score[b];
      });

      // Preserve connectivity at every edit. Starting above target volume,
      // remove the weakest non-attachment cells that are not articulation
      // points. At target volume, exchanges add a desired boundary cell first
      // and then remove a weaker cell only when connectivity survives.
      std::size_t changes = 0;
      std::size_t removal_cursor = 0;
      while (selected_count > proposal_count && changes < maximum_changes)
        {
          bool removed = false;
          while (removal_cursor < removal_order.size())
            {
              const auto cell = removal_order[removal_cursor++];
              if (!active[cell] || !connected_without(cell) ||
                  !well_composed_after_change(cell, false))
                continue;
              active[cell] = 0;
              --selected_count;
              ++changes;
              removed = true;
              // A previously blocked cell can become removable as the design
              // changes, so revisit the sensitivity order after each deletion.
              removal_cursor = 0;
              break;
            }
          if (!removed)
            break;
        }
      if (selected_count < proposal_count)
        {
          while (selected_count < proposal_count && changes < maximum_changes)
            {
              std::size_t best = n;
              for (std::size_t i = 0; i < n; ++i)
                if (!active[i] && desired[i])
                  {
                    bool frontier = false;
                    for_each_neighbor(i, cells_x, cells_y, [&](const auto neighbor) {
                      frontier = frontier || active[neighbor];
                    });
                    if (frontier && well_composed_after_change(i, true) &&
                        (best == n || score[i] > score[best] ||
                                     (score[i] == score[best] && i < best)))
                      best = i;
                  }
              if (best == n)
                break;
              active[best] = 1;
              ++selected_count;
              ++changes;
            }
        }
      else if (selected_count == proposal_count)
        {
          std::vector<std::size_t> additions;
          for (std::size_t i = 0; i < n; ++i)
            if (!active[i] && desired[i])
              additions.push_back(i);
          std::stable_sort(additions.begin(), additions.end(), [&](const auto a, const auto b) {
            return score[a] == score[b] ? a < b : score[a] > score[b];
          });
          for (const auto add : additions)
            {
              const auto maximum_swaps = beso_swap_budget(
                n, move_limit, maximum_addition_ratio, swap_budget_ratio);
              if (changes / 2 >= maximum_swaps)
                break;
              bool frontier = false;
              for_each_neighbor(add, cells_x, cells_y, [&](const auto neighbor) {
                frontier = frontier || active[neighbor];
              });
              if (!frontier)
                continue;
              if (swap_tabu_updates > 0 && tabu_until_[add] >= update_index_)
                continue;
              if (!well_composed_after_change(add, true))
                continue;
              active[add] = 1;
              ++selected_count;
              std::size_t remove = n;
              for (const auto cell : removal_order)
                if (cell != add && active[cell] && !desired[cell] &&
                    !(swap_tabu_updates > 0 &&
                      tabu_until_[cell] >= update_index_) &&
                    // A connected edit must preserve the same first-order
                    // objective acceptance rule as classic BESO. Connectivity
                    // can restrict the removal candidates, but must not turn
                    // an otherwise unfavorable exchange into an accepted move.
                    score[add] > score[cell] &&
                    connected_without(cell) &&
                    well_composed_after_change(cell, false))
                  {
                    remove = cell;
                    break;
                  }
              if (remove == n)
                {
                  active[add] = 0;
                  --selected_count;
                  continue;
                }
              active[remove] = 0;
              --selected_count;
              changes += 2;
            }
        }
      std::size_t flips = 0;
      for (std::size_t i = 0; i < n; ++i)
        flips += active[i] != (x(i) >= 0.5 ? 1 : 0);
      const std::size_t permitted_flips =
        selected_count == proposal_count && swap_budget_ratio > 0.0 ?
          std::max(maximum_changes,
                   2 * beso_swap_budget(n, move_limit,
                                        maximum_addition_ratio,
                                        swap_budget_ratio)) : maximum_changes;
      if (flips > permitted_flips)
        {
          // Keep a final guard against publishing an over-budget update.
          Kokkos::deep_copy(updated, design);
          return;
        }

      auto host_updated = Kokkos::create_mirror_view(updated);
      for (std::size_t i = 0; i < n; ++i)
        {
          const bool old_value = x(i) >= 0.5;
          host_updated(i) = active[i] ? 1.0 : 0.0;
          if (old_value != static_cast<bool>(active[i]) && swap_tabu_updates > 0)
            tabu_until_[i] = update_index_ + swap_tabu_updates;
        }
      Kokkos::deep_copy(updated, host_updated);
      ExecutionSpace().fence();
    }

  private:
    template <typename Function>
    static void for_each_neighbor(const std::size_t cell,
                                  const unsigned int cells_x,
                                  const unsigned int cells_y,
                                  Function &&function)
    {
      const unsigned int x = static_cast<unsigned int>(cell % cells_x);
      const unsigned int y = static_cast<unsigned int>(cell / cells_x);
      if (x > 0)
        function(cell - 1);
      if (x + 1 < cells_x)
        function(cell + 1);
      if (y > 0)
        function(cell - cells_x);
      if (y + 1 < cells_y)
        function(cell + cells_x);
    }

    BidirectionalEvolution<ExecutionSpace> classic_;
    std::size_t update_index_ = 0;
    std::vector<std::size_t> tabu_until_;
  };
} // namespace topd2
