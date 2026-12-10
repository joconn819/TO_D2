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
  struct BesoSwapCandidate
  {
    std::size_t add_cell = 0;
    std::size_t remove_cell = 0;
    double ranking_gain = 0.0;
  };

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

    double local_volume_multiplier() const { return local_volume_multiplier_; }
    double local_volume_violation() const { return local_volume_violation_; }
    double local_volume_max_fraction() const { return local_volume_max_fraction_; }
    const std::vector<BesoSwapCandidate> &candidate_swaps() const
    {
      return candidate_swaps_;
    }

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
                const unsigned int swap_tabu_updates = 0,
                const unsigned int maximum_member_width_cells = 0,
                const double maximum_member_width_penalty = 0.0,
                const unsigned int local_volume_radius_cells = 0,
                const double local_volume_max_fraction = 0.5,
                const double local_volume_dual_step = 1.0,
                const double local_volume_multiplier_cap = 100.0,
                const double local_volume_ks_tolerance = 0.02,
                const unsigned int candidate_reanalysis_count = 0)
    {
      candidate_swaps_.clear();
      const std::size_t n = design.extent(0);
      if (cells_x == 0 || cells_y == 0 ||
          static_cast<std::size_t>(cells_x) * cells_y != n)
        throw std::invalid_argument(
          "connected BESO requires positive 2D grid dimensions matching the design");
      if (!(std::isfinite(maximum_member_width_penalty) &&
            maximum_member_width_penalty >= 0.0 &&
            maximum_member_width_penalty <= 10.0) ||
          ((maximum_member_width_cells == 0) !=
           (maximum_member_width_penalty == 0.0)))
        throw std::invalid_argument(
          "connected BESO maximum-width control requires a positive cell width "
          "and penalty in (0, 10], or both controls disabled");
      if (!(std::isfinite(local_volume_max_fraction) &&
            local_volume_max_fraction > 0.0 && local_volume_max_fraction < 1.0 &&
            std::isfinite(local_volume_dual_step) && local_volume_dual_step > 0.0 &&
            std::isfinite(local_volume_multiplier_cap) &&
            local_volume_multiplier_cap > 0.0 &&
            std::isfinite(local_volume_ks_tolerance) &&
            local_volume_ks_tolerance > 0.0 && local_volume_ks_tolerance < 1.0) ||
          (local_volume_radius_cells > 0 && maximum_member_width_penalty > 0.0))
        throw std::invalid_argument(
          "connected BESO local-volume constraint options are invalid or conflict "
          "with the experimental width penalty");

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

      const std::size_t local_constraint_target_count =
        static_cast<std::size_t>(std::floor(
          target_volume / dv(0) + 1e-12));
      const std::size_t local_constraint_current_count =
        static_cast<std::size_t>(std::count(
          active.begin(), active.end(), static_cast<unsigned char>(1)));
      // During the initial removal from a solid block, the local-volume
      // gradient is nearly uniform and can distort the load path without
      // distinguishing useful member layouts. Activate the dual constraint
      // only once the binary design reaches its target volume.
      if (local_volume_radius_cells > 0 &&
          local_constraint_current_count <= local_constraint_target_count)
        {
          // Aggregate local solid-fraction bounds with a conservative KS
          // maximum. Windows intersecting mandatory attachment cells are
          // excluded, defining an explicit transition band around pads.
          const std::size_t stride = static_cast<std::size_t>(cells_x) + 1;
          std::vector<double> solid_prefix(
            (static_cast<std::size_t>(cells_y) + 1) * stride, 0.0);
          std::vector<double> required_prefix(solid_prefix.size(), 0.0);
          for (unsigned int y = 0; y < cells_y; ++y)
            for (unsigned int x_cell = 0; x_cell < cells_x; ++x_cell)
              {
                const auto cell = static_cast<std::size_t>(y) * cells_x + x_cell;
                const auto prefix_index =
                  (static_cast<std::size_t>(y) + 1) * stride + x_cell + 1;
                const auto above = static_cast<std::size_t>(y) * stride + x_cell + 1;
                const auto left = (static_cast<std::size_t>(y) + 1) * stride + x_cell;
                const auto corner = static_cast<std::size_t>(y) * stride + x_cell;
                solid_prefix[prefix_index] = (active[cell] ? 1.0 : 0.0) +
                  solid_prefix[above] + solid_prefix[left] - solid_prefix[corner];
                required_prefix[prefix_index] = (required[cell] ? 1.0 : 0.0) +
                  required_prefix[above] + required_prefix[left] -
                  required_prefix[corner];
              }

          struct Window
          {
            unsigned int x0, y0, x1, y1;
            double area, fraction, constraint;
          };
          std::vector<Window> windows;
          const unsigned int radius = local_volume_radius_cells;
          double max_constraint = -std::numeric_limits<double>::infinity();
          double max_fraction = 0.0;
          for (unsigned int y = 0; y < cells_y; ++y)
            for (unsigned int x_cell = 0; x_cell < cells_x; ++x_cell)
              {
                const unsigned int x0 = x_cell > radius ? x_cell - radius : 0;
                const unsigned int y0 = y > radius ? y - radius : 0;
                const unsigned int x1 = std::min(cells_x, x_cell + radius + 1);
                const unsigned int y1 = std::min(cells_y, y + radius + 1);
                const auto rect_sum = [&](const std::vector<double> &prefix) {
                  return prefix[static_cast<std::size_t>(y1) * stride + x1] -
                    prefix[static_cast<std::size_t>(y0) * stride + x1] -
                    prefix[static_cast<std::size_t>(y1) * stride + x0] +
                    prefix[static_cast<std::size_t>(y0) * stride + x0];
                };
                if (rect_sum(required_prefix) > 0.0)
                  continue;
                const double area = static_cast<double>(x1 - x0) * (y1 - y0);
                const double fraction = rect_sum(solid_prefix) / area;
                const double constraint = fraction - local_volume_max_fraction;
                windows.push_back({x0, y0, x1, y1, area, fraction, constraint});
                max_constraint = std::max(max_constraint, constraint);
                max_fraction = std::max(max_fraction, fraction);
              }
          if (windows.empty())
            throw std::invalid_argument(
              "connected BESO local-volume constraint has no feasible windows "
              "outside mandatory attachment transition bands");

          const double kappa = std::max(
            1.0, std::log(static_cast<double>(windows.size())) /
              local_volume_ks_tolerance);
          double exp_sum = 0.0;
          std::vector<double> exp_weights(windows.size());
          for (std::size_t i = 0; i < windows.size(); ++i)
            {
              exp_weights[i] = std::exp(kappa *
                (windows[i].constraint - max_constraint));
              exp_sum += exp_weights[i];
            }
          local_volume_violation_ = max_constraint + std::log(exp_sum) / kappa;
          local_volume_max_fraction_ = max_fraction;
          local_volume_multiplier_ = std::clamp(
            local_volume_multiplier_ + local_volume_dual_step *
              local_volume_violation_,
            0.0, local_volume_multiplier_cap);

          std::vector<double> derivative_difference(
            (static_cast<std::size_t>(cells_y) + 1) * stride, 0.0);
          for (std::size_t i = 0; i < windows.size(); ++i)
            {
              const auto &window = windows[i];
              const double contribution = exp_weights[i] / (exp_sum * window.area);
              derivative_difference[static_cast<std::size_t>(window.y0) * stride +
                                    window.x0] += contribution;
              derivative_difference[static_cast<std::size_t>(window.y0) * stride +
                                    window.x1] -= contribution;
              derivative_difference[static_cast<std::size_t>(window.y1) * stride +
                                    window.x0] -= contribution;
              derivative_difference[static_cast<std::size_t>(window.y1) * stride +
                                    window.x1] += contribution;
            }
          for (unsigned int y = 0; y < cells_y; ++y)
            for (unsigned int x_cell = 0; x_cell < cells_x; ++x_cell)
              {
                const auto position = static_cast<std::size_t>(y) * stride + x_cell;
                double gradient = derivative_difference[position];
                if (x_cell > 0) gradient += derivative_difference[position - 1];
                if (y > 0) gradient += derivative_difference[position - stride];
                if (x_cell > 0 && y > 0)
                  gradient -= derivative_difference[position - stride - 1];
                derivative_difference[position] = gradient;
                const auto cell = static_cast<std::size_t>(y) * cells_x + x_cell;
                if (!required[cell] && gradient > 0.0)
                  score[cell] -= local_volume_multiplier_ * gradient / dv(cell);
              }

          // The local constraint changes the sensitivity ordering, so rebuild
          // the proposal set at the same target count before connectivity,
          // attachment, and swap-budget gates are applied.
          std::fill(desired.begin(), desired.end(), 0);
          for (const auto cell : required_cells)
            desired[cell] = 1;
          std::vector<std::size_t> ranking;
          ranking.reserve(n - required_cells.size());
          for (std::size_t i = 0; i < n; ++i)
            if (!required[i])
              ranking.push_back(i);
          std::stable_sort(ranking.begin(), ranking.end(), [&](const auto a, const auto b) {
            return score[a] == score[b] ? a < b : score[a] > score[b];
          });
          std::size_t desired_count = required_cells.size();
          for (const auto cell : ranking)
            if (desired_count < proposal_count)
              {
                desired[cell] = 1;
                ++desired_count;
              }
        }

      // Experimental maximum member-width control. For each cell-centered
      // (2w+1)-cell window, penalize the fourth power of solid fraction above
      // one half. Its exact discrete derivative is accumulated by rectangle
      // prefix sums, then combined with BESO's filtered sensitivity ranking.
      // This is a ranking regularizer, not a strict geometric guarantee.
      if (maximum_member_width_cells > 0)
        {
          const std::size_t stride = static_cast<std::size_t>(cells_x) + 1;
          std::vector<double> prefix(
            (static_cast<std::size_t>(cells_y) + 1) * stride, 0.0);
          for (unsigned int y = 0; y < cells_y; ++y)
            for (unsigned int x_cell = 0; x_cell < cells_x; ++x_cell)
              prefix[(static_cast<std::size_t>(y) + 1) * stride + x_cell + 1] =
                (active[static_cast<std::size_t>(y) * cells_x + x_cell] ? 1.0 : 0.0) +
                prefix[static_cast<std::size_t>(y) * stride + x_cell + 1] +
                prefix[(static_cast<std::size_t>(y) + 1) * stride + x_cell] -
                prefix[static_cast<std::size_t>(y) * stride + x_cell];

          std::vector<double> derivative_difference(
            (static_cast<std::size_t>(cells_y) + 1) * stride, 0.0);
          const unsigned int radius = maximum_member_width_cells;
          const double threshold = 0.5;
          for (unsigned int y = 0; y < cells_y; ++y)
            for (unsigned int x_cell = 0; x_cell < cells_x; ++x_cell)
              {
                const unsigned int x0 = x_cell > radius ? x_cell - radius : 0;
                const unsigned int y0 = y > radius ? y - radius : 0;
                const unsigned int x1 = std::min(
                  cells_x, x_cell + radius + 1);
                const unsigned int y1 = std::min(cells_y, y + radius + 1);
                const double area = static_cast<double>(x1 - x0) * (y1 - y0);
                const double solid_count =
                  prefix[static_cast<std::size_t>(y1) * stride + x1] -
                  prefix[static_cast<std::size_t>(y0) * stride + x1] -
                  prefix[static_cast<std::size_t>(y1) * stride + x0] +
                  prefix[static_cast<std::size_t>(y0) * stride + x0];
                const double excess = std::max(0.0, solid_count / area - threshold);
                if (excess == 0.0)
                  continue;
                const double contribution = 4.0 * excess * excess * excess / area;
                derivative_difference[static_cast<std::size_t>(y0) * stride + x0] +=
                  contribution;
                derivative_difference[static_cast<std::size_t>(y0) * stride + x1] -=
                  contribution;
                derivative_difference[static_cast<std::size_t>(y1) * stride + x0] -=
                  contribution;
                derivative_difference[static_cast<std::size_t>(y1) * stride + x1] +=
                  contribution;
              }

          std::vector<double> width_gradient(n, 0.0);
          double maximum_gradient = 0.0;
          for (unsigned int y = 0; y < cells_y; ++y)
            for (unsigned int x_cell = 0; x_cell < cells_x; ++x_cell)
              {
                const auto position =
                  static_cast<std::size_t>(y) * stride + x_cell;
                double value = derivative_difference[position];
                if (x_cell > 0)
                  value += derivative_difference[position - 1];
                if (y > 0)
                  value += derivative_difference[position - stride];
                if (x_cell > 0 && y > 0)
                  value -= derivative_difference[position - stride - 1];
                derivative_difference[position] = value;
                const auto cell = static_cast<std::size_t>(y) * cells_x + x_cell;
                width_gradient[cell] = value;
                maximum_gradient = std::max(maximum_gradient, value);
              }

          double minimum_score = std::numeric_limits<double>::infinity();
          double maximum_score = -std::numeric_limits<double>::infinity();
          for (std::size_t i = 0; i < n; ++i)
            if (!required[i])
              {
                minimum_score = std::min(minimum_score, score[i]);
                maximum_score = std::max(maximum_score, score[i]);
              }
          const double score_scale = std::max(
            maximum_score - minimum_score,
            1e-12 * std::max(1.0, std::abs(maximum_score)));
          if (maximum_gradient > 0.0)
            for (std::size_t i = 0; i < n; ++i)
              if (!required[i])
                score[i] -= maximum_member_width_penalty * score_scale *
                  width_gradient[i] / maximum_gradient;

          std::fill(desired.begin(), desired.end(), 0);
          for (const auto cell : required_cells)
            desired[cell] = 1;
          std::vector<std::size_t> ranking;
          ranking.reserve(n - required_cells.size());
          for (std::size_t i = 0; i < n; ++i)
            if (!required[i])
              ranking.push_back(i);
          std::stable_sort(ranking.begin(), ranking.end(), [&](const auto a, const auto b) {
            return score[a] == score[b] ? a < b : score[a] > score[b];
          });
          std::size_t desired_count = required_cells.size();
          for (const auto cell : ranking)
            if (desired_count < proposal_count)
              {
                desired[cell] = 1;
                ++desired_count;
              }
        }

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

      // Optional finite-change diagnostic: expose a small, deterministic
      // shortlist of legal target-volume swaps before the heuristic edits the
      // working mask. The model layer can reanalyze these one at a time.
      if (candidate_reanalysis_count > 0 && selected_count == proposal_count)
        {
          std::vector<std::size_t> additions;
          for (std::size_t i = 0; i < n; ++i)
            if (!active[i] && desired[i])
              additions.push_back(i);
          std::stable_sort(additions.begin(), additions.end(), [&](const auto a, const auto b) {
            return score[a] == score[b] ? a < b : score[a] > score[b];
          });
          if (additions.size() > 16)
            additions.resize(16);
          std::vector<std::size_t> diagnostic_removals;
          for (const auto add : additions)
            {
              bool frontier = false;
              for_each_neighbor(add, cells_x, cells_y, [&](const auto neighbor) {
                frontier = frontier || active[neighbor];
              });
              if (!frontier ||
                  (swap_tabu_updates > 0 && tabu_until_[add] >= update_index_) ||
                  !well_composed_after_change(add, true))
                continue;
              active[add] = 1;
              ++selected_count;
              for (const auto remove : removal_order)
                if (remove != add && active[remove] && !desired[remove] &&
                    std::find(diagnostic_removals.begin(),
                              diagnostic_removals.end(), remove) ==
                      diagnostic_removals.end() &&
                    !(swap_tabu_updates > 0 &&
                      tabu_until_[remove] >= update_index_) &&
                    score[add] > score[remove] &&
                    connected_without(remove) &&
                    well_composed_after_change(remove, false))
                  {
                    candidate_swaps_.push_back(
                      {add, remove, score[add] - score[remove]});
                    diagnostic_removals.push_back(remove);
                    // Keep the diagnostic shortlist diverse in additions:
                    // several removals for one cell would overstate rank
                    // agreement without sampling different candidate members.
                    break;
                  }
              active[add] = 0;
              --selected_count;
            }
          std::stable_sort(candidate_swaps_.begin(), candidate_swaps_.end(),
                           [](const auto &a, const auto &b) {
            if (a.ranking_gain != b.ranking_gain)
              return a.ranking_gain > b.ranking_gain;
            if (a.add_cell != b.add_cell)
              return a.add_cell < b.add_cell;
            return a.remove_cell < b.remove_cell;
          });
          if (candidate_swaps_.size() > candidate_reanalysis_count)
            candidate_swaps_.resize(candidate_reanalysis_count);
        }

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
    double local_volume_multiplier_ = 0.0;
    double local_volume_violation_ = 0.0;
    double local_volume_max_fraction_ = 0.0;
    std::vector<BesoSwapCandidate> candidate_swaps_;
  };
} // namespace topd2
