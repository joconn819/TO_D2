#pragma once

#include "CutCellDomain2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2::geometry
{
  struct LevelSetReinitializationDiagnostics2D
  {
    std::size_t nodal_queries = 0;
    std::size_t interface_segments = 0;
    std::size_t exact_segment_distance_evaluations = 0;
  };

  namespace internal
  {
    class SegmentDistanceBvh2D
    {
    public:
      explicit SegmentDistanceBvh2D(
        const std::vector<CutCellDomainBoundarySegment2D> &segments)
      {
        records_.reserve(segments.size());
        for (const auto &tagged : segments)
          {
            const auto &segment = tagged.geometry;
            const double dx = segment.end.x - segment.start.x;
            const double dy = segment.end.y - segment.start.y;
            const double length_squared = dx * dx + dy * dy;
            if (!(length_squared > 0.0) || !std::isfinite(length_squared))
              continue;
            records_.push_back({segment.start, segment.end,
                                std::min(segment.start.x, segment.end.x),
                                std::max(segment.start.x, segment.end.x),
                                std::min(segment.start.y, segment.end.y),
                                std::max(segment.start.y, segment.end.y),
                                0.5 * (segment.start.x + segment.end.x),
                                0.5 * (segment.start.y + segment.end.y)});
          }
        if (records_.empty())
          return;
        order_.resize(records_.size());
        std::iota(order_.begin(), order_.end(), 0);
        nodes_.reserve(2 * records_.size());
        root_ = build(0, order_.size());
      }

      bool empty() const noexcept { return records_.empty(); }

      double distance(const Point2D point,
                      std::size_t *evaluations = nullptr) const
      {
        if (records_.empty())
          return std::numeric_limits<double>::infinity();
        double best_squared = std::numeric_limits<double>::infinity();
        query(root_, point, best_squared, evaluations);
        return std::sqrt(best_squared);
      }

    private:
      struct SegmentRecord
      {
        Point2D start;
        Point2D end;
        double min_x;
        double max_x;
        double min_y;
        double max_y;
        double center_x;
        double center_y;
      };

      struct Node
      {
        double min_x = 0.0;
        double max_x = 0.0;
        double min_y = 0.0;
        double max_y = 0.0;
        std::size_t begin = 0;
        std::size_t end = 0;
        std::size_t left = std::numeric_limits<std::size_t>::max();
        std::size_t right = std::numeric_limits<std::size_t>::max();

        bool leaf() const noexcept
        {
          return left == std::numeric_limits<std::size_t>::max();
        }
      };

      std::size_t build(const std::size_t begin, const std::size_t end)
      {
        Node node;
        node.begin = begin;
        node.end = end;
        node.min_x = node.min_y = std::numeric_limits<double>::infinity();
        node.max_x = node.max_y = -std::numeric_limits<double>::infinity();
        double min_center_x = std::numeric_limits<double>::infinity();
        double max_center_x = -std::numeric_limits<double>::infinity();
        double min_center_y = std::numeric_limits<double>::infinity();
        double max_center_y = -std::numeric_limits<double>::infinity();
        for (std::size_t position = begin; position < end; ++position)
          {
            const auto &segment = records_[order_[position]];
            node.min_x = std::min(node.min_x, segment.min_x);
            node.max_x = std::max(node.max_x, segment.max_x);
            node.min_y = std::min(node.min_y, segment.min_y);
            node.max_y = std::max(node.max_y, segment.max_y);
            min_center_x = std::min(min_center_x, segment.center_x);
            max_center_x = std::max(max_center_x, segment.center_x);
            min_center_y = std::min(min_center_y, segment.center_y);
            max_center_y = std::max(max_center_y, segment.center_y);
          }
        const std::size_t node_index = nodes_.size();
        nodes_.push_back(node);
        constexpr std::size_t leaf_size = 8;
        if (end - begin <= leaf_size)
          return node_index;

        const bool split_x = max_center_x - min_center_x >=
                             max_center_y - min_center_y;
        const std::size_t middle = begin + (end - begin) / 2;
        std::nth_element(order_.begin() + begin, order_.begin() + middle,
                         order_.begin() + end,
                         [&](const std::size_t a, const std::size_t b) {
                           return split_x ?
                             records_[a].center_x < records_[b].center_x :
                             records_[a].center_y < records_[b].center_y;
                         });
        const std::size_t left = build(begin, middle);
        const std::size_t right = build(middle, end);
        nodes_[node_index].left = left;
        nodes_[node_index].right = right;
        return node_index;
      }

      static double box_distance_squared(const Node &node,
                                         const Point2D point)
      {
        const double dx = point.x < node.min_x ? node.min_x - point.x :
                          point.x > node.max_x ? point.x - node.max_x : 0.0;
        const double dy = point.y < node.min_y ? node.min_y - point.y :
                          point.y > node.max_y ? point.y - node.max_y : 0.0;
        return dx * dx + dy * dy;
      }

      double segment_distance_squared(const SegmentRecord &segment,
                                      const Point2D point) const
      {
        const double dx = segment.end.x - segment.start.x;
        const double dy = segment.end.y - segment.start.y;
        const double length_squared = dx * dx + dy * dy;
        const double projection = std::clamp(
          ((point.x - segment.start.x) * dx +
           (point.y - segment.start.y) * dy) / length_squared,
          0.0, 1.0);
        const double closest_x = segment.start.x + projection * dx;
        const double closest_y = segment.start.y + projection * dy;
        const double delta_x = point.x - closest_x;
        const double delta_y = point.y - closest_y;
        return delta_x * delta_x + delta_y * delta_y;
      }

      void query(const std::size_t node_index,
                 const Point2D point,
                 double &best_squared,
                 std::size_t *evaluations) const
      {
        const auto &node = nodes_[node_index];
        if (box_distance_squared(node, point) > best_squared)
          return;
        if (node.leaf())
          {
            for (std::size_t position = node.begin; position < node.end;
                 ++position)
              {
                if (evaluations != nullptr)
                  ++*evaluations;
                best_squared = std::min(
                  best_squared,
                  segment_distance_squared(records_[order_[position]], point));
              }
            return;
          }
        const double left_distance = box_distance_squared(
          nodes_[node.left], point);
        const double right_distance = box_distance_squared(
          nodes_[node.right], point);
        if (left_distance <= right_distance)
          {
            if (left_distance <= best_squared)
              query(node.left, point, best_squared, evaluations);
            if (right_distance <= best_squared)
              query(node.right, point, best_squared, evaluations);
          }
        else
          {
            if (right_distance <= best_squared)
              query(node.right, point, best_squared, evaluations);
            if (left_distance <= best_squared)
              query(node.left, point, best_squared, evaluations);
          }
      }

      std::vector<SegmentRecord> records_;
      std::vector<std::size_t> order_;
      std::vector<Node> nodes_;
      std::size_t root_ = std::numeric_limits<std::size_t>::max();
    };
  }

  /** Reinitialize nodal values to signed distance from the sampled interface.
   *
   * The zero set is first converted to the checked, piecewise-linear segments
   * used by the cut-cell geometry preview. A segment AABB hierarchy computes
   * exact closest-point distances without scanning every segment for every
   * node. The returned field keeps the original bounds, nodal layout, and
   * nodal signs. It approximates the represented polygonal interface; it does
   * not recover an unknown continuous boundary exactly.
   */
  inline SampledLevelSet2D reinitialize_signed_distance_2d(
    const SampledLevelSet2D &level_set,
    const std::size_t area_samples_per_axis = 32,
    LevelSetReinitializationDiagnostics2D *diagnostics = nullptr)
  {
    const auto domain = make_cut_cell_domain_2d(
      level_set, area_samples_per_axis);
    if (domain.interface_segments.empty())
      throw std::invalid_argument(
        "cannot reinitialize sampled level set without an interface");
    internal::SegmentDistanceBvh2D search(domain.interface_segments);
    if (search.empty())
      throw std::invalid_argument(
        "cannot reinitialize sampled level set without nondegenerate segments");

    std::vector<double> distances;
    distances.reserve(level_set.nx() * level_set.ny());
    LevelSetReinitializationDiagnostics2D local_diagnostics;
    local_diagnostics.interface_segments = domain.interface_segments.size();
    for (std::size_t j = 0; j < level_set.ny(); ++j)
      for (std::size_t i = 0; i < level_set.nx(); ++i)
        {
          const Point2D point{
            level_set.x_min() +
              (level_set.x_max() - level_set.x_min()) *
                static_cast<double>(i) /
                static_cast<double>(level_set.nx() - 1),
            level_set.y_min() +
              (level_set.y_max() - level_set.y_min()) *
                static_cast<double>(j) /
                static_cast<double>(level_set.ny() - 1)};
          ++local_diagnostics.nodal_queries;
          const double distance = search.distance(
            point, diagnostics == nullptr ? nullptr :
              &local_diagnostics.exact_segment_distance_evaluations);
          if (!std::isfinite(distance))
            throw std::runtime_error(
              "sampled interface has no nondegenerate segments");
          const double original = level_set.sample(i, j);
          distances.push_back(original < 0.0 ? -distance :
                              original > 0.0 ? distance : 0.0);
        }
    if (diagnostics != nullptr)
      *diagnostics = local_diagnostics;
    return SampledLevelSet2D(level_set.x_min(), level_set.x_max(),
                             level_set.y_min(), level_set.y_max(),
                             level_set.nx(), level_set.ny(),
                             std::move(distances));
  }
}
