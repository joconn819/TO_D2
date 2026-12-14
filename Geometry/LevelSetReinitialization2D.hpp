#pragma once

#include "CutCellDomain2D.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2::geometry
{
  /** Reinitialize nodal values to signed distance from the sampled interface.
   *
   * The zero set is first converted to the checked, piecewise-linear segments
   * used by the cut-cell geometry preview. Each original grid node receives
   * its closest Euclidean distance to those segments, with the sign of the
   * original bilinear field. The returned field keeps the original bounds and
   * nodal layout. This is a geometric redistancing operation: it preserves the
   * polygonal interface represented by the cut-cell preview approximately; it
   * is not a Hamilton-Jacobi evolution or an exact-distance reconstruction of
   * an unknown continuous boundary.
   */
  inline SampledLevelSet2D reinitialize_signed_distance_2d(
    const SampledLevelSet2D &level_set,
    const std::size_t area_samples_per_axis = 32)
  {
    const auto domain = make_cut_cell_domain_2d(
      level_set, area_samples_per_axis);
    if (domain.interface_segments.empty())
      throw std::invalid_argument(
        "cannot reinitialize sampled level set without an interface");

    std::vector<double> distances;
    distances.reserve(level_set.nx() * level_set.ny());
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
          double distance = std::numeric_limits<double>::infinity();
          for (const auto &tagged : domain.interface_segments)
            {
              const auto &segment = tagged.geometry;
              const double dx = segment.end.x - segment.start.x;
              const double dy = segment.end.y - segment.start.y;
              const double length_squared = dx * dx + dy * dy;
              if (!(length_squared > 0.0))
                continue;
              const double projection = std::clamp(
                ((point.x - segment.start.x) * dx +
                 (point.y - segment.start.y) * dy) / length_squared,
                0.0, 1.0);
              const double closest_x = segment.start.x + projection * dx;
              const double closest_y = segment.start.y + projection * dy;
              distance = std::min(
                distance,
                std::hypot(point.x - closest_x, point.y - closest_y));
            }
          if (!std::isfinite(distance))
            throw std::runtime_error(
              "sampled interface has no nondegenerate segments");
          const double original = level_set.sample(i, j);
          distances.push_back(original < 0.0 ? -distance :
                              original > 0.0 ? distance : 0.0);
        }
    return SampledLevelSet2D(level_set.x_min(), level_set.x_max(),
                             level_set.y_min(), level_set.y_max(),
                             level_set.nx(), level_set.ny(),
                             std::move(distances));
  }
}
