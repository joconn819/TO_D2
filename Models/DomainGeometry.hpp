#pragma once

#include <cmath>
#include <algorithm>
#include <limits>

namespace topd2
{
  // Axis-aligned physical bounds for a generated 2D rectangle.  Loads,
  // sources, sinks, and response regions remain normalized to [0, 1] in the
  // case format and map through this box at the model boundary.
  struct DomainGeometry2D
  {
    double origin_x = 0.0;
    double origin_y = 0.0;
    double width = 1.0;
    double height = 1.0;

    double x_max() const { return origin_x + width; }
    double y_max() const { return origin_y + height; }
    double x(double fraction) const { return origin_x + fraction * width; }
    double y(double fraction) const { return origin_y + fraction * height; }

    double coordinate_tolerance() const
    {
      const double extent = std::max(width, height);
      const double coordinate = std::max(
        {std::abs(origin_x), std::abs(origin_y), std::abs(x_max()),
         std::abs(y_max()), extent});
      return std::max(1e-12 * extent,
                      32.0 * std::numeric_limits<double>::epsilon() * coordinate);
    }

    bool is_valid() const
    {
      return std::isfinite(origin_x) && std::isfinite(origin_y) &&
             std::isfinite(width) && std::isfinite(height) &&
             width > 0.0 && height > 0.0 &&
             std::isfinite(x_max()) && std::isfinite(y_max()) &&
             x_max() > origin_x && y_max() > origin_y;
    }
  };
}
