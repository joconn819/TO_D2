#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace topd2
{
  // Physical bounds of an axis-aligned generated box. Patch coordinates
  // remain normalized. Region and sampled field coordinates are physical.
  struct DomainGeometry3D
  {
    std::array<double, 3> origin{{0., 0., 0.}};
    std::array<double, 3> extent{{2., 1., 1.}};

    double position(unsigned int axis, double fraction) const
    {
      return origin[axis] + fraction * extent[axis];
    }

    double volume() const { return extent[0] * extent[1] * extent[2]; }

    double tolerance() const
    {
      double result = 0.;
      for (unsigned int i = 0; i < 3; ++i)
        result = std::max({result, 1e-12 * extent[i],
          32. * std::numeric_limits<double>::epsilon() *
            std::max(std::abs(origin[i]), std::abs(position(i, 1.)))});
      return result;
    }

    bool is_valid() const
    {
      for (unsigned int i = 0; i < 3; ++i)
        if (!std::isfinite(origin[i]) || !std::isfinite(extent[i]) ||
            !(extent[i] > 0.) || !std::isfinite(position(i, 1.)) ||
            !(position(i, 1.) > origin[i]))
          return false;
      return std::isfinite(volume()) && volume() > 0.;
    }
  };
}
