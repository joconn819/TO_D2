#pragma once

#include <algorithm>
#include <vector>

namespace topd2
{
  // A clipped traction acts on every face with positive overlap, including
  // those whose midpoint lies outside the patch. Exclude endpoint contact.
  inline std::vector<unsigned char> boundary_patch_rows(
    const unsigned int rows, const double center, const double width)
  {
    std::vector<unsigned char> selected(rows, 0);
    const double lower = center - 0.5 * width;
    const double upper = center + 0.5 * width;
    for (unsigned int i = 0; i < rows; ++i)
      selected[i] =
        std::min(static_cast<double>(i + 1) / rows, upper) -
        std::max(static_cast<double>(i) / rows, lower) > 1e-14;
    return selected;
  }
} // namespace topd2
