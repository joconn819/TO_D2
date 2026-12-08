#pragma once

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace topd2
{
  inline double gray_fraction(const std::vector<double> &physical_density,
                              const double lower_threshold = 0.1,
                              const double upper_threshold = 0.9)
  {
    if (physical_density.empty() || !std::isfinite(lower_threshold) ||
        !std::isfinite(upper_threshold) || lower_threshold < 0.0 ||
        upper_threshold > 1.0 || lower_threshold >= upper_threshold)
      throw std::invalid_argument("invalid gray-fraction inputs");

    std::size_t gray_cells = 0;
    for (const double density : physical_density)
      {
        if (!std::isfinite(density) || density < 0.0 || density > 1.0)
          throw std::invalid_argument(
            "physical density values must be finite and in [0, 1]");
        // Treat roundoff at either cutoff as the cutoff itself. This keeps
        // the reported gray fraction stable when equivalent CPU and GPU
        // filter reductions differ by a few ulps.
        constexpr double threshold_roundoff =
          64.0 * std::numeric_limits<double>::epsilon();
        if (density > lower_threshold + threshold_roundoff &&
            density < upper_threshold - threshold_roundoff)
          ++gray_cells;
      }
    return static_cast<double>(gray_cells) /
           static_cast<double>(physical_density.size());
  }
}
