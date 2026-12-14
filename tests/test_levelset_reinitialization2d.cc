#include "../Geometry/LevelSetReinitialization2D.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
  double area(const topd2::geometry::SampledLevelSet2D &field,
              const std::size_t samples_per_axis = 48)
  {
    double value = 0.0;
    const double dx = (field.x_max() - field.x_min()) / field.cells_x();
    const double dy = (field.y_max() - field.y_min()) / field.cells_y();
    for (std::size_t j = 0; j < field.cells_y(); ++j)
      for (std::size_t i = 0; i < field.cells_x(); ++i)
        value += field.negative_fraction(i, j, samples_per_axis) * dx * dy;
    return value;
  }

  double perimeter(const topd2::geometry::SampledLevelSet2D &field)
  {
    const auto domain = topd2::geometry::make_cut_cell_domain_2d(field, 8);
    double value = 0.0;
    for (const auto &segment : domain.interface_segments)
      value += segment.geometry.length;
    return value;
  }

  double brute_force_distance(const topd2::geometry::Point2D point,
                              const topd2::geometry::CutCellDomain2D &domain)
  {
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
        distance = std::min(distance,
          std::hypot(point.x - segment.start.x - projection * dx,
                     point.y - segment.start.y - projection * dy));
      }
    return distance;
  }
}

int main()
{
  using topd2::geometry::Point2D;
  using topd2::geometry::SampledLevelSet2D;
  try
    {
      constexpr std::size_t nx = 81, ny = 81;
      constexpr double radius = 0.63;
      std::vector<double> values;
      values.reserve(nx * ny);
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          {
            const double x = -1.0 + 2.0 * i / (nx - 1);
            const double y = -1.0 + 2.0 * j / (ny - 1);
            values.push_back(std::hypot(x, y) - radius);
          }
      const SampledLevelSet2D input(-1.0, 1.0, -1.0, 1.0,
                                    nx, ny, std::move(values));
      topd2::geometry::LevelSetReinitializationDiagnostics2D small_diagnostics;
      const auto output = topd2::geometry::reinitialize_signed_distance_2d(
        input, 8, &small_diagnostics);
      const auto input_domain = topd2::geometry::make_cut_cell_domain_2d(input, 8);
      if (output.nx() != nx || output.ny() != ny ||
          output.x_min() != input.x_min() || output.x_max() != input.x_max() ||
          output.y_min() != input.y_min() || output.y_max() != input.y_max())
        throw std::runtime_error("reinitialization changed the sample grid");

      std::size_t sign_mismatches = 0;
      double max_near_interface_error = 0.0;
      double max_bvh_distance_error = 0.0;
      double grad_sum = 0.0;
      std::size_t grad_count = 0;
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          {
            const double x = -1.0 + 2.0 * i / (nx - 1);
            const double y = -1.0 + 2.0 * j / (ny - 1);
            const double original = input.sample(i, j);
            const double actual = output.sample(i, j);
            if ((original < 0.0) != (actual < 0.0) ||
                (original > 0.0) != (actual > 0.0))
              ++sign_mismatches;
            const Point2D node{-1.0 + 2.0 * i / (nx - 1),
                               -1.0 + 2.0 * j / (ny - 1)};
            max_bvh_distance_error = std::max(
              max_bvh_distance_error,
              std::abs(std::abs(actual) -
                       brute_force_distance(node, input_domain)));
            if (std::abs(original) < 0.12)
              max_near_interface_error = std::max(
                max_near_interface_error,
                std::abs(std::abs(actual) - std::abs(original)));
          }
      for (std::size_t j = 0; j < output.cells_y(); ++j)
        for (std::size_t i = 0; i < output.cells_x(); ++i)
          {
            const Point2D point{-1.0 + 2.0 * (i + 0.5) / output.cells_x(),
                                -1.0 + 2.0 * (j + 0.5) / output.cells_y()};
            if (std::abs(output.signed_distance(point)) < 0.15)
              {
                const auto gradient = output.gradient(point);
                grad_sum += std::hypot(gradient.x, gradient.y);
                ++grad_count;
              }
          }
      const double area_before = area(input);
      const double area_after = area(output);
      const double perimeter_before = perimeter(input);
      const double perimeter_after = perimeter(output);
      const double mean_grad = grad_count == 0 ? 0.0 : grad_sum / grad_count;
      std::cout << "reinit sign_mismatches=" << sign_mismatches
                << " near_interface_max_error=" << max_near_interface_error
                << " area_before=" << area_before
                << " area_after=" << area_after
                << " perimeter_before=" << perimeter_before
                << " perimeter_after=" << perimeter_after
                << " narrow_band_mean_gradient=" << mean_grad
                << " narrow_band_samples=" << grad_count
                << " brute_force_distance_error=" << max_bvh_distance_error
                << " bvh_segment_evaluations="
                << small_diagnostics.exact_segment_distance_evaluations
                << '/' << small_diagnostics.nodal_queries *
                          small_diagnostics.interface_segments << '\n';
      if (sign_mismatches != 0 || max_near_interface_error > 0.02 ||
          max_bvh_distance_error > 1e-14 ||
          std::abs(area_after - area_before) > 2e-3 ||
          std::abs(perimeter_after - perimeter_before) > 2e-3 ||
          grad_count < 100 || std::abs(mean_grad - 1.0) > 0.08)
        throw std::runtime_error("sampled level-set reinitialization failed");

      bool rejected = false;
      try
        {
          (void)topd2::geometry::reinitialize_signed_distance_2d(
            SampledLevelSet2D(-1.0, 1.0, -1.0, 1.0, 3, 3,
                              std::vector<double>(9, 1.0)));
        }
      catch (const std::invalid_argument &)
        {
          rejected = true;
        }
      if (!rejected)
        throw std::runtime_error("reinitialization accepted a field without an interface");

      constexpr std::size_t large_n = 257;
      std::vector<double> large_values;
      large_values.reserve(large_n * large_n);
      for (std::size_t j = 0; j < large_n; ++j)
        for (std::size_t i = 0; i < large_n; ++i)
          {
            const double x = -1.0 + 2.0 * i / (large_n - 1);
            const double y = -1.0 + 2.0 * j / (large_n - 1);
            large_values.push_back(std::hypot(x, y) - radius);
          }
      const SampledLevelSet2D large_input(
        -1.0, 1.0, -1.0, 1.0, large_n, large_n,
        std::move(large_values));
      topd2::geometry::LevelSetReinitializationDiagnostics2D large_diagnostics;
      const auto large_output = topd2::geometry::reinitialize_signed_distance_2d(
        large_input, 8, &large_diagnostics);
      const std::size_t naive_distance_evaluations =
        large_diagnostics.nodal_queries * large_diagnostics.interface_segments;
      if (large_diagnostics.nodal_queries != large_n * large_n ||
          large_diagnostics.interface_segments < 400 ||
          large_diagnostics.exact_segment_distance_evaluations * 10 >=
            naive_distance_evaluations ||
          std::abs(area(large_output, 12) - area(large_input, 12)) > 1e-3)
        throw std::runtime_error(
          "large-grid reinitialization did not preserve metrics efficiently");
      std::cout << "large_reinit nodes=" << large_diagnostics.nodal_queries
                << " segments=" << large_diagnostics.interface_segments
                << " exact_evaluations="
                << large_diagnostics.exact_segment_distance_evaluations
                << " naive_evaluations=" << naive_distance_evaluations
                << " area_before=" << area(large_input, 12)
                << " area_after=" << area(large_output, 12) << '\n';
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
