#include "../Geometry/LevelSetEvolution2D.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace
{
  using topd2::geometry::SampledLevelSet2D;

  double sampled_area(const SampledLevelSet2D &field,
                      const std::size_t samples_per_axis)
  {
    const double dx = (field.x_max() - field.x_min()) / field.cells_x();
    const double dy = (field.y_max() - field.y_min()) / field.cells_y();
    double value = 0.0;
    for (std::size_t j = 0; j < field.cells_y(); ++j)
      for (std::size_t i = 0; i < field.cells_x(); ++i)
        value += field.negative_fraction(i, j, samples_per_axis) * dx * dy;
    return value;
  }

  double polygon_perimeter(const SampledLevelSet2D &field)
  {
    const auto domain = topd2::geometry::make_cut_cell_domain_2d(field, 8);
    double value = 0.0;
    for (const auto &segment : domain.interface_segments)
      value += segment.geometry.length;
    return value;
  }
}

int main()
{
  try
    {
      constexpr std::size_t nx = 65, ny = 65;
      constexpr double radius = 0.57;
      std::vector<double> phi;
      phi.reserve(nx * ny);
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          {
            const double x = -1.0 + 2.0 * i / (nx - 1);
            const double y = -1.0 + 2.0 * j / (ny - 1);
            phi.push_back(std::hypot(x, y) - radius);
          }
      const SampledLevelSet2D sampled_circle(
        -1.0, 1.0, -1.0, 1.0, nx, ny, std::move(phi));
      const auto circle = topd2::geometry::reinitialize_signed_distance_2d(
        sampled_circle, 8);

      const double speed_value = 0.7;
      const std::vector<double> constant_speed(nx * ny, speed_value);
      const double derivative =
        topd2::geometry::enclosed_area_shape_derivative_2d(
          circle, constant_speed, 8);
      const double perimeter = polygon_perimeter(circle);
      constexpr double dt = 0.004;
      auto perturbed_area = [&](const double step) {
        std::vector<double> values;
        values.reserve(nx * ny);
        for (std::size_t j = 0; j < ny; ++j)
          for (std::size_t i = 0; i < nx; ++i)
            values.push_back(circle.sample(i,j) - step * speed_value);
        return sampled_area(SampledLevelSet2D(
          -1.0,1.0,-1.0,1.0,nx,ny,std::move(values)),32);
      };
      const double finite_difference =
        (perturbed_area(dt) - perturbed_area(-dt)) / (2.0 * dt);
      const double derivative_error = std::abs(finite_difference-derivative) /
                                      std::max(1.0,std::abs(derivative));

      std::vector<double> variable_speed;
      variable_speed.reserve(nx * ny);
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          {
            const double x = -1.0 + 2.0 * i / (nx - 1);
            const double y = -1.0 + 2.0 * j / (ny - 1);
            variable_speed.push_back(0.8 + 0.35*x - 0.2*y);
          }
      constexpr std::size_t volume_samples = 8;
      const double target_area = sampled_area(circle, volume_samples);
      const auto update = topd2::geometry::advance_level_set_preserving_area_2d(
        circle, variable_speed, 0.02, target_area, volume_samples, 56);
      const double volume_error = std::abs(update.area_after-target_area);
      const auto checked = topd2::geometry::make_cut_cell_domain_2d(
        update.level_set, 8);
      if (checked.interface_segments.empty())
        throw std::runtime_error("volume correction erased the interface");

      std::cout << "shape_area_derivative=" << derivative
                << " finite_difference=" << finite_difference
                << " relative_derivative_error=" << derivative_error
                << " polygon_perimeter=" << perimeter
                << " volume_correction_speed=" << update.volume_correction_speed
                << " area_before=" << update.area_before
                << " area_after=" << update.area_after
                << " target_area=" << target_area
                << " corrected_interface_segments="
                << checked.interface_segments.size() << '\n';
      if (derivative_error > 0.015 || volume_error > 2e-5 ||
          std::abs(update.area_before-target_area) > 1e-12 ||
          !std::isfinite(update.volume_correction_speed))
        throw std::runtime_error(
          "sampled area derivative or volume correction failed");
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
