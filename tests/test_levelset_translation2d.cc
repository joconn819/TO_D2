#include "../Geometry/LevelSetEvolution2D.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

int main()
{
  try
    {
      using namespace topd2::geometry;
      constexpr double radius = 0.57;
      constexpr double pi = 3.14159265358979323846;
      double previous_error = 0.0;
      for (const std::size_t n : {33u, 65u, 129u})
        {
          const double dx = 2.0 / (n-1);
          const double dt = 0.64 * dx;
          std::vector<double> phi, speed;
          for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i)
              {
                const double x = -1.0 + i*dx;
                const double y = -1.0 + j*dx;
                const double r = std::hypot(x,y);
                phi.push_back(r-radius);
                // Normal component of unit translation along the x axis.
                speed.push_back(r > 0.0 ? x/r : 0.0);
              }
          const SampledLevelSet2D circle(-1., 1., -1., 1., n, n, std::move(phi));
          constexpr std::size_t samples = 12;
          const double area = internal::sampled_inside_area_2d(circle, samples);
          const auto update = advance_level_set_preserving_area_2d(
            circle, speed, dt, area, samples, 32);
          double max_error = 0.0;
          double mean_square = 0.0;
          for (unsigned int k = 0; k < 360; ++k)
            {
              const double angle = 2.0*pi*k/360;
              // Evaluate the updated field on the exact translated circle.
              const double error = std::abs(update.level_set.signed_distance(
                {dt + radius*std::cos(angle), radius*std::sin(angle)}));
              max_error = std::max(max_error, error);
              mean_square += error*error/360;
            }
          std::cout << "nodes=" << n << " dt=" << dt
                    << " max_contour_field_error=" << max_error
                    << " rms=" << std::sqrt(mean_square)
                    << " area_error=" << update.area_after-area
                    << " correction=" << update.volume_correction_speed << '\n';
          if (std::abs(update.area_after-area) > 2e-4 ||
              (previous_error > 0.0 && max_error > 0.5*previous_error))
            throw std::runtime_error("translated circle refinement failed");
          previous_error = max_error;
        }
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
