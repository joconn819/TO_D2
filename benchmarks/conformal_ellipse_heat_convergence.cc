#include "../Geometry/SampledLevelSet2D.hpp"
#include "../Models/ConformalEllipseHeat2D.hpp"
#include "../Models/ImplicitHeat2D.hpp"

#include <deal.II/base/point.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <utility>
#include <vector>

int main()
{
  using namespace dealii;
  using namespace topd2::models;
  constexpr double pi = 3.14159265358979323846;
  constexpr double cx = 0.12, cy = -0.08, a = 0.72, b = 0.43;
  std::vector<Point<2>> points;
  for (unsigned int j = 1; j <= 8; ++j)
    for (unsigned int i = 0; i < 16; ++i)
      {
        const double r = 0.1 * j;
        const double theta = 2.0 * pi * i / 16;
        points.emplace_back(cx + a * r * std::cos(theta),
                            cy + b * r * std::sin(theta));
      }

  const auto solve_cut = [&](const unsigned int nx, const unsigned int ny) {
    std::vector<double> level_values;
    level_values.reserve(nx * ny);
    for (unsigned int j = 0; j < ny; ++j)
      for (unsigned int i = 0; i < nx; ++i)
        {
          const double x = -1.2 + 2.5 * i / (nx - 1);
          const double y = -1.1 + 2.2 * j / (ny - 1);
          level_values.push_back(
            std::hypot((x - cx) / a, (y - cy) / b) - 1.0);
        }
    topd2::geometry::SampledLevelSet2D level_set(
      -1.2, 1.3, -1.1, 1.1, nx, ny, std::move(level_values));
    const auto preview = solve_implicit_heat_sampled_2d(level_set);
    std::vector<double> local_density(preview.active_cells, 0.65);
    ImplicitHeatDensityOptions2D options;
    options.minimum_density = 0.05;
    options.minimum_conductivity_ratio = 0.02;
    options.simp_exponent = 3.0;
    auto state = solve_implicit_heat_density_2d(
      level_set, local_density, options);
    auto sampled_state = sample_implicit_heat_density_state_2d(
      level_set, state, points);
    return std::make_pair(std::move(state), std::move(sampled_state));
  };

  std::cout << std::setprecision(12);

  constexpr unsigned int radial[] = {4, 8, 16, 32, 64};
  constexpr unsigned int angular[] = {32, 64, 128, 256, 512};
  std::vector<double> previous;
  ConformalEllipseHeatResult2D finest_conformal;
  for (unsigned int level = 0; level < 5; ++level)
    {
      const auto result = solve_conformal_ellipse_heat_2d(
        radial[level], angular[level], points);
      std::cout << "conformal " << radial[level] << 'x' << angular[level]
                << " dofs=" << result.degrees_of_freedom
                << " area=" << result.area
                << " perimeter=" << result.perimeter
                << " compliance=" << result.compliance
                << " heat_balance=" << result.relative_heat_balance
                << " residual=" << result.relative_algebraic_residual;
      if (!previous.empty())
        {
          double diff2 = 0.0, maximum = 0.0;
          for (std::size_t i = 0; i < points.size(); ++i)
            {
              const double difference = result.sampled_state[i] - previous[i];
              diff2 += difference * difference;
              maximum = std::max(maximum, std::abs(difference));
            }
          std::cout << " state_vs_previous_rms="
                    << std::sqrt(diff2 / points.size())
                    << " state_vs_previous_max=" << maximum;
        }
      std::cout << '\n';
      previous = result.sampled_state;
      if (level + 1 == 5)
        finest_conformal = result;
    }

  for (const auto &[nx, ny] :
       {std::pair<unsigned int, unsigned int>{33, 29}, {65, 57}, {129, 113}})
    {
      const auto [cut, cut_state] = solve_cut(nx, ny);
      double difference2 = 0.0, maximum = 0.0;
      for (std::size_t i = 0; i < points.size(); ++i)
        {
          const double difference =
            cut_state[i] - finest_conformal.sampled_state[i];
          difference2 += difference * difference;
          maximum = std::max(maximum, std::abs(difference));
        }
      std::cout << "cut " << nx << 'x' << ny
                << " dofs=" << cut.degrees_of_freedom
                << " area=" << cut.inside_area
                << " compliance=" << cut.thermal_compliance
                << " heat_balance=" << cut.relative_heat_balance
                << " residual=" << cut.relative_algebraic_residual
                << " state_vs_conformal64x512_rms="
                << std::sqrt(difference2 / points.size())
                << " state_vs_conformal64x512_max=" << maximum << '\n';
    }
}
