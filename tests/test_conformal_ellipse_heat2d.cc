#include "../Models/ConformalEllipseHeat2D.hpp"
#include "../Models/ImplicitHeat2D.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

int main()
{
  using namespace dealii;
  using namespace topd2::models;
  try
    {
      constexpr double pi = 3.14159265358979323846;
      constexpr double cx = 0.12, cy = -0.08, a = 0.72, b = 0.43;
      const double h = std::pow((a-b)/(a+b),2);
      const double ellipse_perimeter = pi*(a+b)*(1.0+3.0*h/(10.0+std::sqrt(4.0-3.0*h)));
      std::vector<Point<2>> samples;
      for (unsigned int j = 1; j <= 8; ++j)
        for (unsigned int i = 0; i < 16; ++i)
          {
            const double r = 0.1 * j;
            const double theta = 2.0*pi*i/16;
            samples.emplace_back(cx+a*r*std::cos(theta),cy+b*r*std::sin(theta));
          }
      constexpr unsigned int nx = 33, ny = 29;
      std::vector<double> level_values;
      level_values.reserve(nx*ny);
      for (unsigned int j = 0; j < ny; ++j)
        for (unsigned int i = 0; i < nx; ++i)
          {
            const double x = -1.2 + 2.5*i/(nx-1);
            const double y = -1.1 + 2.2*j/(ny-1);
            level_values.push_back(std::hypot((x-cx)/a,(y-cy)/b)-1.0);
          }
      const topd2::geometry::SampledLevelSet2D cut_ellipse(
        -1.2,1.3,-1.1,1.1,nx,ny,std::move(level_values));
      const auto cut_geometry = solve_implicit_heat_sampled_2d(cut_ellipse);
      std::vector<double> density(cut_geometry.active_cells,0.65);
      ImplicitHeatDensityOptions2D density_options;
      density_options.minimum_density = 0.05;
      density_options.minimum_conductivity_ratio = 0.02;
      density_options.simp_exponent = 3.0;
      const auto cut = solve_implicit_heat_density_2d(
        cut_ellipse,density,density_options);
      const auto cut_state = sample_implicit_heat_density_state_2d(
        cut_ellipse,cut,samples);
      std::cout << "cut Q1 33x29 area=" << cut.inside_area
                << " compliance=" << cut.thermal_compliance
                << " heat_balance=" << cut.relative_heat_balance
                << " residual=" << cut.relative_algebraic_residual << '\n';
      const unsigned int radial[] = {4, 8, 16};
      const unsigned int angular[] = {32, 64, 128};
      ConformalEllipseHeatResult2D previous;
      for (unsigned int level = 0; level < 3; ++level)
        {
          const auto result = solve_conformal_ellipse_heat_2d(
            radial[level], angular[level], samples);
          std::cout << "diagnostic " << level << " area=" << result.area
                    << " perimeter=" << result.perimeter
                    << " compliance=" << result.compliance
                    << " generated=" << result.generated_heat
                    << " boundary=" << result.boundary_heat_rate
                    << " balance=" << result.relative_heat_balance
                    << " residual=" << result.relative_algebraic_residual << '\n';
          if (std::abs(result.area-pi*a*b)/(pi*a*b) > 0.03 ||
              std::abs(result.perimeter-ellipse_perimeter)/ellipse_perimeter > 0.03 ||
              result.relative_heat_balance > 0.2 ||
              result.relative_algebraic_residual > 2e-10 ||
              result.sampled_state.size() != samples.size())
            throw std::runtime_error("conformal ellipse diagnostics failed");
          if (level > 0)
            {
              double diff2 = 0.0, maxdiff = 0.0;
              for (std::size_t i = 0; i < samples.size(); ++i)
                {
                  const double d = result.sampled_state[i]-previous.sampled_state[i];
                  diff2 += d*d;
                  maxdiff = std::max(maxdiff, std::abs(d));
                }
              std::cout << "ellipse P1 " << radial[level] << 'x' << angular[level]
                        << " area=" << result.area << " perimeter=" << result.perimeter
                        << " compliance=" << result.compliance
                        << " heat_balance=" << result.relative_heat_balance
                        << " residual=" << result.relative_algebraic_residual
                        << " common_state_rms=" << std::sqrt(diff2/samples.size())
                        << " common_state_max=" << maxdiff << '\n';
              if (!(result.compliance > 0.0) || maxdiff > 10.0)
                throw std::runtime_error("refinement comparison failed");
            }
          double cut_diff2 = 0.0, cut_maxdiff = 0.0;
          for (std::size_t i = 0; i < samples.size(); ++i)
            {
              if (!std::isfinite(result.sampled_state[i]) ||
                  !std::isfinite(cut_state[i]))
                throw std::runtime_error("nonfinite common-point heat state");
              const double d = result.sampled_state[i]-cut_state[i];
              cut_diff2 += d*d;
              cut_maxdiff = std::max(cut_maxdiff,std::abs(d));
            }
          std::cout << "  vs cut Q1: common_state_rms="
                    << std::sqrt(cut_diff2/samples.size())
                    << " common_state_max=" << cut_maxdiff
                    << " area_delta=" << result.area-cut.inside_area
                    << " exact_area_error=" << result.area-pi*a*b
                    << " perimeter_exact_delta="
                    << result.perimeter-ellipse_perimeter
                    << '\n';
          if (!std::isfinite(cut_maxdiff) || cut_maxdiff > 10.0)
            throw std::runtime_error("cut-to-conformal state comparison failed");
          if (level + 1 == 3 &&
              (std::abs(result.area-cut.inside_area)/cut.inside_area >= 0.01 ||
               std::abs(result.compliance-cut.thermal_compliance)/
                 cut.thermal_compliance >= 0.05))
            throw std::runtime_error(
              "finest conformal/cut area or compliance gap exceeds gate");
          previous = result;
        }
      return 0;
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what() << '\n';
      return 1;
    }
}
