#include "../Geometry/LevelSetShapeSpeed2D.hpp"
#include "../Models/ConformalSampledHeat2D.hpp"
#include "../Models/ImplicitHeat2D.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

int main()
{
  using namespace topd2::geometry;
  using namespace topd2::models;
  try
    {
      constexpr std::size_t n = 49;
      constexpr double h = 2.0/(n-1);
      std::vector<double> phi;
      for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
          phi.push_back(std::hypot(-1+i*h-.037, -1+j*h+.023)-.72);
      const SampledLevelSet2D outer(-1,1,-1,1,n,n,std::move(phi));
      auto field = reinitialize_signed_distance_2d(
        seed_circular_void_2d(outer, {.20,-.04}, .21), 8);
      const auto initial_field = field;
      ImplicitHeatDensityOptions2D options;
      options.source = 4;
      options.minimum_density = .05;
      options.minimum_conductivity_ratio = .02;
      const auto solve = [&](const SampledLevelSet2D &geometry) {
        const auto domain = make_cut_cell_domain_2d(geometry, 8);
        return solve_implicit_heat_density_2d(geometry,
          std::vector<double>(domain.active_background_cell_indices.size(), .65), options);
      };
      const auto fitted = [&](const SampledLevelSet2D &geometry, unsigned int level) {
        const auto domain = make_cut_cell_domain_2d(geometry, 8);
        return solve_conformal_sampled_heat_2d(geometry,
          std::vector<double>(domain.active_background_cell_indices.size(), .65),
          .05, .02, 3, level, {}, 4, true);
      };
      auto state = solve(field);
      const double target = internal::sampled_inside_area_2d(field, 8);
      const double initial = state.thermal_compliance;
      std::cout << std::setprecision(12);
      const auto record = [&](unsigned int step, double dt) {
        const double area = internal::sampled_inside_area_2d(field, 8);
        std::cout << "step=" << step << " compliance=" << state.thermal_compliance
                  << " area=" << area << " dt=" << dt
                  << " residual=" << state.relative_algebraic_residual << '\n';
      };
      record(0, 0);
      for (unsigned int step = 1; step <= 3; ++step)
        {
          const auto speed = nodal_shape_descent_speed_2d(
            field, state.compliance_nitsche_flux_hadamard_nodal_weights);
          bool accepted = false;
          for (double dt = .25*h; dt >= h/128; dt *= .5)
            {
              const auto moved = advance_level_set_preserving_area_2d(field, speed, dt, target, 8, 32);
              auto candidate = reinitialize_signed_distance_2d(moved.level_set, 8);
              if (std::abs(internal::sampled_inside_area_2d(candidate, 8)-target) > .002)
                continue;
              auto trial = solve(candidate);
              if (trial.relative_algebraic_residual > 1e-8 ||
                  trial.relative_heat_balance > 1e-8 ||
                  trial.thermal_compliance >= state.thermal_compliance*(1-1e-8))
                continue;
              field = std::move(candidate);
              state = std::move(trial);
              record(step, dt);
              accepted = true;
              break;
            }
          if (!accepted) throw std::runtime_error("heat hole line search failed");
        }
      if (state.thermal_compliance >= initial) throw std::runtime_error("no heat decrease");
      for (unsigned int level : {0u, 1u, 2u})
        {
          const auto before = fitted(initial_field, level), after = fitted(field, level);
          const double gap = std::abs(after.compliance-state.thermal_compliance)/state.thermal_compliance;
          std::cout << "level=" << level << " dofs=" << after.degrees_of_freedom
                    << " initial=" << before.compliance << " final=" << after.compliance
                    << " cut_gap=" << gap << " residual=" << after.relative_algebraic_residual << '\n';
          if (after.compliance >= before.compliance || after.relative_algebraic_residual > 1e-8 ||
              (level == 2 && gap > .02))
            throw std::runtime_error("conformal heat hole reanalysis failed");
        }
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
