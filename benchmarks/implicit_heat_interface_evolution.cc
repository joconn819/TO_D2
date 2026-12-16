#include "../Geometry/LevelSetEvolution2D.hpp"
#include "../Models/ConformalSampledHeat2D.hpp"
#include "../Models/ImplicitHeat2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace
{
  using namespace topd2::geometry;

  // Convert the nodal shape functional into a local speed using lumped
  // boundary basis integrals. Nodes away from the interface start at zero.
  std::vector<double> descent_speed(const SampledLevelSet2D &field,
                                    const std::vector<double> &weights)
  {
    if (weights.size() != field.nx() * field.ny())
      throw std::runtime_error("missing heat shape weights");
    std::vector<double> lump(weights.size(), 0.0), speed(weights.size(), 0.0);
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const auto domain = make_cut_cell_domain_2d(field, 8);
    for (const auto &segment : domain.interface_segments)
      {
        const auto i = segment.background_cell_index % field.cells_x();
        const auto j = segment.background_cell_index / field.cells_x();
        const std::array<std::size_t, 4> nodes{{j*field.nx()+i,
          j*field.nx()+i+1, (j+1)*field.nx()+i+1, (j+1)*field.nx()+i}};
        for (const auto &q : segment.geometry.quadrature)
          {
            const double x = std::clamp((q.point.x-field.x_min()-i*dx)/dx, 0.0, 1.0);
            const double y = std::clamp((q.point.y-field.y_min()-j*dy)/dy, 0.0, 1.0);
            const std::array<double, 4> basis{{(1-x)*(1-y), x*(1-y), x*y, (1-x)*y}};
            for (unsigned int k = 0; k < 4; ++k)
              lump[nodes[k]] += basis[k] * q.weight;
          }
      }
    double maximum = 0.0;
    for (std::size_t k = 0; k < speed.size(); ++k)
      if (lump[k] > 1e-14)
        {
          speed[k] = -weights[k] / lump[k];
          maximum = std::max(maximum, std::abs(speed[k]));
        }
    if (!(maximum > 0.0))
      throw std::runtime_error("zero heat shape speed");
    for (auto &value : speed)
      value /= maximum;
    return speed;
  }
}

int main(int argc, char **argv)
{
  using namespace topd2::geometry;
  try
    {
      constexpr std::size_t n = 49;
      constexpr double h = 2.0/(n-1);
      std::vector<double> phi;
      for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
          phi.push_back(std::hypot((-1.0+i*h-0.037)/0.67,
                                   (-1.0+j*h+0.023)/0.43)-1.0);
      auto field = reinitialize_signed_distance_2d(
        SampledLevelSet2D(-1, 1, -1, 1, n, n, std::move(phi)), 8);
      topd2::models::ImplicitHeatDensityOptions2D options;
      options.source = 4.0;
      options.minimum_conductivity_ratio = 0.02;
      options.minimum_density = 0.05;
      const auto solve = [&](const SampledLevelSet2D &geometry) {
        const auto domain = make_cut_cell_domain_2d(geometry, 8);
        return topd2::models::solve_implicit_heat_density_2d(geometry,
          std::vector<double>(domain.active_background_cell_indices.size(), 0.65), options);
      };
      auto state = solve(field);
      const auto initial_field = field;
      const auto initial_active_cells = state.active_cells;
      const double target = internal::sampled_inside_area_2d(field, 8);
      const double initial = state.thermal_compliance;
      std::ofstream file;
      if (argc > 1)
        {
          file.open(argv[1]);
          if (!file) throw std::runtime_error("cannot open history");
          file << std::setprecision(17)
               << "step,compliance,area,step_size,residual,heat_balance\n";
        }
      const auto record = [&](unsigned int step, double dt) {
        const double area = internal::sampled_inside_area_2d(field, 8);
        std::cout << "step=" << step << " compliance=" << state.thermal_compliance
                  << " area=" << area << " dt=" << dt
                  << " residual=" << state.relative_algebraic_residual
                  << " balance=" << state.relative_heat_balance << '\n';
        if (file) file << step << ',' << state.thermal_compliance << ',' << area << ','
                       << dt << ',' << state.relative_algebraic_residual << ','
                       << state.relative_heat_balance << '\n';
      };
      std::cout << std::setprecision(12);
      record(0, 0.0);
      for (unsigned int step = 1; step <= 3; ++step)
        {
          const auto speed = descent_speed(field, state.compliance_nitsche_flux_hadamard_nodal_weights);
          bool accepted = false;
          for (double dt = 0.5*h; dt >= h/128.0; dt *= 0.5)
            {
              const auto moved = advance_level_set_preserving_area_2d(field, speed, dt, target, 8, 32);
              auto candidate = reinitialize_signed_distance_2d(moved.level_set, 8);
              if (std::abs(internal::sampled_inside_area_2d(candidate, 8)-target) > 0.002)
                continue;
              auto trial = solve(candidate);
              if (trial.relative_algebraic_residual > 1e-8 || trial.relative_heat_balance > 1e-8 ||
                  trial.thermal_compliance >= state.thermal_compliance*(1.0-1e-8))
                continue;
              field = std::move(candidate);
              state = std::move(trial);
              record(step, dt);
              accepted = true;
              break;
            }
          if (!accepted) throw std::runtime_error("heat shape line search failed");
        }
      if (!(state.thermal_compliance < initial))
        throw std::runtime_error("heat objective did not decrease");
      if (argc > 2)
        for (unsigned int level = 2; level <= 5; ++level)
          {
            const auto initial_fitted = topd2::models::solve_conformal_sampled_heat_2d(
              initial_field, std::vector<double>(initial_active_cells, 0.65), 0.05, 0.02, 3.0, level);
            const auto fitted = topd2::models::solve_conformal_sampled_heat_2d(
              field, std::vector<double>(state.active_cells, 0.65), 0.05, 0.02, 3.0, level);
            std::cout << "conformal_level=" << level << " dofs=" << fitted.degrees_of_freedom
                      << " initial_compliance=" << initial_fitted.compliance
                      << " compliance=" << fitted.compliance << " area=" << fitted.mesh_area
                      << " residual=" << fitted.relative_algebraic_residual
                      << " balance=" << fitted.relative_heat_balance << '\n';
            if (fitted.compliance >= initial_fitted.compliance ||
                fitted.relative_algebraic_residual > 1e-8 ||
                std::abs(fitted.mesh_area-target) > 0.002 ||
                (level == 5 && (fitted.relative_heat_balance > 0.02 ||
                 std::abs(fitted.compliance-state.thermal_compliance)/state.thermal_compliance > 0.02)))
              throw std::runtime_error("conformal heat reanalysis gate failed");
          }
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
