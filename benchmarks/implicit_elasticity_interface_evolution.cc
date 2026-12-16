#include "../Geometry/LevelSetShapeSpeed2D.hpp"
#include "../Models/ImplicitElasticity2D.hpp"
#include "elasticity_interface_conformal.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char **argv)
{
  using namespace topd2::geometry;
  try
    {
      constexpr std::size_t nx = 65, ny = 33;
      constexpr double h = 1.0/(ny-1);
      std::vector<double> phi;
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          phi.push_back(0.213 - std::hypot(i*h-1.0, j*h-0.5));
      auto field = reinitialize_signed_distance_2d(
        SampledLevelSet2D(0, 2, 0, 1, nx, ny, std::move(phi)), 8);
      topd2::models::ImplicitElasticityReferenceOptions2D options;
      options.free_interface_compliance = true;
      options.ghost_penalty = 0.5;
      const auto solve = [&](const SampledLevelSet2D &geometry) {
        return topd2::models::solve_implicit_elasticity_sampled_2d(geometry, options);
      };
      auto state = solve(field);
      const auto initial_field = field;
      const double target = internal::sampled_inside_area_2d(field, 8);
      const double initial = state.compliance;
      std::ofstream file;
      if (argc > 1)
        {
          file.open(argv[1]);
          if (!file) throw std::runtime_error("cannot open history");
          file << std::setprecision(17)
               << "step,compliance,area,step_size,residual\n";
        }
      const auto record = [&](unsigned int step, double dt) {
        const double area = internal::sampled_inside_area_2d(field, 8);
        std::cout << "step=" << step << " compliance=" << state.compliance
                  << " area=" << area << " dt=" << dt
                  << " residual=" << state.relative_algebraic_residual << '\n';
        if (file) file << step << ',' << state.compliance << ',' << area << ','
                       << dt << ',' << state.relative_algebraic_residual << '\n';
      };
      std::cout << std::setprecision(12);
      record(0, 0.0);
      // Unit outward speed: compare the continuum traction-free shape
      // functional with a centered difference of the discrete cut response.
      constexpr double epsilon = 0.2*h;
      std::vector<double> plus, minus;
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          {
            plus.push_back(field.sample(i,j)-epsilon);
            minus.push_back(field.sample(i,j)+epsilon);
          }
      double predicted = 0.0;
      for (const double weight : state.compliance_shape_nodal_weights) predicted += weight;
      const double difference = (solve(SampledLevelSet2D(0,2,0,1,nx,ny,std::move(plus))).compliance -
                                 solve(SampledLevelSet2D(0,2,0,1,nx,ny,std::move(minus))).compliance) /
                                (2*epsilon);
      std::cout << "shape_unit_prediction=" << predicted << " centered_difference=" << difference << '\n';
      if (std::abs(predicted-difference)/std::max(std::abs(predicted), 1e-30) > 0.05)
        throw std::runtime_error("elasticity shape derivative screen failed");
      for (unsigned int step = 1; step <= 3; ++step)
        {
          const auto speed = nodal_shape_descent_speed_2d(field, state.compliance_shape_nodal_weights);
          bool accepted = false;
          for (double dt = 0.25*h; dt >= h/128.0; dt *= 0.5)
            {
              const auto moved = advance_level_set_preserving_area_2d(field, speed, dt, target, 8, 32);
              auto candidate = reinitialize_signed_distance_2d(moved.level_set, 8);
              if (std::abs(internal::sampled_inside_area_2d(candidate, 8)-target) > 0.002)
                continue;
              auto trial = solve(candidate);
              if (trial.relative_algebraic_residual > 1e-8 ||
                  trial.compliance >= state.compliance*(1.0-1e-8))
                continue;
              field = std::move(candidate);
              state = std::move(trial);
              record(step, dt);
              accepted = true;
              break;
            }
          if (!accepted) throw std::runtime_error("elasticity shape line search failed");
        }
      if (!(state.compliance < initial))
        throw std::runtime_error("elasticity objective did not decrease");
      if (argc > 2)
        for (unsigned int angular : {32u, 64u, 128u, 256u})
          {
            const double before = conformal_plate_compliance(initial_field, angular, angular/4);
            const double after = conformal_plate_compliance(field, angular, angular/4);
            std::cout << "conformal_angular=" << angular << " radial=" << angular/4
                      << " initial_compliance=" << before << " compliance=" << after << '\n';
            if (!(after < before))
              throw std::runtime_error("conformal elasticity did not confirm decrease");
            if (angular == 256 &&
                std::abs(after-state.compliance)/state.compliance > 0.02)
              throw std::runtime_error("conformal elasticity response gap exceeds 2%");
          }
      if (argc > 2)
        for (unsigned int level : {0u, 1u, 2u})
          {
            const double before = conformal_plate_cellwise_compliance(initial_field, level);
            const double after = conformal_plate_cellwise_compliance(field, level);
            const double gap = std::abs(after-state.compliance)/state.compliance;
            std::cout << "cellwise_level=" << level << " initial_compliance=" << before
                      << " compliance=" << after << " cut_gap=" << gap << '\n';
            if (!(after < before) || (level == 2 && gap > 0.02))
              throw std::runtime_error("cellwise elasticity reanalysis failed");
          }
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
