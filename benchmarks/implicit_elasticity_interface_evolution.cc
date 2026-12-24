#include "../Geometry/BilinearCutQ1ComplianceGradient2D.hpp"
#include "../Geometry/BilinearCutAreaGradient2D.hpp"
#include "../Geometry/LevelSetEvolution2D.hpp"
#include "../Geometry/LevelSetReinitialization2D.hpp"
#include "DiscreteShapeNodalGradient.hpp"
#include <fstream>
#include "../Geometry/LevelSetShapeSpeed2D.hpp"
#include "../Models/ImplicitElasticity2D.hpp"
#include "../Models/ImplicitElasticityOperator2D.hpp"
#include "elasticity_interface_conformal.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char **argv)
{
  using namespace topd2::geometry;
  try
    {
      if (argc > 1 && (std::string(argv[1]) == "discrete" || std::string(argv[1]) == "nodal" || std::string(argv[1]) == "descent" || std::string(argv[1]) == "sequence" || (std::string(argv[1]) == "evolve" || std::string(argv[1]) == "analytic-evolve-reinit") || ((std::string(argv[1]) == "analytic-evolve" || std::string(argv[1]) == "analytic-evolve-reinit") || std::string(argv[1]) == "seeded-analytic-evolve") || std::string(argv[1]) == "compare" || std::string(argv[1]) == "sensitivity"))
        {
          const std::size_t nx = argc > 2 ? std::stoul(argv[2]) : 65;
          const std::size_t ny = (nx+1)/2;
          const double ghost = argc > 3 ? std::stod(argv[3]) : 0.5;
          if (nx < 9 || nx % 2 == 0)
            throw std::invalid_argument("discrete shape requires an odd grid size");
          std::vector<double> phi(nx*ny), direction(nx*ny);
          double min_abs = 1.;
          for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i)
              {
                const double x = 2.*i/(nx-1)-1.013;
                const double y = double(j)/(ny-1)-0.487;
                const double theta = std::atan2(y, x);
                phi[j*nx+i] = 0.213-std::hypot(x,y);
                direction[j*nx+i] = -(1.+0.3*std::cos(4*theta));
                min_abs = std::min(min_abs, std::abs(phi[j*nx+i]));
              }
          if (std::string(argv[1]) == "seeded-analytic-evolve")
            {
              const auto seed = seed_circular_void_2d(SampledLevelSet2D(0,2,0,1,nx,ny,phi),
                                                       {.45,.5},.13);
              min_abs=1.;
              for (std::size_t k=0;k<phi.size();++k)
                { phi[k]=seed.sample(k%nx,k/nx); min_abs=std::min(min_abs,std::abs(phi[k])); }
            }
          const double epsilon = std::min(1e-6, min_abs/3.);
          auto p = phi, m = phi;
          for (std::size_t i = 0; i < phi.size(); ++i)
            {
              p[i] += epsilon*direction[i];
              m[i] -= epsilon*direction[i];
            }
          const SampledLevelSet2D base_field(0,2,0,1,nx,ny,phi);
          const SampledLevelSet2D plus_field(0,2,0,1,nx,ny,p);
          const SampledLevelSet2D minus_field(0,2,0,1,nx,ny,m);
          topd2::models::ImplicitElasticityReferenceOptions2D options;
          options.free_interface_compliance = true;
          options.ghost_penalty = ghost;
          if (std::string(argv[1]) != "discrete" && std::string(argv[1]) != "sensitivity")
            options.cut_quadrature_order = 6;
          if ((std::string(argv[1]) == "compare" || std::string(argv[1]) == "sensitivity") && argc > 5)
            options.cut_quadrature_order = std::stoul(argv[5]);
          const auto base = topd2::models::assemble_implicit_elasticity_operator_2d(
            base_field, options, true);
          const auto plus = topd2::models::assemble_implicit_elasticity_operator_2d(plus_field, options);
          const auto minus = topd2::models::assemble_implicit_elasticity_operator_2d(minus_field, options);
          if (plus.active_background_cell_indices != base.active_background_cell_indices ||
              minus.active_background_cell_indices != base.active_background_cell_indices ||
              plus.rows.size() != base.state.size() || minus.rows.size() != base.state.size())
            throw std::runtime_error("discrete shape perturbation changed active topology");
          const auto contract = [&](const auto &system) {
            double value = 0.;
            for (std::size_t i = 0; i < base.state.size(); ++i)
              {
                value += 2*base.state[i]*system.load[i];
                for (const auto &[j, entry] : system.rows[i])
                  value -= base.state[i]*entry*base.state[j];
              }
            return value;
          };
          const double adjoint = (contract(plus)-contract(minus))/(2*epsilon);
          if (std::string(argv[1]) == "sequence" || (std::string(argv[1]) == "evolve" || std::string(argv[1]) == "analytic-evolve-reinit") || ((std::string(argv[1]) == "analytic-evolve" || std::string(argv[1]) == "analytic-evolve-reinit") || std::string(argv[1]) == "seeded-analytic-evolve") || std::string(argv[1]) == "compare" || std::string(argv[1]) == "sensitivity")
            {
              if (nx > 33 && !(std::string(argv[1]) == "seeded-analytic-evolve" && nx <= 65)) throw std::invalid_argument("sequence grid exceeds reference limit");
              auto values = phi;
              auto current = base;
              unsigned int accepted_reinitializations = 0;
              double previous = 0.;
              for (std::size_t i = 0; i < base.state.size(); ++i) previous += base.state[i]*base.load[i];
              for (unsigned int iteration = 0; iteration < 3; ++iteration)
                {
                  const auto &u = current.state;
                  const double nodal_epsilon = (std::string(argv[1]) == "compare" || std::string(argv[1]) == "sensitivity") && argc > 4 ?
                    std::stod(argv[4]) : 1e-4;
                  const auto derivatives = [&]() {
                    if (((std::string(argv[1]) == "analytic-evolve" || std::string(argv[1]) == "analytic-evolve-reinit") || std::string(argv[1]) == "seeded-analytic-evolve"))
                      {
                        const SampledLevelSet2D field(0,2,0,1,nx,ny,values);
                        return shape_gradient_pairs(bilinear_grid_elastic_free_compliance_gradient_2d(
                          field,current.nodal_state,options.young_modulus,options.poisson_ratio),
                          bilinear_grid_area_2d(field).gradient);
                      }
                    return discrete_shape_nodal_derivatives(nx,ny,values,nodal_epsilon,
                    [&](const std::vector<double> &v) {
                      const auto system = topd2::models::assemble_implicit_elasticity_operator_2d(
                        SampledLevelSet2D(0,2,0,1,nx,ny,v),options);
                      if (system.active_background_cell_indices != base.active_background_cell_indices ||
                          system.rows.size() != u.size())
                        throw std::runtime_error("sequence changed active topology");
                      double value = 0.;
                      for (std::size_t i = 0; i < u.size(); ++i)
                        {
                          value += 2*u[i]*system.load[i];
                          for (const auto &[j,entry] : system.rows[i]) value -= u[i]*entry*u[j];
                        }
                      return std::array<double,2>{{value,system.inside_area}};
                    });
                  }();
                  if (iteration == 0 && ((std::string(argv[1]) != "analytic-evolve" && std::string(argv[1]) != "analytic-evolve-reinit") && std::string(argv[1]) != "seeded-analytic-evolve"))
                    {
                      const auto exact = topd2::geometry::bilinear_grid_area_2d(SampledLevelSet2D(0,2,0,1,nx,ny,values));
                      double gradient_gap = 0.;
                      for (std::size_t k = 0; k < values.size(); ++k)
                        gradient_gap = std::max(gradient_gap,std::abs(exact.gradient[k]-derivatives[k][1]));
                      std::cout << std::setprecision(12) << "bilinear_area_gap=" << std::abs(exact.area-base.inside_area)
                                << " area_gradient_gap=" << gradient_gap << '\n';
                      if (std::abs(exact.area-base.inside_area) > 1e-5 || gradient_gap > 2e-4)
                        return 1;
                    }
                  if (iteration == 0 && (std::string(argv[1]) == "compare" || std::string(argv[1]) == "sensitivity"))
                    {
                      const auto analytic = bilinear_grid_elastic_free_compliance_gradient_2d(
                        SampledLevelSet2D(0,2,0,1,nx,ny,values),base.nodal_state,
                        options.young_modulus,options.poisson_ratio);
                      double gap=0.,scale=0.;
                      std::size_t worst=0;
                      for (std::size_t k=0;k<analytic.size();++k)
                        {
                          if (std::abs(analytic[k]-derivatives[k][0])>gap)
                            { gap=std::abs(analytic[k]-derivatives[k][0]); worst=k; }
                          scale=std::max(scale,std::abs(derivatives[k][0]));
                        }
                      std::cout << std::setprecision(12) << "bilinear_compliance_gap=" << gap
                                << " relative=" << gap/std::max(scale,1e-30) << " node=" << worst
                                << " analytic=" << analytic[worst] << " native=" << derivatives[worst][0] << '\n';
                      if (!std::isfinite(gap) || (std::string(argv[1]) == "compare" && gap/std::max(scale,1e-30) > (options.cut_quadrature_order >= 6 ? 1e-3 : .05))) return 1;
                    }
                  if (std::string(argv[1]) == "compare" || std::string(argv[1]) == "sensitivity") return 0;
                  double margin = 1.;
                  for (double value : values) margin = std::min(margin,std::abs(value));
                  auto next = discrete_shape_area_descent(values,derivatives,base.inside_area,
                    std::min(1e-4,margin/20.),[&](const auto &v) {
                      const auto system = topd2::models::assemble_implicit_elasticity_operator_2d(
                        SampledLevelSet2D(0,2,0,1,nx,ny,v),options);
                      if (system.active_background_cell_indices != base.active_background_cell_indices)
                        throw std::runtime_error("sequence changed active topology");
                      return system.inside_area;
                    });
                  auto solved = topd2::models::assemble_implicit_elasticity_operator_2d(
                    SampledLevelSet2D(0,2,0,1,nx,ny,next),options,true);
                  double compliance = 0.;
                  for (std::size_t i = 0; i < solved.state.size(); ++i)
                    compliance += solved.state[i]*solved.load[i];
                  const double area_error = std::abs(solved.inside_area-base.inside_area);
                  std::cout << std::setprecision(12) << "step=" << iteration+1
                            << " compliance=" << compliance << " area_error=" << area_error << '\n';
                  if (!(compliance < previous) || area_error > 1e-10) return 1;
                  if ((std::string(argv[1]) == "evolve" || std::string(argv[1]) == "analytic-evolve-reinit"))
                    {
                      const auto distance = reinitialize_signed_distance_2d(
                        SampledLevelSet2D(0,2,0,1,nx,ny,next));
                      std::vector<double> redistanced(next.size());
                      for (std::size_t k = 0; k < next.size(); ++k) redistanced[k] = distance.sample(k%nx,k/nx);
                      const auto corrected = restore_discrete_area_by_shift(redistanced,base.inside_area,
                        [&](const auto &v) {
                          return topd2::models::assemble_implicit_elasticity_operator_2d(
                            SampledLevelSet2D(0,2,0,1,nx,ny,v),options).inside_area;
                        });
                      auto candidate = topd2::models::assemble_implicit_elasticity_operator_2d(
                        SampledLevelSet2D(0,2,0,1,nx,ny,corrected),options,true);
                      double candidate_compliance = 0.;
                      for (std::size_t k = 0; k < candidate.state.size(); ++k)
                        candidate_compliance += candidate.state[k]*candidate.load[k];
                      const bool accepted = candidate.active_background_cell_indices == base.active_background_cell_indices &&
                        std::abs(candidate.inside_area-base.inside_area) < 1e-10 &&
                        candidate_compliance <= previous;
                      std::cout << std::setprecision(12) << "reinit_step=" << iteration+1
                                << " accepted=" << accepted << " candidate=" << candidate_compliance
                                << " area_error=" << std::abs(candidate.inside_area-base.inside_area) << '\n';
                      if (accepted)
                        { ++accepted_reinitializations; next = corrected; solved = std::move(candidate); compliance = candidate_compliance; }
                    }
                  previous = compliance;
                  values = next;
                  current = std::move(solved);
                }
              if (std::string(argv[1]) == "seeded-analytic-evolve")
                {
                  const SampledLevelSet2D initial_field(0,2,0,1,nx,ny,phi);
                  const SampledLevelSet2D final_field(0,2,0,1,nx,ny,values);
                  for (unsigned int level : {0u,1u,2u})
                    {
                      const double before=conformal_plate_cellwise_compliance(initial_field,level);
                      const double after=conformal_plate_cellwise_compliance(final_field,level);
                      const double gap=std::abs(after-previous)/previous;
                      std::cout << std::setprecision(12) << "conformal_level=" << level
                        << " initial=" << before << " final=" << after << " cut_gap=" << gap << '\n';
                      if (!(after < before) || (level == 2 && gap > .05)) return 1;
                    }
                  return 0;
                }
              if (((std::string(argv[1]) == "analytic-evolve" || std::string(argv[1]) == "analytic-evolve-reinit") || std::string(argv[1]) == "seeded-analytic-evolve")) return 0;
              if ((std::string(argv[1]) == "evolve" || std::string(argv[1]) == "analytic-evolve-reinit")) return accepted_reinitializations > 0 ? 0 : 1;
              const auto redistanced = reinitialize_signed_distance_2d(
                SampledLevelSet2D(0,2,0,1,nx,ny,values));
              std::vector<double> redistanced_values(values.size());
              for (std::size_t k = 0; k < values.size(); ++k)
                {
                  redistanced_values[k] = redistanced.sample(k%nx,k/nx);
                  if ((redistanced_values[k] < 0.) != (values[k] < 0.)) return 1;
                }
              const auto trial = topd2::models::assemble_implicit_elasticity_operator_2d(
                SampledLevelSet2D(0,2,0,1,nx,ny,redistanced_values),options,true);
              double compliance = 0.;
              for (std::size_t k = 0; k < trial.state.size(); ++k) compliance += trial.state[k]*trial.load[k];
              std::cout << std::setprecision(12) << "reinitialization compliance=" << compliance
                        << " area_drift=" << trial.inside_area-base.inside_area
                        << " compliance_drift=" << compliance-previous << '\n';
              const auto corrected = restore_discrete_area_by_shift(redistanced_values,base.inside_area,
                [&](const auto &v) {
                  return topd2::models::assemble_implicit_elasticity_operator_2d(
                    SampledLevelSet2D(0,2,0,1,nx,ny,v),options).inside_area;
                });
              const auto checked = topd2::models::assemble_implicit_elasticity_operator_2d(
                SampledLevelSet2D(0,2,0,1,nx,ny,corrected),options,true);
              double corrected_compliance = 0.;
              for (std::size_t k = 0; k < checked.state.size(); ++k)
                corrected_compliance += checked.state[k]*checked.load[k];
              const double error = std::abs(checked.inside_area-base.inside_area);
              const bool accepted = corrected_compliance <= previous;
              if (accepted && error < 1e-10) values = corrected;
              std::cout << "corrected_reinitialization compliance=" << corrected_compliance
                        << " area_error=" << error << " accepted=" << accepted << '\n';
              return std::isfinite(compliance) && error < 1e-10 ? 0 : 1;
            }
          if (std::string(argv[1]) == "descent")
            {
              if (nx > 33) throw std::invalid_argument("descent reference is limited to 33 long-axis nodes");
              const auto derivatives = discrete_shape_nodal_derivatives(nx,ny,phi,1e-6,
                [&](const std::vector<double> &values) {
                  const auto system = topd2::models::assemble_implicit_elasticity_operator_2d(
                    SampledLevelSet2D(0,2,0,1,nx,ny,values),options);
                  if (system.active_background_cell_indices != base.active_background_cell_indices ||
                      system.rows.size() != base.state.size())
                    throw std::runtime_error("nodal shape perturbation changed active topology");
                  return std::array<double,2>{{contract(system),system.inside_area}};
                });
              const auto next = discrete_shape_area_descent(phi,derivatives,base.inside_area,
                std::min(1e-4,min_abs/10.),[&](const auto &values) {
                  const auto system = topd2::models::assemble_implicit_elasticity_operator_2d(
                    SampledLevelSet2D(0,2,0,1,nx,ny,values),options);
                  if (system.active_background_cell_indices != base.active_background_cell_indices)
                    throw std::runtime_error("descent changed active topology");
                  return system.inside_area;
                });
              const auto solved = topd2::models::solve_implicit_elasticity_sampled_2d(
                SampledLevelSet2D(0,2,0,1,nx,ny,next),options);
              const auto initial = topd2::models::solve_implicit_elasticity_sampled_2d(base_field,options);
              const auto next_system = topd2::models::assemble_implicit_elasticity_operator_2d(
                SampledLevelSet2D(0,2,0,1,nx,ny,next),options);
              const double area_error = std::abs(next_system.inside_area-base.inside_area);
              std::cout << std::setprecision(12) << "descent nodes=" << nx
                        << " initial=" << initial.compliance << " final=" << solved.compliance
                        << " area_error=" << area_error << '\n';
              return solved.compliance < initial.compliance && area_error < 1e-10 ? 0 : 1;
            }
          if (std::string(argv[1]) == "nodal")
            {
              if (nx > 33) throw std::invalid_argument("nodal reference is limited to 33 long-axis nodes");
              const auto gradient = discrete_shape_nodal_gradient(nx,ny,phi,1e-6,
                [&](const std::vector<double> &values) {
                  const auto system = topd2::models::assemble_implicit_elasticity_operator_2d(
                    SampledLevelSet2D(0,2,0,1,nx,ny,values),options);
                  if (system.active_background_cell_indices != base.active_background_cell_indices ||
                      system.rows.size() != base.state.size())
                    throw std::runtime_error("nodal shape perturbation changed active topology");
                  return contract(system);
                });
              double contraction = 0.;
              for (std::size_t i = 0; i < gradient.size(); ++i) contraction += gradient[i]*direction[i];
              const double gap = std::abs(contraction-adjoint)/std::max(1.,std::abs(adjoint));
              if (argc > 4)
                {
                  std::ofstream out(argv[4]);
                  if (!out) throw std::runtime_error("cannot write nodal gradient");
                  out << std::setprecision(17) << "node,gradient\n";
                  for (std::size_t i = 0; i < gradient.size(); ++i) out << i << ',' << gradient[i] << '\n';
                }
              std::cout << std::setprecision(12) << "nodal nodes=" << nx
                        << " contraction=" << contraction << " direction=" << adjoint << " gap=" << gap << '\n';
              return std::isfinite(gap) && gap < 2e-4 ? 0 : 1;
            }
          const double fd = (topd2::models::solve_implicit_elasticity_sampled_2d(
            plus_field, options).compliance - topd2::models::solve_implicit_elasticity_sampled_2d(
            minus_field, options).compliance)/(2*epsilon);
          const double error = std::abs(adjoint-fd)/std::max(std::abs(fd), 1e-30);
          std::cout << std::setprecision(12) << "discrete nodes=" << nx << " ghost=" << ghost
                    << " epsilon=" << epsilon << " adjoint=" << adjoint
                    << " solved_fd=" << fd << " relative_error=" << error << '\n';
          return std::isfinite(error) && error < 2e-4 ? 0 : 1;
        }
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
