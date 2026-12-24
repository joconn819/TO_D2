#include "../Geometry/BilinearCutQ1ComplianceGradient2D.hpp"
#include "../Geometry/BilinearCutAreaGradient2D.hpp"
#include "../Geometry/LevelSetEvolution2D.hpp"
#include "../Geometry/LevelSetReinitialization2D.hpp"
#include "../Geometry/SampledLevelSet2D.hpp"
#include "DiscreteShapeNodalGradient.hpp"
#include <fstream>
#include "../Models/ImplicitHeat2D.hpp"
#include "../Models/ConformalSampledHeat2D.hpp"
#include "../Geometry/CutCellDomain2D.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

int main(const int argc, char **argv)
{
  using namespace dealii;
  using namespace topd2::models;
  constexpr double pi = 3.14159265358979323846;
  constexpr double cx = 0.037, cy = -0.023, radius = 0.57;
  constexpr double source = 4.0, density_value = 0.65;
  constexpr double minimum_conductivity_ratio = 0.02;
  const unsigned int nx = argc > 1 ? std::stoul(argv[1]) : 129;
  const unsigned int ny = nx;
  const double nitsche_penalty = argc > 2 ? std::stod(argv[2]) : 10.0;
  const double ghost_penalty = argc > 3 ? std::stod(argv[3]) : 0.5;
  const unsigned int cut_order = argc > 7 ? std::stoul(argv[7]) :
    (argc > 4 && ((std::string(argv[4]) == "analytic-evolve" || std::string(argv[4]) == "analytic-evolve-reinit") || std::string(argv[4]) == "seeded-analytic-evolve") ? 6 : 2);
  constexpr double x_min = -1.0, x_max = 1.0;
  constexpr double y_min = -1.0, y_max = 1.0;
  const double hx = (x_max - x_min) / (nx - 1);
  const double hy = (y_max - y_min) / (ny - 1);

  const auto make_samples = [&](const double r) {
    std::vector<double> samples;
    samples.reserve(nx * ny);
    for (unsigned int j = 0; j < ny; ++j)
      for (unsigned int i = 0; i < nx; ++i)
        {
          const double x = x_min + hx * i;
          const double y = y_min + hy * j;
          samples.push_back(std::hypot(x - cx, y - cy) - r);
        }
    return samples;
  };
  const auto solve_samples = [&](const std::vector<double> &samples) {
    topd2::geometry::SampledLevelSet2D level_set(
      x_min, x_max, y_min, y_max, nx, ny, samples);
    const auto preview = solve_implicit_heat_sampled_2d(level_set);
    std::vector<double> density(preview.active_cells, density_value);
    ImplicitHeatDensityOptions2D options;
    options.cut_quadrature_order = cut_order;
    options.nitsche_penalty = nitsche_penalty;
    options.ghost_penalty = ghost_penalty;
    options.source = source;
    options.minimum_density = 0.05;
    options.minimum_conductivity_ratio = minimum_conductivity_ratio;
    options.simp_exponent = 3.0;
    const auto result = solve_implicit_heat_density_2d(
      level_set, density, options);
    return result;
  };

  // Differentiate the assembled discrete operator in one fixed-topology
  // direction. This includes cut quadrature, Nitsche and ghost terms.
  if (argc > 4 && (std::string(argv[4]) == "discrete" || std::string(argv[4]) == "nodal" || std::string(argv[4]) == "descent" || std::string(argv[4]) == "sequence" || (std::string(argv[4]) == "evolve" || std::string(argv[4]) == "analytic-evolve-reinit") || ((std::string(argv[4]) == "analytic-evolve" || std::string(argv[4]) == "analytic-evolve-reinit") || std::string(argv[4]) == "seeded-analytic-evolve") || std::string(argv[4]) == "compare" || std::string(argv[4]) == "sensitivity"))
    {
      auto samples = make_samples(radius);
      if (std::string(argv[4]) == "seeded-analytic-evolve")
        {
          const auto seed = topd2::geometry::seed_circular_void_2d(
            topd2::geometry::SampledLevelSet2D(x_min,x_max,y_min,y_max,nx,ny,samples),
            {.14,.04},.16);
          for (std::size_t k=0;k<samples.size();++k) samples[k]=seed.sample(k%nx,k/nx);
        }
      const auto base = solve_samples(samples);
      std::vector<double> direction(samples.size());
      double min_abs = 1.;
      for (unsigned int j = 0; j < ny; ++j)
        for (unsigned int i = 0; i < nx; ++i)
          {
            const double theta = std::atan2(y_min + hy*j - cy,
                                            x_min + hx*i - cx);
            direction[j*nx+i] = -(1.0 + 0.3*std::cos(4*theta));
            min_abs = std::min(min_abs, std::abs(samples[j*nx+i]));
          }
      const double requested_epsilon = argc > 5 ? std::stod(argv[5]) : 1e-6;
      if (!(std::isfinite(requested_epsilon) && requested_epsilon > 0.))
        throw std::invalid_argument("invalid discrete shape step");
      const double epsilon = std::min(requested_epsilon, min_abs / 3.);
      auto plus_samples = samples, minus_samples = samples;
      for (std::size_t i = 0; i < samples.size(); ++i)
        {
          plus_samples[i] += epsilon*direction[i];
          minus_samples[i] -= epsilon*direction[i];
        }
      ImplicitHeatDensityOptions2D options;
      options.cut_quadrature_order = cut_order;
    options.nitsche_penalty = nitsche_penalty;
      options.ghost_penalty = ghost_penalty;
      options.source = source;
      options.minimum_density = 0.05;
      options.minimum_conductivity_ratio = minimum_conductivity_ratio;
      options.simp_exponent = 3.;
      const std::vector<double> density(base.active_cells, density_value);
      const auto assemble = [&](const std::vector<double> &values) {
        return assemble_implicit_heat_density_system_2d(
          topd2::geometry::SampledLevelSet2D(
            x_min, x_max, y_min, y_max, nx, ny, values), density, options);
      };
      const auto plus = assemble(plus_samples), minus = assemble(minus_samples);
      if (plus.active_background_cell_indices != base.active_background_cell_indices ||
          minus.active_background_cell_indices != base.active_background_cell_indices ||
          plus.degrees_of_freedom != base.degrees_of_freedom ||
          minus.degrees_of_freedom != base.degrees_of_freedom)
        throw std::runtime_error("discrete shape perturbation changed active topology");
      const auto contract = [&](const auto &system) {
        const auto &u = base.state_solution;
        double value = 0.;
        for (std::size_t i = 0; i < u.size(); ++i)
          {
            value += 2*u[i]*system.load_vector[i];
            for (const auto &[j, entry] : system.state_jacobian_rows[i])
              value -= u[i]*entry*u[j];
          }
        return value;
      };
      const double adjoint = (contract(plus) - contract(minus))/(2*epsilon);
      if (std::string(argv[4]) == "sequence" || (std::string(argv[4]) == "evolve" || std::string(argv[4]) == "analytic-evolve-reinit") || ((std::string(argv[4]) == "analytic-evolve" || std::string(argv[4]) == "analytic-evolve-reinit") || std::string(argv[4]) == "seeded-analytic-evolve") || std::string(argv[4]) == "compare" || std::string(argv[4]) == "sensitivity")
        {
          if (nx > 33 && !(std::string(argv[4]) == "seeded-analytic-evolve" && nx <= 65)) throw std::invalid_argument("sequence grid exceeds reference limit");
          auto values = samples;
          auto current = base;
          unsigned int accepted_reinitializations = 0;
          for (unsigned int iteration = 0; iteration < 3; ++iteration)
            {
              const auto &u = current.state_solution;
              const auto derivatives = [&]() {
                if (((std::string(argv[4]) == "analytic-evolve" || std::string(argv[4]) == "analytic-evolve-reinit") || std::string(argv[4]) == "seeded-analytic-evolve"))
                  {
                    const topd2::geometry::SampledLevelSet2D field(x_min,x_max,y_min,y_max,nx,ny,values);
                    std::vector<dealii::Point<2>> points;
                    for (unsigned int j=0;j<ny;++j)
                      for (unsigned int i=0;i<nx;++i)
                        points.emplace_back(x_min+hx*i,y_min+hy*j);
                    auto state = sample_implicit_heat_density_state_2d(field,current,points);
                    for (double &value : state) if (!std::isfinite(value)) value=0.;
                    const double conductivity = minimum_conductivity_ratio +
                      (1.-minimum_conductivity_ratio)*std::pow(density_value,3.);
                    return shape_gradient_pairs(topd2::geometry::bilinear_grid_heat_compliance_gradient_2d(
                      field,state,source,conductivity,conductivity*nitsche_penalty/std::min(hx,hy)),
                      topd2::geometry::bilinear_grid_area_2d(field).gradient);
                  }
                return discrete_shape_nodal_derivatives(nx,ny,values,requested_epsilon,
                [&](const std::vector<double> &v) {
                  const auto system = assemble(v);
                  if (system.active_background_cell_indices != base.active_background_cell_indices ||
                      system.degrees_of_freedom != base.degrees_of_freedom)
                    throw std::runtime_error("sequence changed active topology");
                  double value = 0.;
                  for (std::size_t i = 0; i < u.size(); ++i)
                    {
                      value += 2*u[i]*system.load_vector[i];
                      for (const auto &[j,entry] : system.state_jacobian_rows[i])
                        value -= u[i]*entry*u[j];
                    }
                  return std::array<double,2>{{value,system.inside_area}};
                });
              }();
              if (iteration == 0 && ((std::string(argv[4]) != "analytic-evolve" && std::string(argv[4]) != "analytic-evolve-reinit") && std::string(argv[4]) != "seeded-analytic-evolve"))
                {
                  const auto exact = topd2::geometry::bilinear_grid_area_2d(topd2::geometry::SampledLevelSet2D(x_min,x_max,y_min,y_max,nx,ny,values));
                  double gradient_gap = 0.;
                  for (std::size_t k = 0; k < values.size(); ++k)
                    gradient_gap = std::max(gradient_gap,std::abs(exact.gradient[k]-derivatives[k][1]));
                  std::cout << std::setprecision(12) << "bilinear_area_gap=" << std::abs(exact.area-base.inside_area)
                            << " area_gradient_gap=" << gradient_gap << '\n';
                      if (std::abs(exact.area-base.inside_area) > 1e-5 || gradient_gap > 2e-4)
                        return 1;
                }
              if (iteration == 0 && ((std::string(argv[4]) != "analytic-evolve" && std::string(argv[4]) != "analytic-evolve-reinit") && std::string(argv[4]) != "seeded-analytic-evolve"))
                {
                  std::vector<dealii::Point<2>> points;
                  for (unsigned int j=0;j<ny;++j)
                    for (unsigned int i=0;i<nx;++i)
                      points.emplace_back(x_min+hx*i,y_min+hy*j);
                  auto nodal_state = sample_implicit_heat_density_state_2d(
                    topd2::geometry::SampledLevelSet2D(x_min,x_max,y_min,y_max,nx,ny,values),
                    current,points);
                  for (double &value : nodal_state) if (!std::isfinite(value)) value=0.;
                  const double conductivity = minimum_conductivity_ratio +
                    (1.-minimum_conductivity_ratio)*std::pow(density_value,3.);
                  const auto analytic = topd2::geometry::bilinear_grid_heat_compliance_gradient_2d(
                    topd2::geometry::SampledLevelSet2D(x_min,x_max,y_min,y_max,nx,ny,values),
                    nodal_state,source,conductivity,conductivity*nitsche_penalty/std::min(hx,hy));
                  double gap=0., scale=0.;
                  for (std::size_t k=0;k<analytic.size();++k)
                    {
                      gap=std::max(gap,std::abs(analytic[k]-derivatives[k][0]));
                      scale=std::max(scale,std::abs(derivatives[k][0]));
                    }
                  std::cout << std::setprecision(12) << "bilinear_compliance_gap=" << gap
                            << " relative=" << gap/std::max(scale,1e-30) << '\n';
                  if (!std::isfinite(gap) || (std::string(argv[4]) != "sensitivity" && gap/std::max(scale,1e-30) > (cut_order >= 6 ? 1e-3 : .05)))
                    return 1;
                }
              if (std::string(argv[4]) == "compare" || std::string(argv[4]) == "sensitivity") return 0;
              double margin = 1.;
              for (double value : values) margin = std::min(margin,std::abs(value));
              auto next = discrete_shape_area_descent(values,derivatives,base.inside_area,
                std::min(1e-4,margin/20.),[&](const auto &v) {
                  const auto system = assemble(v);
                  if (system.active_background_cell_indices != base.active_background_cell_indices)
                    throw std::runtime_error("sequence changed active topology");
                  return system.inside_area;
                });
              auto solved = solve_samples(next);
              const double area_error = std::abs(solved.inside_area-base.inside_area);
              std::cout << std::setprecision(12) << "step=" << iteration+1
                        << " compliance=" << solved.thermal_compliance
                        << " area_error=" << area_error << '\n';
              if (!(solved.thermal_compliance < current.thermal_compliance) || area_error > 1e-10)
                return 1;
              if ((std::string(argv[4]) == "evolve" || std::string(argv[4]) == "analytic-evolve-reinit"))
                {
                  const auto distance = topd2::geometry::reinitialize_signed_distance_2d(
                    topd2::geometry::SampledLevelSet2D(x_min,x_max,y_min,y_max,nx,ny,next));
                  std::vector<double> redistanced(next.size());
                  for (std::size_t k = 0; k < next.size(); ++k) redistanced[k] = distance.sample(k%nx,k/nx);
                  const auto corrected = restore_discrete_area_by_shift(redistanced,base.inside_area,
                    [&](const auto &v) { return solve_samples(v).inside_area; });
                  auto candidate = solve_samples(corrected);
                  const bool accepted = candidate.active_background_cell_indices == base.active_background_cell_indices &&
                    std::abs(candidate.inside_area-base.inside_area) < 1e-10 &&
                    candidate.thermal_compliance <= current.thermal_compliance;
                  std::cout << std::setprecision(12) << "reinit_step=" << iteration+1
                            << " accepted=" << accepted << " candidate=" << candidate.thermal_compliance
                            << " area_error=" << std::abs(candidate.inside_area-base.inside_area) << '\n';
                  if (accepted) { ++accepted_reinitializations; next = corrected; solved = std::move(candidate); }
                }
              values = next;
              current = std::move(solved);
            }
          if (std::string(argv[4]) == "seeded-analytic-evolve")
            {
              const auto fitted = [&](const std::vector<double> &v, unsigned int level) {
                const topd2::geometry::SampledLevelSet2D field(x_min,x_max,y_min,y_max,nx,ny,v);
                const auto domain = topd2::geometry::make_cut_cell_domain_2d(field,8);
                return solve_conformal_sampled_heat_2d(field,
                  std::vector<double>(domain.active_background_cell_indices.size(),density_value),
                  .05,minimum_conductivity_ratio,3.,level,{},source,true);
              };
              for (unsigned int level : {0u,1u,2u})
                {
                  const auto before=fitted(samples,level), after=fitted(values,level);
                  const double gap=std::abs(after.compliance-current.thermal_compliance)/current.thermal_compliance;
                  std::cout << std::setprecision(12) << "conformal_level=" << level
                    << " dofs=" << after.degrees_of_freedom << " initial=" << before.compliance
                    << " final=" << after.compliance << " cut_gap=" << gap << '\n';
                  if (!(after.compliance < before.compliance) || after.relative_algebraic_residual > 1e-8 ||
                      (level == 2 && gap > .05)) return 1;
                }
              return 0;
            }
          if (((std::string(argv[4]) == "analytic-evolve" || std::string(argv[4]) == "analytic-evolve-reinit") || std::string(argv[4]) == "seeded-analytic-evolve")) return 0;
          if ((std::string(argv[4]) == "evolve" || std::string(argv[4]) == "analytic-evolve-reinit")) return accepted_reinitializations > 0 ? 0 : 1;
          const auto redistanced = topd2::geometry::reinitialize_signed_distance_2d(
            topd2::geometry::SampledLevelSet2D(x_min,x_max,y_min,y_max,nx,ny,values));
          std::vector<double> redistanced_values(values.size());
          for (std::size_t k = 0; k < values.size(); ++k)
            {
              redistanced_values[k] = redistanced.sample(k%nx,k/nx);
              if ((redistanced_values[k] < 0.) != (values[k] < 0.)) return 1;
            }
          const auto trial = solve_samples(redistanced_values);
          std::cout << std::setprecision(12) << "reinitialization compliance="
                    << trial.thermal_compliance << " area_drift=" << trial.inside_area-base.inside_area
                    << " compliance_drift=" << trial.thermal_compliance-current.thermal_compliance << '\n';
          const auto corrected = restore_discrete_area_by_shift(redistanced_values,base.inside_area,
            [&](const auto &v) { return solve_samples(v).inside_area; });
          const auto checked = solve_samples(corrected);
          const double error = std::abs(checked.inside_area-base.inside_area);
          const bool accepted = checked.thermal_compliance <= current.thermal_compliance;
          if (accepted && error < 1e-10) values = corrected;
          std::cout << "corrected_reinitialization compliance=" << checked.thermal_compliance
                    << " area_error=" << error << " accepted=" << accepted << '\n';
          return std::isfinite(trial.thermal_compliance) && error < 1e-10 ? 0 : 1;
        }
      if (std::string(argv[4]) == "descent")
        {
          if (nx > 33) throw std::invalid_argument("descent reference is limited to 33 nodes per axis");
          const auto derivatives = discrete_shape_nodal_derivatives(nx,ny,samples,requested_epsilon,
            [&](const std::vector<double> &values) {
              const auto system = assemble(values);
              if (system.active_background_cell_indices != base.active_background_cell_indices ||
                  system.degrees_of_freedom != base.degrees_of_freedom)
                throw std::runtime_error("nodal shape perturbation changed active topology");
              return std::array<double,2>{{contract(system),system.inside_area}};
            });
          const auto next = discrete_shape_area_descent(samples,derivatives,base.inside_area,
            std::min(1e-4,min_abs/10.),[&](const auto &values) {
              const auto system = assemble(values);
              if (system.active_background_cell_indices != base.active_background_cell_indices)
                throw std::runtime_error("descent changed active topology");
              return system.inside_area;
            });
          const auto solved = solve_samples(next);
          const double area_error = std::abs(solved.inside_area-base.inside_area);
          std::cout << std::setprecision(12) << "descent nodes=" << nx
                    << " initial=" << base.thermal_compliance << " final=" << solved.thermal_compliance
                    << " area_error=" << area_error << '\n';
          return solved.thermal_compliance < base.thermal_compliance && area_error < 1e-10 ? 0 : 1;
        }
      if (std::string(argv[4]) == "nodal")
        {
          if (nx > 33) throw std::invalid_argument("nodal reference is limited to 33 nodes per axis");
          const auto gradient = discrete_shape_nodal_gradient(nx,ny,samples,requested_epsilon,
            [&](const std::vector<double> &values) {
              const auto system = assemble(values);
              if (system.active_background_cell_indices != base.active_background_cell_indices ||
                  system.degrees_of_freedom != base.degrees_of_freedom)
                throw std::runtime_error("nodal shape perturbation changed active topology");
              return contract(system);
            });
          double contraction = 0.;
          for (std::size_t i = 0; i < gradient.size(); ++i) contraction += gradient[i]*direction[i];
          const double gap = std::abs(contraction-adjoint)/std::max(1.,std::abs(adjoint));
          if (argc > 6)
            {
              std::ofstream out(argv[6]);
              if (!out) throw std::runtime_error("cannot write nodal gradient");
              out << std::setprecision(17) << "node,gradient\n";
              for (std::size_t i = 0; i < gradient.size(); ++i) out << i << ',' << gradient[i] << '\n';
            }
          std::cout << std::setprecision(12) << "nodal nodes=" << nx
                    << " contraction=" << contraction << " direction=" << adjoint << " gap=" << gap << '\n';
          return std::isfinite(gap) && gap < 2e-4 ? 0 : 1;
        }
      const auto solved_plus = solve_samples(plus_samples);
      const auto solved_minus = solve_samples(minus_samples);
      const double fd = (solved_plus.thermal_compliance -
                         solved_minus.thermal_compliance)/(2*epsilon);
      const double error = std::abs(adjoint-fd)/std::max(1., std::abs(fd));
      std::cout << std::setprecision(12) << "discrete nodes=" << nx
                << " epsilon=" << epsilon << " adjoint=" << adjoint
                << " solved_fd=" << fd << " relative_error=" << error << '\n';
      return std::isfinite(error) && error < 2e-5 ? 0 : 1;
    }

  // An ellipse exercises varying curvature and normal speeds on a contour
  // with an independent dilation reference.
  if (argc > 4 && std::string(argv[4]) == "ellipse")
    {
      constexpr double a = 0.65, b = 0.38;
      const double conductivity = minimum_conductivity_ratio +
        (1.0 - minimum_conductivity_ratio) * std::pow(density_value, 3.0);
      const double exact_compliance = source * source * pi * a * b /
        (4.0 * conductivity * (1.0/(a*a) + 1.0/(b*b)));
      std::vector<double> samples(nx*ny), speed(nx*ny), perturbation(nx*ny);
      for (unsigned int j = 0; j < ny; ++j)
        for (unsigned int i = 0; i < nx; ++i)
          {
            const double x = x_min + hx*i - cx, y = y_min + hy*j - cy;
            samples[j*nx+i] = x*x/(a*a) + y*y/(b*b) - 1.0;
          }
      const auto base = solve_samples(samples);
      for (const bool varying : {false, true})
        {
          for (unsigned int j = 0; j < ny; ++j)
            for (unsigned int i = 0; i < nx; ++i)
              {
                const double x = x_min + hx*i - cx, y = y_min + hy*j - cy;
                const double theta = std::atan2(y/b, x/a);
                const double modulation = varying ? 1.0 + 0.3*std::cos(4*theta) : 1.0;
                const double norm = 2.0*std::hypot(x/(a*a), y/(b*b));
                perturbation[j*nx+i] = 2.0*modulation;
                speed[j*nx+i] = 2.0*modulation/std::max(norm, 1.0);
              }
          const double prediction = std::inner_product(
            speed.begin(), speed.end(),
            base.compliance_nitsche_flux_hadamard_nodal_weights.begin(), 0.0);
          const double epsilon = 0.5*hx;
          auto plus_samples = samples, minus_samples = samples;
          for (std::size_t i = 0; i < samples.size(); ++i)
            {
              plus_samples[i] -= epsilon*perturbation[i];
              minus_samples[i] += epsilon*perturbation[i];
            }
          const auto plus = solve_samples(plus_samples), minus = solve_samples(minus_samples);
          const double fd = (plus.thermal_compliance-minus.thermal_compliance)/(2*epsilon);
          const double gap = std::abs(fd-prediction)/std::max(std::abs(fd), 1e-30);
          std::cout << std::setprecision(12) << "ellipse nodes=" << nx
                    << " varying=" << varying << " compliance=" << base.thermal_compliance
                    << " exact_compliance=" << exact_compliance
                    << " prediction=" << prediction << " fd=" << fd
                    << " relative_gap=" << gap
                    << " exact_dilation=" << 4*exact_compliance
                    << " exact_shape_derivative=" << 4*exact_compliance
                    << " flux_exact_gap=" << std::abs(prediction-4*exact_compliance)/(4*exact_compliance)
                    << " fd_exact_gap=" << std::abs(fd-4*exact_compliance)/(4*exact_compliance)
                    << " residual=" << std::max({base.relative_algebraic_residual,
                         plus.relative_algebraic_residual, minus.relative_algebraic_residual})
                    << '\n';
          if (!std::isfinite(gap) || gap > 0.02 ||
              std::abs(prediction-4*exact_compliance)/(4*exact_compliance) > 0.02 ||
              std::abs(fd-4*exact_compliance)/(4*exact_compliance) > 0.02)
            return 1;
        }
      return 0;
    }

  const double conductivity = minimum_conductivity_ratio +
    (1.0 - minimum_conductivity_ratio) *
      std::pow(density_value, 3.0);
  const double exact_compliance =
    source * source * pi * std::pow(radius, 4.0) /
    (8.0 * conductivity);
  const double exact_derivative =
    source * source * pi * std::pow(radius, 3.0) /
    (2.0 * conductivity);
  const auto base_samples = make_samples(radius);
  const auto base = solve_samples(base_samples);
  std::vector<double> nodal_speed(nx * ny);
  for (unsigned int j = 0; j < ny; ++j)
    for (unsigned int i = 0; i < nx; ++i)
      {
        const double x = x_min + hx * i;
        const double y = y_min + hy * j;
        const double theta = std::atan2(y - cy, x - cx);
        nodal_speed[j * nx + i] = 1.0 + 0.3 * std::cos(theta);
      }
  double nodal_prediction = 0.0;
  double nitsche_nodal_prediction = 0.0;
  for (std::size_t i = 0; i < nodal_speed.size(); ++i)
    if (i < base.compliance_raw_flux_hadamard_nodal_weights.size())
      nodal_prediction +=
        base.compliance_raw_flux_hadamard_nodal_weights[i] * nodal_speed[i];
  for (std::size_t i = 0;
       i < base.compliance_nitsche_flux_hadamard_nodal_weights.size(); ++i)
    nitsche_nodal_prediction +=
      base.compliance_nitsche_flux_hadamard_nodal_weights[i] * nodal_speed[i];
  std::cout << std::setprecision(12)
            << "circle radius=" << radius << " nodes=" << nx << 'x' << ny
            << " nitsche_penalty=" << nitsche_penalty
            << " ghost_penalty=" << ghost_penalty
            << " dofs=" << base.degrees_of_freedom
            << " cut_area=" << base.inside_area
            << " exact_area=" << pi * radius * radius
            << " compliance=" << base.thermal_compliance
            << " exact_compliance=" << exact_compliance
            << " raw_flux_estimate="
            << base.compliance_raw_flux_hadamard_estimate
            << " nitsche_flux_estimate="
            << base.compliance_nitsche_flux_hadamard_estimate
            << " nitsche_nodal_prediction=" << nitsche_nodal_prediction
            << " exact_shape_derivative=" << exact_derivative
            << " flux_relative_error="
            << std::abs(base.compliance_raw_flux_hadamard_estimate -
                        exact_derivative) / exact_derivative
            << " nodal_gradient_sum="
            << std::accumulate(
                 base.compliance_raw_flux_hadamard_nodal_weights.begin(),
                 base.compliance_raw_flux_hadamard_nodal_weights.end(),
                               0.0)
            << " nonuniform_prediction=" << nodal_prediction
            << " heat_balance=" << base.relative_heat_balance
            << " residual=" << base.relative_algebraic_residual << '\n';

  for (const double multiple : {0.5, 1.0, 2.0, 4.0})
    {
      const double epsilon = multiple * hx;
      const auto plus = solve_samples(make_samples(radius + epsilon));
      const auto minus = solve_samples(make_samples(radius - epsilon));
      const double finite_difference =
        (plus.thermal_compliance - minus.thermal_compliance) /
        (2.0 * epsilon);
      std::cout << "epsilon_over_h=" << multiple
                << " fd_derivative=" << finite_difference
                << " exact_derivative=" << exact_derivative
                << " relative_error="
                << std::abs(finite_difference - exact_derivative) /
                     exact_derivative
                << " plus_residual=" << plus.relative_algebraic_residual
                << " minus_residual=" << minus.relative_algebraic_residual
                << " plus_heat_balance=" << plus.relative_heat_balance
                << " minus_heat_balance=" << minus.relative_heat_balance
                << '\n';
    }

  const double epsilon = 0.5 * hx;
  std::vector<double> plus_samples(base_samples.size());
  std::vector<double> minus_samples(base_samples.size());
  for (std::size_t i = 0; i < base_samples.size(); ++i)
    {
      plus_samples[i] = base_samples[i] - epsilon * nodal_speed[i];
      minus_samples[i] = base_samples[i] + epsilon * nodal_speed[i];
    }
  const auto plus = solve_samples(plus_samples);
  const auto minus = solve_samples(minus_samples);
  const double finite_difference =
    (plus.thermal_compliance - minus.thermal_compliance) / (2.0 * epsilon);
  std::cout << "nonuniform_epsilon_over_h=0.5 fd_derivative="
            << finite_difference
            << " nodal_prediction=" << nodal_prediction
            << " nitsche_nodal_prediction=" << nitsche_nodal_prediction
            << " exact_derivative=" << exact_derivative
            << " relative_error="
            << std::abs(finite_difference - nodal_prediction) /
                 std::max(std::abs(nodal_prediction), 1e-30)
            << " nitsche_relative_error="
            << std::abs(finite_difference - nitsche_nodal_prediction) /
                 std::max(std::abs(nitsche_nodal_prediction), 1e-30)
            << " residual_max="
            << std::max(plus.relative_algebraic_residual,
                        minus.relative_algebraic_residual)
            << '\n';

  std::vector<double> high_frequency_speed(nx * ny);
  double high_frequency_prediction = 0.0;
  for (unsigned int j = 0; j < ny; ++j)
    for (unsigned int i = 0; i < nx; ++i)
      {
        const double x = x_min + hx * i;
        const double y = y_min + hy * j;
        const double theta = std::atan2(y - cy, x - cx);
        const std::size_t node = j * nx + i;
        high_frequency_speed[node] = 1.0 + 0.3 * std::cos(4.0 * theta);
        high_frequency_prediction +=
          base.compliance_nitsche_flux_hadamard_nodal_weights[node] *
          high_frequency_speed[node];
      }
  for (std::size_t i = 0; i < base_samples.size(); ++i)
    {
      plus_samples[i] = base_samples[i] - epsilon * high_frequency_speed[i];
      minus_samples[i] = base_samples[i] + epsilon * high_frequency_speed[i];
    }
  const auto high_plus = solve_samples(plus_samples);
  const auto high_minus = solve_samples(minus_samples);
  const double high_frequency_fd =
    (high_plus.thermal_compliance - high_minus.thermal_compliance) /
    (2.0 * epsilon);
  std::cout << "high_frequency_speed=1+0.3*cos(4theta) fd_derivative="
            << high_frequency_fd
            << " nitsche_nodal_prediction=" << high_frequency_prediction
            << " relative_error="
            << std::abs(high_frequency_fd - high_frequency_prediction) /
                 std::max(std::abs(high_frequency_prediction), 1e-30)
            << '\n';
}
