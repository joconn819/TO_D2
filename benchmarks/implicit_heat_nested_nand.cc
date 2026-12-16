#include "../Geometry/SampledLevelSet2D.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Design/DensityFilterFromPoints.hpp"
#include "../Models/ConformalEllipseHeat2D.hpp"
#include "../Models/ImplicitHeatNested2D.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace
{
  using ExecutionSpace = Kokkos::DefaultHostExecutionSpace;
  using Filter = topd2::DensityFilterFromPoints<ExecutionSpace, 2>;

  struct FilteredAnalysis
  {
    topd2::models::ImplicitHeatCircleResult2D state;
    std::vector<double> objective_gradient;
    std::vector<double> volume_gradient;
  };

  double relative_error(const double a, const double b)
  {
    return std::abs(a - b) / std::max({std::abs(a), std::abs(b), 1e-30});
  }
}

int main(const int argc, char **argv)
{
  constexpr double cx = 0.12, cy = -0.08, a = 0.72, b = 0.43;
  constexpr double x_min = -1.2, x_max = 1.3;
  constexpr double y_min = -1.1, y_max = 1.1;
  constexpr unsigned int nx = 33, ny = 29;
  std::vector<double> level_values;
  level_values.reserve(nx * ny);
  for (unsigned int j = 0; j < ny; ++j)
    for (unsigned int i = 0; i < nx; ++i)
      {
        const double x = x_min + (x_max - x_min) * i / (nx - 1);
        const double y = y_min + (y_max - y_min) * j / (ny - 1);
        level_values.push_back(
          std::hypot((x - cx) / a, (y - cy) / b) - 1.0);
      }
  topd2::geometry::SampledLevelSet2D level_set(
    x_min, x_max, y_min, y_max, nx, ny, std::move(level_values));

  Kokkos::initialize();
  int exit_code = 0;
  try
    {
      topd2::models::ImplicitHeatNestedOptions2D options;
      if (argc > 2)
        {
          if (std::string(argv[2]) != "--cuda")
            throw std::invalid_argument("expected --cuda after output directory");
          options.cuda_design_backend = true;
        }
      options.density.source = 4.0;
      options.density.minimum_density = 0.05;
      options.density.minimum_conductivity_ratio = 0.02;
      options.density.simp_exponent = 3.0;
      options.density.ghost_penalty = 0.5;
      options.density.nitsche_penalty = 10.0;
      options.density_filter_radius = 0.16;
      options.maximum_volume_fraction = 0.40;
      options.move_limit = 0.15;
      options.design_change_tolerance = 1e-3;
      options.stable_updates = 5;
      options.maximum_iterations = 80;

      const auto descriptor = topd2::geometry::make_cut_cell_domain_2d(
        level_set, 12);
      const std::vector<double> uniform_seed(
        descriptor.active_background_cell_indices.size(),
        options.maximum_volume_fraction);
      const auto geometry = topd2::models::solve_implicit_heat_density_2d(
        level_set, uniform_seed, options.density);
      const double dx = (x_max - x_min) / (nx - 1);
      const double dy = (y_max - y_min) / (ny - 1);
      std::vector<Filter::Point> centers;
      centers.reserve(geometry.active_cells);
      std::size_t interior_cell = geometry.active_cells;
      std::size_t cut_cell = geometry.active_cells;
      double smallest_cut_fraction = 1.0;
      for (std::size_t active = 0; active < geometry.active_cells; ++active)
        {
          const std::size_t background =
            geometry.active_background_cell_indices[active];
          const std::size_t i = background % (nx - 1);
          const std::size_t j = background / (nx - 1);
          centers.push_back(Filter::Point{{
            x_min + (static_cast<double>(i) + 0.5) * dx,
            y_min + (static_cast<double>(j) + 0.5) * dy}});
          const double fraction =
            geometry.cell_inside_areas[active] / (dx * dy);
          if (fraction >= 1.0 - 1e-10 && interior_cell == geometry.active_cells)
            interior_cell = active;
          if (fraction > 1e-10 && fraction < smallest_cut_fraction)
            {
              smallest_cut_fraction = fraction;
              cut_cell = active;
            }
        }
      if (interior_cell == geometry.active_cells ||
          cut_cell == geometry.active_cells)
        throw std::runtime_error("could not select interior and cut cells");
      Filter filter(centers, geometry.cell_inside_areas,
                    options.density_filter_radius);
      const auto analyze = [&](const std::vector<double> &design) {
        using View = Kokkos::View<double *, typename ExecutionSpace::memory_space>;
        View input("nested_nand_fd_design", design.size());
        View physical("nested_nand_fd_physical", design.size());
        for (std::size_t i = 0; i < design.size(); ++i)
          input(i) = design[i];
        filter.apply(input, physical);
        std::vector<double> physical_density(design.size());
        for (std::size_t i = 0; i < design.size(); ++i)
          physical_density[i] = physical(i);
        auto state = topd2::models::solve_implicit_heat_density_2d(
          level_set, physical_density, options.density);
        View physical_objective_gradient("nested_nand_fd_objective_gradient",
                                         design.size());
        View physical_volume_gradient("nested_nand_fd_volume_gradient",
                                      design.size());
        View objective_gradient("nested_nand_fd_mapped_objective_gradient",
                                design.size());
        View volume_gradient("nested_nand_fd_mapped_volume_gradient",
                             design.size());
        for (std::size_t i = 0; i < design.size(); ++i)
          {
            physical_objective_gradient(i) =
              state.compliance_density_gradient[i];
            physical_volume_gradient(i) = state.cell_volume_gradient[i];
          }
        filter.apply_transpose(physical_objective_gradient,
                               objective_gradient);
        filter.apply_transpose(physical_volume_gradient, volume_gradient);
        FilteredAnalysis result{std::move(state),
                                std::vector<double>(design.size()),
                                std::vector<double>(design.size())};
        for (std::size_t i = 0; i < design.size(); ++i)
          {
            result.objective_gradient[i] = objective_gradient(i);
            result.volume_gradient[i] = volume_gradient(i);
          }
        return result;
      };
      std::vector<double> check_design(geometry.active_cells);
      for (std::size_t i = 0; i < check_design.size(); ++i)
        check_design[i] = 0.40 + 0.03 * std::sin(0.37 * i);
      const auto check = analyze(check_design);
      constexpr double epsilon = 1e-5;
      for (const std::size_t cell : {interior_cell, cut_cell})
        {
          auto plus_design = check_design;
          auto minus_design = check_design;
          plus_design[cell] += epsilon;
          minus_design[cell] -= epsilon;
          const auto plus = analyze(plus_design);
          const auto minus = analyze(minus_design);
          const double compliance_fd =
            (plus.state.thermal_compliance - minus.state.thermal_compliance) /
            (2.0 * epsilon);
          const double volume_fd =
            (plus.state.design_volume_fraction -
             minus.state.design_volume_fraction) / (2.0 * epsilon);
          std::cout << std::setprecision(12)
                    << "gradient_check="
                    << (cell == interior_cell ? "interior" : "boundary_cut")
                    << " active_cell=" << cell
                    << " cut_fraction="
                    << geometry.cell_inside_areas[cell] / (dx * dy)
                    << " objective_fd=" << compliance_fd
                    << " objective_adjoint=" << check.objective_gradient[cell]
                    << " objective_relative_error="
                    << relative_error(compliance_fd,
                                      check.objective_gradient[cell])
                    << " volume_fd=" << volume_fd
                    << " volume_chain=" << check.volume_gradient[cell]
                    << " volume_relative_error="
                    << relative_error(volume_fd, check.volume_gradient[cell])
                    << '\n';
        }

      const auto result = topd2::models::optimize_implicit_heat_nested_2d(
        level_set, options);

      std::cout << std::setprecision(12)
                << "nested cut-heat NAND active_cells="
                << result.final_analysis.active_cells
                << " dofs=" << result.final_analysis.degrees_of_freedom
                << " updates=" << result.history.size()
                << " stop_reason=" << result.stop_reason
                << " initial_compliance="
                << result.initial_analysis.thermal_compliance
                << " final_compliance="
                << result.final_analysis.thermal_compliance
                << " final_volume="
                << result.final_analysis.design_volume_fraction
                << " final_residual="
                << result.final_analysis.relative_algebraic_residual
                << " final_heat_balance="
                << result.final_analysis.relative_heat_balance
                << '\n';
      for (const auto &item : result.history)
        std::cout << "iteration=" << item.iteration
                  << " compliance=" << item.compliance
                  << " volume=" << item.volume_fraction
                  << " max_design_change=" << item.maximum_design_change
                  << " cg_iterations=" << item.cg_iterations
                  << " residual=" << item.relative_residual
                  << " heat_balance=" << item.relative_heat_balance
                  << '\n';
      std::vector<dealii::Point<2>> sample_points;
      constexpr double pi = 3.14159265358979323846;
      for (unsigned int radial = 1; radial <= 8; ++radial)
        for (unsigned int angular = 0; angular < 16; ++angular)
          {
            const double r = 0.1 * radial;
            const double theta = 2.0 * pi * angular / 16.0;
            sample_points.emplace_back(cx + a * r * std::cos(theta),
                                       cy + b * r * std::sin(theta));
          }
      const auto cut_samples =
        topd2::models::sample_implicit_heat_density_state_2d(
          level_set, result.final_analysis, sample_points);
      std::vector<double> previous_conformal_state;
      for (const auto &[radial_cells, angular_cells] :
           {std::pair<unsigned int, unsigned int>{16, 128}, {32, 256},
            {64, 512}, {128, 1024}})
        {
          const auto conformal =
            topd2::models::solve_conformal_ellipse_heat_2d(
              radial_cells, angular_cells, sample_points, level_set,
              result.final_physical_density,
              options.density.minimum_conductivity_ratio,
              options.density.simp_exponent,
              options.density.minimum_density);
          double state_difference2 = 0.0;
          double state_difference_max = 0.0;
          double refinement_difference2 = 0.0;
          double refinement_difference_max = 0.0;
          for (std::size_t i = 0; i < cut_samples.size(); ++i)
            {
              const double difference =
                cut_samples[i] - conformal.sampled_state[i];
              state_difference2 += difference * difference;
              state_difference_max =
                std::max(state_difference_max, std::abs(difference));
              if (!previous_conformal_state.empty())
                {
                  const double refinement_difference =
                    conformal.sampled_state[i] - previous_conformal_state[i];
                  refinement_difference2 +=
                    refinement_difference * refinement_difference;
                  refinement_difference_max = std::max(
                    refinement_difference_max,
                    std::abs(refinement_difference));
                }
            }
          std::cout << "conformal_reanalysis=" << conformal.radial_cells << 'x'
                    << conformal.angular_cells
                    << " dofs=" << conformal.degrees_of_freedom
                    << " area=" << conformal.area
                    << " perimeter=" << conformal.perimeter
                    << " compliance=" << conformal.compliance
                    << " projected_volume=" << conformal.density_volume_fraction
                    << " residual=" << conformal.relative_algebraic_residual
                    << " heat_balance=" << conformal.relative_heat_balance
                    << " state_vs_cut_sample_rms="
                    << std::sqrt(state_difference2 / cut_samples.size())
                    << " state_vs_cut_sample_max=" << state_difference_max;
          if (!previous_conformal_state.empty())
            std::cout << " state_vs_previous_conformal_rms="
                      << std::sqrt(refinement_difference2 /
                                   cut_samples.size())
                      << " state_vs_previous_conformal_max="
                      << refinement_difference_max;
          std::cout << " compliance_relative_difference="
                    << relative_error(conformal.compliance,
                                      result.final_analysis.thermal_compliance)
                    << '\n';
          previous_conformal_state = conformal.sampled_state;
        }
      if (argc > 1)
        {
          const std::filesystem::path output_directory(argv[1]);
          std::filesystem::create_directories(output_directory);
          std::ofstream history(output_directory / "optimization-history.csv");
          history << std::setprecision(17);
          history << "iteration,compliance,volume_fraction,max_design_change,"
                     "cg_iterations,relative_residual,relative_heat_balance\n";
          for (const auto &item : result.history)
            history << item.iteration << ',' << item.compliance << ','
                    << item.volume_fraction << ','
                    << item.maximum_design_change << ',' << item.cg_iterations
                    << ',' << item.relative_residual << ','
                    << item.relative_heat_balance << '\n';
          std::ofstream density(output_directory / "final-active-density.csv");
          density << std::setprecision(17);
          density << "active_index,background_cell,inside_area,design_density,"
                     "physical_density\n";
          for (std::size_t i = 0; i < result.final_design_density.size(); ++i)
            density << i << ','
                    << result.final_analysis.active_background_cell_indices[i]
                    << ',' << result.final_analysis.cell_inside_areas[i] << ','
                    << result.final_design_density[i] << ','
                    << result.final_physical_density[i] << '\n';
          std::ofstream levelset(output_directory / "level-set.csv");
          levelset << std::setprecision(17);
          for (unsigned int j = 0; j < ny; ++j)
            {
              for (unsigned int i = 0; i < nx; ++i)
                {
                  if (i != 0)
                    levelset << ',';
                  const double x =
                    x_min + (x_max - x_min) * i / (nx - 1);
                  const double y =
                    y_min + (y_max - y_min) * j / (ny - 1);
                  levelset << std::hypot((x - cx) / a, (y - cy) / b) - 1.0;
                }
              levelset << '\n';
            }
        }
      if (result.final_analysis.design_volume_fraction >
            options.maximum_volume_fraction + 1e-8 ||
          result.final_analysis.relative_algebraic_residual > 1e-9 ||
          result.final_analysis.relative_heat_balance > 1e-9)
        exit_code = 2;
    }
  catch (const std::exception &error)
    {
      std::cerr << "implicit_heat_nested_nand: " << error.what() << '\n';
      exit_code = 1;
    }
  Kokkos::finalize();
  return exit_code;
}
