#include "../Models/ImplicitHeat2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

int main()
{
  using topd2::models::ImplicitHeatCircleOptions2D;
  using topd2::models::solve_implicit_heat_circle_2d;

  ImplicitHeatCircleOptions2D coarse_options;
  coarse_options.subdivisions = 16;
  const auto coarse = solve_implicit_heat_circle_2d(coarse_options);

  auto intermediate_options = coarse_options;
  intermediate_options.center = {0.0, 0.0};
  const auto intermediate =
    solve_implicit_heat_circle_2d(intermediate_options);

  auto severe_cut_options = coarse_options;
  severe_cut_options.center = {0.037, 0.037};
  severe_cut_options.radius = 0.72;
  const auto severe_cut = solve_implicit_heat_circle_2d(severe_cut_options);

  auto fine_options = coarse_options;
  fine_options.subdivisions = 32;
  const auto fine = solve_implicit_heat_circle_2d(fine_options);

  constexpr std::size_t ellipse_nx = 33;
  constexpr std::size_t ellipse_ny = 29;
  constexpr double x_min = -1.2;
  constexpr double x_max = 1.3;
  constexpr double y_min = -1.1;
  constexpr double y_max = 1.1;
  constexpr double ellipse_center_x = 0.12;
  constexpr double ellipse_center_y = -0.08;
  constexpr double ellipse_a = 0.72;
  constexpr double ellipse_b = 0.43;
  std::vector<double> ellipse_samples;
  ellipse_samples.reserve(ellipse_nx * ellipse_ny);
  for (std::size_t j = 0; j < ellipse_ny; ++j)
    for (std::size_t i = 0; i < ellipse_nx; ++i)
      {
        const double x = x_min + (x_max - x_min) * i / (ellipse_nx - 1);
        const double y = y_min + (y_max - y_min) * j / (ellipse_ny - 1);
        const double dx = (x - ellipse_center_x) / ellipse_a;
        const double dy = (y - ellipse_center_y) / ellipse_b;
        ellipse_samples.push_back(std::hypot(dx, dy) - 1.0);
      }
  const topd2::geometry::SampledLevelSet2D ellipse_level_set(
    x_min, x_max, y_min, y_max, ellipse_nx, ellipse_ny,
    std::move(ellipse_samples));
  topd2::models::ImplicitHeatSampledOptions2D sampled_options;
  sampled_options.solution_offset = 0.2;
  const auto ellipse =
    topd2::models::solve_implicit_heat_sampled_2d(ellipse_level_set,
                                                   sampled_options);

  constexpr std::size_t clipped_n = 33;
  constexpr double clipped_box_half_width = 1.2;
  std::vector<double> clipped_circle_samples;
  clipped_circle_samples.reserve(clipped_n * clipped_n);
  for (std::size_t j = 0; j < clipped_n; ++j)
    for (std::size_t i = 0; i < clipped_n; ++i)
      {
        const double x = -clipped_box_half_width +
          2.0 * clipped_box_half_width * i / (clipped_n - 1);
        const double y = -clipped_box_half_width +
          2.0 * clipped_box_half_width * j / (clipped_n - 1);
        clipped_circle_samples.push_back(std::hypot(x + 0.437, y) - 0.91);
      }
  const topd2::geometry::SampledLevelSet2D clipped_circle(
    -clipped_box_half_width, clipped_box_half_width,
    -clipped_box_half_width, clipped_box_half_width,
    clipped_n, clipped_n, std::move(clipped_circle_samples));
  auto clipped_options = sampled_options;
  clipped_options.dirichlet_box_boundary_tags = {
    topd2::models::implicit_heat_box_x_min_tag_2d};
  const auto clipped =
    topd2::models::solve_implicit_heat_sampled_2d(clipped_circle,
                                                   clipped_options);
  auto natural_clipped_options = sampled_options;
  const auto natural_clipped =
    topd2::models::solve_implicit_heat_sampled_2d(
      clipped_circle, natural_clipped_options);

  constexpr std::array<unsigned int, 4> sweep_subdivisions{{16, 24, 32, 48}};
  constexpr std::array<topd2::geometry::Point2D, 3> ellipse_centers{{
    {0.0, 0.0}, {0.025, 0.025}, {0.037, 0.037}}};
  std::size_t sampled_sweep_cases = 0;
  double smallest_sampled_cut_fraction = 1.0;
  unsigned int largest_sampled_cg_count = 0;
  for (const unsigned int subdivisions : sweep_subdivisions)
    for (const auto center : ellipse_centers)
      {
        const std::size_t nx = subdivisions + 1;
        const std::size_t ny = subdivisions + 1;
        std::vector<double> values;
        values.reserve(nx * ny);
        for (std::size_t j = 0; j < ny; ++j)
          for (std::size_t i = 0; i < nx; ++i)
            {
              const double x = -1.2 + 2.4 * i / subdivisions;
              const double y = -1.2 + 2.4 * j / subdivisions;
              const double dx = (x - center.x) / ellipse_a;
              const double dy = (y - center.y) / ellipse_b;
              values.push_back(std::hypot(dx, dy) - 1.0);
            }
        const topd2::geometry::SampledLevelSet2D sampled_ellipse(
          -1.2, 1.2, -1.2, 1.2, nx, ny, std::move(values));
        const auto sweep_result =
          topd2::models::solve_implicit_heat_sampled_2d(sampled_ellipse,
                                                         sampled_options);
        smallest_sampled_cut_fraction = std::min(
          smallest_sampled_cut_fraction,
          sweep_result.minimum_intersected_volume_fraction);
        largest_sampled_cg_count =
          std::max(largest_sampled_cg_count, sweep_result.cg_iterations);
        ++sampled_sweep_cases;
        std::cout << "sampled ellipse sweep: " << subdivisions << "x"
                  << subdivisions << " center=" << center.x << ","
                  << center.y << " DoFs=" << sweep_result.degrees_of_freedom
                  << " min_cut="
                  << sweep_result.minimum_intersected_volume_fraction
                  << " CG=" << sweep_result.cg_iterations
                  << " residual=" << sweep_result.relative_algebraic_residual
                  << " balance=" << sweep_result.relative_heat_balance << '\n';
        if (sweep_result.empty_intersected_cell_count != 0 ||
            !(sweep_result.minimum_intersected_volume_fraction > 0.0) ||
            sweep_result.relative_algebraic_residual > 1e-9 ||
            sweep_result.relative_heat_balance > 1e-8 ||
            sweep_result.cg_iterations > 50)
          {
            std::cerr << "sampled ellipse cut-fraction/mesh sweep failed at "
                      << subdivisions << " subdivisions and center ("
                      << center.x << ", " << center.y << ")\n";
            return 1;
          }
      }

  const double analytic_area =
    std::acos(-1.0) * coarse_options.radius * coarse_options.radius;
  if (coarse.active_cells == 0 || coarse.intersected_cells == 0 ||
      coarse.degrees_of_freedom == 0 ||
      coarse.implicit_boundary_tag != 1 ||
      coarse.interface_components != 1 ||
      coarse.closed_interface_components != 1 ||
      coarse.nonmanifold_interface_vertices != 0 ||
      coarse.empty_intersected_cell_count != 0 ||
      !(coarse.minimum_intersected_volume_fraction > 0.0 &&
        coarse.minimum_intersected_volume_fraction < 0.02) ||
      std::abs(coarse.inside_area - analytic_area) / analytic_area > 0.04)
    {
      std::cerr << "coarse implicit heat geometry or active-DoF setup failed\n";
      return 1;
    }

  if (coarse.relative_algebraic_residual > 1e-9 ||
      fine.relative_algebraic_residual > 1e-9 ||
      coarse.relative_heat_balance > 1e-8 ||
      fine.relative_heat_balance > 1e-8 ||
      intermediate.relative_heat_balance > 1e-8 ||
      severe_cut.relative_heat_balance > 1e-8 ||
      intermediate.relative_algebraic_residual > 1e-9 ||
      severe_cut.relative_algebraic_residual > 1e-9)
    {
      std::cerr << "implicit heat algebraic residual or balance failed\n";
      return 1;
    }

  if (ellipse.implicit_boundary_tag != sampled_options.dirichlet_boundary_tag ||
      ellipse.interface_components != 1 ||
      ellipse.closed_interface_components != 1 ||
      ellipse.nonmanifold_interface_vertices != 0 ||
      ellipse.empty_intersected_cell_count != 0 ||
      ellipse.relative_algebraic_residual > 1e-9 ||
      ellipse.relative_heat_balance > 1e-8 || ellipse.l2_error > 0.04)
    {
      std::cerr << "sampled ellipse heat solve or tagged Nitsche balance failed\n";
      return 1;
    }

  if (!(clipped.exterior_dirichlet_measure > 0.8 &&
        clipped.exterior_dirichlet_measure < 1.2) ||
      clipped.empty_intersected_cell_count != 0 ||
      clipped.relative_algebraic_residual > 1e-9 ||
      clipped.relative_heat_balance > 1e-8 ||
      natural_clipped.exterior_dirichlet_measure != 0.0 ||
      std::abs(natural_clipped.l2_error - clipped.l2_error) < 1e-4)
    {
      std::cerr << "clipped box-face Dirichlet assembly or heat balance failed\n";
      return 1;
    }

  bool rejected_unknown_tag = false;
  try
    {
      auto invalid_options = sampled_options;
      invalid_options.dirichlet_boundary_tag = 7;
      (void)topd2::models::solve_implicit_heat_sampled_2d(
        ellipse_level_set, invalid_options);
    }
  catch (const std::invalid_argument &)
    {
      rejected_unknown_tag = true;
    }
  if (!rejected_unknown_tag)
    {
      std::cerr << "sampled heat accepted an unknown embedded boundary tag\n";
      return 1;
    }
  bool rejected_unknown_box_tag = false;
  try
    {
      auto invalid_options = sampled_options;
      invalid_options.dirichlet_box_boundary_tags = {99};
      (void)topd2::models::solve_implicit_heat_sampled_2d(
        ellipse_level_set, invalid_options);
    }
  catch (const std::invalid_argument &)
    {
      rejected_unknown_box_tag = true;
    }
  if (!rejected_unknown_box_tag)
    {
      std::cerr << "sampled heat accepted an unknown exterior boundary tag\n";
      return 1;
    }

  if (!(fine.l2_error < coarse.l2_error) ||
      fine.degrees_of_freedom <= coarse.degrees_of_freedom ||
      fine.active_cells <= coarse.active_cells ||
      fine.empty_intersected_cell_count != 0 ||
      !(fine.minimum_intersected_volume_fraction > 0.0 &&
        fine.minimum_intersected_volume_fraction < 0.02) ||
      std::abs(fine.inside_area - analytic_area) >=
        std::abs(coarse.inside_area - analytic_area) ||
      fine.interface_components != 1 ||
      fine.closed_interface_components != 1 ||
      fine.nonmanifold_interface_vertices != 0)
    {
      std::cerr << "refined implicit heat mesh did not improve its diagnostics\n";
      return 1;
    }

  if (!(intermediate.minimum_intersected_volume_fraction >
        severe_cut.minimum_intersected_volume_fraction) ||
      !(severe_cut.minimum_intersected_volume_fraction >
        coarse.minimum_intersected_volume_fraction) ||
      intermediate.empty_intersected_cell_count != 0 ||
      severe_cut.empty_intersected_cell_count != 0)
    {
      std::cerr << "fixed-grid cut-position sweep did not produce the expected "
                   "range of nonempty cut fractions\n";
      return 1;
    }

  std::cout << "implicit heat circle passed: coarse/fine DoFs "
            << coarse.degrees_of_freedom << "/" << fine.degrees_of_freedom
            << ", fixed-grid min cut fractions "
            << intermediate.minimum_intersected_volume_fraction << "/"
            << severe_cut.minimum_intersected_volume_fraction << "/"
            << coarse.minimum_intersected_volume_fraction
            << ", CG iterations " << intermediate.cg_iterations << "/"
            << severe_cut.cg_iterations << "/" << coarse.cg_iterations
            << ", L2 errors " << coarse.l2_error << "/" << fine.l2_error
            << ", heat balance " << coarse.relative_heat_balance << "/"
            << fine.relative_heat_balance << ", sampled ellipse DoFs "
            << ellipse.degrees_of_freedom << ", L2 " << ellipse.l2_error
            << ", balance " << ellipse.relative_heat_balance
            << ", clipped boundary measure "
            << clipped.exterior_dirichlet_measure << ", clipped balance "
            << clipped.relative_heat_balance << ", clipped L2 "
            << clipped.l2_error << ", natural L2 "
            << natural_clipped.l2_error
            << ", sampled sweep cases/min cut/max CG "
            << sampled_sweep_cases << "/" << smallest_sampled_cut_fraction
            << "/" << largest_sampled_cg_count << '\n';
  return 0;
}
