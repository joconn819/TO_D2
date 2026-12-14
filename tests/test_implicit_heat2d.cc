#include "../Models/ImplicitHeat2D.hpp"

#include <cmath>
#include <iostream>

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
            << fine.relative_heat_balance << '\n';
  return 0;
}
