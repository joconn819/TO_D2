#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"

#include <cstddef>
#include <vector>

namespace topd2::models
{
  inline constexpr unsigned int implicit_heat_box_x_min_tag_2d = 10;
  inline constexpr unsigned int implicit_heat_box_x_max_tag_2d = 11;
  inline constexpr unsigned int implicit_heat_box_y_min_tag_2d = 12;
  inline constexpr unsigned int implicit_heat_box_y_max_tag_2d = 13;

  struct ImplicitHeatCircleOptions2D
  {
    unsigned int subdivisions = 24;
    double background_half_width = 1.2;
    geometry::Point2D center{0.03, -0.02};
    double radius = 0.71;
    double nitsche_penalty = 10.0;
    double ghost_penalty = 0.5;
  };

  struct ImplicitHeatCircleResult2D
  {
    unsigned int background_cells = 0;
    unsigned int active_cells = 0;
    unsigned int intersected_cells = 0;
    unsigned int degrees_of_freedom = 0;
    unsigned int cg_iterations = 0;
    unsigned int empty_intersected_cell_count = 0;
    unsigned int implicit_boundary_tag = 0;
    std::size_t interface_components = 0;
    std::size_t closed_interface_components = 0;
    std::size_t nonmanifold_interface_vertices = 0;
    double inside_area = 0.0;
    double minimum_intersected_volume_fraction = 1.0;
    double generated_heat = 0.0;
    double nitsche_boundary_heat_rate = 0.0;
    double relative_heat_balance = 0.0;
    double relative_algebraic_residual = 0.0;
    double l2_error = 0.0;
    double exterior_dirichlet_measure = 0.0;
  };

  struct ImplicitHeatSampledOptions2D
  {
    double nitsche_penalty = 10.0;
    double ghost_penalty = 0.5;
    // Embedded interface metadata tag selecting the manufactured Dirichlet
    // condition. This is not a deal.II exterior-face boundary id.
    unsigned int dirichlet_boundary_tag = 1;
    double solution_offset = 0.0;
    // Selected exterior box-face tags receive Dirichlet Nitsche treatment.
    // Other clipped exterior portions carry the natural zero-flux condition.
    std::vector<unsigned int> dirichlet_box_boundary_tags;
  };

  /** Solve a manufactured Poisson/heat problem on a sampled implicit disk.
   *
   * This validation fixture uses Q1 background elements, immersed Nitsche
   * enforcement, and ghost-penalty stabilization. It is not case-file or
   * density-optimization support.
   */
  ImplicitHeatCircleResult2D solve_implicit_heat_circle_2d(
    const ImplicitHeatCircleOptions2D &options = {});

  /** Solve a manufactured Poisson problem on a caller-supplied sampled domain.
   *
   * The exact field is `1 + solution_offset - x^2 - y^2`, with source 4 and
   * matching inhomogeneous Nitsche data on the selected embedded-interface
   * tag and selected exterior box-face tags. Unselected clipped box portions
   * use natural zero-flux conditions.
   */
  ImplicitHeatCircleResult2D solve_implicit_heat_sampled_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatSampledOptions2D &options = {});
}
