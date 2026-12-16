#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"

#include <deal.II/base/point.h>

#include <cstddef>
#include <vector>

namespace topd2::models
{
  struct ConformalSampledHeatResult2D
  {
    unsigned int refinement_level = 0;
    std::size_t interface_segments = 0;
    std::size_t active_cells = 0;
    std::size_t degrees_of_freedom = 0;
    double polygon_area = 0.0;
    double mesh_area = 0.0;
    double perimeter = 0.0;
    double density_volume_fraction = 0.0;
    double compliance = 0.0;
    double generated_heat = 0.0;
    double boundary_heat_rate = 0.0;
    double relative_heat_balance = 0.0;
    double relative_algebraic_residual = 0.0;
    std::vector<double> sampled_state;
  };

  /** Solve heat on a closed straight-segment contour star shaped about its
   * vertex mean. The boundary polygon is held fixed under global refinement.
   * With cellwise_mesh enabled, the mesh follows each cut cell and supports
   * closed holes and disconnected regions. The domain must be inside the box.
   * Density values use the active-cell order from make_cut_cell_domain_2d;
   * points outside active background cells receive minimum_density.
   */
  ConformalSampledHeatResult2D solve_conformal_sampled_heat_2d(
    const geometry::SampledLevelSet2D &level_set,
    const std::vector<double> &active_density,
    double minimum_density,
    double minimum_conductivity_ratio,
    double simp_exponent,
    unsigned int refinement_level,
    const std::vector<dealii::Point<2>> &sample_points = {},
    double source = 4.0,
    bool cellwise_mesh = false);
}
