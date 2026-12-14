#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"

#include <deal.II/base/point.h>
#include <vector>

namespace topd2::models
{
  struct ConformalEllipseHeatResult2D
  {
    unsigned int radial_cells = 0;
    unsigned int angular_cells = 0;
    unsigned int degrees_of_freedom = 0;
    double area = 0.0;
    double density_volume_fraction = 0.0;
    double perimeter = 0.0;
    double compliance = 0.0;
    double generated_heat = 0.0;
    double boundary_heat_rate = 0.0;
    double relative_heat_balance = 0.0;
    double relative_algebraic_residual = 0.0;
    std::vector<double> sampled_state;
  };

  ConformalEllipseHeatResult2D solve_conformal_ellipse_heat_2d(
    unsigned int radial_cells,
    unsigned int angular_cells,
    const std::vector<dealii::Point<2>> &sample_points = {});

  /** Reanalyze a cut-grid cellwise density on an independent conformal mesh.
   *
   * Each conformal quadrature point receives the density of its nearest active
   * background-cell center. The domain boundary remains the same analytic
   * ellipse, with homogeneous Dirichlet data on its full perimeter.
   */
  ConformalEllipseHeatResult2D solve_conformal_ellipse_heat_2d(
    unsigned int radial_cells,
    unsigned int angular_cells,
    const std::vector<dealii::Point<2>> &sample_points,
    const geometry::SampledLevelSet2D &density_grid,
    const std::vector<double> &active_density,
    double minimum_conductivity_ratio,
    double simp_exponent);
}
