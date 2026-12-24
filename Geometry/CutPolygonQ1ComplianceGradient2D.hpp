#pragma once

#include "CutPolygonQ1Variation2D.hpp"

namespace topd2::geometry
{
  // Local derivatives for homogeneous symmetric Nitsche conditions and a
  // constant physical volume load. A fixed full-face ghost term contributes
  // zero when its coefficient and selected faces remain unchanged.
  inline double cut_polygon_q1_load_direction_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &direction, const std::array<double,4> &nodal_work)
  {
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x0 = field.x_min()+i*dx, y0 = field.y_min()+j*dy;
    return cut_polygon_integral_direction_2d(field, i, j, direction, [&](Point2D p) {
      const double x = (p.x-x0)/dx, y = (p.y-y0)/dy;
      return (1.-x)*(1.-y)*nodal_work[0] + x*(1.-y)*nodal_work[1] +
             x*y*nodal_work[2] + (1.-x)*y*nodal_work[3];
    });
  }

  inline std::array<double,4> cut_polygon_q1_heat_compliance_gradient_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &state, const double source,
    const double conductivity, const double penalty)
  {
    if (!std::isfinite(source)) throw std::invalid_argument("nonfinite heat source");
    std::array<double,4> gradient{};
    for (std::size_t node = 0; node < 4; ++node)
      {
        std::array<double,4> direction{};
        direction[node] = 1.;
        const auto volume = cut_polygon_q1_stiffness_direction_2d(field,i,j,direction,conductivity);
        const auto boundary = cut_polygon_q1_nitsche_direction_2d(field,i,j,direction,conductivity,penalty);
        gradient[node] = 2.*source*cut_polygon_q1_load_direction_2d(field,i,j,direction,state);
        for (std::size_t a = 0; a < 4; ++a)
          for (std::size_t b = 0; b < 4; ++b)
            gradient[node] -= state[a]*(volume[a][b]+boundary[a][b])*state[b];
      }
    return gradient;
  }

  inline std::array<double,4> cut_polygon_q1_elastic_compliance_gradient_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,8> &state, const std::array<double,2> &body_force,
    const double young, const double poisson, const double penalty)
  {
    if (!std::isfinite(body_force[0]) || !std::isfinite(body_force[1]))
      throw std::invalid_argument("nonfinite elastic body force");
    std::array<double,4> gradient{}, nodal_work{};
    for (std::size_t a = 0; a < 4; ++a)
      nodal_work[a] = state[2*a]*body_force[0] + state[2*a+1]*body_force[1];
    for (std::size_t node = 0; node < 4; ++node)
      {
        std::array<double,4> direction{};
        direction[node] = 1.;
        const auto volume = cut_polygon_q1_elasticity_direction_2d(field,i,j,direction,young,poisson);
        const auto boundary = cut_polygon_q1_elastic_nitsche_direction_2d(
          field,i,j,direction,young,poisson,penalty);
        gradient[node] = 2.*cut_polygon_q1_load_direction_2d(field,i,j,direction,nodal_work);
        for (std::size_t a = 0; a < 8; ++a)
          for (std::size_t b = 0; b < 8; ++b)
            gradient[node] -= state[a]*(volume[a][b]+boundary[a][b])*state[b];
      }
    return gradient;
  }
}
