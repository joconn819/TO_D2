#pragma once

#include "CutCellVariation2D.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

namespace topd2::geometry
{
  /** Derivative of the Q1 scalar stiffness on a straight cut polygon.
   * The background basis and coefficient are fixed in physical coordinates.
   * This covers the volume term only.
   */
  inline std::array<std::array<double,4>,4> cut_polygon_q1_stiffness_direction_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &direction, const double coefficient = 1.)
  {
    if (!std::isfinite(coefficient))
      throw std::invalid_argument("nonfinite Q1 coefficient");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x0 = field.x_min()+i*dx, y0 = field.y_min()+j*dy;
    const auto gradients = [&](const Point2D p) {
      const double x = (p.x-x0)/dx, y = (p.y-y0)/dy;
      return std::array<Point2D,4>{{{-(1.-y)/dx, -(1.-x)/dy},
        {(1.-y)/dx, -x/dy}, {y/dx, x/dy}, {-y/dx, (1.-x)/dy}}};
    };
    std::array<std::array<double,4>,4> result{};
    for (std::size_t a = 0; a < 4; ++a)
      for (std::size_t b = a; b < 4; ++b)
        {
          const double value = cut_polygon_integral_direction_2d(field, i, j, direction,
            [&](const Point2D p) {
              const auto g = gradients(p);
              return coefficient*(g[a].x*g[b].x+g[a].y*g[b].y);
            });
          result[a][b] = result[b][a] = value;
        }
    return result;
  }

  /** Volume stiffness direction for interleaved Q1 plane-stress displacement. */
  inline std::array<std::array<double,8>,8> cut_polygon_q1_elasticity_direction_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &direction, const double young, const double poisson)
  {
    if (!(young > 0.) || !std::isfinite(young) || !(poisson > -1. && poisson < .5))
      throw std::invalid_argument("invalid plane-stress material");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x0 = field.x_min()+i*dx, y0 = field.y_min()+j*dy;
    const double factor = young/(1.-poisson*poisson);
    const auto strains = [&](const Point2D p) {
      const double x = (p.x-x0)/dx, y = (p.y-y0)/dy;
      const std::array<Point2D,4> g{{{-(1.-y)/dx, -(1.-x)/dy},
        {(1.-y)/dx, -x/dy}, {y/dx, x/dy}, {-y/dx, (1.-x)/dy}}};
      std::array<std::array<double,3>,8> b{};
      for (std::size_t n = 0; n < 4; ++n)
        {
          b[2*n] = {g[n].x, 0., g[n].y};
          b[2*n+1] = {0., g[n].y, g[n].x};
        }
      return b;
    };
    std::array<std::array<double,8>,8> result{};
    for (std::size_t a = 0; a < 8; ++a)
      for (std::size_t b = a; b < 8; ++b)
        {
          const double value = cut_polygon_integral_direction_2d(field, i, j, direction,
            [&](const Point2D p) {
              const auto e = strains(p);
              return factor*(e[a][0]*e[b][0]+e[a][1]*e[b][1]+
                poisson*(e[a][0]*e[b][1]+e[a][1]*e[b][0])+
                .5*(1.-poisson)*e[a][2]*e[b][2]);
            });
          result[a][b] = result[b][a] = value;
        }
    return result;
  }
}
