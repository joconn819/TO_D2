#pragma once

#include "CutCellDomain2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace topd2::geometry
{
  struct PolygonAreaVariation2D
  {
    double area = 0.0;
    double directional_derivative = 0.0;
  };

  /** Differentiate the oriented straight-segment polygon area.
   *
   * The direction is a perturbation of nodal phi, not a normal speed.
   * The derivative applies while edge crossings and topology remain fixed.
   * Closed interfaces strictly inside the box and nonzero nodes are required.
   * This functional differs from midpoint sampled bilinear area.
   */
  inline PolygonAreaVariation2D polygon_area_variation_2d(
    const SampledLevelSet2D &field, const std::vector<double> &direction)
  {
    if (direction.size() != field.nx()*field.ny())
      throw std::invalid_argument("invalid polygon area direction size");
    for (const double value : direction)
      if (!std::isfinite(value))
        throw std::invalid_argument("nonfinite polygon area direction");
    for (std::size_t j = 0; j < field.ny(); ++j)
      for (std::size_t i = 0; i < field.nx(); ++i)
        {
          const double value = field.sample(i,j);
          if (value == 0.0 ||
              ((i == 0 || j == 0 || i+1 == field.nx() || j+1 == field.ny()) &&
               value < 0.0))
            throw std::invalid_argument("polygon area needs nonzero nodes and exterior box boundary");
        }
    const auto domain = make_cut_cell_domain_2d(field, 1);
    if (domain.interface_segments.empty() ||
        domain.closed_interface_component_count != domain.interface_component_count ||
        domain.nonmanifold_interface_vertex_count != 0)
      throw std::invalid_argument("polygon area needs closed manifold interfaces");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double tolerance = 1e-9 * std::min(dx,dy);
    auto cross = [](const Point2D a, const Point2D b) { return a.x*b.y-a.y*b.x; };
    PolygonAreaVariation2D result;
    for (const auto &segment : domain.interface_segments)
      {
        const std::size_t i = segment.background_cell_index % field.cells_x();
        const std::size_t j = segment.background_cell_index / field.cells_x();
        const std::array<std::size_t,4> ids{{j*field.nx()+i, j*field.nx()+i+1,
          (j+1)*field.nx()+i+1, (j+1)*field.nx()+i}};
        const double x = field.x_min()+i*dx, y = field.y_min()+j*dy;
        const std::array<Point2D,4> corners{{{x,y},{x+dx,y},{x+dx,y+dy},{x,y+dy}}};
        auto endpoint_velocity = [&](const Point2D point) {
          for (unsigned int k = 0; k < 4; ++k)
            {
              const unsigned int l = (k+1)%4;
              const double a = field.sample(ids[k]%field.nx(), ids[k]/field.nx());
              const double b = field.sample(ids[l]%field.nx(), ids[l]/field.nx());
              if ((a < 0.0) == (b < 0.0))
                continue;
              const double t = a/(a-b);
              const Point2D delta{corners[l].x-corners[k].x, corners[l].y-corners[k].y};
              const Point2D crossing{corners[k].x+t*delta.x, corners[k].y+t*delta.y};
              if (std::hypot(point.x-crossing.x, point.y-crossing.y) <= tolerance)
                {
                  const double dt = (a*direction[ids[l]]-b*direction[ids[k]])/((a-b)*(a-b));
                  return Point2D{dt*delta.x, dt*delta.y};
                }
            }
          throw std::runtime_error("cannot match polygon endpoint to edge");
        };
        const auto a = segment.geometry.start, b = segment.geometry.end;
        const auto da = endpoint_velocity(a), db = endpoint_velocity(b);
        result.area += 0.5*cross(a,b);
        result.directional_derivative += 0.5*(cross(da,b)+cross(a,db));
      }
    return result;
  }
}
