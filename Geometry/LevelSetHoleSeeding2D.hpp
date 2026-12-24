#pragma once

#include "SampledLevelSet2D.hpp"

namespace topd2::geometry
{
  // Subtract a resolved disk from the negative domain. Require all cells
  // intersecting the disk to be strictly inside the original domain.
  inline SampledLevelSet2D seed_circular_hole_2d(
    const SampledLevelSet2D &field, const Point2D center, const double radius)
  {
    if (!std::isfinite(center.x) || !std::isfinite(center.y) ||
        !std::isfinite(radius) || !(radius > 0.) ||
        center.x-radius <= field.x_min() || center.x+radius >= field.x_max() ||
        center.y-radius <= field.y_min() || center.y+radius >= field.y_max())
      throw std::invalid_argument("hole must lie strictly inside grid bounds");

    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    for (std::size_t j=0; j<field.cells_y(); ++j)
      for (std::size_t i=0; i<field.cells_x(); ++i)
        {
          const double x = field.x_min()+i*dx, y = field.y_min()+j*dy;
          const double near_x = std::clamp(center.x,x,x+dx);
          const double near_y = std::clamp(center.y,y,y+dy);
          if (std::hypot(near_x-center.x,near_y-center.y) <= radius &&
              field.classify_cell(i,j) != CellLocation2D::inside)
            throw std::invalid_argument("hole intersects or approaches an existing boundary");
        }

    std::vector<double> values;
    values.reserve(field.nx()*field.ny());
    bool resolved = false;
    for (std::size_t j=0; j<field.ny(); ++j)
      for (std::size_t i=0; i<field.nx(); ++i)
        {
          const double disk = radius-std::hypot(field.x_min()+i*dx-center.x,
                                                field.y_min()+j*dy-center.y);
          const double value = std::max(field.sample(i,j),disk);
          if (value == 0.) throw std::invalid_argument("hole touches a grid node");
          resolved |= value > 0. && field.sample(i,j) < 0.;
          values.push_back(value);
        }
    if (!resolved) throw std::invalid_argument("hole is unresolved on this grid");

    // Preserve the interpolated values on every existing interface cell.
    for (std::size_t j=0; j<field.cells_y(); ++j)
      for (std::size_t i=0; i<field.cells_x(); ++i)
        if (field.classify_cell(i,j) == CellLocation2D::cut)
          for (std::size_t dj=0; dj<2; ++dj)
            for (std::size_t di=0; di<2; ++di)
              if (values[(j+dj)*field.nx()+i+di] != field.sample(i+di,j+dj))
                throw std::invalid_argument("hole changes an existing interface cell");
    return SampledLevelSet2D(field.x_min(),field.x_max(),field.y_min(),field.y_max(),
                             field.nx(),field.ny(),std::move(values));
  }
}
