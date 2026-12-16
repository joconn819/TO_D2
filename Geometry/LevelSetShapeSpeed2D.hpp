#pragma once

#include "LevelSetEvolution2D.hpp"

#include <array>

namespace topd2::geometry
{
  // Convert the nodal shape functional into a local speed using lumped
  // boundary basis integrals. Nodes away from the interface start at zero.
  inline std::vector<double> nodal_shape_descent_speed_2d(const SampledLevelSet2D &field,
                                    const std::vector<double> &weights)
  {
    if (weights.size() != field.nx() * field.ny())
      throw std::runtime_error("missing nodal shape weights");
    for (const double weight : weights)
      if (!std::isfinite(weight))
        throw std::invalid_argument("shape weights must be finite");
    std::vector<double> lump(weights.size(), 0.0), speed(weights.size(), 0.0);
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const auto domain = make_cut_cell_domain_2d(field, 8);
    for (const auto &segment : domain.interface_segments)
      {
        const auto i = segment.background_cell_index % field.cells_x();
        const auto j = segment.background_cell_index / field.cells_x();
        const std::array<std::size_t, 4> nodes{{j*field.nx()+i,
          j*field.nx()+i+1, (j+1)*field.nx()+i+1, (j+1)*field.nx()+i}};
        for (const auto &q : segment.geometry.quadrature)
          {
            const double x = std::clamp((q.point.x-field.x_min()-i*dx)/dx, 0.0, 1.0);
            const double y = std::clamp((q.point.y-field.y_min()-j*dy)/dy, 0.0, 1.0);
            const std::array<double, 4> basis{{(1-x)*(1-y), x*(1-y), x*y, (1-x)*y}};
            for (unsigned int k = 0; k < 4; ++k)
              lump[nodes[k]] += basis[k] * q.weight;
          }
      }
    double maximum = 0.0;
    for (std::size_t k = 0; k < speed.size(); ++k)
      if (lump[k] > 1e-14)
        {
          speed[k] = -weights[k] / lump[k];
          maximum = std::max(maximum, std::abs(speed[k]));
        }
    if (!(maximum > 0.0))
      throw std::runtime_error("zero shape speed");
    for (auto &value : speed)
      value /= maximum;
    return speed;
  }
}
