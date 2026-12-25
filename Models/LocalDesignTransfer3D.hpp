#pragma once

#include "LocalDesignTransfer.hpp"

namespace topd2
{
  struct LocalDesignGrid3D
  {
    unsigned int nx = 4, ny = 4, nz = 4;
    double width = 1, height = 1, depth = 1, filter_radius = .38;
    // Increasing x first, followed by y and z. Roles are -1 void, 0 design, 1 solid.
    std::vector<int> roles;
    std::vector<unsigned int> fixed_parents;
  };

  inline LocalDesignTransfer make_local_design_transfer(
    const LocalDesignGrid3D &grid, const std::vector<double> &design)
  {
    if (!grid.nx || !grid.ny || !grid.nz ||
        static_cast<double>(grid.nx) * grid.ny * grid.nz > 216 ||
        !std::isfinite(grid.width) || grid.width <= 0 ||
        !std::isfinite(grid.height) || grid.height <= 0 ||
        !std::isfinite(grid.depth) || grid.depth <= 0 ||
        !std::isfinite(grid.filter_radius) || grid.filter_radius <= 0)
      throw std::invalid_argument("invalid 3D local design grid");
    const unsigned int cells = grid.nx * grid.ny * grid.nz;
    if (grid.roles.size() != cells)
      throw std::invalid_argument("3D local design role count mismatch");
    LocalDesignTransfer transfer;
    transfer.dx = grid.width / grid.nx;
    transfer.dy = grid.height / grid.ny;
    transfer.dz = grid.depth / grid.nz;
    transfer.active_index.assign(cells, -1);
    std::vector<unsigned int> parents;
    for (unsigned int p = 0; p < cells; ++p)
      {
        if (grid.roles[p] < -1 || grid.roles[p] > 1)
          throw std::invalid_argument("invalid 3D local design role");
        if (grid.roles[p] == 0)
          {
            transfer.active_index[p] = parents.size();
            parents.push_back(p);
          }
      }
    if (parents.empty() || design.size() != parents.size())
      throw std::invalid_argument("3D local design size mismatch");
    for (const double x : design)
      if (!std::isfinite(x) || x < .001 || x > 1)
        throw std::invalid_argument("3D local design outside bounds");
    const unsigned int count = parents.size();
    transfer.density.assign(count, 0.);
    transfer.volume_gradient.assign(count, 0.);
    transfer.filter.resize(count);
    const int rx = static_cast<int>(std::min<double>(grid.nx, std::ceil(grid.filter_radius / transfer.dx)));
    const int ry = static_cast<int>(std::min<double>(grid.ny, std::ceil(grid.filter_radius / transfer.dy)));
    const int rz = static_cast<int>(std::min<double>(grid.nz, std::ceil(grid.filter_radius / transfer.dz)));
    for (unsigned int i = 0; i < count; ++i)
      {
        const int x = parents[i] % grid.nx;
        const int y = (parents[i] / grid.nx) % grid.ny;
        const int z = parents[i] / (grid.nx * grid.ny);
        double sum = 0;
        for (int zz = std::max(0, z-rz); zz <= std::min(int(grid.nz)-1, z+rz); ++zz)
          for (int yy = std::max(0, y-ry); yy <= std::min(int(grid.ny)-1, y+ry); ++yy)
            for (int xx = std::max(0, x-rx); xx <= std::min(int(grid.nx)-1, x+rx); ++xx)
              {
                const int j = transfer.active_index[(zz * grid.ny + yy) * grid.nx + xx];
                const double distance = std::sqrt(
                  std::pow((xx-x)*transfer.dx, 2) + std::pow((yy-y)*transfer.dy, 2) +
                  std::pow((zz-z)*transfer.dz, 2));
                const double weight = grid.filter_radius - distance;
                if (j >= 0 && weight > 0)
                  {
                    transfer.filter[i].emplace_back(j, weight);
                    sum += weight;
                  }
              }
        for (auto &entry : transfer.filter[i])
          {
            entry.second /= sum;
            transfer.density[i] += entry.second * design[entry.first];
            transfer.volume_gradient[entry.first] += entry.second / count;
          }
      }
    return transfer;
  }
}
