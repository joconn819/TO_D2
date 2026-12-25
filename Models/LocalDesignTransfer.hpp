#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2
{
  struct LocalDesignGrid2D
  {
    unsigned int nx = 4, ny = 4;
    double width = 1, height = 1, filter_radius = .38;
    // Row-major parents, increasing x first. -1 is void, 0 design, 1 solid.
    std::vector<int> roles;
    std::vector<unsigned int> fixed_parents;
  };

  inline void select_fixed_local_parents(const std::vector<unsigned int> &parents,
                                         std::vector<bool> &refine)
  {
    if (parents.empty())
      throw std::invalid_argument("fixed patch requires selected parents");
    for (const auto parent : parents)
      {
        if (parent >= refine.size() || refine[parent])
          throw std::invalid_argument("invalid or duplicate fixed patch parent");
        refine[parent] = true;
      }
  }

  struct LocalDesignTransfer
  {
    std::vector<int> active_index;
    std::vector<double> density, volume_gradient;
    std::vector<std::vector<std::pair<unsigned int, double>>> filter;
    double dx = 0, dy = 0, dz = 0;

    std::vector<double> transpose(const std::vector<double> &physical) const
    {
      if (physical.size() != filter.size())
        throw std::invalid_argument("local design gradient size mismatch");
      std::vector<double> result(filter.size(), 0.);
      for (unsigned int i = 0; i < filter.size(); ++i)
        for (const auto &entry : filter[i])
          result[entry.first] += entry.second * physical[i];
      return result;
    }
  };

  inline LocalDesignTransfer make_local_design_transfer(
    const LocalDesignGrid2D &grid, const std::vector<double> &design)
  {
    if (!grid.nx || !grid.ny ||
        static_cast<unsigned long long>(grid.nx) * grid.ny > 100000 ||
        !std::isfinite(grid.width) || grid.width <= 0 ||
        !std::isfinite(grid.height) || grid.height <= 0 ||
        !std::isfinite(grid.filter_radius) || grid.filter_radius <= 0)
      throw std::invalid_argument("invalid local design grid");
    const unsigned int cells = grid.nx * grid.ny;
    if (grid.roles.size() != cells)
      throw std::invalid_argument("local design role count mismatch");
    LocalDesignTransfer transfer;
    transfer.dx = grid.width / grid.nx;
    transfer.dy = grid.height / grid.ny;
    transfer.active_index.assign(cells, -1);
    std::vector<unsigned int> parents;
    for (unsigned int p = 0; p < cells; ++p)
      {
        if (grid.roles[p] < -1 || grid.roles[p] > 1)
          throw std::invalid_argument("invalid local design role");
        if (grid.roles[p] == 0)
          {
            transfer.active_index[p] = parents.size();
            parents.push_back(p);
          }
      }
    if (parents.empty() || design.size() != parents.size())
      throw std::invalid_argument("local design size mismatch");
    for (const double x : design)
      if (!std::isfinite(x) || x < .001 || x > 1)
        throw std::invalid_argument("local design outside bounds");
    const unsigned int count = parents.size();
    transfer.density.assign(count, 0.);
    transfer.volume_gradient.assign(count, 0.);
    transfer.filter.resize(count);
    const int rx = static_cast<int>(std::min<double>(
      grid.nx, std::ceil(grid.filter_radius / transfer.dx)));
    const int ry = static_cast<int>(std::min<double>(
      grid.ny, std::ceil(grid.filter_radius / transfer.dy)));
    for (unsigned int i = 0; i < count; ++i)
      {
        const int x = parents[i] % grid.nx, y = parents[i] / grid.nx;
        double sum = 0;
        for (int yy = std::max(0, y-ry); yy <= std::min(int(grid.ny)-1, y+ry); ++yy)
          for (int xx = std::max(0, x-rx); xx <= std::min(int(grid.nx)-1, x+rx); ++xx)
            {
              const int j = transfer.active_index[yy * grid.nx + xx];
              const double weight = grid.filter_radius -
                std::hypot((xx-x)*transfer.dx, (yy-y)*transfer.dy);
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
