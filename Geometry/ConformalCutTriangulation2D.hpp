#pragma once

#include "CutCell2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2::geometry
{
  struct ConformalCutTriangulation2D
  {
    std::vector<Point2D> vertices;
    std::vector<std::array<std::size_t, 3>> triangles;
  };

  /** Triangulate the negative region cell by cell using the cut geometry's
   * straight segments. Shared edge crossings use shared vertices. This also
   * represents holes and disconnected regions without a global polygon fan.
   * Nodal zero contacts and unresolved cuts are rejected explicitly.
   */
  inline ConformalCutTriangulation2D triangulate_cut_region_2d(
    const SampledLevelSet2D &field)
  {
    ConformalCutTriangulation2D mesh;
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double scale = std::max({1.0, std::abs(field.x_min()),
      std::abs(field.x_max()), std::abs(field.y_min()), std::abs(field.y_max())});
    const double tol = 128 * std::numeric_limits<double>::epsilon() * scale;
    const double area_tol = 128 * std::numeric_limits<double>::epsilon() * dx * dy;
    using Key = std::pair<long long, long long>;
    std::map<Key, std::vector<std::size_t>> bins;
    const auto vertex = [&](const Point2D p) {
      const auto bx = static_cast<long long>(std::llround((p.x-field.x_min())/tol));
      const auto by = static_cast<long long>(std::llround((p.y-field.y_min())/tol));
      for (long long x = bx-1; x <= bx+1; ++x)
        for (long long y = by-1; y <= by+1; ++y)
          if (const auto it = bins.find({x,y}); it != bins.end())
            for (const auto index : it->second)
              if (std::hypot(mesh.vertices[index].x-p.x,
                             mesh.vertices[index].y-p.y) <= tol)
                return index;
      const auto index = mesh.vertices.size();
      mesh.vertices.push_back(p);
      bins[{bx,by}].push_back(index);
      return index;
    };
    const auto cross = [](const Point2D a, const Point2D b, const Point2D c) {
      return (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
    };
    for (std::size_t j = 0; j < field.cells_y(); ++j)
      for (std::size_t i = 0; i < field.cells_x(); ++i)
        {
          const auto cut = cut_cell_geometry(field, i, j, 1);
          if (cut.location == CellLocation2D::outside)
            continue;
          if (std::any_of(cut.nodes_near_zero.begin(), cut.nodes_near_zero.end(),
                          [](const bool zero) { return zero; }) ||
              (cut.location == CellLocation2D::cut &&
               cut.status != CutCellGeometryStatus2D::regular_interface))
            throw std::invalid_argument("unresolved nodal or cell cut in conformal mesh");
          const double x = field.x_min()+i*dx, y = field.y_min()+j*dy;
          const std::array<Point2D,4> corners{{{x,y},{x+dx,y},
                                              {x+dx,y+dy},{x,y+dy}}};
          const std::array<double,4> phi{{field.sample(i,j), field.sample(i+1,j),
            field.sample(i+1,j+1), field.sample(i,j+1)}};
          std::vector<std::pair<std::size_t,std::size_t>> edges;
          const auto edge = [&](const Point2D a, const Point2D b) {
            const auto u = vertex(a), v = vertex(b);
            if (u == v) throw std::invalid_argument("degenerate conformal edge");
            edges.emplace_back(u,v);
          };
          for (unsigned int e = 0; e < 4; ++e)
            {
              const unsigned int n = (e+1)%4;
              if (phi[e] < 0 && phi[n] < 0)
                edge(corners[e], corners[n]);
              else if ((phi[e] < 0) != (phi[n] < 0))
                {
                  const double t = phi[e]/(phi[e]-phi[n]);
                  const Point2D p{corners[e].x+t*(corners[n].x-corners[e].x),
                                  corners[e].y+t*(corners[n].y-corners[e].y)};
                  if (phi[e] < 0) edge(corners[e],p);
                  else edge(p,corners[n]);
                }
            }
          for (const auto &segment : cut.interface_segments)
            edge(segment.start, segment.end);
          while (!edges.empty())
            {
              std::vector<std::size_t> polygon{edges.back().first};
              auto next = edges.back().second;
              edges.pop_back();
              while (next != polygon.front())
                {
                  polygon.push_back(next);
                  const auto it = std::find_if(edges.begin(), edges.end(),
                    [next](const auto &e) { return e.first == next; });
                  if (it == edges.end())
                    throw std::invalid_argument("open conformal cell polygon");
                  next = it->second;
                  edges.erase(it);
                }
              if (polygon.size() < 3)
                throw std::invalid_argument("short conformal cell polygon");
              // Ear clipping also handles a connected saddle polygon.
              while (polygon.size() > 3)
                {
                  bool clipped = false;
                  for (std::size_t k = 0; k < polygon.size(); ++k)
                    {
                      const auto a = polygon[(k+polygon.size()-1)%polygon.size()];
                      const auto b = polygon[k], c = polygon[(k+1)%polygon.size()];
                      const auto pa = mesh.vertices[a], pb = mesh.vertices[b],
                                 pc = mesh.vertices[c];
                      if (cross(pa,pb,pc) <= area_tol) continue;
                      bool occupied = false;
                      for (const auto v : polygon)
                        if (v != a && v != b && v != c)
                          {
                            const auto p = mesh.vertices[v];
                            occupied = occupied || (cross(pa,pb,p) >= -area_tol &&
                              cross(pb,pc,p) >= -area_tol &&
                              cross(pc,pa,p) >= -area_tol);
                          }
                      if (occupied) continue;
                      mesh.triangles.push_back({a,b,c});
                      polygon.erase(polygon.begin()+k);
                      clipped = true;
                      break;
                    }
                  if (!clipped)
                    throw std::invalid_argument("cannot triangulate conformal cell polygon");
                }
              if (cross(mesh.vertices[polygon[0]], mesh.vertices[polygon[1]],
                        mesh.vertices[polygon[2]]) <= area_tol)
                throw std::invalid_argument("degenerate conformal triangle");
              mesh.triangles.push_back({polygon[0],polygon[1],polygon[2]});
            }
        }
    if (mesh.triangles.empty())
      throw std::invalid_argument("empty conformal cut region");
    return mesh;
  }
}
