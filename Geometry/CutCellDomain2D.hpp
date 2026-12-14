#pragma once

#include "CutCell2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace topd2::geometry
{
  // This tag is local to the geometry-only implicit-domain preview. It is
  // metadata for embedded-boundary segments, not a deal.II face boundary ID.
  inline constexpr unsigned int implicit_interface_boundary_tag_2d = 1;

  struct CutCellDomainBoundarySegment2D
  {
    std::size_t background_cell_index = 0;
    std::size_t active_cell_index = 0;
    unsigned int boundary_tag = implicit_interface_boundary_tag_2d;
    std::size_t component_index = 0;
    std::array<std::size_t, 2> vertex_indices{{0, 0}};
    CutCellInterfaceSegment2D geometry;
  };

  /** Row-major active-cell and embedded-interface preview for a sampled field.
   *
   * Cells classified fully outside, and outside-only zero contacts, are not
   * active. Inside and regular cut cells are retained. Ambiguous or unresolved
   * cut topology is rejected so callers cannot silently build an invalid
   * active-cell map. Interface segments are stitched by coordinate tolerance
   * into connected components. These indices and tags are geometry metadata;
   * this type does not create a triangulation, FE DoFs, exterior box-boundary
   * tags, or PDE quadrature.
   */
  struct CutCellDomain2D
  {
    std::size_t cells_x = 0;
    std::size_t cells_y = 0;
    std::vector<CutCellGeometry2D> cells;
    std::vector<std::size_t> active_background_cell_indices;
    std::vector<std::size_t> active_index_by_background_cell;
    std::vector<Point2D> interface_vertices;
    std::vector<CutCellDomainBoundarySegment2D> interface_segments;
    std::size_t interface_component_count = 0;
    std::size_t closed_interface_component_count = 0;
    std::size_t nonmanifold_interface_vertex_count = 0;
  };

  /** Build a checked active-cell map and globally connected interface graph. */
  inline CutCellDomain2D make_cut_cell_domain_2d(
    const SampledLevelSet2D &level_set,
    const std::size_t area_samples_per_axis = 32)
  {
    if (area_samples_per_axis == 0 || area_samples_per_axis > 4096)
      throw std::invalid_argument(
        "cut-cell domain area sampling count must be in [1,4096]");

    CutCellDomain2D result;
    result.cells_x = level_set.cells_x();
    result.cells_y = level_set.cells_y();
    const std::size_t background_cell_count =
      result.cells_x * result.cells_y;
    result.cells.reserve(background_cell_count);
    result.active_index_by_background_cell.assign(
      background_cell_count, std::numeric_limits<std::size_t>::max());

    for (std::size_t j = 0; j < result.cells_y; ++j)
      for (std::size_t i = 0; i < result.cells_x; ++i)
        {
          const std::size_t background_index = j * result.cells_x + i;
          auto cell = cut_cell_geometry(
            level_set, i, j, area_samples_per_axis);
          const bool invalid_topology =
            cell.status == CutCellGeometryStatus2D::ambiguous_topology ||
            cell.status == CutCellGeometryStatus2D::unresolved_orientation ||
            (cell.location == CellLocation2D::cut &&
             cell.status == CutCellGeometryStatus2D::no_interface);
          if (invalid_topology)
            throw std::invalid_argument(
              "sampled implicit domain has unresolved cut topology in background cell " +
              std::to_string(background_index));

          bool retain = cell.location == CellLocation2D::inside;
          if (cell.location == CellLocation2D::cut)
            {
              if (cell.status == CutCellGeometryStatus2D::regular_interface)
                retain = true;
              else if (cell.status == CutCellGeometryStatus2D::zero_only_contact)
                retain = cell.estimated_inside_area_fraction > 0.5;
              if (cell.status == CutCellGeometryStatus2D::regular_interface &&
                  cell.interface_segments.empty())
                throw std::invalid_argument(
                  "regular cut cell has no interface segments at background cell " +
                  std::to_string(background_index));
            }

          if (retain)
            {
              result.active_index_by_background_cell[background_index] =
                result.active_background_cell_indices.size();
              result.active_background_cell_indices.push_back(background_index);
            }
          result.cells.push_back(std::move(cell));
        }

    double coordinate_scale = 1.0;
    for (const double coordinate :
         {level_set.x_min(), level_set.x_max(),
          level_set.y_min(), level_set.y_max()})
      coordinate_scale = std::max(coordinate_scale, std::abs(coordinate));
    const double coordinate_tolerance =
      64.0 * std::numeric_limits<double>::epsilon() * coordinate_scale;

    using VertexKey = std::pair<long long, long long>;
    std::map<VertexKey, std::vector<std::size_t>> vertex_bins;
    auto vertex_index = [&](const Point2D point) {
      const auto bin = [coordinate_tolerance](const double coordinate) {
        const double scaled = coordinate / coordinate_tolerance;
        if (!std::isfinite(scaled) ||
            scaled < static_cast<double>(std::numeric_limits<long long>::min()) ||
            scaled > static_cast<double>(std::numeric_limits<long long>::max()))
          throw std::overflow_error(
            "implicit interface coordinate cannot be quantized");
        return static_cast<long long>(std::llround(scaled));
      };
      const long long x_bin = bin(point.x);
      const long long y_bin = bin(point.y);
      for (long long x_offset = -1; x_offset <= 1; ++x_offset)
        for (long long y_offset = -1; y_offset <= 1; ++y_offset)
          {
            const auto found = vertex_bins.find(
              {x_bin + x_offset, y_bin + y_offset});
            if (found == vertex_bins.end())
              continue;
            for (const std::size_t candidate : found->second)
              {
                const auto &existing = result.interface_vertices[candidate];
                if (std::hypot(existing.x - point.x,
                               existing.y - point.y) <= coordinate_tolerance)
                  return candidate;
              }
          }
      const std::size_t index = result.interface_vertices.size();
      result.interface_vertices.push_back(point);
      vertex_bins[{x_bin, y_bin}].push_back(index);
      return index;
    };

    for (std::size_t background_index = 0;
         background_index < result.cells.size();
         ++background_index)
      {
        const auto &cell = result.cells[background_index];
        if (cell.status != CutCellGeometryStatus2D::regular_interface)
          continue;
        const std::size_t active_index =
          result.active_index_by_background_cell[background_index];
        if (active_index == std::numeric_limits<std::size_t>::max())
          throw std::logic_error(
            "regular interface belongs to an inactive background cell");
        for (const auto &geometry : cell.interface_segments)
          {
            CutCellDomainBoundarySegment2D segment;
            segment.background_cell_index = background_index;
            segment.active_cell_index = active_index;
            segment.vertex_indices = {{vertex_index(geometry.start),
                                       vertex_index(geometry.end)}};
            segment.geometry = geometry;
            result.interface_segments.push_back(std::move(segment));
          }
      }

    std::vector<std::vector<std::size_t>> vertex_to_segments(
      result.interface_vertices.size());
    for (std::size_t segment = 0;
         segment < result.interface_segments.size();
         ++segment)
      for (const std::size_t vertex :
           result.interface_segments[segment].vertex_indices)
        vertex_to_segments[vertex].push_back(segment);

    for (const auto &incident_segments : vertex_to_segments)
      if (incident_segments.size() != 2)
        ++result.nonmanifold_interface_vertex_count;

    std::vector<bool> visited(result.interface_segments.size(), false);
    for (std::size_t start = 0;
         start < result.interface_segments.size();
         ++start)
      if (!visited[start])
        {
          const std::size_t component = result.interface_component_count++;
          bool closed = true;
          std::queue<std::size_t> pending;
          pending.push(start);
          visited[start] = true;
          while (!pending.empty())
            {
              const std::size_t segment_index = pending.front();
              pending.pop();
              auto &segment = result.interface_segments[segment_index];
              segment.component_index = component;
              for (const std::size_t vertex : segment.vertex_indices)
                {
                  if (vertex_to_segments[vertex].size() != 2)
                    closed = false;
                  for (const std::size_t neighbor : vertex_to_segments[vertex])
                    if (!visited[neighbor])
                      {
                        visited[neighbor] = true;
                        pending.push(neighbor);
                      }
                }
            }
          if (closed)
            ++result.closed_interface_component_count;
        }

    return result;
  }
}
