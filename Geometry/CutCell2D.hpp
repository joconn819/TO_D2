#pragma once

#include "SampledLevelSet2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

namespace topd2::geometry
{
  enum class CutCellGeometryStatus2D
  {
    no_interface,
    regular_interface,
    zero_only_contact,
    ambiguous_topology,
    unresolved_orientation
  };

  struct CutCellQuadraturePoint2D
  {
    Point2D point;
    Point2D outward_normal;
    double weight = 0.0;
  };

  struct CutCellInterfaceSegment2D
  {
    // Endpoints are ordered so the negative level-set region lies to the left.
    Point2D start;
    Point2D end;
    Point2D outward_normal;
    double length = 0.0;
    bool orientation_resolved = false;
    std::array<CutCellQuadraturePoint2D, 2> quadrature;
  };

  /** Geometry-only description of one sampled-level-set background cell.
   *
   * The interface is approximated by straight segments between linearly
   * interpolated edge crossings. Interface integration uses two-point Gauss
   * quadrature on those segments. `estimated_inside_area_fraction` is a
   * separate deterministic tensor-midpoint estimate; it is not a cut-cell
   * integration rule. This utility does not select active finite-element
   * cells or assemble PDE terms.
   */
  struct CutCellGeometry2D
  {
    CellLocation2D location = CellLocation2D::outside;
    CutCellGeometryStatus2D status =
      CutCellGeometryStatus2D::no_interface;
    std::array<bool, 4> nodes_near_zero{{false, false, false, false}};
    double value_tolerance = 0.0;
    double coordinate_tolerance = 0.0;
    double estimated_inside_area_fraction = 0.0;
    std::size_t area_samples_per_axis = 0;
    std::size_t area_sample_count = 0;
    std::vector<CutCellInterfaceSegment2D> interface_segments;
  };

  /** Construct a local piecewise-linear cut-cell geometry preview.
   *
   * Edge crossings use the sampled bilinear field and a scale-aware nodal
   * zero tolerance. Four-edge saddle topology uses the exact bilinear saddle
   * value as an asymptotic decider; a near-zero saddle is returned as
   * ambiguous instead of choosing a connectivity arbitrarily. Isolated zero
   * contacts create no zero-length interface segment. A bilinear gradient
   * that cannot orient a segment leaves that segment explicitly unresolved.
   */
  inline CutCellGeometry2D cut_cell_geometry(
    const SampledLevelSet2D &level_set,
    const std::size_t i,
    const std::size_t j,
    const std::size_t area_samples_per_axis = 64)
  {
    if (area_samples_per_axis == 0 || area_samples_per_axis > 4096)
      throw std::invalid_argument(
        "cut-cell area sampling count must be in [1,4096]");

    // Counterclockwise corner and edge order: bottom-left, bottom-right,
    // top-right, top-left. Edges use indices bottom, right, top, left.
    const std::array<double, 4> phi{{level_set.sample(i, j),
                                     level_set.sample(i + 1, j),
                                     level_set.sample(i + 1, j + 1),
                                     level_set.sample(i, j + 1)}};
    const double dx = (level_set.x_max() - level_set.x_min()) /
                      static_cast<double>(level_set.nx() - 1);
    const double dy = (level_set.y_max() - level_set.y_min()) /
                      static_cast<double>(level_set.ny() - 1);
    const double x0 = level_set.x_min() + static_cast<double>(i) * dx;
    const double y0 = level_set.y_min() + static_cast<double>(j) * dy;
    const std::array<Point2D, 4> corners{{{x0, y0},
                                          {x0 + dx, y0},
                                          {x0 + dx, y0 + dy},
                                          {x0, y0 + dy}}};
    const std::array<std::array<std::size_t, 2>, 4> edge_corners{{
      {{0, 1}}, {{1, 2}}, {{2, 3}}, {{3, 0}}}};

    CutCellGeometry2D result;
    double value_scale = 0.0;
    for (const double value : phi)
      value_scale = std::max(value_scale, std::abs(value));
    // A level set is unchanged by positive scalar rescaling. Keep the zero
    // tolerance relative to the field itself rather than imposing a unit
    // floor that would erase valid small-magnitude fields.
    result.value_tolerance =
      32.0 * std::numeric_limits<double>::epsilon() * value_scale;
    const double coordinate_scale = std::max(
      {1.0, std::abs(x0), std::abs(x0 + dx), std::abs(y0),
       std::abs(y0 + dy)});
    result.coordinate_tolerance =
      32.0 * std::numeric_limits<double>::epsilon() * coordinate_scale;

    std::array<double, 4> canonical_phi = phi;
    unsigned int negative_nodes = 0;
    unsigned int positive_nodes = 0;
    for (std::size_t corner = 0; corner < phi.size(); ++corner)
      {
        result.nodes_near_zero[corner] =
          std::abs(phi[corner]) <= result.value_tolerance;
        if (result.nodes_near_zero[corner])
          canonical_phi[corner] = 0.0;
        else if (phi[corner] < 0.0)
          ++negative_nodes;
        else
          ++positive_nodes;
      }
    if (negative_nodes == 4)
      result.location = CellLocation2D::inside;
    else if (positive_nodes == 4)
      result.location = CellLocation2D::outside;
    else
      result.location = CellLocation2D::cut;

    if (result.location == CellLocation2D::inside)
      {
        result.estimated_inside_area_fraction = 1.0;
        return result;
      }
    if (result.location == CellLocation2D::outside)
        return result;

    bool has_near_zero_node = false;
    for (const bool is_zero : result.nodes_near_zero)
      has_near_zero_node = has_near_zero_node || is_zero;

    std::vector<std::array<Point2D, 2>> segment_endpoints;
    if (has_near_zero_node)
      {
        // Mixed strict signs plus nodal zeros can produce several valid
        // topologies. Keep those cases explicit instead of losing incident
        // edge identity while deduplicating a shared zero vertex.
        if (negative_nodes > 0 && positive_nodes > 0)
          {
            result.status = CutCellGeometryStatus2D::ambiguous_topology;
            return result;
          }
        if (negative_nodes == 0 && positive_nodes == 0)
          {
            result.status = CutCellGeometryStatus2D::ambiguous_topology;
            return result;
          }
        if (negative_nodes == 0)
          {
            result.status = CutCellGeometryStatus2D::zero_only_contact;
            return result;
          }

        // With negative values and no positive values, the cell is inside
        // except on any exactly-zero nodal edge. Emit each such edge once.
        result.estimated_inside_area_fraction = 1.0;
        for (std::size_t edge = 0; edge < edge_corners.size(); ++edge)
          {
            const auto first = edge_corners[edge][0];
            const auto second = edge_corners[edge][1];
            if (canonical_phi[first] == 0.0 && canonical_phi[second] == 0.0)
              segment_endpoints.push_back({{corners[first], corners[second]}});
          }
        if (segment_endpoints.empty())
          {
            result.status = CutCellGeometryStatus2D::zero_only_contact;
            return result;
          }
      }
    else
      {
        result.area_samples_per_axis = area_samples_per_axis;
        result.area_sample_count =
          area_samples_per_axis * area_samples_per_axis;
        std::size_t inside_samples = 0;
        for (std::size_t sy = 0; sy < area_samples_per_axis; ++sy)
          for (std::size_t sx = 0; sx < area_samples_per_axis; ++sx)
            {
              const double tx =
                (static_cast<double>(sx) + 0.5) / area_samples_per_axis;
              const double ty =
                (static_cast<double>(sy) + 0.5) / area_samples_per_axis;
              const double value =
                (1.0 - tx) * (1.0 - ty) * canonical_phi[0] +
                tx * (1.0 - ty) * canonical_phi[1] +
                tx * ty * canonical_phi[2] +
                (1.0 - tx) * ty * canonical_phi[3];
              if (value < 0.0)
                ++inside_samples;
            }
        result.estimated_inside_area_fraction =
          static_cast<double>(inside_samples) /
          static_cast<double>(result.area_sample_count);

        std::array<std::optional<Point2D>, 4> crossing_by_edge;
        std::size_t crossing_count = 0;
        for (std::size_t edge = 0; edge < edge_corners.size(); ++edge)
          {
            const auto first = edge_corners[edge][0];
            const auto second = edge_corners[edge][1];
            const double a = canonical_phi[first];
            const double b = canonical_phi[second];
            if ((a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0))
              {
                const double fraction = a / (a - b);
                crossing_by_edge[edge] = Point2D{
                  corners[first].x +
                    fraction * (corners[second].x - corners[first].x),
                  corners[first].y +
                    fraction * (corners[second].y - corners[first].y)};
                ++crossing_count;
              }
          }

        if (crossing_count == 2)
          {
            std::array<Point2D, 2> pair{};
            std::size_t position = 0;
            for (const auto &point : crossing_by_edge)
              if (point)
                pair[position++] = *point;
            segment_endpoints.push_back(pair);
          }
        else if (crossing_count == 4)
          {
            const double a = canonical_phi[0];
            const double b = canonical_phi[1] - a;
            const double c = canonical_phi[3] - a;
            const double d = canonical_phi[0] - canonical_phi[1] +
                             canonical_phi[2] - canonical_phi[3];
            if (std::abs(d) <= result.value_tolerance)
              {
                result.status = CutCellGeometryStatus2D::ambiguous_topology;
                return result;
              }
            const double saddle_x = -c / d;
            const double saddle_y = -b / d;
            if (!(saddle_x > 0.0 && saddle_x < 1.0 &&
                  saddle_y > 0.0 && saddle_y < 1.0))
              {
                result.status = CutCellGeometryStatus2D::ambiguous_topology;
                return result;
              }
            const double saddle_value = a - b * c / d;
            if (std::abs(saddle_value) <= result.value_tolerance)
              {
                result.status = CutCellGeometryStatus2D::ambiguous_topology;
                return result;
              }

            // Pair the two edges surrounding each corner whose sign differs
            // from the saddle's sign (the bilinear asymptotic decider).
            const std::array<std::array<std::size_t, 2>, 4> corner_edges{{
              {{3, 0}}, {{0, 1}}, {{1, 2}}, {{2, 3}}}};
            for (std::size_t corner = 0; corner < 4; ++corner)
              if ((canonical_phi[corner] < 0.0) != (saddle_value < 0.0))
                segment_endpoints.push_back(
                  {{*crossing_by_edge[corner_edges[corner][0]],
                    *crossing_by_edge[corner_edges[corner][1]]}});
            if (segment_endpoints.size() != 2)
              {
                result.status = CutCellGeometryStatus2D::ambiguous_topology;
                return result;
              }
          }
        else if (crossing_count == 0)
          {
            result.status = CutCellGeometryStatus2D::no_interface;
            return result;
          }
        else
          {
            result.status = crossing_count == 1 ?
              CutCellGeometryStatus2D::zero_only_contact :
              CutCellGeometryStatus2D::ambiguous_topology;
            return result;
          }
      }

    const double inverse_sqrt_three = 1.0 / std::sqrt(3.0);
    bool unresolved_orientation = false;
    for (const auto &pair : segment_endpoints)
      {
        auto start = pair[0];
        auto end = pair[1];
        const double segment_x = end.x - start.x;
        const double segment_y = end.y - start.y;
        const double length = std::hypot(segment_x, segment_y);
        if (!(length > result.coordinate_tolerance))
          {
            unresolved_orientation = true;
            continue;
          }

        const double midpoint_x = 0.5 * (start.x + end.x);
        const double midpoint_y = 0.5 * (start.y + end.y);
        const double tx = std::clamp((midpoint_x - x0) / dx, 0.0, 1.0);
        const double ty = std::clamp((midpoint_y - y0) / dy, 0.0, 1.0);
        const double gradient_x =
          ((canonical_phi[1] - canonical_phi[0]) * (1.0 - ty) +
           (canonical_phi[2] - canonical_phi[3]) * ty) / dx;
        const double gradient_y =
          ((canonical_phi[3] - canonical_phi[0]) * (1.0 - tx) +
           (canonical_phi[2] - canonical_phi[1]) * tx) / dy;
        const double gradient_norm = std::hypot(gradient_x, gradient_y);
        const double orientation = segment_x * gradient_y -
                                   segment_y * gradient_x;
        CutCellInterfaceSegment2D segment;
        segment.length = length;
        if (!(gradient_norm > 0.0) ||
            std::abs(orientation) <= result.value_tolerance)
          {
            segment.start = start;
            segment.end = end;
            segment.orientation_resolved = false;
            unresolved_orientation = true;
          }
        else
          {
            // The negative side is left exactly when cross(tangent, grad(phi))
            // is negative; grad(phi) is the outward normal direction.
            if (orientation > 0.0)
              std::swap(start, end);
            segment.start = start;
            segment.end = end;
            segment.outward_normal = {gradient_x / gradient_norm,
                                      gradient_y / gradient_norm};
            segment.orientation_resolved = true;
            for (std::size_t q = 0; q < segment.quadrature.size(); ++q)
              {
                const double offset = q == 0 ? -inverse_sqrt_three :
                                                inverse_sqrt_three;
                const double fraction = 0.5 * (1.0 + offset);
                segment.quadrature[q] = {
                  {start.x + fraction * (end.x - start.x),
                   start.y + fraction * (end.y - start.y)},
                  segment.outward_normal,
                  0.5 * length};
              }
          }
        result.interface_segments.push_back(segment);
      }

    result.status = unresolved_orientation ?
      CutCellGeometryStatus2D::unresolved_orientation :
      CutCellGeometryStatus2D::regular_interface;
    return result;
  }
}
