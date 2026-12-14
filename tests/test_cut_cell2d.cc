#include "../Geometry/CutCellDomain2D.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
  using topd2::geometry::CutCellGeometryStatus2D;
  using topd2::geometry::SampledLevelSet2D;

  bool close(const double a, const double b, const double tolerance)
  {
    return std::abs(a - b) <= tolerance;
  }

  int fail(const std::string &message)
  {
    std::cerr << message << '\n';
    return 1;
  }

  SampledLevelSet2D from_ccw(const std::array<double, 4> &values)
  {
    // Public sampled data is row-major: bottom row, then top row. The cut
    // geometry helper accepts counterclockwise corner order.
    return SampledLevelSet2D(0.0,
                             1.0,
                             0.0,
                             1.0,
                             2,
                             2,
                             {values[0], values[1], values[3], values[2]});
  }

  int check_oriented_quadrature(const topd2::geometry::CutCellGeometry2D &cell,
                                const double expected_length,
                                const double tolerance)
  {
    if (cell.status != CutCellGeometryStatus2D::regular_interface ||
        cell.interface_segments.empty())
      return fail("regular cut did not produce interface segments");

    for (const auto &segment : cell.interface_segments)
      {
        const double dx = segment.end.x - segment.start.x;
        const double dy = segment.end.y - segment.start.y;
        const double length = std::hypot(dx, dy);
        if (!segment.orientation_resolved ||
            !close(segment.length, length, tolerance) ||
            !(segment.length > 0.0))
          return fail("cut segment length or orientation was not resolved");

        const double normal_norm =
          std::hypot(segment.outward_normal.x, segment.outward_normal.y);
        if (!close(normal_norm, 1.0, tolerance))
          return fail("cut segment outward normal is not unit length");

        double quadrature_weight = 0.0;
        for (const auto &point : segment.quadrature)
          {
            quadrature_weight += point.weight;
            if (!close(point.outward_normal.x,
                       segment.outward_normal.x,
                       tolerance) ||
                !close(point.outward_normal.y,
                       segment.outward_normal.y,
                       tolerance))
              return fail("quadrature normal differs from segment normal");
          }
        if (!close(quadrature_weight, segment.length, tolerance))
          return fail("two-point quadrature weights do not sum to segment length");
      }

    double total_length = 0.0;
    for (const auto &segment : cell.interface_segments)
      total_length += segment.length;
    if (!close(total_length, expected_length, tolerance))
      return fail("cut-cell total interface length is incorrect");
    return 0;
  }
}

int main()
{
  using topd2::geometry::CellLocation2D;
  using topd2::geometry::cut_cell_geometry;
  using topd2::geometry::implicit_interface_boundary_tag_2d;
  using topd2::geometry::make_cut_cell_domain_2d;

  // phi=x+y-0.5 has an exact straight interface and a triangular inside area.
  const auto diagonal = from_ccw({-0.5, 0.5, 1.5, 0.5});
  const auto cut = cut_cell_geometry(diagonal, 0, 0, 128);
  if (cut.location != CellLocation2D::cut ||
      cut.status != CutCellGeometryStatus2D::regular_interface ||
      cut.interface_segments.size() != 1)
    return fail("linear cut classification or segment count failed");

  const auto &segment = cut.interface_segments.front();
  const double root_half = std::sqrt(0.5);
  if (!close(segment.length, root_half, 1e-14) ||
      !close(segment.start.x, 0.5, 1e-14) ||
      !close(segment.start.y, 0.0, 1e-14) ||
      !close(segment.end.x, 0.0, 1e-14) ||
      !close(segment.end.y, 0.5, 1e-14) ||
      !close(segment.outward_normal.x, root_half, 1e-14) ||
      !close(segment.outward_normal.y, root_half, 1e-14))
    return fail("linear cut endpoints, orientation, or normal failed");

  if (check_oriented_quadrature(cut, root_half, 1e-14) != 0)
    return 1;
  const double expected_q = 0.5 * (1.0 - 1.0 / std::sqrt(3.0));
  if (!close(segment.quadrature[0].point.x, 0.5 * (1.0 - expected_q), 1e-14) ||
      !close(segment.quadrature[0].point.y, 0.5 * expected_q, 1e-14) ||
      !close(cut.estimated_inside_area_fraction, 0.125, 0.005) ||
      cut.area_sample_count != 128 * 128)
    return fail("cut-cell quadrature points or sampled area estimate failed");

  // Positive level-set rescaling must preserve geometry, while sign reversal
  // preserves the contour and reverses the inside/outside normal.
  const auto scaled = from_ccw({-5e-20, 5e-20, 1.5e-19, 5e-20});
  const auto scaled_cut = cut_cell_geometry(scaled, 0, 0, 128);
  if (scaled_cut.status != cut.status ||
      scaled_cut.interface_segments.size() != cut.interface_segments.size() ||
      !close(scaled_cut.interface_segments[0].start.x, segment.start.x, 1e-14) ||
      !close(scaled_cut.interface_segments[0].start.y, segment.start.y, 1e-14) ||
      !close(scaled_cut.interface_segments[0].outward_normal.x,
             segment.outward_normal.x,
             1e-14) ||
      !close(scaled_cut.interface_segments[0].outward_normal.y,
             segment.outward_normal.y,
             1e-14))
    return fail("positive scalar rescaling changed cut geometry");

  const auto reversed = from_ccw({0.5, -0.5, -1.5, -0.5});
  const auto reversed_cut = cut_cell_geometry(reversed, 0, 0, 128);
  if (reversed_cut.status != CutCellGeometryStatus2D::regular_interface ||
      !close(reversed_cut.interface_segments[0].length, root_half, 1e-14) ||
      !close(reversed_cut.interface_segments[0].outward_normal.x,
             -root_half,
             1e-14) ||
      !close(reversed_cut.interface_segments[0].outward_normal.y,
             -root_half,
             1e-14))
    return fail("sign reversal did not reverse the interface normal");

  const auto inside = from_ccw({-2.0, -1.0, -0.5, -1.0});
  const auto outside = from_ccw({0.5, 1.0, 2.0, 1.0});
  const auto all_zero = from_ccw({0.0, 0.0, 0.0, 0.0});
  if (cut_cell_geometry(inside, 0, 0).location != CellLocation2D::inside ||
      cut_cell_geometry(inside, 0, 0).estimated_inside_area_fraction != 1.0 ||
      cut_cell_geometry(outside, 0, 0).location != CellLocation2D::outside ||
      cut_cell_geometry(outside, 0, 0).estimated_inside_area_fraction != 0.0 ||
      cut_cell_geometry(all_zero, 0, 0).status !=
        CutCellGeometryStatus2D::ambiguous_topology)
    return fail("full-cell or all-zero classification failed");

  const auto isolated_zero_outside = from_ccw({0.0, 1.0, 1.0, 1.0});
  const auto isolated_zero_inside = from_ccw({0.0, -1.0, -1.0, -1.0});
  const auto zero_contact_outside =
    cut_cell_geometry(isolated_zero_outside, 0, 0);
  const auto zero_contact_inside = cut_cell_geometry(isolated_zero_inside, 0, 0);
  if (zero_contact_outside.status !=
        CutCellGeometryStatus2D::zero_only_contact ||
      zero_contact_outside.estimated_inside_area_fraction != 0.0 ||
      zero_contact_inside.status !=
        CutCellGeometryStatus2D::zero_only_contact ||
      zero_contact_inside.estimated_inside_area_fraction != 1.0 ||
      !zero_contact_outside.interface_segments.empty() ||
      !zero_contact_inside.interface_segments.empty())
    return fail("isolated nodal zero contact handling failed");

  // A whole zero edge is a real interface with a resolved outward normal.
  const auto zero_edge = from_ccw({0.0, 0.0, -1.0, -1.0});
  const auto edge_cut = cut_cell_geometry(zero_edge, 0, 0);
  if (edge_cut.interface_segments.size() != 1 ||
      check_oriented_quadrature(edge_cut, 1.0, 1e-14) != 0 ||
      !close(edge_cut.interface_segments[0].outward_normal.x, 0.0, 1e-14) ||
      !close(edge_cut.interface_segments[0].outward_normal.y, -1.0, 1e-14))
    return fail("zero-edge interface handling failed");

  // Alternating signs produce four edge crossings. Both saddle signs should
  // resolve into two segments; a near-zero saddle remains explicitly
  // ambiguous.
  for (std::size_t saddle_case = 0; saddle_case < 3; ++saddle_case)
    {
      const std::array<double, 4> values = saddle_case == 0 ?
        std::array<double, 4>{-1.0, 2.0, -1.0, 2.0} :
        (saddle_case == 1 ?
           std::array<double, 4>{1.0, -2.0, 1.0, -2.0} :
           std::array<double, 4>{2.0, -1.0, 2.0, -1.0});
      const auto saddle = from_ccw(values);
      const auto saddle_cut = cut_cell_geometry(saddle, 0, 0, 64);
      if (saddle_cut.status !=
            CutCellGeometryStatus2D::regular_interface ||
          saddle_cut.interface_segments.size() != 2)
        return fail("bilinear saddle decider did not resolve two branches");
      std::array<bool, 2> isolated_corners_seen{{false, false}};
      for (const auto &branch : saddle_cut.interface_segments)
        {
          const auto dx = branch.end.x - branch.start.x;
          const auto dy = branch.end.y - branch.start.y;
          const double outward_alignment =
            (branch.outward_normal.x * dy -
             branch.outward_normal.y * dx) / branch.length;
          if (!branch.orientation_resolved ||
              !close(outward_alignment, 1.0, 1e-12))
            return fail("saddle branch is not oriented with negative side left");

          const double midpoint_x = 0.5 * (branch.start.x + branch.end.x);
          const double midpoint_y = 0.5 * (branch.start.y + branch.end.y);
          std::size_t corner = 2;
          if (saddle_case < 2)
            {
              if (midpoint_x < 0.5 && midpoint_y < 0.5)
                corner = 0; // bottom-left isolated corner
              else if (midpoint_x > 0.5 && midpoint_y > 0.5)
                corner = 1; // top-right isolated corner
            }
          else
            {
              if (midpoint_x > 0.5 && midpoint_y < 0.5)
                corner = 0; // bottom-right isolated corner
              else if (midpoint_x < 0.5 && midpoint_y > 0.5)
                corner = 1; // top-left isolated corner
            }
          if (corner == 2 || isolated_corners_seen[corner])
            return fail("saddle branch pairing is inconsistent with its decider");
          isolated_corners_seen[corner] = true;
        }
      if (!isolated_corners_seen[0] || !isolated_corners_seen[1])
        return fail("saddle branches did not resolve both isolated corners");
    }

  const auto near_zero_saddle = from_ccw({-1.0, 1.0, -1.0 + 1e-15, 1.0});
  if (cut_cell_geometry(near_zero_saddle, 0, 0).status !=
      CutCellGeometryStatus2D::ambiguous_topology)
    return fail("near-zero bilinear saddle was not marked ambiguous");

  bool rejected_bad_sample_count = false;
  try
    {
      (void)cut_cell_geometry(diagonal, 0, 0, 0);
    }
  catch (const std::invalid_argument &)
    {
      rejected_bad_sample_count = true;
    }
  bool rejected_bad_cell_index = false;
  try
    {
      (void)cut_cell_geometry(diagonal, 1, 0);
    }
  catch (const std::out_of_range &)
    {
      rejected_bad_cell_index = true;
    }
  if (!rejected_bad_sample_count || !rejected_bad_cell_index)
    return fail("invalid cut-cell query was not rejected");

  // Assemble a global descriptor for an analytic circle sampled on a
  // background grid. Its embedded contour should stitch into one closed
  // component and every retained cut cell should map to one active index.
  constexpr std::size_t nodes_per_axis = 41;
  constexpr double radius = 0.31;
  std::vector<double> circle_samples;
  circle_samples.reserve(nodes_per_axis * nodes_per_axis);
  for (std::size_t j = 0; j < nodes_per_axis; ++j)
    for (std::size_t i = 0; i < nodes_per_axis; ++i)
      {
        const double x = static_cast<double>(i) /
                         static_cast<double>(nodes_per_axis - 1);
        const double y = static_cast<double>(j) /
                         static_cast<double>(nodes_per_axis - 1);
        circle_samples.push_back(std::hypot(x - 0.5, y - 0.5) - radius);
      }
  const SampledLevelSet2D sampled_circle(0.0,
                                         1.0,
                                         0.0,
                                         1.0,
                                         nodes_per_axis,
                                         nodes_per_axis,
                                         std::move(circle_samples));
  const auto domain = make_cut_cell_domain_2d(sampled_circle, 16);
  const std::size_t background_cells =
    (nodes_per_axis - 1) * (nodes_per_axis - 1);
  if (domain.cells.size() != background_cells ||
      domain.active_index_by_background_cell.size() != background_cells ||
      domain.active_background_cell_indices.empty() ||
      domain.active_background_cell_indices.size() >= background_cells ||
      domain.interface_segments.empty() ||
      domain.interface_component_count != 1 ||
      domain.closed_interface_component_count != 1 ||
      domain.nonmanifold_interface_vertex_count != 0)
    return fail("sampled circle active cells or interface topology failed");

  double sampled_area = 0.0;
  std::size_t retained_cells = 0;
  for (std::size_t background = 0; background < domain.cells.size(); ++background)
    {
      const auto active = domain.active_index_by_background_cell[background];
      const auto &cell = domain.cells[background];
      if (cell.location == CellLocation2D::outside)
        {
          if (active != std::numeric_limits<std::size_t>::max())
            return fail("outside cell was assigned an active index");
          continue;
        }
      if (active == std::numeric_limits<std::size_t>::max() ||
          active >= domain.active_background_cell_indices.size() ||
          domain.active_background_cell_indices[active] != background)
        return fail("active background-cell mapping is not reversible");
      sampled_area += cell.estimated_inside_area_fraction /
                      static_cast<double>(background_cells);
      ++retained_cells;
    }
  if (retained_cells != domain.active_background_cell_indices.size() ||
      !close(sampled_area, std::acos(-1.0) * radius * radius, 0.01))
    return fail("sampled circle active-cell area estimate failed");

  double interface_length = 0.0;
  for (const auto &tagged : domain.interface_segments)
    {
      if (tagged.boundary_tag != implicit_interface_boundary_tag_2d ||
          tagged.active_cell_index !=
            domain.active_index_by_background_cell[tagged.background_cell_index] ||
          tagged.component_index != 0)
        return fail("global implicit-interface tag or cell mapping failed");
      interface_length += tagged.geometry.length;
    }
  if (!close(interface_length, 2.0 * std::acos(-1.0) * radius, 0.02))
    return fail("sampled circle stitched interface length is inaccurate");

  const auto outside_zero_domain =
    make_cut_cell_domain_2d(isolated_zero_outside);
  const auto inside_zero_domain =
    make_cut_cell_domain_2d(isolated_zero_inside);
  if (!outside_zero_domain.active_background_cell_indices.empty() ||
      inside_zero_domain.active_background_cell_indices.size() != 1)
    return fail("zero-only contacts produced the wrong active-cell selection");

  bool rejected_ambiguous_domain = false;
  try
    {
      (void)make_cut_cell_domain_2d(near_zero_saddle);
    }
  catch (const std::invalid_argument &)
    {
      rejected_ambiguous_domain = true;
    }
  if (!rejected_ambiguous_domain)
    return fail("ambiguous cut topology was accepted into the domain descriptor");

  std::cout << "cut-cell classifications, segments, normals, quadrature, "
               "zero contacts, saddles, scale invariance, and global topology "
               "passed\n";
  return 0;
}
