#pragma once

#include "CutCell2D.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

namespace topd2::geometry
{
  struct CutEdgeVariation2D
  {
    Point2D crossing;
    Point2D velocity;
  };

  /** Differentiate a strict sign-changing edge with fixed background endpoints.
   * Nodal contacts and topology changes are outside this derivative's contract.
   */
  inline CutEdgeVariation2D cut_edge_variation_2d(
    const Point2D a, const Point2D b, const double phi_a, const double phi_b,
    const double direction_a, const double direction_b)
  {
    if (!std::isfinite(phi_a) || !std::isfinite(phi_b) ||
        !std::isfinite(direction_a) || !std::isfinite(direction_b) ||
        !((phi_a < 0 && phi_b > 0) || (phi_a > 0 && phi_b < 0)))
      throw std::invalid_argument("cut-edge variation requires a strict sign change");
    // Rescale the values and directions together to avoid squaring large values.
    const double scale = std::max(std::abs(phi_a), std::abs(phi_b));
    const double p = phi_a / scale, q = phi_b / scale;
    const double dp = direction_a / scale, dq = direction_b / scale;
    const double denominator = p - q;
    const double t = p / denominator;
    const double dt = (p * dq - q * dp) / (denominator * denominator);
    return {{a.x + t * (b.x-a.x), a.y + t * (b.y-a.y)},
            {dt * (b.x-a.x), dt * (b.y-a.y)}};
  }

  struct CutSegmentVariation2D
  {
    double length_derivative = 0.;
    std::array<Point2D, 2> quadrature_velocity;
    double quadrature_weight_derivative = 0.;
  };

  /** Differentiate straight-segment length and its two Gauss points.
   * The caller supplies endpoint velocities in the segment's fixed ordering.
   */
  inline CutSegmentVariation2D cut_segment_variation_2d(
    const Point2D a, const Point2D b, const Point2D da, const Point2D db)
  {
    const double dx = b.x-a.x, dy = b.y-a.y;
    const double length = std::hypot(dx, dy);
    if (!(length > 0.) || !std::isfinite(length) ||
        !std::isfinite(da.x) || !std::isfinite(da.y) ||
        !std::isfinite(db.x) || !std::isfinite(db.y))
      throw std::invalid_argument("cut-segment variation requires finite nonzero geometry");
    CutSegmentVariation2D result;
    result.length_derivative = (dx/length)*(db.x-da.x) + (dy/length)*(db.y-da.y);
    result.quadrature_weight_derivative = .5 * result.length_derivative;
    const double offset = 1. / std::sqrt(3.);
    for (std::size_t q = 0; q < 2; ++q)
      {
        const double t = .5 * (1. + (q == 0 ? -offset : offset));
        result.quadrature_velocity[q] =
          {da.x + t*(db.x-da.x), da.y + t*(db.y-da.y)};
      }
    return result;
  }

  struct CutNormalVariation2D
  {
    Point2D normal;
    Point2D derivative;
  };

  /** Differentiate the bilinear-field normal at the moving segment midpoint.
   * Corners follow bottom-left, bottom-right, top-right, top-left ordering.
   */
  inline CutNormalVariation2D cut_normal_variation_2d(
    const std::array<double, 4> &phi, const std::array<double, 4> &direction,
    const Point2D origin, const Point2D spacing, const Point2D midpoint,
    const Point2D velocity)
  {
    if (!(spacing.x > 0.) || !(spacing.y > 0.))
      throw std::invalid_argument("invalid cut-cell spacing");
    for (std::size_t k = 0; k < 4; ++k)
      if (!std::isfinite(phi[k]) || !std::isfinite(direction[k]))
        throw std::invalid_argument("nonfinite cut-cell field");
    const double x = (midpoint.x-origin.x)/spacing.x;
    const double y = (midpoint.y-origin.y)/spacing.y;
    const double vx = velocity.x/spacing.x, vy = velocity.y/spacing.y;
    const double mixed = phi[2]-phi[3]-phi[1]+phi[0];
    const double gx = ((phi[1]-phi[0])*(1.-y)+(phi[2]-phi[3])*y)/spacing.x;
    const double gy = ((phi[3]-phi[0])*(1.-x)+(phi[2]-phi[1])*x)/spacing.y;
    const double dgx = ((direction[1]-direction[0])*(1.-y)+
                        (direction[2]-direction[3])*y+mixed*vy)/spacing.x;
    const double dgy = ((direction[3]-direction[0])*(1.-x)+
                        (direction[2]-direction[1])*x+mixed*vx)/spacing.y;
    const double norm = std::hypot(gx, gy);
    if (!(norm > 0.) || !std::isfinite(norm) || !std::isfinite(dgx) || !std::isfinite(dgy))
      throw std::invalid_argument("unresolved cut-cell normal");
    const Point2D normal{gx/norm, gy/norm};
    const double parallel = normal.x*dgx+normal.y*dgy;
    return {normal, {(dgx-normal.x*parallel)/norm, (dgy-normal.y*parallel)/norm}};
  }

  struct CutAreaVariation2D
  {
    double area = 0.;
    double derivative = 0.;
  };

  /** Area of the straight-segment negative region in one fixed background cell.
   * This differs from the midpoint estimate of the bilinear negative region.
   */
  inline CutAreaVariation2D cut_polygon_area_variation_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double, 4> &direction)
  {
    const auto cut = cut_cell_geometry(field, i, j, 1);
    for (std::size_t k = 0; k < 4; ++k)
      if (cut.nodes_near_zero[k] || !std::isfinite(direction[k]))
        throw std::invalid_argument("cut polygon needs strict nonzero nodes");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    if (cut.location == CellLocation2D::inside) return {dx*dy, 0.};
    if (cut.location == CellLocation2D::outside) return {};
    if (cut.status != CutCellGeometryStatus2D::regular_interface)
      throw std::invalid_argument("cut polygon needs resolved topology");
    const double x = field.x_min()+i*dx, y = field.y_min()+j*dy;
    const std::array<Point2D,4> corners{{{x,y},{x+dx,y},{x+dx,y+dy},{x,y+dy}}};
    const std::array<double,4> phi{{field.sample(i,j),field.sample(i+1,j),
                                   field.sample(i+1,j+1),field.sample(i,j+1)}};
    std::vector<CutEdgeVariation2D> crossings;
    CutAreaVariation2D result;
    const auto accumulate = [&](const Point2D a, const Point2D b,
                                const Point2D da, const Point2D db) {
      // Translate to the cell origin to reduce cancellation in the area sum.
      const Point2D u{a.x-x,a.y-y}, v{b.x-x,b.y-y};
      result.area += .5*(u.x*v.y-u.y*v.x);
      result.derivative += .5*(da.x*v.y-da.y*v.x+u.x*db.y-u.y*db.x);
    };
    for (std::size_t k = 0; k < 4; ++k)
      {
        const auto l = (k+1)%4;
        if (phi[k] < 0 && phi[l] < 0)
          accumulate(corners[k], corners[l], {}, {});
        else if ((phi[k] < 0) != (phi[l] < 0))
          {
            const auto v = cut_edge_variation_2d(corners[k], corners[l], phi[k], phi[l],
                                                 direction[k], direction[l]);
            crossings.push_back(v);
            if (phi[k] < 0) accumulate(corners[k], v.crossing, {}, v.velocity);
            else accumulate(v.crossing, corners[l], v.velocity, {});
          }
      }
    const auto velocity = [&](const Point2D p) {
      for (const auto &v : crossings)
        if (std::hypot(p.x-v.crossing.x, p.y-v.crossing.y) <= 4*cut.coordinate_tolerance)
          return v.velocity;
      throw std::runtime_error("cannot match cut polygon endpoint");
    };
    for (const auto &segment : cut.interface_segments)
      accumulate(segment.start, segment.end, velocity(segment.start), velocity(segment.end));
    return result;
  }

  struct PolygonAreaGradient2D
  {
    double area = 0.;
    std::vector<double> nodal_gradient;
  };

  /** Assemble the derivative of the straight cut-polygon area on the grid.
   * Entries use the same row-major nodal order as SampledLevelSet2D.
   */
  inline PolygonAreaGradient2D cut_polygon_area_gradient_2d(const SampledLevelSet2D &field)
  {
    PolygonAreaGradient2D result;
    result.nodal_gradient.resize(field.nx()*field.ny(), 0.);
    for (std::size_t j = 0; j < field.cells_y(); ++j)
      for (std::size_t i = 0; i < field.cells_x(); ++i)
        {
          const auto area = cut_polygon_area_variation_2d(field, i, j, {});
          result.area += area.area;
          const std::array<std::size_t,4> nodes{{j*field.nx()+i,j*field.nx()+i+1,
            (j+1)*field.nx()+i+1,(j+1)*field.nx()+i}};
          for (std::size_t k = 0; k < 4; ++k)
            {
              std::array<double,4> direction{};
              direction[k] = 1.;
              result.nodal_gradient[nodes[k]] +=
                cut_polygon_area_variation_2d(field, i, j, direction).derivative;
            }
        }
    return result;
  }

  /** Directional derivative of a fixed integrand over a cut polygon.
   * The integrand is evaluated on the straight interface. Three-point Gauss
   * quadrature is exact for a cubic integrand along each segment.
   */
  template <typename Integrand>
  double cut_polygon_integral_direction_2d(const SampledLevelSet2D &field,
    const std::size_t i, const std::size_t j, const std::array<double,4> &direction,
    const Integrand &integrand)
  {
    const auto cut = cut_cell_geometry(field, i, j, 1);
    for (std::size_t k = 0; k < 4; ++k)
      if (cut.nodes_near_zero[k] || !std::isfinite(direction[k]))
        throw std::invalid_argument("cut integral needs strict nonzero nodes");
    if (cut.location != CellLocation2D::cut) return 0.;
    if (cut.status != CutCellGeometryStatus2D::regular_interface)
      throw std::invalid_argument("cut integral needs resolved topology");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x = field.x_min()+i*dx, y = field.y_min()+j*dy;
    const std::array<Point2D,4> corners{{{x,y},{x+dx,y},{x+dx,y+dy},{x,y+dy}}};
    const std::array<double,4> phi{{field.sample(i,j),field.sample(i+1,j),
                                   field.sample(i+1,j+1),field.sample(i,j+1)}};
    std::vector<CutEdgeVariation2D> crossings;
    for (std::size_t k = 0; k < 4; ++k)
      {
        const auto l = (k+1)%4;
        if ((phi[k] < 0) != (phi[l] < 0))
          crossings.push_back(cut_edge_variation_2d(corners[k], corners[l], phi[k], phi[l],
                                                   direction[k], direction[l]));
      }
    const auto velocity = [&](const Point2D p) {
      for (const auto &v : crossings)
        if (std::hypot(p.x-v.crossing.x, p.y-v.crossing.y) <= 4*cut.coordinate_tolerance)
          return v.velocity;
      throw std::runtime_error("cannot match cut integral endpoint");
    };
    double result = 0.;
    const std::array<double,3> points{{.5*(1.-std::sqrt(3./5.)), .5,
                                       .5*(1.+std::sqrt(3./5.))}};
    const std::array<double,3> weights{{5./18., 4./9., 5./18.}};
    for (const auto &segment : cut.interface_segments)
      {
        const auto a = segment.start, b = segment.end;
        const auto da = velocity(a), db = velocity(b);
        for (std::size_t q = 0; q < points.size(); ++q)
          {
            const double t = points[q];
            const Point2D p{a.x+t*(b.x-a.x), a.y+t*(b.y-a.y)};
            const Point2D v{da.x+t*(db.x-da.x), da.y+t*(db.y-da.y)};
            // Outward normal times arclength is (dy, -dx) for this orientation.
            result += weights[q]*integrand(p)*(v.x*(b.y-a.y)-v.y*(b.x-a.x));
          }
      }
    return result;
  }
}
