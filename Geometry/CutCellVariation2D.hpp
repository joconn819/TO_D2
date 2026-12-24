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
}
