#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace topd2::geometry
{
  /**
   * A point in a two-dimensional Cartesian coordinate system.
   *
   * This small geometry type is independent of deal.II so it can be used by
   * mesh-preflight and geometry-only code without constructing a triangulation.
   */
  struct Point2D
  {
    double x = 0.0;
    double y = 0.0;
  };

  enum class CellLocation2D
  {
    inside,
    cut,
    outside
  };

  /**
   * Analytic signed-distance primitive for a disk in 2D.
   *
   * The convention is negative inside, zero on the circle, and positive
   * outside. This is only a geometry primitive and corner-based cell
   * classifier: it does not clip cells, compute cut-cell measures, create
   * interface quadrature, or provide cut-cell PDE support.
   */
  class ImplicitCircle2D
  {
  public:
    ImplicitCircle2D(const Point2D center, const double radius)
      : center_(center), radius_(radius)
    {
      if (!std::isfinite(center_.x) || !std::isfinite(center_.y) ||
          !std::isfinite(radius_) || radius_ <= 0.0)
        throw std::invalid_argument(
          "implicit circle center must be finite and radius must be positive");
    }

    const Point2D &center() const noexcept
    {
      return center_;
    }

    double radius() const noexcept
    {
      return radius_;
    }

    double signed_distance(const Point2D point) const
    {
      if (!std::isfinite(point.x) || !std::isfinite(point.y))
        throw std::invalid_argument("implicit circle query point must be finite");
      return std::hypot(point.x - center_.x, point.y - center_.y) - radius_;
    }

    /**
     * Classify an axis-aligned rectangular cell against the disk.
     *
     * Uses exact Euclidean distance extrema between a point and a rectangle:
     * the closest point is obtained by clamping the circle center to the cell,
     * and the farthest point is one of its four corners. A scale-aware
     * floating-point tolerance leaves near-tangent/ambiguous cells in the cut
     * class. This detects a disk enclosed in a cell or a circle crossing the
     * cell even when all corners are outside.
     *
     * This is only an intersection classifier. It does not clip cells, compute
     * cut-cell measures, create interface quadrature, or provide cut-cell PDE
     * support.
     */
    CellLocation2D classify_cell(const double x_min,
                                 const double x_max,
                                 const double y_min,
                                 const double y_max) const
    {
      if (!std::isfinite(x_min) || !std::isfinite(x_max) ||
          !std::isfinite(y_min) || !std::isfinite(y_max) ||
          !(x_min < x_max) || !(y_min < y_max))
        throw std::invalid_argument(
          "implicit circle cell bounds must be finite and strictly ordered");

      const std::array<Point2D, 4> corners = {{{x_min, y_min},
                                               {x_max, y_min},
                                               {x_max, y_max},
                                               {x_min, y_max}}};
      const double coordinate_scale = std::max(
        {1.0,
         std::abs(center_.x),
         std::abs(center_.y),
         std::abs(x_min),
         std::abs(x_max),
         std::abs(y_min),
         std::abs(y_max),
         radius_});
      const double zero_tolerance =
        32.0 * std::numeric_limits<double>::epsilon() * coordinate_scale;

      double farthest_distance = 0.0;
      for (const Point2D corner : corners)
        farthest_distance =
          std::max(farthest_distance,
                   std::hypot(corner.x - center_.x, corner.y - center_.y));

      const double closest_x = std::clamp(center_.x, x_min, x_max);
      const double closest_y = std::clamp(center_.y, y_min, y_max);
      const double closest_distance =
        std::hypot(closest_x - center_.x, closest_y - center_.y);

      if (farthest_distance < radius_ - zero_tolerance)
        return CellLocation2D::inside;
      if (closest_distance > radius_ + zero_tolerance)
        return CellLocation2D::outside;
      return CellLocation2D::cut;
    }

  private:
    Point2D center_;
    double  radius_;
  };
} // namespace topd2::geometry
