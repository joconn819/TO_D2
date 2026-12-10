#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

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
   * outside. This header provides geometry primitives only; it does not clip
   * cells, create interface quadrature, or integrate with PDE/optimization
   * code.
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
     * This method only classifies the intersection. `area_fraction` computes
     * the corresponding geometric material area, but neither method clips
     * cells, creates interface quadrature, or provides cut-cell PDE support.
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

    /**
     * Return the fraction of an axis-aligned rectangle covered by the disk.
     *
     * Circular-segment integrals are evaluated analytically in long double,
     * splitting at every circle/rectangle-edge intersection so the active
     * clipped boundary is constant on each interval. Full-inside and
     * full-outside cases return exactly one and zero. The result is clamped to
     * [0,1] to absorb final-rounding noise. This geometric measure is not
     * cut-cell quadrature and has no PDE or optimization integration.
     */
    double area_fraction(const double x_min,
                         const double x_max,
                         const double y_min,
                         const double y_max) const
    {
      validate_cell(x_min, x_max, y_min, y_max);
      const CellLocation2D location =
        classify_cell(x_min, x_max, y_min, y_max);
      if (location == CellLocation2D::inside)
        return 1.0;
      if (location == CellLocation2D::outside)
        return 0.0;

      using Real = long double;
      const Real radius = static_cast<Real>(radius_);
      const Real x_lower = static_cast<Real>(x_min) - center_.x;
      const Real x_upper = static_cast<Real>(x_max) - center_.x;
      const Real y_lower = static_cast<Real>(y_min) - center_.y;
      const Real y_upper = static_cast<Real>(y_max) - center_.y;
      const Real radius_squared = radius * radius;

      std::vector<Real> breaks{x_lower, x_upper};
      add_x_intersections(y_lower, radius, x_lower, x_upper, breaks);
      add_x_intersections(y_upper, radius, x_lower, x_upper, breaks);
      std::sort(breaks.begin(), breaks.end());
      breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());

      Real area = 0.0L;
      for (std::size_t i = 1; i < breaks.size(); ++i)
        {
          const Real a = breaks[i - 1];
          const Real b = breaks[i];
          if (!(a < b))
            continue;
          const Real midpoint = a + (b - a) / 2.0L;
          const Real midpoint_squared = midpoint * midpoint;
          if (midpoint_squared >= radius_squared)
            continue;

          const Real midpoint_height =
            std::sqrt(std::max(0.0L, radius_squared - midpoint_squared));
          const Real clipped_lower = std::max(y_lower, -midpoint_height);
          const Real clipped_upper = std::min(y_upper, midpoint_height);
          if (!(clipped_lower < clipped_upper))
            continue;

          const Real height_integral =
            circle_height_antiderivative(b, radius, radius_squared) -
            circle_height_antiderivative(a, radius, radius_squared);
          const Real width = b - a;
          const bool upper_is_circle = midpoint_height < y_upper;
          const bool lower_is_circle = -midpoint_height > y_lower;
          const Real upper_integral = upper_is_circle ? height_integral :
                                                        y_upper * width;
          const Real lower_integral = lower_is_circle ? -height_integral :
                                                        y_lower * width;
          area += upper_integral - lower_integral;
        }

      const Real rectangle_area =
        (static_cast<Real>(x_max) - static_cast<Real>(x_min)) *
        (static_cast<Real>(y_max) - static_cast<Real>(y_min));
      if (!(rectangle_area > 0.0L) || !std::isfinite(rectangle_area))
        throw std::invalid_argument("implicit circle cell area is not finite");
      const Real fraction = area / rectangle_area;
      return static_cast<double>(std::clamp(fraction, 0.0L, 1.0L));
    }

  private:
    static void validate_cell(const double x_min,
                              const double x_max,
                              const double y_min,
                              const double y_max)
    {
      if (!std::isfinite(x_min) || !std::isfinite(x_max) ||
          !std::isfinite(y_min) || !std::isfinite(y_max) ||
          !(x_min < x_max) || !(y_min < y_max))
        throw std::invalid_argument(
          "implicit circle cell bounds must be finite and strictly ordered");
    }

    static long double circle_height_antiderivative(
      const long double x,
      const long double radius,
      const long double radius_squared)
    {
      const long double normalized =
        std::clamp(x / radius, -1.0L, 1.0L);
      const long double height =
        std::sqrt(std::max(0.0L, radius_squared - x * x));
      return 0.5L * (x * height + radius_squared * std::asin(normalized));
    }

    static void add_x_intersections(const long double y,
                                    const long double radius,
                                    const long double x_lower,
                                    const long double x_upper,
                                    std::vector<long double> &breaks)
    {
      if (std::abs(y) > radius)
        return;
      const long double radicand =
        std::max(0.0L, radius * radius - y * y);
      const long double offset = std::sqrt(radicand);
      if (-offset > x_lower && -offset < x_upper)
        breaks.push_back(-offset);
      if (offset > x_lower && offset < x_upper)
        breaks.push_back(offset);
    }

    Point2D center_;
    double  radius_;
  };
} // namespace topd2::geometry
