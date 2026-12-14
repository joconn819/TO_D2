#pragma once

#include "ImplicitCircle2D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2::geometry
{
  /**
   * A rectangular nodal sample of a 2D signed-distance-like field.
   *
   * Samples are stored row-major, with x varying fastest: `values[j * nx + i]`.
   * Negative values denote the inside of the represented domain, positive
   * values the outside. Queries use bilinear interpolation and its analytic
   * piecewise gradient; cell cut fractions use deterministic midpoint
   * sampling of that interpolant.
   *
   * This is a geometry utility only. It does not construct cut cells,
   * interface quadrature, boundary tags, or PDE/optimization operators.
   */
  class SampledLevelSet2D
  {
  public:
    SampledLevelSet2D(const double x_min,
                      const double x_max,
                      const double y_min,
                      const double y_max,
                      const std::size_t nx,
                      const std::size_t ny,
                      std::vector<double> values)
      : x_min_(x_min)
      , x_max_(x_max)
      , y_min_(y_min)
      , y_max_(y_max)
      , nx_(nx)
      , ny_(ny)
      , values_(std::move(values))
    {
      if (!std::isfinite(x_min_) || !std::isfinite(x_max_) ||
          !std::isfinite(y_min_) || !std::isfinite(y_max_) ||
          !(x_min_ < x_max_) || !(y_min_ < y_max_))
        throw std::invalid_argument(
          "sampled level-set bounds must be finite and strictly ordered");
      if (nx_ < 2 || ny_ < 2 ||
          nx_ > std::numeric_limits<std::size_t>::max() / ny_ ||
          values_.size() != nx_ * ny_)
        throw std::invalid_argument(
          "sampled level-set dimensions must match at least a 2 by 2 grid");
      for (const double value : values_)
        if (!std::isfinite(value))
          throw std::invalid_argument(
            "sampled level-set values must all be finite");
    }

    std::size_t nx() const noexcept { return nx_; }
    std::size_t ny() const noexcept { return ny_; }
    std::size_t cells_x() const noexcept { return nx_ - 1; }
    std::size_t cells_y() const noexcept { return ny_ - 1; }
    double x_min() const noexcept { return x_min_; }
    double x_max() const noexcept { return x_max_; }
    double y_min() const noexcept { return y_min_; }
    double y_max() const noexcept { return y_max_; }

    double sample(const std::size_t i, const std::size_t j) const
    {
      if (i >= nx_ || j >= ny_)
        throw std::out_of_range("sampled level-set node index is out of range");
      return values_[index(i, j)];
    }

    double signed_distance(const Point2D point) const
    {
      const auto cell = query_cell(point);
      const auto v = cell_values(cell.first, cell.second);
      const double tx = cell_coordinate(point.x, x_min_, x_max_, nx_, cell.first);
      const double ty = cell_coordinate(point.y, y_min_, y_max_, ny_, cell.second);
      return interpolate(v, tx, ty);
    }

    /** Piecewise analytic gradient of the bilinear interpolant. */
    Point2D gradient(const Point2D point) const
    {
      const auto cell = query_cell(point);
      const auto v = cell_values(cell.first, cell.second);
      const double tx = cell_coordinate(point.x, x_min_, x_max_, nx_, cell.first);
      const double ty = cell_coordinate(point.y, y_min_, y_max_, ny_, cell.second);
      const double dx = (x_max_ - x_min_) / static_cast<double>(nx_ - 1);
      const double dy = (y_max_ - y_min_) / static_cast<double>(ny_ - 1);
      const double dphi_dtx = (1.0 - ty) * (v[1] - v[0]) +
                              ty * (v[3] - v[2]);
      const double dphi_dty = (1.0 - tx) * (v[2] - v[0]) +
                              tx * (v[3] - v[1]);
      return {dphi_dtx / dx, dphi_dty / dy};
    }

    /**
     * Classify one background cell from the extrema of its bilinear
     * interpolant. A bilinear function reaches its extrema on the rectangle's
     * boundary, so the four nodal values suffice. Values near zero are kept in
     * the cut class using a scale-aware roundoff tolerance.
     */
    CellLocation2D classify_cell(const std::size_t i,
                                 const std::size_t j) const
    {
      const auto v = cell_values(i, j);
      double scale = 1.0;
      for (double value : v)
        scale = std::max(scale, std::abs(value));
      const double tolerance =
        32.0 * std::numeric_limits<double>::epsilon() * scale;
      const bool all_inside = std::all_of(
        v.begin(), v.end(), [tolerance](double value) {
          return value < -tolerance;
        });
      if (all_inside)
        return CellLocation2D::inside;
      const bool all_outside = std::all_of(
        v.begin(), v.end(), [tolerance](double value) {
          return value > tolerance;
        });
      return all_outside ? CellLocation2D::outside : CellLocation2D::cut;
    }

    /**
     * Return the approximate fraction of a cell where the bilinear field is
     * negative. `samples_per_axis` midpoint samples are used per direction;
     * this is a geometric preview estimate, not a cut-cell integration rule.
     */
    double negative_fraction(const std::size_t i,
                            const std::size_t j,
                            const std::size_t samples_per_axis = 64) const
    {
      const auto v = cell_values(i, j);
      if (samples_per_axis == 0 || samples_per_axis > 4096)
        throw std::invalid_argument(
          "sampled level-set fraction sampling count must be in [1,4096]");
      const auto location = classify_cell(i, j);
      if (location == CellLocation2D::inside)
        return 1.0;
      if (location == CellLocation2D::outside)
        return 0.0;

      std::size_t inside = 0;
      for (std::size_t sy = 0; sy < samples_per_axis; ++sy)
        for (std::size_t sx = 0; sx < samples_per_axis; ++sx)
          {
            const double tx = (static_cast<double>(sx) + 0.5) /
                              static_cast<double>(samples_per_axis);
            const double ty = (static_cast<double>(sy) + 0.5) /
                              static_cast<double>(samples_per_axis);
            if (interpolate(v, tx, ty) < 0.0)
              ++inside;
          }
      const double count = static_cast<double>(samples_per_axis);
      return static_cast<double>(inside) / (count * count);
    }

    /**
     * Find zero crossings on the four cell edges in counterclockwise order.
     * Each returned point is unique, including crossings exactly at a shared
     * cell vertex. A level-set edge that is identically zero contributes its
     * two endpoints. The returned geometry follows the piecewise bilinear
     * sampled field and is not an interface mesh.
     */
    std::vector<Point2D> cell_edge_zero_crossings(const std::size_t i,
                                                  const std::size_t j) const
    {
      const auto v = cell_values(i, j);
      const double dx = (x_max_ - x_min_) / static_cast<double>(nx_ - 1);
      const double dy = (y_max_ - y_min_) / static_cast<double>(ny_ - 1);
      const double x0 = x_min_ + static_cast<double>(i) * dx;
      const double y0 = y_min_ + static_cast<double>(j) * dy;
      const Point2D p[4] = {{x0, y0}, {x0 + dx, y0},
                            {x0 + dx, y0 + dy}, {x0, y0 + dy}};
      const double phi[4] = {v[0], v[1], v[3], v[2]};
      double scale = 1.0;
      for (double value : phi)
        scale = std::max(scale, std::abs(value));
      const double value_tolerance =
        32.0 * std::numeric_limits<double>::epsilon() * scale;
      const double coordinate_scale = std::max(
        {1.0, std::abs(x_min_), std::abs(x_max_),
         std::abs(y_min_), std::abs(y_max_)});
      const double coordinate_tolerance =
        32.0 * std::numeric_limits<double>::epsilon() * coordinate_scale;
      std::vector<Point2D> points;
      const auto add_unique = [&points, coordinate_tolerance](const Point2D point) {
        for (const auto existing : points)
          if (std::hypot(existing.x - point.x, existing.y - point.y) <=
              coordinate_tolerance)
            return;
        points.push_back(point);
      };
      for (std::size_t edge = 0; edge < 4; ++edge)
        {
          const std::size_t next = (edge + 1) % 4;
          const double a = phi[edge];
          const double b = phi[next];
          if (std::abs(a) <= value_tolerance)
            add_unique(p[edge]);
          if (std::abs(b) <= value_tolerance)
            add_unique(p[next]);
          if ((a < -value_tolerance && b > value_tolerance) ||
              (a > value_tolerance && b < -value_tolerance))
            {
              const double fraction = a / (a - b);
              add_unique({p[edge].x + fraction * (p[next].x - p[edge].x),
                          p[edge].y + fraction * (p[next].y - p[edge].y)});
            }
        }
      return points;
    }

  private:
    std::size_t index(const std::size_t i, const std::size_t j) const noexcept
    {
      return j * nx_ + i;
    }

    std::array<double, 4> cell_values(const std::size_t i,
                                      const std::size_t j) const
    {
      if (i >= nx_ - 1 || j >= ny_ - 1)
        throw std::out_of_range("sampled level-set cell index is out of range");
      return {{values_[index(i, j)], values_[index(i + 1, j)],
               values_[index(i, j + 1)], values_[index(i + 1, j + 1)]}};
    }

    std::pair<std::size_t, std::size_t> query_cell(const Point2D point) const
    {
      if (!std::isfinite(point.x) || !std::isfinite(point.y) ||
          point.x < x_min_ || point.x > x_max_ ||
          point.y < y_min_ || point.y > y_max_)
        throw std::out_of_range(
          "sampled level-set query must be finite and inside its bounds");
      const double gx = (point.x - x_min_) /
                        (x_max_ - x_min_) * static_cast<double>(nx_ - 1);
      const double gy = (point.y - y_min_) /
                        (y_max_ - y_min_) * static_cast<double>(ny_ - 1);
      return {std::min(static_cast<std::size_t>(gx), nx_ - 2),
              std::min(static_cast<std::size_t>(gy), ny_ - 2)};
    }

    static double cell_coordinate(const double value,
                                  const double lower,
                                  const double upper,
                                  const std::size_t count,
                                  const std::size_t cell)
    {
      const double spacing = (upper - lower) /
                             static_cast<double>(count - 1);
      return std::clamp((value - (lower + static_cast<double>(cell) * spacing)) /
                          spacing,
                        0.0, 1.0);
    }

    static double interpolate(const std::array<double, 4> &v,
                              const double tx,
                              const double ty)
    {
      return (1.0 - tx) * (1.0 - ty) * v[0] +
             tx * (1.0 - ty) * v[1] +
             (1.0 - tx) * ty * v[2] + tx * ty * v[3];
    }

    double x_min_;
    double x_max_;
    double y_min_;
    double y_max_;
    std::size_t nx_;
    std::size_t ny_;
    std::vector<double> values_;
  };
} // namespace topd2::geometry
