#pragma once

#include "LevelSetReinitialization2D.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2::geometry
{
  struct VolumeControlledLevelSetUpdate2D
  {
    SampledLevelSet2D level_set;
    double volume_correction_speed = 0.0;
    double area_before = 0.0;
    double area_after = 0.0;
  };

  // Subtract a resolved disk from the negative domain. Require all cells
  // intersecting the disk to be strictly inside the original domain.
  inline SampledLevelSet2D seed_circular_void_2d(
    const SampledLevelSet2D &field, const Point2D center, const double radius)
  {
    if (!std::isfinite(center.x) || !std::isfinite(center.y) ||
        !std::isfinite(radius) || !(radius > 0.) ||
        center.x-radius <= field.x_min() || center.x+radius >= field.x_max() ||
        center.y-radius <= field.y_min() || center.y+radius >= field.y_max())
      throw std::invalid_argument("hole must lie strictly inside grid bounds");

    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    for (std::size_t j=0; j<field.cells_y(); ++j)
      for (std::size_t i=0; i<field.cells_x(); ++i)
        {
          const double x = field.x_min()+i*dx, y = field.y_min()+j*dy;
          const double near_x = std::clamp(center.x,x,x+dx);
          const double near_y = std::clamp(center.y,y,y+dy);
          if (std::hypot(near_x-center.x,near_y-center.y) <= radius &&
              field.classify_cell(i,j) != CellLocation2D::inside)
            throw std::invalid_argument("hole intersects or approaches an existing boundary");
        }

    std::vector<double> values;
    values.reserve(field.nx()*field.ny());
    bool resolved = false;
    for (std::size_t j=0; j<field.ny(); ++j)
      for (std::size_t i=0; i<field.nx(); ++i)
        {
          const double disk = radius-std::hypot(field.x_min()+i*dx-center.x,
                                                field.y_min()+j*dy-center.y);
          const double value = std::max(field.sample(i,j),disk);
          if (value == 0.) throw std::invalid_argument("hole touches a grid node");
          resolved |= value > 0. && field.sample(i,j) < 0.;
          values.push_back(value);
        }
    if (!resolved) throw std::invalid_argument("hole is unresolved on this grid");

    // Preserve the interpolated values on every existing interface cell.
    for (std::size_t j=0; j<field.cells_y(); ++j)
      for (std::size_t i=0; i<field.cells_x(); ++i)
        if (field.classify_cell(i,j) == CellLocation2D::cut)
          for (std::size_t dj=0; dj<2; ++dj)
            for (std::size_t di=0; di<2; ++di)
              if (values[(j+dj)*field.nx()+i+di] != field.sample(i+di,j+dj))
                throw std::invalid_argument("hole changes an existing interface cell");
    return SampledLevelSet2D(field.x_min(),field.x_max(),field.y_min(),field.y_max(),
                             field.nx(),field.ny(),std::move(values));
  }

  namespace internal
  {
    inline void validate_normal_speed_2d(
      const SampledLevelSet2D &level_set,
      const std::vector<double> &nodal_speed)
    {
      if (nodal_speed.size() != level_set.nx() * level_set.ny())
        throw std::invalid_argument(
          "normal speed must have one value per level-set node");
      for (const double speed : nodal_speed)
        if (!std::isfinite(speed))
          throw std::invalid_argument("normal speed values must be finite");
    }

    inline double sampled_inside_area_2d(
      const SampledLevelSet2D &field,
      const std::size_t samples_per_axis)
    {
      const double dx = (field.x_max() - field.x_min()) /
                        static_cast<double>(field.cells_x());
      const double dy = (field.y_max() - field.y_min()) /
                        static_cast<double>(field.cells_y());
      double area = 0.0;
      for (std::size_t j = 0; j < field.cells_y(); ++j)
        for (std::size_t i = 0; i < field.cells_x(); ++i)
          area += field.negative_fraction(i, j, samples_per_axis) * dx * dy;
      return area;
    }
  }

  /** First shape derivative of enclosed area for an outward nodal speed.
   *
   * Speed is bilinearly interpolated from a row-major nodal array. The
   * derivative is integrated on the checked piecewise-linear interface as
   * `dA/dt = integral_boundary(speed ds)`. This verifies the area functional,
   * not the shape derivative of a PDE response.
   */
  inline double enclosed_area_shape_derivative_2d(
    const SampledLevelSet2D &level_set,
    const std::vector<double> &nodal_outward_speed,
    const std::size_t area_samples_per_axis = 32)
  {
    internal::validate_normal_speed_2d(level_set, nodal_outward_speed);
    const auto domain = make_cut_cell_domain_2d(
      level_set, area_samples_per_axis);
    if (domain.interface_segments.empty())
      throw std::invalid_argument(
        "cannot differentiate area without an interface");
    const SampledLevelSet2D speed_field(
      level_set.x_min(), level_set.x_max(), level_set.y_min(),
      level_set.y_max(), level_set.nx(), level_set.ny(),
      nodal_outward_speed);
    double derivative = 0.0;
    for (const auto &tagged : domain.interface_segments)
      for (const auto &q : tagged.geometry.quadrature)
        derivative += speed_field.signed_distance(q.point) * q.weight;
    return derivative;
  }

  /** Apply one explicit normal-speed step with a scalar area correction.
   *
   * Nodal values are updated by `phi_new = phi - dt*(speed-lambda)*|grad phi|`.
   * The gradient norm uses centered nodal differences and one-sided
   * differences at the box boundary. Positive speed points outward because
   * negative level-set values denote the interior. Bisection chooses lambda to match `target_area` under the same
   * deterministic midpoint area estimator. The result is not reinitialized;
   * callers may apply `reinitialize_signed_distance_2d` afterward.
   */
  inline VolumeControlledLevelSetUpdate2D
  advance_level_set_preserving_area_2d(
    const SampledLevelSet2D &level_set,
    const std::vector<double> &nodal_outward_speed,
    const double time_step,
    const double target_area,
    const std::size_t area_samples_per_axis = 16,
    const unsigned int bisection_iterations = 56)
  {
    internal::validate_normal_speed_2d(level_set, nodal_outward_speed);
    if (!std::isfinite(time_step) || time_step <= 0.0 ||
        !std::isfinite(target_area) ||
        area_samples_per_axis == 0 || area_samples_per_axis > 256 ||
        bisection_iterations == 0 || bisection_iterations > 128)
      throw std::invalid_argument("invalid level-set update controls");

    const double box_area = (level_set.x_max() - level_set.x_min()) *
                            (level_set.y_max() - level_set.y_min());
    if (target_area < 0.0 || target_area > box_area)
      throw std::invalid_argument("target area lies outside the background box");

    double maximum_magnitude = 0.0;
    double maximum_field_magnitude = 0.0;
    for (std::size_t j = 0; j < level_set.ny(); ++j)
      for (std::size_t i = 0; i < level_set.nx(); ++i)
        {
          const std::size_t k = j * level_set.nx() + i;
          maximum_magnitude = std::max(
            maximum_magnitude, std::abs(nodal_outward_speed[k]));
          maximum_field_magnitude = std::max(
            maximum_field_magnitude, std::abs(level_set.sample(i, j)));
        }
    const double bracket = maximum_magnitude +
                           maximum_field_magnitude / time_step + 1.0;

    // The input may be a sampled contour rather than an exact signed
    // distance. The Hamilton-Jacobi factor keeps speed in physical units.
    const double dx = (level_set.x_max()-level_set.x_min()) / level_set.cells_x();
    const double dy = (level_set.y_max()-level_set.y_min()) / level_set.cells_y();
    std::vector<double> gradient_norm(nodal_outward_speed.size());
    for (std::size_t j = 0; j < level_set.ny(); ++j)
      for (std::size_t i = 0; i < level_set.nx(); ++i)
        {
          const auto il = i ? i-1 : i;
          const auto ir = std::min(i+1, level_set.nx()-1);
          const auto jb = j ? j-1 : j;
          const auto jt = std::min(j+1, level_set.ny()-1);
          const double gx = (level_set.sample(ir,j)-level_set.sample(il,j))/((ir-il)*dx);
          const double gy = (level_set.sample(i,jt)-level_set.sample(i,jb))/((jt-jb)*dy);
          gradient_norm[j*level_set.nx()+i] = std::hypot(gx, gy);
        }

    auto make_candidate = [&](const double correction) {
      std::vector<double> values;
      values.reserve(nodal_outward_speed.size());
      for (std::size_t j = 0; j < level_set.ny(); ++j)
        for (std::size_t i = 0; i < level_set.nx(); ++i)
          {
            const std::size_t k = j * level_set.nx() + i;
            values.push_back(level_set.sample(i, j) - time_step *
              (nodal_outward_speed[k] - correction) * gradient_norm[k]);
          }
      return SampledLevelSet2D(
        level_set.x_min(), level_set.x_max(), level_set.y_min(),
        level_set.y_max(), level_set.nx(), level_set.ny(),
        std::move(values));
    };

    double lower = -bracket;
    double upper = bracket;
    double area_lower = internal::sampled_inside_area_2d(
      make_candidate(lower), area_samples_per_axis);
    double area_upper = internal::sampled_inside_area_2d(
      make_candidate(upper), area_samples_per_axis);
    if (target_area > area_lower + 1e-12 * box_area ||
        target_area < area_upper - 1e-12 * box_area)
      throw std::runtime_error(
        "area correction could not bracket the requested target");

    for (unsigned int iteration = 0; iteration < bisection_iterations;
         ++iteration)
      {
        const double middle = 0.5 * (lower + upper);
        const auto candidate = make_candidate(middle);
        const double area = internal::sampled_inside_area_2d(
          candidate, area_samples_per_axis);
        if (area > target_area)
          lower = middle;
        else
          upper = middle;
      }

    const double correction = 0.5 * (lower + upper);
    auto result = make_candidate(correction);
    VolumeControlledLevelSetUpdate2D update{
      std::move(result), correction,
      internal::sampled_inside_area_2d(level_set, area_samples_per_axis), 0.0};
    update.area_after = internal::sampled_inside_area_2d(
      update.level_set, area_samples_per_axis);
    return update;
  }
}
