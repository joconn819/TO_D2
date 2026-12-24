#pragma once

#include "CutCellVariation2D.hpp"

#include <numeric>

namespace topd2::geometry
{
  struct PolygonAreaDescentStep2D
  {
    SampledLevelSet2D level_set;
    double area_before;
    double area_after;
    double objective_direction;
    double area_correction;
  };

  // Project a nodal descent direction onto the polygon-area tangent, then
  // correct its finite-step area along the initial area gradient. The caller
  // evaluates the PDE objective and can reduce the step when needed.
  inline PolygonAreaDescentStep2D polygon_area_descent_step_2d(
    const SampledLevelSet2D &field, const std::vector<double> &objective_gradient,
    const double step, const std::vector<bool> &movable = {})
  {
    const std::size_t count = field.nx()*field.ny();
    if (objective_gradient.size() != count || (!movable.empty() && movable.size() != count) ||
        !(step > 0.) || !std::isfinite(step))
      throw std::invalid_argument("invalid polygon descent controls");
    const auto area = cut_polygon_area_gradient_2d(field);
    std::vector<double> tangent(count), normal(count), original(count);
    double norm = 0., product = 0., slope = 0.;
    for (std::size_t k = 0; k < count; ++k)
      {
        if (!std::isfinite(objective_gradient[k]))
          throw std::invalid_argument("nonfinite polygon objective gradient");
        original[k] = field.sample(k%field.nx(),k/field.nx());
        normal[k] = movable.empty() || movable[k] ? area.nodal_gradient[k] : 0.;
        tangent[k] = movable.empty() || movable[k] ? -objective_gradient[k] : 0.;
        norm += normal[k]*normal[k];
        product += tangent[k]*normal[k];
      }
    if (!(norm > 0.) || !std::isfinite(norm))
      throw std::invalid_argument("polygon area has no movable gradient");
    for (std::size_t k = 0; k < count; ++k)
      {
        tangent[k] -= product/norm*normal[k];
        slope += objective_gradient[k]*tangent[k];
      }
    const auto candidate = [&](const double correction) {
      std::vector<double> values(count);
      for (std::size_t k = 0; k < count; ++k)
        {
          values[k] = original[k] + step*tangent[k] + correction*normal[k];
          if (!std::isfinite(values[k]) || (values[k] < 0.) != (original[k] < 0.) || values[k] == 0.)
            throw std::runtime_error("polygon descent crossed a nodal topology change");
        }
      return SampledLevelSet2D(field.x_min(),field.x_max(),field.y_min(),field.y_max(),
                               field.nx(),field.ny(),std::move(values));
    };
    double correction = 0.;
    for (unsigned int iteration = 0; iteration < 16; ++iteration)
      {
        auto next = candidate(correction);
        const auto next_area = cut_polygon_area_gradient_2d(next);
        const double error = next_area.area-area.area;
        const double box_area = (field.x_max()-field.x_min())*(field.y_max()-field.y_min());
        if (std::abs(error) <= 1e-13*box_area)
          return {std::move(next),area.area,next_area.area,slope,correction};
        double derivative = 0.;
        for (std::size_t k = 0; k < count; ++k)
          derivative += next_area.nodal_gradient[k]*normal[k];
        if (!(std::abs(derivative) > 0.) || !std::isfinite(derivative))
          break;
        correction -= error/derivative;
      }
    throw std::runtime_error("polygon area correction did not converge");
  }
}
