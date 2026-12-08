#pragma once

#include "MovingAsymptotes.hpp"
#include "ConstrainedMovingAsymptotes.hpp"
#include "OptimalityCriteria.hpp"
#include "OptimizerCapabilities.hpp"
#include "OptimizerType.hpp"

#include <stdexcept>
#include <vector>

namespace topd2
{
  template <typename ExecutionSpace, typename DesignView>
  void update_design_with_constraints(
    const OptimizerType optimizer_type,
    ConstrainedMovingAsymptotes<ExecutionSpace> &moving_asymptotes,
    const DesignView &design,
    const DesignView &objective_gradient,
    const typename ConstrainedMovingAsymptotes<ExecutionSpace>::ConstraintGradientView
      &constraint_gradients,
    const std::vector<double> &constraint_values,
    const DesignView &updated,
    const double move_limit,
    const double lower_bound,
    const double upper_bound)
  {
    validate_optimizer_request(optimizer_type,
                               OptimizationFormulation::nand,
                               constraint_values.size(),
                               0,
                               true,
                               false);
    if (optimizer_type != OptimizerType::moving_asymptotes)
      throw std::invalid_argument(
        "response constraints currently require the MMA optimizer");
    moving_asymptotes.update(design,
                             objective_gradient,
                             constraint_gradients,
                             constraint_values,
                             updated,
                             move_limit,
                             lower_bound,
                             upper_bound);
  }

  template <typename ExecutionSpace, typename DesignView>
  void update_design(OptimizerType optimizer_type,
                     OptimalityCriteria<ExecutionSpace> &optimality_criteria,
                     MovingAsymptotes<ExecutionSpace> &moving_asymptotes,
                     const DesignView &design,
                     const DesignView &objective_gradient,
                     const DesignView &volume_gradient,
                     const DesignView &updated,
                     const double maximum_volume,
                     const double move_limit,
                     const double lower_bound,
                     const double upper_bound)
  {
    validate_optimizer_request(optimizer_type,
                               OptimizationFormulation::nand,
                               1,
                               0,
                               true,
                               true);
    if (optimizer_type == OptimizerType::optimality_criteria)
      optimality_criteria.update(design,
                                 objective_gradient,
                                 volume_gradient,
                                 updated,
                                 maximum_volume,
                                 move_limit,
                                 lower_bound,
                                 upper_bound);
    else if (optimizer_type == OptimizerType::moving_asymptotes)
      moving_asymptotes.update(design,
                               objective_gradient,
                               volume_gradient,
                               updated,
                               maximum_volume,
                               move_limit,
                               lower_bound,
                               upper_bound);
    else
      throw std::invalid_argument("unsupported optimizer type");
  }
}
