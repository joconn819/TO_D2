#pragma once

#include "MovingAsymptotes.hpp"
#include "OptimalityCriteria.hpp"
#include "OptimizerCapabilities.hpp"
#include "OptimizerType.hpp"

#include <stdexcept>

namespace topd2
{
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
