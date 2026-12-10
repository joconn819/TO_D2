#pragma once

namespace topd2
{
  enum class OptimizerType
  {
    optimality_criteria,
    moving_asymptotes,
    gcmma,
    bidirectional_evolution,
    connected_bidirectional_evolution,
    sand_sqp
  };

  inline constexpr bool is_beso_optimizer(const OptimizerType optimizer)
  {
    return optimizer == OptimizerType::bidirectional_evolution ||
           optimizer == OptimizerType::connected_bidirectional_evolution;
  }
}
