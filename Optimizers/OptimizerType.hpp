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
    sand_sqp,
    evolutionary_structural_optimization
  };

  inline constexpr bool is_beso_optimizer(const OptimizerType optimizer)
  {
    return optimizer == OptimizerType::bidirectional_evolution ||
           optimizer == OptimizerType::connected_bidirectional_evolution;
  }

  inline constexpr bool is_binary_design_optimizer(
    const OptimizerType optimizer)
  {
    return is_beso_optimizer(optimizer) ||
           optimizer == OptimizerType::evolutionary_structural_optimization;
  }
}
