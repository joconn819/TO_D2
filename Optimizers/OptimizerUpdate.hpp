#pragma once

#include "MovingAsymptotes.hpp"
#include "BidirectionalEvolution.hpp"
#include "ConnectedBidirectionalEvolution.hpp"
#include "ConstrainedMovingAsymptotes.hpp"
#include "EvolutionaryStructuralOptimization.hpp"
#include "GCMMA.hpp"
#include "NandVolumeAdapters.hpp"
#include "OptimalityCriteria.hpp"
#include "OptimizerCapabilities.hpp"
#include "OptimizerType.hpp"

#include <stdexcept>
#include <cmath>
#include <vector>

namespace topd2
{
  template <typename ExecutionSpace, typename DesignView>
  void update_design_with_gcmma(
    GCMMA<ExecutionSpace> &gcmma,
    const DesignView &design,
    const DesignView &objective_gradient,
    const DesignView &volume_gradient,
    const DesignView &updated,
    const double current_objective,
    const double maximum_volume,
    const double move_limit,
    const double lower_bound,
    const double upper_bound,
    const typename GCMMA<ExecutionSpace>::ObjectiveEvaluator &evaluate_objective)
  {
    validate_optimizer_request(OptimizerType::gcmma,
                               OptimizationFormulation::nand,
                               1,
                               0,
                               true,
                               true);
    gcmma.update(design,
                 objective_gradient,
                 volume_gradient,
                 updated,
                 current_objective,
                 maximum_volume,
                 move_limit,
                 lower_bound,
                 upper_bound,
                 evaluate_objective);
  }

  inline void validate_optimizer_design_mapping(
    const OptimizerType optimizer_type,
    const double filter_radius,
    const bool sensitivity_filter,
    const bool projection_enabled,
    const bool regularization_enabled,
    const double minimum_density,
    const bool linear_material_law)
  {
    if (is_binary_design_optimizer(optimizer_type) &&
        (!std::isfinite(filter_radius) || filter_radius < 0.0 ||
         (filter_radius != 0.0 && !sensitivity_filter) || projection_enabled ||
         regularization_enabled || minimum_density != 0.0 ||
         !linear_material_law))
      throw std::invalid_argument(
        "binary evolutionary optimizers currently require identity or one-field sensitivity mapping, linear material interpolation, no projection or regularization, and minimum_density=0");
  }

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
                     BidirectionalEvolution<ExecutionSpace> &bidirectional_evolution,
                     const DesignView &design,
                     const DesignView &objective_gradient,
                     const DesignView &volume_gradient,
                     const DesignView &updated,
                     const double maximum_volume,
                     const double move_limit,
                     const double lower_bound,
                     const double upper_bound,
                     ConnectedBidirectionalEvolution<ExecutionSpace> *connected_beso =
                       nullptr,
                     const unsigned int cells_x = 0,
                     const unsigned int cells_y = 0,
                     const double maximum_addition_ratio = -1.0,
                     const double swap_budget_ratio = 0.0,
                     const unsigned int swap_tabu_updates = 0,
                     const unsigned int maximum_member_width_cells = 0,
                     const double maximum_member_width_penalty = 0.0,
                     const unsigned int local_volume_radius_cells = 0,
                     const double local_volume_max_fraction = 0.5,
                     const double local_volume_dual_step = 1.0,
                     const double local_volume_multiplier_cap = 100.0,
                     const double local_volume_ks_tolerance = 0.02,
                     const unsigned int candidate_reanalysis_count = 0)
  {
    validate_optimizer_request(optimizer_type,
                               OptimizationFormulation::nand,
                               1,
                               0,
                               !is_binary_design_optimizer(optimizer_type),
                               true);
    if (optimizer_type == OptimizerType::optimality_criteria ||
        optimizer_type == OptimizerType::moving_asymptotes)
      {
        const NandVolumeUpdateProblem<ExecutionSpace> problem{
          design, objective_gradient, volume_gradient, updated};
        const NandVolumeUpdateOptions options{
          maximum_volume, move_limit, lower_bound, upper_bound};
        if (optimizer_type == OptimizerType::optimality_criteria)
          OptimalityCriteriaNandVolumeAdapter{}.update(
            optimality_criteria, problem, options);
        else
          MovingAsymptotesNandVolumeAdapter{}.update(
            moving_asymptotes, problem, options);
      }
    else if (optimizer_type == OptimizerType::bidirectional_evolution)
      bidirectional_evolution.update(design,
                                     objective_gradient,
                                     volume_gradient,
                                     updated,
                                     maximum_volume,
                                     move_limit,
                                     lower_bound,
                                     upper_bound,
                                     nullptr,
                                     maximum_addition_ratio,
                                     swap_budget_ratio);
    else if (optimizer_type == OptimizerType::connected_bidirectional_evolution)
      {
        if (connected_beso == nullptr || cells_x == 0 || cells_y == 0)
          throw std::invalid_argument(
            "BESO_CONNECTED requires its optimizer instance and 2D grid dimensions");
        connected_beso->update(design,
                               objective_gradient,
                               volume_gradient,
                               updated,
                               maximum_volume,
                               move_limit,
                               lower_bound,
                               upper_bound,
                               cells_x,
                               cells_y,
                               maximum_addition_ratio,
                                    swap_budget_ratio,
                                    swap_tabu_updates,
                                    maximum_member_width_cells,
                                    maximum_member_width_penalty,
                                    local_volume_radius_cells,
                                    local_volume_max_fraction,
                                    local_volume_dual_step,
                                    local_volume_multiplier_cap,
                                    local_volume_ks_tolerance,
                                    candidate_reanalysis_count);
      }
    else if (optimizer_type ==
             OptimizerType::evolutionary_structural_optimization)
      {
        EvolutionaryStructuralOptimization<ExecutionSpace> eso;
        eso.update(design, objective_gradient, volume_gradient, updated,
                   maximum_volume, move_limit);
      }
    else
      throw std::invalid_argument("unsupported optimizer type");
  }

  // Preserve the original two-optimizer API for small clients and focused
  // OC/MMA checks while model paths opt into the explicit BESO adapter.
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
    BidirectionalEvolution<ExecutionSpace> bidirectional_evolution;
    update_design(optimizer_type,
                  optimality_criteria,
                  moving_asymptotes,
                  bidirectional_evolution,
                  design,
                  objective_gradient,
                  volume_gradient,
                  updated,
                  maximum_volume,
                  move_limit,
                  lower_bound,
                  upper_bound);
  }
}
