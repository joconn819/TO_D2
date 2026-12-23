#pragma once

#include "OptimizerType.hpp"

#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>

namespace topd2
{
  enum class OptimizationFormulation
  {
    nand,
    sand
  };

  struct OptimizerCapabilities
  {
    OptimizerType type;
    const char *name;
    bool requires_objective_gradient;
    bool supports_continuous_density;
    bool supports_binary_design;
    std::size_t maximum_inequality_constraints;
    bool supports_equality_constraints;
    bool supports_nand;
    bool supports_sand;
    bool requires_hessian;
    bool volume_constraint_only;
    bool requires_constraint_gradients;
    const char *design_bounds;
    const char *subproblem_solver;
  };

#include "OptimizerCapabilities.generated.hpp"

  inline const OptimizerCapabilities &optimizer_capabilities(
    const OptimizerType optimizer)
  {
    for (const auto &capabilities : optimizer_capability_registry)
      if (capabilities.type == optimizer)
        return capabilities;
    throw std::invalid_argument("unknown optimizer type");
  }

  inline void validate_optimizer_request(
    const OptimizerType optimizer,
    const OptimizationFormulation formulation,
    const std::size_t inequality_constraint_count,
    const std::size_t equality_constraint_count,
    const bool continuous_density_design,
    const bool volume_constraint_only = true)
  {
    const auto &capabilities = optimizer_capabilities(optimizer);
    if ((formulation == OptimizationFormulation::nand &&
         !capabilities.supports_nand) ||
        (formulation == OptimizationFormulation::sand &&
         !capabilities.supports_sand))
      throw std::invalid_argument(std::string(capabilities.name) +
                                  " does not support the requested formulation");
    if (inequality_constraint_count >
          capabilities.maximum_inequality_constraints ||
        (equality_constraint_count != 0 &&
         !capabilities.supports_equality_constraints))
      throw std::invalid_argument(std::string(capabilities.name) +
                                  " does not support the requested constraint set");
    if (continuous_density_design &&
        !capabilities.supports_continuous_density)
      throw std::invalid_argument(std::string(capabilities.name) +
                                  " does not support continuous density variables");
    if (!continuous_density_design && !capabilities.supports_binary_design)
      throw std::invalid_argument(std::string(capabilities.name) +
                                  " does not support binary design variables");
    if (inequality_constraint_count > 0 &&
        capabilities.volume_constraint_only && !volume_constraint_only)
      throw std::invalid_argument(std::string(capabilities.name) +
                                  " currently supports only a volume constraint");
  }
} // namespace topd2
