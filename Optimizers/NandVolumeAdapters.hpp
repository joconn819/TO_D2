#pragma once

#include "MovingAsymptotes.hpp"
#include "OptimalityCriteria.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace topd2
{
  // Common data for the narrow continuous NAND case with one linear volume
  // constraint. The coefficients are physical cell-volume weights for OC and
  // dV/dx coefficients for MMA. They coincide for the supported cellwise
  // design mapping; callers must not use this adapter for a different volume
  // parameterization.
  template <typename ExecutionSpace>
  struct NandVolumeUpdateProblem
  {
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;

    View design;
    View objective_gradient;
    View volume_coefficients;
    View updated;
  };

  // Only options shared by OC and ordinary one-volume MMA live here. Response
  // constraints, actual-objective callbacks, and binary/grid-specific controls
  // belong to their own typed optimizer paths and cannot be silently ignored.
  struct NandVolumeUpdateOptions
  {
    double maximum_volume = std::numeric_limits<double>::quiet_NaN();
    double move_limit = std::numeric_limits<double>::quiet_NaN();
    double lower_bound = std::numeric_limits<double>::quiet_NaN();
    double upper_bound = std::numeric_limits<double>::quiet_NaN();
  };

  template <typename ExecutionSpace>
  void validate_nand_volume_update(
    const NandVolumeUpdateProblem<ExecutionSpace> &problem,
    const NandVolumeUpdateOptions &options)
  {
    const std::size_t n = problem.design.extent(0);
    if (n == 0 || problem.objective_gradient.extent(0) != n ||
        problem.volume_coefficients.extent(0) != n ||
        problem.updated.extent(0) != n)
      throw std::invalid_argument(
        "NAND volume optimizer requires nonempty, matching design views");
    if (problem.design.data() == problem.updated.data())
      throw std::invalid_argument(
        "NAND volume optimizer requires a separate candidate view");
    if (!(std::isfinite(options.maximum_volume) &&
          options.maximum_volume >= 0.0 &&
          std::isfinite(options.move_limit) && options.move_limit > 0.0 &&
          std::isfinite(options.lower_bound) &&
          std::isfinite(options.upper_bound) &&
          options.lower_bound < options.upper_bound))
      throw std::invalid_argument(
        "NAND volume optimizer requires a finite volume, move, and bounds");
  }

  struct OptimalityCriteriaNandVolumeAdapter
  {
    template <typename ExecutionSpace>
    void update(OptimalityCriteria<ExecutionSpace> &optimizer,
                const NandVolumeUpdateProblem<ExecutionSpace> &problem,
                const NandVolumeUpdateOptions &options) const
    {
      validate_nand_volume_update(problem, options);
      optimizer.update(problem.design,
                       problem.objective_gradient,
                       problem.volume_coefficients,
                       problem.updated,
                       options.maximum_volume,
                       options.move_limit,
                       options.lower_bound,
                       options.upper_bound);
    }
  };

  struct MovingAsymptotesNandVolumeAdapter
  {
    template <typename ExecutionSpace>
    void update(MovingAsymptotes<ExecutionSpace> &optimizer,
                const NandVolumeUpdateProblem<ExecutionSpace> &problem,
                const NandVolumeUpdateOptions &options) const
    {
      validate_nand_volume_update(problem, options);
      optimizer.update(problem.design,
                       problem.objective_gradient,
                       problem.volume_coefficients,
                       problem.updated,
                       options.maximum_volume,
                       options.move_limit,
                       options.lower_bound,
                       options.upper_bound);
    }
  };
} // namespace topd2
