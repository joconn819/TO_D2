#pragma once

#include "ImplicitHeat2D.hpp"

#include <string>
#include <vector>

namespace topd2::models
{
  struct ImplicitHeatNestedOptions2D
  {
    ImplicitHeatDensityOptions2D density;
    // Optional design densities in active-cell ordering. An empty vector keeps
    // the uniform maximum-volume start.
    std::vector<double> initial_design_density;
    // CUDA accelerates the design filter and MMA; the cut PDE remains on CPU.
    bool cuda_design_backend = false;
    double density_filter_radius = 0.0;
    double maximum_volume_fraction = 0.4;
    double move_limit = 0.15;
    double design_change_tolerance = 1e-3;
    unsigned int stable_updates = 5;
    unsigned int maximum_iterations = 100;
  };

  struct ImplicitHeatNestedIteration2D
  {
    unsigned int iteration = 0;
    double compliance = 0.0;
    double volume_fraction = 0.0;
    double maximum_design_change = 0.0;
    unsigned int cg_iterations = 0;
    double relative_residual = 0.0;
    double relative_heat_balance = 0.0;
  };

  struct ImplicitHeatNestedResult2D
  {
    ImplicitHeatCircleResult2D initial_analysis;
    ImplicitHeatCircleResult2D final_analysis;
    std::vector<double> final_design_density;
    std::vector<double> final_physical_density;
    std::vector<ImplicitHeatNestedIteration2D> history;
    std::string stop_reason;
    unsigned int stable_update_count = 0;
  };

  /** Nested density NAND for a fixed sampled cut-heat domain.
   *
   * Each iteration solves the cut state and maps its compliance and cut-volume
   * derivatives through the transpose of the cut-area-weighted density filter.
   * The current support is one compliance objective and one cut-volume bound.
   */
  ImplicitHeatNestedResult2D optimize_implicit_heat_nested_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatNestedOptions2D &options = {});
}
