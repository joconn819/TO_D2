#pragma once

#include "ImplicitHeat2D.hpp"
#include "../Optimizers/DenseEqualitySQP.hpp"

namespace topd2::models
{
  struct ImplicitHeatSANDOptions2D
  {
    ImplicitHeatDensityOptions2D density;
    double density_filter_radius = 0.0;
    double maximum_volume_fraction = 0.4;
    unsigned int maximum_iterations = 20;
    double feasibility_tolerance = 1e-7;
    double stationarity_tolerance = 1e-6;
  };

  struct ImplicitHeatSANDResult2D
  {
    optimizers::DenseEqualitySQPDiagnostics optimizer;
    ImplicitHeatCircleResult2D initial_analysis;
    ImplicitHeatCircleResult2D final_analysis;
    std::vector<double> final_design_density;
    std::vector<double> final_physical_density;
    std::vector<double> final_temperature;
    double temperature_variable_scale = 1.0;
    double final_pde_residual_inf = 0.0;
    double final_volume_fraction = 0.0;
  };

  /** Full-space fixed-domain heat SAND on a sampled implicit domain. */
  ImplicitHeatSANDResult2D optimize_implicit_heat_sand_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatSANDOptions2D &options = {});
}
