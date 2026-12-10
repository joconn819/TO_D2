#pragma once

#include "HeatSAND.hpp"
#include "../Optimizers/DenseEqualitySQP.hpp"

#include <cstdint>

namespace topd2
{
  struct HeatSANDOptimizationOptions2D
  {
    unsigned int subdivisions_x = 8;
    unsigned int subdivisions_y = 4;
    unsigned int maximum_iterations = 100;
    double conductivity = 1.0;
    double heat_source = 1.0;
    double maximum_volume_fraction = 0.4;
    double minimum_density = 1e-3;
    double minimum_conductivity_ratio = 1e-6;
    double penalty = 3.0;
    double ramp_parameter = 0.0;
    MaterialInterpolation interpolation = MaterialInterpolation::simp;
    HeatSinkPatch2D sink_patch;
    DomainGeometry2D domain;
    bool has_mean_temperature_constraint = false;
    HeatResponseConstraint mean_temperature_constraint;
    double feasibility_tolerance = 1e-7;
    double stationarity_tolerance = 1e-6;
  };

  struct HeatSANDOptimizationResult2D
  {
    HeatManufacturedResult initial_analysis;
    HeatManufacturedResult final_analysis;
    optimizers::DenseEqualitySQPDiagnostics optimizer;
    std::vector<double> final_density;
    std::vector<double> final_temperature;
    double temperature_variable_scale = 1.0;
    double final_pde_residual_inf = 0.0;
    double final_state_reanalysis_gap_inf = 0.0;
    double final_volume_fraction = 0.0;
    double final_mean_temperature = 0.0;
    double final_mean_temperature_reanalysis_gap = 0.0;
    double initial_mean_temperature_constraint_residual = 0.0;
    double final_mean_temperature_constraint_residual = 0.0;
    std::uint64_t estimated_dense_numeric_bytes = 0;
  };

  // Small, host-side full-space SAND solve. This deliberately has a strict
  // 128-cell limit because its equality Jacobian and SQP KKT system are dense.
  HeatSANDOptimizationResult2D optimize_heat_sand_volume_to_sink_2d(
    const HeatSANDOptimizationOptions2D &options);
}
