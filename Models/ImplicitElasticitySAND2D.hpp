#pragma once

#include "ImplicitElasticityOperator2D.hpp"
#include "../Optimizers/DenseEqualitySQP.hpp"

namespace topd2::models
{
  struct ImplicitElasticitySANDOptions2D
  {
    ImplicitElasticityReferenceOptions2D material;
    double density_filter_radius = 0.15;
    double minimum_density = 0.001;
    double maximum_volume_fraction = 0.4;
    unsigned int maximum_iterations = 12;
    double feasibility_tolerance = 1e-7;
    double stationarity_tolerance = 1e-6;
  };

  struct ImplicitElasticitySANDResult2D
  {
    optimizers::DenseEqualitySQPDiagnostics optimizer;
    std::vector<double> final_design_density, final_physical_density, final_displacement;
    double initial_compliance = 0., final_compliance = 0.;
    double displacement_variable_scale = 1., final_pde_residual_inf = 0.;
    double final_volume_fraction = 0.;
  };

  ImplicitElasticitySANDResult2D optimize_implicit_elasticity_sand_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticitySANDOptions2D &options);
}
