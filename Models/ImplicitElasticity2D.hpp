#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"

#include <array>

namespace topd2::models
{
  struct ImplicitElasticityPatchResult2D
  {
    unsigned int background_cells = 0;
    unsigned int active_cells = 0;
    unsigned int intersected_cells = 0;
    unsigned int empty_intersected_cells = 0;
    unsigned int degrees_of_freedom = 0;
    double minimum_estimated_intersected_volume_fraction = 0.0;
    double l2_displacement_error = 0.0;
    double relative_algebraic_residual = 0.0;
    double relative_traction_error = 0.0;
    double relative_force_imbalance = 0.0;
  };

  struct ImplicitElasticityReferenceOptions2D
  {
    double young_modulus = 1.0;
    double poisson_ratio = 0.3;
    double nitsche_penalty = 40.0;
    std::array<double, 2> reference_point{{0.08, -0.06}};
    std::array<double, 2> displacement_offset{{0.04, -0.02}};
    // Row-major displacement gradient: [du_x/dx, du_x/dy, du_y/dx, du_y/dy].
    std::array<double, 4> displacement_gradient{{0.03, 0.02, -0.01, -0.025}};
  };

  ImplicitElasticityPatchResult2D solve_implicit_elasticity_sampled_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticityReferenceOptions2D &options = {});

  // Retained manufactured ellipse wrapper for the fixed-domain patch check.
  ImplicitElasticityPatchResult2D solve_implicit_elasticity_patch_2d();
}
