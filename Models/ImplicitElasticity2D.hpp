#pragma once

namespace topd2::models
{
  struct ImplicitElasticityPatchResult2D
  {
    unsigned int degrees_of_freedom = 0;
    double l2_displacement_error = 0.0;
    double relative_algebraic_residual = 0.0;
    double relative_traction_error = 0.0;
    double relative_force_imbalance = 0.0;
  };

  ImplicitElasticityPatchResult2D solve_implicit_elasticity_patch_2d();
}
