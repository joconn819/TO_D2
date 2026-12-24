#pragma once

#include "ImplicitElasticity2D.hpp"

#include <cstddef>
#include <utility>

namespace topd2::models
{
  struct ImplicitElasticityOperator2D
  {
    double inside_area = 0.;
    std::vector<std::size_t> active_background_cell_indices;
    std::vector<std::vector<std::pair<std::size_t, double>>> rows;
    std::vector<double> load;
    std::vector<double> state;
    // Interleaved displacement on row-major background vertices when solved.
    std::vector<double> nodal_state;
  };

  // Free-interface compliance operator, including ghost stabilization.
  // The optional state uses the same DoF ordering as the sparse rows.
  ImplicitElasticityOperator2D assemble_implicit_elasticity_operator_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticityReferenceOptions2D &options,
    bool solve_state = false);
}
