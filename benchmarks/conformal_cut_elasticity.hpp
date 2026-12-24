#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"
#include <cstddef>
#include <vector>

struct ConformalCutElasticityResult
{
  std::size_t cells, dofs;
  double compliance, relative_free_residual;
};

// Plane strain, unit modulus, left clamp and downward unit right traction.
ConformalCutElasticityResult solve_conformal_cut_elasticity(
  const topd2::geometry::SampledLevelSet2D &field,
  const std::vector<std::size_t> &active_indices,
  const std::vector<double> &density, unsigned int refinement);
