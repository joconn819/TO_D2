#pragma once

#include "Elasticity.hpp"

namespace topd2
{
  // Export the optimizer's raw variables in deal.II active cell order.
  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket_with_design(
    const ElasticityGmshOptimizationProblem &problem,
    bool use_cuda,
    std::vector<double> &design);
}
