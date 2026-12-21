#pragma once

#include "Elasticity.hpp"
#include "../Responses/PrincipalStress.hpp"

namespace topd2
{
  // Export the optimizer's raw variables in deal.II active cell order.
  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket_with_design(
    const ElasticityGmshOptimizationProblem &problem,
    bool use_cuda,
    std::vector<double> &design);

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket_principal(
    const ElasticityGmshOptimizationProblem &problem, bool use_cuda,
    PrincipalStress selection, std::vector<double> *design = nullptr);

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket_stress_objective(
    const ElasticityGmshOptimizationProblem &problem, bool use_cuda,
    std::optional<PrincipalStress> selection, std::vector<double> *design = nullptr);
}
