#pragma once

#include "Elasticity.hpp"
#include <map>
#include "../Responses/PrincipalStress.hpp"

namespace topd2
{
  // Physical cell group IDs are independent of the constitutive table.
  using GmshDesignRoles = std::map<unsigned int, DomainRegionRole>;

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_regions(
    const ElasticityGmshOptimizationProblem &problem, bool use_cuda,
    const GmshDesignRoles &roles, std::vector<double> *design = nullptr,
    std::optional<PrincipalStress> principal = {}, bool stress_objective = false);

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
