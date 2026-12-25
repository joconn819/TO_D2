#pragma once

#include "LocalDesignTransfer.hpp"
#include <string>
#include <vector>

namespace topd2
{
  struct LocalElasticityTransferProblem : LocalDesignGrid2D
  {
    double young_modulus = 1, void_modulus = .001, poisson_ratio = .3;
    double vertical_traction = -1;
    bool bridge_support = false;
  };

  struct LocalElasticityTransferResult
  {
    double compliance = 0, volume = 0, free_residual = 0;
    double loaded_length = 0, vertical_resultant = 0;
    unsigned int analysis_cells = 0, design_cells = 0, hanging_nodes = 0;
    unsigned int degrees_of_freedom = 0, q2_cells = 0;
    std::vector<double> gradient, volume_gradient, physical_density;
    std::vector<double> patch_scores;
    std::vector<unsigned int> selected_parents;
  };

  void run_local_elasticity_transfer_cli(const std::string &input_path);

  LocalElasticityTransferResult evaluate_local_elasticity_transfer(
    const LocalElasticityTransferProblem &problem, const std::string &policy,
    const std::vector<double> &design);
}
