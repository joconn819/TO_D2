#pragma once

#include "LocalDesignTransfer.hpp"
#include <string>
#include <vector>

namespace topd2
{
  struct LocalHeatTransferResult
  {
    double compliance = 0;
    double volume = 0;
    double free_residual = 0;
    double sink_length = 0;
    unsigned int analysis_cells = 0;
    unsigned int design_cells = 0;
    unsigned int hanging_nodes = 0;
    unsigned int degrees_of_freedom = 0;
    unsigned int q2_cells = 0;
    std::vector<double> gradient;
    std::vector<double> volume_gradient;
    std::vector<double> physical_density;
    std::vector<double> cell_indicators;
    std::vector<double> weighted_cell_indicators;
    std::vector<double> patch_scores;
    std::vector<unsigned int> selected_parents;
  };

  struct LocalHeatTransferProblem : LocalDesignGrid2D
  {
    double conductivity = 1, void_conductivity = .001, source = 1;
  };

  LocalHeatTransferResult evaluate_local_heat_transfer(
    const LocalHeatTransferProblem &problem, const std::string &policy,
    const std::vector<double> &design);

  void run_local_heat_transfer_cli(const std::string &input_path);

  // A bounded 2D Q1 fixture with a fixed 4x4 design grid. The policy selects
  // coarse, local, uniform, p, hp, or adaptive analysis refinement.
  LocalHeatTransferResult evaluate_local_heat_transfer(
    const std::string &policy, const std::vector<double> &design);
}
