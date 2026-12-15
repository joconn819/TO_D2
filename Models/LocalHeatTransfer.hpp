#pragma once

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
  };

  // A bounded 2D Q1 fixture with a fixed 4x4 design grid. The policy selects
  // coarse, local, uniform, p, or hp analysis refinement.
  LocalHeatTransferResult evaluate_local_heat_transfer(
    const std::string &policy, const std::vector<double> &design);
}
