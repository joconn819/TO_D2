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
    std::vector<double> gradient;
  };

  // A bounded 2D Q1 fixture with a fixed 4x4 design grid. The policy selects
  // coarse, local, or uniform analysis refinement.
  LocalHeatTransferResult evaluate_local_heat_transfer(
    const std::string &policy, const std::vector<double> &design);
}
