#pragma once

#include "LocalDesignTransfer3D.hpp"
#include "LocalHeatTransfer.hpp"

namespace topd2
{
  struct LocalHeatTransferProblem3D : LocalDesignGrid3D
  {
    double conductivity = 1, void_conductivity = .001, source = 1;
  };

  struct LocalHeatTransferResult3D : LocalHeatTransferResult
  {
    double sink_area = 0;
  };

  void run_local_heat_transfer_3d_cli(const std::string &input_path);

  LocalHeatTransferResult3D evaluate_local_heat_transfer(
    const LocalHeatTransferProblem3D &problem, const std::string &policy,
    const std::vector<double> &design);
}
