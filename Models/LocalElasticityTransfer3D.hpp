#pragma once

#include "LocalDesignTransfer3D.hpp"
#include "LocalElasticityTransfer.hpp"

namespace topd2
{
  struct LocalElasticityTransferProblem3D : LocalDesignGrid3D
  {
    double young_modulus = 1, void_modulus = .001, poisson_ratio = .3;
    double vertical_traction = -1;
    bool bridge_support = false;
  };

  struct LocalElasticityTransferResult3D : LocalElasticityTransferResult
  {
    double loaded_area = 0;
  };

  void run_local_elasticity_transfer_3d_cli(const std::string &input_path);

  LocalElasticityTransferResult3D evaluate_local_elasticity_transfer(
    const LocalElasticityTransferProblem3D &problem, const std::string &policy,
    const std::vector<double> &design);
}
