#pragma once

#include "ElasticitySAND.hpp"
#include "../Optimizers/DenseEqualitySQP.hpp"

#include <vector>

namespace topd2::internal
{
  // Build the objective and stacked PDE callbacks used by the dense
  // elasticity SAND optimizer. The model must outlive the returned callbacks.
  optimizers::DenseEqualitySQPCallbacks
  make_elasticity_sand_core_callbacks(
    const ElasticitySANDOperator2D &model,
    const optimizers::DenseVector &state_scales,
    const optimizers::DenseVector &objective_weights,
    double maximum_volume_fraction);
}
