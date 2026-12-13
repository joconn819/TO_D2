#pragma once

#include "DenseEqualitySQP.hpp"

namespace topd2::optimizers
{
  // Solve a dense square KKT matrix through deal.II's sparse UMFPACK adapter.
  // Exact zero entries are omitted when building the sparse matrix.
  DenseVector sparse_umfpack_kkt_solve(const DenseMatrix &matrix,
                                       const DenseVector &right_hand_side);
}
