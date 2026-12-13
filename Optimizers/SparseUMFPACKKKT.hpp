#pragma once

#include "DenseEqualitySQP.hpp"

namespace topd2::optimizers
{
  // Solve a dense square KKT matrix through deal.II's sparse UMFPACK adapter.
  // Exact zero entries are omitted when building the sparse matrix.
  DenseVector sparse_umfpack_kkt_solve(const DenseMatrix &matrix,
                                       const DenseVector &right_hand_side);

  // Assemble [H A^T; A -regularization I] directly into sparse storage.
  // H remains dense because the current SQP uses a full BFGS matrix.
  DenseVector sparse_umfpack_sparse_kkt_solve(
    const DenseMatrix &hessian, const SparseRows &constraints,
    const DenseVector &right_hand_side, double regularization);
}
