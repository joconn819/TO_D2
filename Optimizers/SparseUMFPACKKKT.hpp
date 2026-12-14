#pragma once

#include "DenseEqualitySQP.hpp"

#include <cstddef>
#include <functional>

namespace topd2::optimizers
{
  // Solve a dense square KKT matrix through deal.II's sparse UMFPACK adapter.
  // Exact zero entries are omitted when building the sparse matrix.
  DenseVector sparse_umfpack_kkt_solve(const DenseMatrix &matrix,
                                       const DenseVector &right_hand_side);

  // Solve a general sparse square system represented by row entries.
  DenseVector sparse_umfpack_solve(std::size_t dimension,
                                   const SparseRows &matrix,
                                   const DenseVector &right_hand_side);
  std::vector<DenseVector> sparse_umfpack_solve(
    std::size_t dimension, const SparseRows &matrix,
    const std::vector<DenseVector> &right_hand_sides);

  // Factor S = A diag(hessian_diagonal)^-1 A^T + regularization I once,
  // then solve it repeatedly through the returned callable.
  SparseSchurSolve make_sparse_umfpack_schur_preconditioner(
    const SparseRows &constraints, const DenseVector &hessian_diagonal,
    double regularization);
  SparseSchurSolve make_sparse_umfpack_schur_preconditioner(
    const SparseRows &constraints, const DenseVector &hessian_diagonal,
    double regularization,
    const std::function<DenseVector(const DenseVector &)> &apply_inverse_hessian);
  // Exact Schur solve using a sparse alpha A A^T base plus the bounded-rank
  // correction in H^-1 = alpha I + U C U^T. The callback is retained as a
  // safe fallback if the sparse base or small Woodbury system is singular.
  SparseSchurSolve make_sparse_umfpack_low_rank_schur_preconditioner(
    const SparseRows &constraints, double regularization,
    const LowRankInverseHessian &inverse_hessian,
    const std::function<DenseVector(const DenseVector &)> &apply_inverse_hessian,
    SparseSchurSetupDiagnostics *diagnostics = nullptr);

  // Assemble [H A^T; A -regularization I] directly into sparse storage.
  // H remains dense because the current SQP uses a full BFGS matrix.
  DenseVector sparse_umfpack_sparse_kkt_solve(
    const DenseMatrix &hessian, const SparseRows &constraints,
    const DenseVector &right_hand_side, double regularization);
}
