#include "../Solvers/LinearSolver.hpp"

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <cstdlib>
#include <iostream>

namespace
{
  struct SmallPerturbedOperator
  {
    void vmult(dealii::Vector<double> &dst,
               const dealii::Vector<double> &src) const
    {
      dst[0] = 4.2 * src[0] + src[1];
      dst[1] = src[0] + 3.5 * src[1];
    }
  };
}

int main()
{
  dealii::DynamicSparsityPattern dynamic_pattern(2, 2);
  dynamic_pattern.add(0, 0);
  dynamic_pattern.add(0, 1);
  dynamic_pattern.add(1, 0);
  dynamic_pattern.add(1, 1);
  dealii::SparsityPattern pattern;
  pattern.copy_from(dynamic_pattern);
  dealii::SparseMatrix<double> base_matrix(pattern), perturbed_matrix(pattern);
  base_matrix.set(0, 0, 4.0);
  base_matrix.set(0, 1, 1.0);
  base_matrix.set(1, 0, 1.0);
  base_matrix.set(1, 1, 3.0);
  perturbed_matrix.set(0, 0, 4.2);
  perturbed_matrix.set(0, 1, 1.0);
  perturbed_matrix.set(1, 0, 1.0);
  perturbed_matrix.set(1, 1, 3.5);

  dealii::Vector<double> rhs(2), base_state(2), warm_state(2), cold_state(2);
  rhs[0] = 1.0;
  rhs[1] = 2.0;
  const topd2::LinearSolverOptions converged_options{1e-13, 20};
  topd2::solve_linear_system(base_matrix, rhs, base_state,
                             topd2::LinearSolverType::sparse_direct,
                             converged_options);
  warm_state = base_state;

  topd2::LinearSolverOptions bounded_options{1e-15, 1};
  bounded_options.use_initial_guess = true;
  bounded_options.allow_incomplete_solution = true;
  const auto warm = topd2::solve_linear_system(
    perturbed_matrix, rhs, warm_state,
    topd2::LinearSolverType::cg_jacobi, bounded_options);
  bounded_options.use_initial_guess = false;
  const auto cold = topd2::solve_linear_system(
    perturbed_matrix, rhs, cold_state,
    topd2::LinearSolverType::cg_jacobi, bounded_options);

  if (warm.iterations != 1 || cold.iterations != 1 ||
      !(warm.relative_residual < cold.relative_residual))
    {
      std::cerr << "bounded warm-start CG did not improve the perturbed-state estimate\n";
      return EXIT_FAILURE;
    }

  dealii::Vector<double> matrix_free_state = base_state;
  topd2::IdentityPreconditioner<dealii::Vector<double>> identity;
  const SmallPerturbedOperator perturbed_operator;
  bounded_options.use_initial_guess = true;
  topd2::MatrixFreeCGSolver<SmallPerturbedOperator,
                            dealii::Vector<double>,
                            decltype(identity)>
    matrix_free_solver(perturbed_operator, identity, bounded_options);
  const auto matrix_free = matrix_free_solver.solve(rhs, matrix_free_state);
  if (matrix_free.iterations != 1 ||
      !(matrix_free.relative_residual > 0.0))
    {
      std::cerr << "bounded warm-start matrix-free CG did not return its estimate\n";
      return EXIT_FAILURE;
    }
  std::cout << "warm-start residual=" << warm.relative_residual
            << " cold-start residual=" << cold.relative_residual << '\n';
  return EXIT_SUCCESS;
}
