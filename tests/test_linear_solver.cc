#include "../Solvers/LinearSolver.hpp"

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <cmath>
#include <cstdlib>
#include <iostream>

int main()
{
  using namespace dealii;
  constexpr unsigned int size = 4;
  DynamicSparsityPattern dynamic_sparsity(size);
  for (unsigned int i = 0; i < size; ++i)
    {
      dynamic_sparsity.add(i, i);
      if (i + 1 < size)
        {
          dynamic_sparsity.add(i, i + 1);
          dynamic_sparsity.add(i + 1, i);
        }
    }
  SparsityPattern sparsity;
  sparsity.copy_from(dynamic_sparsity);
  SparseMatrix<double> matrix(sparsity);
  for (unsigned int i = 0; i < size; ++i)
    matrix.set(i, i, 4.0 + i);
  for (unsigned int i = 0; i + 1 < size; ++i)
    {
      matrix.set(i, i + 1, -1.0);
      matrix.set(i + 1, i, -1.0);
    }

  Vector<double> exact(size);
  exact(0) = 1.0;
  exact(1) = -2.0;
  exact(2) = 0.5;
  exact(3) = 3.0;
  Vector<double> rhs(size);
  matrix.vmult(rhs, exact);

  Vector<double> direct_solution(size);
  const auto direct = topd2::solve_linear_system(
    matrix, rhs, direct_solution, topd2::LinearSolverType::sparse_direct);
  Vector<double> cg_none_solution(size);
  const auto cg_none = topd2::solve_linear_system(
    matrix, rhs, cg_none_solution, topd2::LinearSolverType::cg);
  Vector<double> cg_solution(size);
  const auto cg = topd2::solve_linear_system(
    matrix, rhs, cg_solution, topd2::LinearSolverType::cg_jacobi);
  Vector<double> ssor_solution(size);
  const auto ssor = topd2::solve_linear_system(
    matrix, rhs, ssor_solution, topd2::LinearSolverType::cg_ssor);
  Vector<double> difference(cg_solution);
  difference -= direct_solution;
  Vector<double> cg_none_difference(cg_none_solution);
  cg_none_difference -= direct_solution;
  Vector<double> ssor_difference(ssor_solution);
  ssor_difference -= direct_solution;

  if (difference.l2_norm() > 1e-10 || cg_none_difference.l2_norm() > 1e-10 ||
      direct.relative_residual > 1e-12 || cg_none.relative_residual > 1e-10 ||
      cg_none.iterations == 0 ||
      cg.relative_residual > 1e-10 || cg.iterations == 0 ||
      ssor_difference.l2_norm() > 1e-10 || ssor.relative_residual > 1e-10 ||
      ssor.iterations == 0 ||
      direct.iterations != 1)
    {
      std::cerr << "linear solver parity/residual check failed: difference="
                << difference.l2_norm() << ", direct residual="
                << direct.relative_residual << ", CG residual="
                << cg.relative_residual << ", unpreconditioned CG residual="
                << cg_none.relative_residual << ", CG iterations=" << cg.iterations
                << ", SSOR residual=" << ssor.relative_residual
                << ", SSOR iterations=" << ssor.iterations
                << '\n';
      return EXIT_FAILURE;
    }

  Vector<double> adjoint_rhs(size);
  adjoint_rhs(0) = 0.25;
  adjoint_rhs(1) = 1.0;
  adjoint_rhs(2) = -3.0;
  adjoint_rhs(3) = 0.5;
  Vector<double> direct_adjoint(size);
  Vector<double> cg_adjoint(size);
  topd2::LinearSystemSolver<SparseMatrix<double>, Vector<double>> reusable_cg(
    matrix, topd2::LinearSolverType::cg_jacobi);
  Vector<double> reused_state(size);
  Vector<double> reused_adjoint(size);
  const auto reused_state_diagnostics = reusable_cg.solve(rhs, reused_state);
  const auto reused_adjoint_diagnostics = reusable_cg.solve(
    adjoint_rhs, reused_adjoint);
  topd2::solve_linear_system(matrix,
                             adjoint_rhs,
                             direct_adjoint,
                             topd2::LinearSolverType::sparse_direct);
  const auto adjoint_cg = topd2::solve_linear_system(
    matrix, adjoint_rhs, cg_adjoint, topd2::LinearSolverType::cg_jacobi);
  cg_adjoint -= direct_adjoint;
  reused_state -= direct_solution;
  reused_adjoint -= direct_adjoint;
  if (cg_adjoint.l2_norm() > 1e-10 || adjoint_cg.relative_residual > 1e-10 ||
      reused_state.l2_norm() > 1e-10 || reused_adjoint.l2_norm() > 1e-10 ||
      reused_state_diagnostics.relative_residual > 1e-10 ||
      reused_adjoint_diagnostics.relative_residual > 1e-10)
    {
      std::cerr << "adjoint solver parity/residual check failed: difference="
                << cg_adjoint.l2_norm() << ", residual="
                << adjoint_cg.relative_residual << '\n';
      return EXIT_FAILURE;
    }

  Vector<double> ssor_adjoint(size);
  const auto adjoint_ssor = topd2::solve_linear_system(
    matrix, adjoint_rhs, ssor_adjoint, topd2::LinearSolverType::cg_ssor);
  ssor_adjoint -= direct_adjoint;
  if (ssor_adjoint.l2_norm() > 1e-10 ||
      adjoint_ssor.relative_residual > 1e-10)
    {
      std::cerr << "adjoint SSOR parity/residual check failed: difference="
                << ssor_adjoint.l2_norm() << ", residual="
                << adjoint_ssor.relative_residual << '\n';
      return EXIT_FAILURE;
    }

  std::cout << "direct, CG, and CG-Jacobi agree; relative residuals "
            << direct.relative_residual << ", " << cg_none.relative_residual
            << " and " << cg.relative_residual
            << '\n';
  return EXIT_SUCCESS;
}
