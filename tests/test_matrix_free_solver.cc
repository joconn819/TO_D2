#include "../Solvers/LinearSolver.hpp"

#include <deal.II/lac/vector.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace
{
  class DiagonalOperator
  {
  public:
    explicit DiagonalOperator(const std::vector<double> &diagonal)
      : diagonal_(diagonal)
    {}

    void vmult(dealii::Vector<double> &destination,
               const dealii::Vector<double> &source) const
    {
      if (destination.size() != diagonal_.size() ||
          source.size() != diagonal_.size())
        throw std::invalid_argument("operator/vector size mismatch");
      ++applications_;
      for (unsigned int i = 0; i < diagonal_.size(); ++i)
        destination[i] = diagonal_[i] * source[i];
    }

    unsigned int applications() const
    {
      return applications_;
    }

  private:
    const std::vector<double> &diagonal_;
    mutable unsigned int applications_ = 0;
  };
}

int main()
{
  using namespace dealii;
  const std::vector<double> diagonal{2.0, 3.0, 5.0, 7.0};
  const DiagonalOperator matrix_free_operator(diagonal);
  const PreconditionIdentity identity_preconditioner;
  Vector<double> exact(diagonal.size());
  exact(0) = 1.0;
  exact(1) = -2.0;
  exact(2) = 0.5;
  exact(3) = 3.0;
  Vector<double> right_hand_side(exact.size());
  matrix_free_operator.vmult(right_hand_side, exact);

  Vector<double> solution(exact.size());
  topd2::MatrixFreeCGSolver<DiagonalOperator, Vector<double>,
                            PreconditionIdentity>
    solver(matrix_free_operator, identity_preconditioner);
  const auto diagnostics = solver.solve(right_hand_side, solution);

  Vector<double> error(solution);
  error -= exact;
  Vector<double> residual(right_hand_side.size());
  matrix_free_operator.vmult(residual, solution);
  residual -= right_hand_side;
  if (error.l2_norm() > 1e-10 || diagnostics.relative_residual > 1e-10 ||
      residual.l2_norm() / right_hand_side.l2_norm() > 1e-10 ||
      diagnostics.iterations == 0 || matrix_free_operator.applications() <= 2)
    {
      std::cerr << "matrix-free CG check failed: error=" << error.l2_norm()
                << ", reported residual=" << diagnostics.relative_residual
                << ", iterations=" << diagnostics.iterations
                << ", operator applications="
                << matrix_free_operator.applications() << '\n';
      return EXIT_FAILURE;
    }

  std::cout << "matrix-free CG converged in " << diagnostics.iterations
            << " iterations with relative residual "
            << diagnostics.relative_residual << '\n';
  return EXIT_SUCCESS;
}
