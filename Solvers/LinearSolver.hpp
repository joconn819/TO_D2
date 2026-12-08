#pragma once

#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_direct.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace topd2
{
  enum class LinearSolverType
  {
    sparse_direct,
    cg_jacobi,
    cg_ssor,
    cg_mg
  };

  enum class LinearOperatorRepresentation
  {
    assembled,
    matrix_free,
    matrix_free_cpu
  };

  struct LinearSolverOptions
  {
    double relative_tolerance = 1e-10;
    unsigned int maximum_iterations = 1000;
  };

  struct LinearSolveDiagnostics
  {
    unsigned int iterations = 0;
    double relative_residual = 0.0;
  };

  template <typename VectorType>
  class DiagonalPreconditioner
  {
  public:
    explicit DiagonalPreconditioner(const VectorType &diagonal)
      : inverse_diagonal_(diagonal.size())
    {
      for (unsigned int i = 0; i < diagonal.size(); ++i)
        {
          if (!(std::isfinite(diagonal[i]) && diagonal[i] > 0.0))
            throw std::invalid_argument(
              "diagonal preconditioner requires positive finite entries");
          inverse_diagonal_[i] = 1.0 / diagonal[i];
        }
    }

    void vmult(VectorType &destination, const VectorType &source) const
    {
      if (destination.size() != inverse_diagonal_.size() ||
          source.size() != inverse_diagonal_.size())
        throw std::invalid_argument("preconditioner/vector size mismatch");
      for (unsigned int i = 0; i < source.size(); ++i)
        destination[i] = inverse_diagonal_[i] * source[i];
    }

  private:
    VectorType inverse_diagonal_;
  };

  // Iterative solve adapter for operators that expose vmult() without storing
  // a global matrix. The operator and preconditioner stay caller-owned so
  // callers can reuse expensive setup across right-hand sides.
  template <typename OperatorType,
            typename VectorType,
            typename PreconditionerType>
  class MatrixFreeCGSolver
  {
  public:
    MatrixFreeCGSolver(const OperatorType &operator_action,
                       const PreconditionerType &preconditioner,
                       const LinearSolverOptions &options = {})
      : operator_action_(operator_action)
      , preconditioner_(preconditioner)
      , options_(options)
    {
      if (!(std::isfinite(options_.relative_tolerance) &&
            options_.relative_tolerance > 0.0 &&
            options_.relative_tolerance < 1.0) ||
          options_.maximum_iterations == 0)
        throw std::invalid_argument("invalid linear solver options");
    }

    LinearSolveDiagnostics solve(const VectorType &right_hand_side,
                                 VectorType &solution) const
    {
      if (right_hand_side.size() != solution.size())
        throw std::invalid_argument("linear solver vector sizes do not match");
      solution = 0.0;
      const double rhs_norm = right_hand_side.l2_norm();
      dealii::SolverControl control(
        options_.maximum_iterations,
        options_.relative_tolerance * std::max(rhs_norm, 1e-30));
      dealii::SolverCG<VectorType> conjugate_gradient(control);
      conjugate_gradient.solve(operator_action_,
                               solution,
                               right_hand_side,
                               preconditioner_);

      VectorType residual(right_hand_side);
      operator_action_.vmult(residual, solution);
      residual -= right_hand_side;
      return {control.last_step(),
              residual.l2_norm() / std::max(rhs_norm, 1e-30)};
    }

  private:
    const OperatorType &operator_action_;
    const PreconditionerType &preconditioner_;
    LinearSolverOptions options_;
  };

  // Keeps the factorization or preconditioner alive for repeated right-hand
  // sides. CG variants require a symmetric positive-definite matrix.
  template <typename MatrixType, typename VectorType>
  class LinearSystemSolver
  {
  public:
    LinearSystemSolver(const MatrixType &matrix,
                       const LinearSolverType solver_type,
                       const LinearSolverOptions &options = {})
      : matrix_(matrix)
      , solver_type_(solver_type)
      , options_(options)
    {
      validate_options(options_);
      switch (solver_type_)
        {
          case LinearSolverType::sparse_direct:
            direct_solver_.initialize(matrix_);
            break;
          case LinearSolverType::cg_jacobi:
            jacobi_.initialize(matrix_);
            break;
          case LinearSolverType::cg_ssor:
            ssor_.initialize(matrix_, 1.2);
            break;
          default:
            throw std::invalid_argument("unsupported linear solver type");
        }
    }

    LinearSolveDiagnostics solve(const VectorType &right_hand_side,
                                 VectorType &solution)
    {
      if (right_hand_side.size() != solution.size())
        throw std::invalid_argument("linear solver vector sizes do not match");
      solution = 0.0;
      unsigned int iterations = 0;
      switch (solver_type_)
        {
          case LinearSolverType::sparse_direct:
            direct_solver_.vmult(solution, right_hand_side);
            iterations = 1;
            break;
          case LinearSolverType::cg_jacobi:
            iterations = solve_cg(right_hand_side, solution, jacobi_);
            break;
          case LinearSolverType::cg_ssor:
            iterations = solve_cg(right_hand_side, solution, ssor_);
            break;
          default:
            throw std::invalid_argument("unsupported linear solver type");
        }

      VectorType residual(right_hand_side);
      matrix_.vmult(residual, solution);
      residual -= right_hand_side;
      const double rhs_norm = right_hand_side.l2_norm();
      return {iterations,
              residual.l2_norm() / std::max(rhs_norm, 1e-30)};
    }

  private:
    static void validate_options(const LinearSolverOptions &options)
    {
      if (!(std::isfinite(options.relative_tolerance) &&
            options.relative_tolerance > 0.0 &&
            options.relative_tolerance < 1.0) ||
          options.maximum_iterations == 0)
        throw std::invalid_argument("invalid linear solver options");
    }

    template <typename PreconditionerType>
    unsigned int solve_cg(const VectorType &right_hand_side,
                          VectorType &solution,
                          const PreconditionerType &preconditioner) const
    {
      const double rhs_norm = right_hand_side.l2_norm();
      const double absolute_tolerance = options_.relative_tolerance *
        std::max(rhs_norm, 1e-30);
      dealii::SolverControl control(options_.maximum_iterations,
                                    absolute_tolerance);
      dealii::SolverCG<VectorType> conjugate_gradient(control);
      conjugate_gradient.solve(matrix_,
                               solution,
                               right_hand_side,
                               preconditioner);
      return control.last_step();
    }

    const MatrixType &matrix_;
    LinearSolverType solver_type_;
    LinearSolverOptions options_;
    dealii::SparseDirectUMFPACK direct_solver_;
    dealii::PreconditionJacobi<MatrixType> jacobi_;
    dealii::PreconditionSSOR<MatrixType> ssor_;
  };

  template <typename MatrixType, typename VectorType>
  LinearSolveDiagnostics
  solve_linear_system(const MatrixType &matrix,
                      const VectorType &right_hand_side,
                      VectorType &solution,
                      const LinearSolverType solver_type,
                      const LinearSolverOptions &options = {})
  {
    LinearSystemSolver<MatrixType, VectorType> solver(matrix,
                                                       solver_type,
                                                       options);
    return solver.solve(right_hand_side, solution);
  }
} // namespace topd2
