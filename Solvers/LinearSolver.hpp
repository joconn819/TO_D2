#pragma once

#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_direct.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <iomanip>
#include <sstream>
#include <utility>

namespace topd2
{
  enum class LinearSolverType
  {
    sparse_direct,
    cg,
    cg_jacobi,
    cg_ssor,
    cg_mg
  };

  enum class LinearOperatorRepresentation
  {
    assembled,
    matrix_free,
    matrix_free_cpu,
    matrix_free_portable
  };

  enum class LinearPreconditionerType
  {
    automatic,
    none,
    jacobi,
    geometric_multigrid
  };

  struct LinearSolverOptions
  {
    double relative_tolerance = 1e-10;
    unsigned int maximum_iterations = 1000;
    LinearPreconditionerType preconditioner =
      LinearPreconditionerType::automatic;
    // Optional warm start for iterative solves. A deliberately truncated
    // solve may retain its current iterate when allow_incomplete_solution is
    // set; normal solves still require convergence.
    bool use_initial_guess = false;
    bool allow_incomplete_solution = false;
  };

  struct LinearSolveDiagnostics
  {
    unsigned int iterations = 0;
    double relative_residual = 0.0;
    double preconditioner_setup_seconds = 0.0;
    double preconditioner_apply_seconds = 0.0;
  };

  class LinearSolveFailure : public std::runtime_error
  {
  public:
    LinearSolveFailure(const unsigned int iterations, const double relative_residual,
                       const double tolerance)
      : std::runtime_error(message(iterations, relative_residual, tolerance))
      , iterations(iterations)
      , relative_residual(relative_residual)
    {}

    const unsigned int iterations;
    const double relative_residual;

  private:
    static std::string message(const unsigned int iterations, const double residual,
                               const double tolerance)
    {
      std::ostringstream out;
      out << std::setprecision(12) << "CG did not converge after " << iterations
          << " iterations; true relative residual=" << residual
          << ", tolerance=" << tolerance;
      return out.str();
    }
  };

  template <typename Operator, typename Vector>
  [[noreturn]] void throw_linear_solve_failure(const Operator &op, const Vector &rhs,
                                               const Vector &solution,
                                               const unsigned int iterations,
                                               const double tolerance)
  {
    Vector residual(rhs);
    op.vmult(residual, solution);
    residual -= rhs;
    throw LinearSolveFailure(iterations, residual.l2_norm() / std::max(rhs.l2_norm(), 1e-30),
                             tolerance);
  }

  template <typename PreconditionerType, typename VectorType>
  class TimedPreconditioner
  {
  public:
    explicit TimedPreconditioner(const PreconditionerType &preconditioner)
      : preconditioner_(preconditioner)
    {}

    void vmult(VectorType &destination, const VectorType &source) const
    {
      const auto start = std::chrono::steady_clock::now();
      preconditioner_.vmult(destination, source);
      apply_seconds_ += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    }

    double apply_seconds() const
    {
      return apply_seconds_;
    }

  private:
    const PreconditionerType &preconditioner_;
    mutable double apply_seconds_ = 0.0;
  };

  template <typename VectorType>
  class DiagonalPreconditioner
  {
  public:
    explicit DiagonalPreconditioner(const VectorType &diagonal)
      : setup_start_(std::chrono::steady_clock::now())
      , inverse_diagonal_(diagonal.size())
    {
      for (unsigned int i = 0; i < diagonal.size(); ++i)
        {
          if (!(std::isfinite(diagonal[i]) && diagonal[i] > 0.0))
            throw std::invalid_argument(
              "diagonal preconditioner requires positive finite entries");
          inverse_diagonal_[i] = 1.0 / diagonal[i];
        }
      setup_seconds_ = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - setup_start_).count();
    }

    void vmult(VectorType &destination, const VectorType &source) const
    {
      if (destination.size() != inverse_diagonal_.size() ||
          source.size() != inverse_diagonal_.size())
        throw std::invalid_argument("preconditioner/vector size mismatch");
      for (unsigned int i = 0; i < source.size(); ++i)
        destination[i] = inverse_diagonal_[i] * source[i];
    }

    double setup_seconds() const
    {
      return setup_seconds_;
    }

  private:
    std::chrono::steady_clock::time_point setup_start_;
    VectorType inverse_diagonal_;
    double setup_seconds_ = 0.0;
  };

  template <typename VectorType>
  class IdentityPreconditioner
  {
  public:
    void vmult(VectorType &destination, const VectorType &source) const
    {
      destination = source;
    }

    double setup_seconds() const
    {
      return 0.0;
    }
  };

  // CG's recursively updated residual can drift from b-Ax on long solves.
  // Restart from the current solution when the explicitly computed residual
  // misses the requested tolerance. Count all iterations against one limit.
  template <typename Operator, typename VectorType, typename Preconditioner>
  unsigned int solve_cg_with_true_residual(
    const Operator &op, const VectorType &rhs, VectorType &solution,
    const Preconditioner &preconditioner, const LinearSolverOptions &options)
  {
    const double rhs_norm = std::max(rhs.l2_norm(), 1e-30);
    const double tolerance = options.relative_tolerance * rhs_norm;
    unsigned int iterations = 0;
    bool restarted = false;
    while (iterations < options.maximum_iterations)
      {
        dealii::SolverControl control(options.maximum_iterations - iterations,
                                      restarted ? .5 * tolerance : tolerance);
        dealii::SolverCG<VectorType> cg(control);
        try
          {
            cg.solve(op, solution, rhs, preconditioner);
          }
        catch (const dealii::SolverControl::NoConvergence &)
          {
            iterations += control.last_step();
            if (options.allow_incomplete_solution)
              return iterations;
            throw_linear_solve_failure(op, rhs, solution, iterations,
                                       options.relative_tolerance);
          }
        iterations += control.last_step();
        VectorType residual(rhs);
        op.vmult(residual, solution);
        residual -= rhs;
        const double norm = residual.l2_norm();
        if (std::isfinite(norm) && norm <= tolerance)
          return iterations;
        if (!std::isfinite(norm) || control.last_step() == 0)
          break;
        restarted = true;
      }
    if (!options.allow_incomplete_solution)
      throw_linear_solve_failure(op, rhs, solution, iterations,
                                 options.relative_tolerance);
    return iterations;
  }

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
      if (!options_.use_initial_guess)
        solution = 0.0;
      const double rhs_norm = right_hand_side.l2_norm();
      TimedPreconditioner<PreconditionerType, VectorType> timed_preconditioner(
        preconditioner_);
      const auto iterations = solve_cg_with_true_residual(
        operator_action_, right_hand_side, solution, timed_preconditioner, options_);

      VectorType residual(right_hand_side);
      operator_action_.vmult(residual, solution);
      residual -= right_hand_side;
      const double setup_seconds = preconditioner_setup_reported_ ? 0.0 :
        preconditioner_.setup_seconds();
      preconditioner_setup_reported_ = true;
      return {iterations,
              residual.l2_norm() / std::max(rhs_norm, 1e-30),
              setup_seconds,
              timed_preconditioner.apply_seconds()};
    }

  private:
    const OperatorType &operator_action_;
    const PreconditionerType &preconditioner_;
    LinearSolverOptions options_;
    mutable bool preconditioner_setup_reported_ = false;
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
          case LinearSolverType::cg:
            break;
          case LinearSolverType::cg_jacobi:
            {
              const auto start = std::chrono::steady_clock::now();
              jacobi_.initialize(matrix_);
              preconditioner_setup_seconds_ = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
            }
            break;
          case LinearSolverType::cg_ssor:
            {
              const auto start = std::chrono::steady_clock::now();
              ssor_.initialize(matrix_, 1.2);
              preconditioner_setup_seconds_ = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
            }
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
      if (solver_type_ == LinearSolverType::sparse_direct ||
          !options_.use_initial_guess)
        solution = 0.0;
      unsigned int iterations = 0;
      double preconditioner_apply_seconds = 0.0;
      switch (solver_type_)
        {
          case LinearSolverType::sparse_direct:
            direct_solver_.vmult(solution, right_hand_side);
            iterations = 1;
            break;
          case LinearSolverType::cg:
            {
              const auto result = solve_cg(right_hand_side, solution, identity_);
              iterations = result.first;
              preconditioner_apply_seconds = result.second;
            }
            break;
          case LinearSolverType::cg_jacobi:
            {
              const auto result = solve_cg(right_hand_side, solution, jacobi_);
              iterations = result.first;
              preconditioner_apply_seconds = result.second;
            }
            break;
          case LinearSolverType::cg_ssor:
            {
              const auto result = solve_cg(right_hand_side, solution, ssor_);
              iterations = result.first;
              preconditioner_apply_seconds = result.second;
            }
            break;
          default:
            throw std::invalid_argument("unsupported linear solver type");
        }

      VectorType residual(right_hand_side);
      matrix_.vmult(residual, solution);
      residual -= right_hand_side;
      const double rhs_norm = right_hand_side.l2_norm();
      const double preconditioner_setup_seconds =
        preconditioner_setup_reported_ ? 0.0 : preconditioner_setup_seconds_;
      preconditioner_setup_reported_ = true;
      return {iterations,
              residual.l2_norm() / std::max(rhs_norm, 1e-30),
              preconditioner_setup_seconds,
              preconditioner_apply_seconds};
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
    std::pair<unsigned int, double>
    solve_cg(const VectorType &right_hand_side,
             VectorType &solution,
             const PreconditionerType &preconditioner) const
    {
      TimedPreconditioner<PreconditionerType, VectorType> timed_preconditioner(
        preconditioner);
      const auto iterations = solve_cg_with_true_residual(
        matrix_, right_hand_side, solution, timed_preconditioner, options_);
      return {iterations, timed_preconditioner.apply_seconds()};
    }

    const MatrixType &matrix_;
    LinearSolverType solver_type_;
    LinearSolverOptions options_;
    double preconditioner_setup_seconds_ = 0.0;
    bool preconditioner_setup_reported_ = false;
    dealii::SparseDirectUMFPACK direct_solver_;
    IdentityPreconditioner<VectorType> identity_;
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
