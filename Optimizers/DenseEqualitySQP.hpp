#pragma once

// Small-problem, dense SAND_SQP (equality-constrained SQP). Inequalities use g(x) <= 0;
// variable bounds are enforced by the QP active set and projected line search.
// maximum_step_norm acts on caller-scaled coordinates, so coupled variables
// with different physical units should be nondimensionalized by the caller.
// It evaluates only the supplied SAND callbacks and never calls a NAND solver.
// This utility is intentionally independent of the production optimizer API.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <chrono>
#include <deque>
#include <functional>
#include <limits>
#include <stdexcept>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace topd2::optimizers
{
  using DenseVector = std::vector<double>;
  using DenseMatrix = std::vector<DenseVector>;
  // Compact representation of H^{-1} = alpha I + U C U^T. The basis vectors
  // are stored by column. This is used by exact sparse Schur solvers that can
  // exploit the bounded rank of the L-BFGS correction.
  struct LowRankInverseHessian
  {
    std::size_t dimension = 0;
    double alpha = 1.0;
    DenseMatrix basis_columns;
    DenseMatrix core;
  };
  using SparseRow = std::vector<std::pair<std::size_t, double>>;
  using SparseRows = std::vector<SparseRow>;
  using DenseKKTLinearSolver =
    std::function<DenseVector(const DenseMatrix &, const DenseVector &)>;
  using SparseKKTLinearSolver = std::function<DenseVector(
    const DenseMatrix &, const SparseRows &, const DenseVector &, double)>;
  using SparseSchurSolve = std::function<DenseVector(const DenseVector &)>;
  struct SparseSchurSetupDiagnostics
  {
    bool low_rank_fallback = false;
  };
  using SparseSchurPreconditionerFactory = std::function<SparseSchurSolve(
    const SparseRows &, const DenseVector &, double,
    const std::function<DenseVector(const DenseVector &)> &)>;
  using LowRankSparseSchurPreconditionerFactory =
    std::function<SparseSchurSolve(const SparseRows &, double,
                                   const LowRankInverseHessian &,
                                   const std::function<DenseVector(
                                     const DenseVector &)> &,
                                   SparseSchurSetupDiagnostics *)>;

  struct MatrixFreeKKTOptions
  {
    unsigned int restart = 30;
    unsigned int maximum_iterations = 600;
    double relative_tolerance = 1e-9;
  };

  // Complete algebraic input for replaying a failed matrix-free L-BFGS QP.
  // Constraint rows and the assembled RHS are already in scaled coordinates.
  struct KKTFailureSnapshot
  {
    unsigned int sqp_iteration = 0;
    unsigned int qp_solve_index = 0;
    std::string capture_reason = "terminal_failure";
    std::size_t primal_dimension = 0;
    SparseRows constraints;
    DenseVector right_hand_side;
    DenseVector hessian_diagonal;
    double matrix_scale = 1.0;
    double lbfgs_initial_scale = 1.0;
    std::vector<std::pair<DenseVector, DenseVector>> lbfgs_pairs;
    std::vector<double> regularization_scale_factors;
    MatrixFreeKKTOptions gmres_options;
    std::string source_revision = "unknown";
    std::string tracked_source_changes = "unknown";
    std::string compiler_id = "unknown";
    std::string compiler_version = "unknown";
    std::string build_type = "unknown";
  };

  struct DenseEqualitySQPCallbacks
  {
    std::function<double(const DenseVector &)> objective;
    std::function<DenseVector(const DenseVector &)> objective_gradient;
    std::function<DenseVector(const DenseVector &)> equalities;
    std::function<DenseMatrix(const DenseVector &)> equality_jacobian;
    // Optional row-sparse alternative; when provided it is preferred and
    // avoids constructing a dense equality Jacobian.
    std::function<SparseRows(const DenseVector &)> equality_jacobian_sparse;
    // Optional full-space feasibility correction for nonlinear trial points.
    // It may adjust state and design variables while preserving the trial's
    // intended direction as closely as the problem-specific projection allows.
    std::function<DenseVector(const DenseVector &, const DenseVector &)>
      restore_feasibility;
    // Inequalities are in g(x) <= 0 convention. Empty callbacks mean none.
    std::function<DenseVector(const DenseVector &)> inequalities;
    std::function<DenseMatrix(const DenseVector &)> inequality_jacobian;
  };

  struct DenseEqualitySQPOptions
  {
    unsigned int max_iterations = 200;
    unsigned int max_line_search_steps = 30;
    unsigned int max_active_set_steps = 2;
    double feasibility_tolerance = 1e-8;
    double stationarity_tolerance = 1e-7;
    double active_tolerance = 1e-7;
    double initial_hessian_diagonal = 1.0;
    // Positive infinity disables magnitude-based BFGS restarts.
    double maximum_hessian_abs_entry_before_reset =
      std::numeric_limits<double>::infinity();
    // Euclidean trust-region radius in the caller's scaled variable coordinates.
    double maximum_step_norm = 5.0;
    double minimum_step = 1e-10;
    double armijo = 1e-4;
    // Permit the O(step^2) constraint error from a nonlinear SQP model.
    double nonlinear_feasibility_allowance = 1.0;
    DenseVector equality_scales;
    DenseVector inequality_scales;
    // Optional alternative for the active-set KKT linear systems. The
    // default keeps the standalone dense Gaussian-elimination reference.
    DenseKKTLinearSolver kkt_linear_solver;
    std::string kkt_linear_solver_name = "custom";
    // Receives the dense BFGS Hessian and sparse active-constraint rows. This
    // avoids dense Jacobian and KKT storage, but BFGS remains O(n^2).
    SparseKKTLinearSolver sparse_kkt_linear_solver;
    // A positive memory size enables limited-memory direct BFGS. Matrix-free
    // GMRES can be enabled independently; otherwise the dense/UMFPACK path is
    // retained and the limited-memory Hessian is materialized for that solve.
    unsigned int lbfgs_memory = 0;
    bool use_matrix_free_kkt = false;
    MatrixFreeKKTOptions matrix_free_kkt;
    SparseSchurPreconditionerFactory sparse_schur_preconditioner_factory;
    LowRankSparseSchurPreconditionerFactory
      low_rank_sparse_schur_preconditioner_factory;
    std::function<std::string(const KKTFailureSnapshot &)>
      matrix_free_kkt_failure_snapshot;
    // Optional one-based QP solve index to capture before that QP is solved.
    unsigned int matrix_free_kkt_snapshot_qp = 0;
    // Alternatively capture the first completed QP at or above this total.
    unsigned int matrix_free_kkt_snapshot_min_iterations = 0;
    std::function<std::string(const KKTFailureSnapshot &)>
      matrix_free_kkt_selected_snapshot;
  };

  struct DenseEqualitySQPDiagnostics
  {
    struct QPLinearTrace
    {
      unsigned int iteration = 0;
      unsigned int constraint_rows = 0;
      unsigned int linear_iterations = 0;
      unsigned int linear_restarts = 0;
      unsigned int linear_matvecs = 0;
      unsigned int regularization_retries = 0;
      double regularization = 0.0;
      double relative_residual = 0.0;
      double schur_setup_seconds = 0.0;
      double schur_apply_seconds = 0.0;
      unsigned int schur_low_rank_fallbacks = 0;
    };
    struct IterationTrace
    {
      unsigned int iteration = 0;
      unsigned int active_inequalities = 0;
      unsigned int active_bounds = 0;
      unsigned int line_search_trials = 0;
      bool accepted = false;
      double objective = 0.0;
      double scaled_feasibility_l1 = 0.0;
      double projected_stationarity = 0.0;
      double normalized_lagrangian_gradient = 0.0;
      double normalized_dual_violation = 0.0;
      double normalized_bound_dual_violation = 0.0;
      double normalized_inequality_dual_violation = 0.0;
      int most_violated_bound_index = -1;
      int most_violated_bound_side = 0;
      double kkt_regularization = 0.0;
      double hessian_max_abs_entry = 0.0;
      unsigned int kkt_linear_iterations = 0;
      unsigned int kkt_linear_restarts = 0;
      unsigned int kkt_linear_matvecs = 0;
      double kkt_relative_residual = 0.0;
      bool hessian_magnitude_reset = false;
      double qp_step_norm = 0.0;
      double qp_model_directional_derivative = 0.0;
      double accepted_alpha = 0.0;
      double actual_step_norm = 0.0;
      double actual_directional_derivative = 0.0;
      double accepted_objective_change = 0.0;
      double accepted_feasibility_l1 = 0.0;
      double last_trial_alpha = 0.0;
      double last_trial_actual_step_norm = 0.0;
      double last_trial_directional_derivative = 0.0;
      double last_trial_objective_change = 0.0;
      double last_trial_feasibility_l1 = 0.0;
    };
    std::vector<IterationTrace> iteration_trace;
    std::vector<QPLinearTrace> qp_linear_trace;
    unsigned int iterations = 0;
    unsigned int objective_evaluations = 0;
    unsigned int line_search_backtracks = 0;
    unsigned int active_set_changes = 0;
    unsigned int trust_region_capped_steps = 0;
    unsigned int equality_restoration_calls = 0;
    double objective = std::numeric_limits<double>::quiet_NaN();
    double equality_violation = std::numeric_limits<double>::infinity();
    double scaled_equality_violation = std::numeric_limits<double>::infinity();
    double inequality_violation = std::numeric_limits<double>::infinity();
    double scaled_inequality_violation = std::numeric_limits<double>::infinity();
    double bound_violation = std::numeric_limits<double>::infinity();
    double projected_stationarity = std::numeric_limits<double>::infinity();
    double step_norm = 0.0;
    bool trust_region_limited = false;
    bool limited_memory_bfgs = false;
    bool hessian_magnitude_is_upper_bound = false;
    unsigned int bfgs_memory_size = 0;
    double maximum_kkt_regularization = 0.0;
    double maximum_equality_restoration_norm = 0.0;
    double maximum_restoration_residual_before = 0.0;
    double maximum_restoration_residual_after = 0.0;
    double last_line_search_alpha = 0.0;
    unsigned int last_fraction_to_boundary_index =
      std::numeric_limits<unsigned int>::max();
    double last_fraction_to_boundary_x = 0.0;
    double last_fraction_to_boundary_bound = 0.0;
    double last_fraction_to_boundary_step = 0.0;
    double last_line_search_objective_change = 0.0;
    double last_line_search_directional_derivative = 0.0;
    double last_line_search_feasibility_l1 = 0.0;
    double last_qp_step_norm = 0.0;
    double last_qp_model_directional_derivative = 0.0;
    double first_line_search_objective_change = 0.0;
    double first_line_search_directional_derivative = 0.0;
    double first_line_search_feasibility_l1 = 0.0;
    double first_line_search_actual_step_norm = 0.0;
    bool first_line_search_trial_evaluated = false;
    bool last_line_search_trial_evaluated = false;
    unsigned int variables = 0;
    unsigned int equalities = 0;
    unsigned int qp_solves = 0;
    unsigned int selected_kkt_snapshot_qp = 0;
    std::string selected_kkt_snapshot_path;
    std::string selected_kkt_snapshot_status = "disabled";
    unsigned int total_kkt_linear_iterations = 0;
    unsigned int total_kkt_linear_matvecs = 0;
    unsigned int maximum_kkt_linear_restarts = 0;
    unsigned int kkt_linear_failures_recovered = 0;
    double maximum_kkt_relative_residual = 0.0;
    unsigned int maximum_kkt_dimension = 0;
    std::string kkt_linear_solver = "dense_gaussian";
    double equality_jacobian_seconds = 0.0;
    double qp_solve_seconds = 0.0;
    double feasibility_restoration_seconds = 0.0;
    unsigned int non_descent_hessian_resets = 0;
    unsigned int hessian_magnitude_resets = 0;
    double maximum_bfgs_hessian_abs_entry = 0.0;
    double hessian_abs_entry_reset_threshold =
      std::numeric_limits<double>::infinity();
    bool converged = false;
    std::string stop_reason = "not_started";
  };

  struct DenseEqualitySQPResult
  {
    DenseVector x;
    DenseEqualitySQPDiagnostics diagnostics;
  };

  namespace dense_sqp_detail
  {
    inline double norm_inf(const DenseVector &v)
    {
      double result = 0.0;
      for (const double value : v)
        result = std::max(result, std::abs(value));
      return result;
    }

    inline double norm_two(const DenseVector &v)
    {
      double squared = 0.0;
      for (const double value : v) squared += value * value;
      return std::sqrt(squared);
    }

    inline double dot(const DenseVector &a, const DenseVector &b)
    {
      if (a.size() != b.size())
        throw std::invalid_argument("dense SQP vector size mismatch");
      double result = 0.0;
      for (std::size_t i = 0; i < a.size(); ++i)
        result += a[i] * b[i];
      return result;
    }

    inline DenseVector matvec(const DenseMatrix &a, const DenseVector &x)
    {
      DenseVector result(a.size(), 0.0);
      for (std::size_t i = 0; i < a.size(); ++i)
        result[i] = dot(a[i], x);
      return result;
    }

    inline DenseVector solve(DenseMatrix a, DenseVector b)
    {
      const std::size_t n = b.size();
      if (a.size() != n)
        throw std::invalid_argument("dense SQP linear system is not square");
      for (const auto &row : a)
        if (row.size() != n)
          throw std::invalid_argument("dense SQP linear system is not square");
      for (std::size_t k = 0; k < n; ++k)
        {
          std::size_t pivot = k;
          for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(a[i][k]) > std::abs(a[pivot][k])) pivot = i;
          if (std::abs(a[pivot][k]) < 1e-14)
            throw std::runtime_error("singular dense SQP KKT system");
          std::swap(a[k], a[pivot]);
          std::swap(b[k], b[pivot]);
          const double diagonal = a[k][k];
          for (std::size_t j = k; j < n; ++j) a[k][j] /= diagonal;
          b[k] /= diagonal;
          for (std::size_t i = 0; i < n; ++i)
            if (i != k)
              {
                const double factor = a[i][k];
                for (std::size_t j = k; j < n; ++j)
                  a[i][j] -= factor * a[k][j];
                b[i] -= factor * b[k];
              }
        }
      return b;
    }

    inline double equality_error(const DenseVector &c)
    {
      return norm_inf(c);
    }

    inline double inequality_error(const DenseVector &g)
    {
      double result = 0.0;
      for (const double value : g) result = std::max(result, value);
      return std::max(0.0, result);
    }

    inline double bound_error(const DenseVector &x, const DenseVector &lower,
                              const DenseVector &upper)
    {
      double result = 0.0;
      for (std::size_t i = 0; i < x.size(); ++i)
        result = std::max(result, std::max(lower[i] - x[i], x[i] - upper[i]));
      return std::max(0.0, result);
    }

    inline DenseVector gradient(const DenseEqualitySQPCallbacks &cb,
                                const DenseVector &x)
    {
      auto g = cb.objective_gradient(x);
      if (g.size() != x.size())
        throw std::invalid_argument("objective gradient has wrong size");
      return g;
    }

    inline DenseMatrix jacobian(const std::function<DenseMatrix(const DenseVector &)> &f,
                                const DenseVector &x, std::size_t rows)
    {
      if (rows == 0) return {};
      auto j = f(x);
      if (j.size() != rows)
        throw std::invalid_argument("constraint Jacobian has wrong row count");
      for (const auto &row : j)
        if (row.size() != x.size())
          throw std::invalid_argument("constraint Jacobian has wrong column count");
      return j;
    }

    inline SparseRows sparse_jacobian(
      const DenseEqualitySQPCallbacks &cb, const DenseVector &x,
      std::size_t rows)
    {
      if (rows == 0) return {};
      if (cb.equality_jacobian_sparse)
        {
          auto result = cb.equality_jacobian_sparse(x);
          if (result.size() != rows)
            throw std::invalid_argument("sparse equality Jacobian has wrong row count");
          for (const auto &row : result)
            {
              std::size_t previous = 0;
              bool first = true;
              for (const auto &[column, value] : row)
                {
                  if (column >= x.size() || !std::isfinite(value) ||
                      (!first && column <= previous))
                    throw std::invalid_argument(
                      "sparse equality Jacobian rows must be finite, sorted, unique, and in range");
                  previous = column;
                  first = false;
                }
            }
          return result;
        }
      const auto dense = jacobian(cb.equality_jacobian, x, rows);
      SparseRows result(rows);
      for (std::size_t r = 0; r < rows; ++r)
        for (std::size_t c = 0; c < x.size(); ++c)
          if (dense[r][c] != 0.0)
            result[r].emplace_back(c, dense[r][c]);
      return result;
    }

    inline SparseRow sparse_row(const DenseVector &dense)
    {
      SparseRow result;
      for (std::size_t c = 0; c < dense.size(); ++c)
        if (dense[c] != 0.0)
          result.emplace_back(c, dense[c]);
      return result;
    }

    inline double row_dot(const SparseRow &row, const DenseVector &x)
    {
      double result = 0.0;
      for (const auto &[column, value] : row)
        result += value * x[column];
      return result;
    }

    class LimitedMemoryBFGS
    {
    public:
      explicit LimitedMemoryBFGS(const unsigned int memory = 0)
        : memory_(memory)
      {}

      void reset(const double diagonal, const std::size_t dimension = 0)
      {
        gamma_ = diagonal;
        dimension_ = dimension;
        pairs_.clear();
        terms_.clear();
      }

      DenseVector apply(const DenseVector &v) const
      {
        DenseVector result(v.size());
        for (std::size_t i = 0; i < v.size(); ++i)
          result[i] = gamma_ * v[i];
        for (const auto &term : terms_)
          {
            const double yv = dot(term.y, v) / term.sy;
            const double bsv = dot(term.bs, v) / term.sbs;
            for (std::size_t i = 0; i < v.size(); ++i)
              result[i] += term.y[i] * yv - term.bs[i] * bsv;
          }
        return result;
      }

      DenseVector apply_inverse(const DenseVector &v) const
      {
        DenseVector q = v;
        DenseVector alpha(pairs_.size(), 0.0);
        DenseVector rho(pairs_.size(), 0.0);
        for (std::size_t reverse = pairs_.size(); reverse-- > 0;)
          {
            const auto &[s, y] = pairs_[reverse];
            const double sy = dot(s, y);
            if (!(std::isfinite(sy) && sy > 1e-14))
              throw std::runtime_error("L-BFGS inverse has invalid secant curvature");
            rho[reverse] = 1.0 / sy;
            alpha[reverse] = rho[reverse] * dot(s, q);
            for (std::size_t i = 0; i < q.size(); ++i)
              q[i] -= alpha[reverse] * y[i];
          }
        DenseVector result(q.size());
        for (std::size_t i = 0; i < q.size(); ++i)
          result[i] = q[i] / gamma_;
        for (std::size_t index = 0; index < pairs_.size(); ++index)
          {
            const auto &[s, y] = pairs_[index];
            const double beta = rho[index] * dot(y, result);
            for (std::size_t i = 0; i < result.size(); ++i)
              result[i] += s[i] * (alpha[index] - beta);
          }
        return result;
      }

      LowRankInverseHessian inverse_low_rank_representation() const
      {
        LowRankInverseHessian result;
        result.dimension = dimension_;
        result.alpha = 1.0 / gamma_;
        if (!(std::isfinite(result.alpha) && result.alpha > 0.0))
          throw std::runtime_error("L-BFGS inverse has invalid initial scale");
        for (const auto &[s, y] : pairs_)
          {
            const double sy = dot(s, y);
            if (!(std::isfinite(sy) && sy > 1e-14))
              throw std::runtime_error(
                "L-BFGS inverse has invalid secant curvature");
            const std::size_t old_rank = result.basis_columns.size();
            DenseVector w(dimension_);
            for (std::size_t i = 0; i < dimension_; ++i)
              w[i] = result.alpha * y[i];
            DenseVector projections(old_rank, 0.0), coefficients(old_rank, 0.0);
            for (std::size_t b = 0; b < old_rank; ++b)
              projections[b] = dot(result.basis_columns[b], y);
            for (std::size_t a = 0; a < old_rank; ++a)
              {
                for (std::size_t b = 0; b < old_rank; ++b)
                  coefficients[a] += result.core[a][b] * projections[b];
                for (std::size_t i = 0; i < dimension_; ++i)
                  w[i] += result.basis_columns[a][i] * coefficients[a];
              }
            const double yhy = dot(y, w);
            const double rho = 1.0 / sy;
            const double diagonal = rho + rho * rho * yhy;
            if (!(std::isfinite(diagonal) && std::isfinite(rho)))
              throw std::runtime_error(
                "L-BFGS inverse low-rank update is non-finite");

            DenseMatrix expanded(old_rank + 2,
                                 DenseVector(old_rank + 2, 0.0));
            for (std::size_t i = 0; i < old_rank; ++i)
              for (std::size_t j = 0; j < old_rank; ++j)
                expanded[i][j] = result.core[i][j];
            expanded[old_rank][old_rank] = diagonal;
            expanded[old_rank][old_rank + 1] = -rho;
            expanded[old_rank + 1][old_rank] = -rho;
            result.core = std::move(expanded);
            result.basis_columns.push_back(s);
            result.basis_columns.push_back(std::move(w));
          }
        return result;
      }

      double initial_scale() const { return gamma_; }

      const std::deque<std::pair<DenseVector, DenseVector>> &pairs() const
      {
        return pairs_;
      }

      void restore_state(
        const std::size_t dimension, const double initial_scale,
        const std::vector<std::pair<DenseVector, DenseVector>> &pairs)
      {
        if (dimension == 0 ||
            !(std::isfinite(initial_scale) && initial_scale > 0.0))
          throw std::invalid_argument(
            "L-BFGS replay state has invalid dimensions or scale");
        for (const auto &[s, y] : pairs)
          if (s.size() != dimension || y.size() != dimension)
            throw std::invalid_argument(
              "L-BFGS replay pair has the wrong dimension");
        memory_ = static_cast<unsigned int>(pairs.size());
        dimension_ = dimension;
        gamma_ = initial_scale;
        pairs_.assign(pairs.begin(), pairs.end());
        rebuild_terms();
      }

      DenseVector diagonal() const
      {
        DenseVector result(dimension_, gamma_);
        for (const auto &term : terms_)
          for (std::size_t i = 0; i < dimension_; ++i)
            result[i] += term.y[i] * term.y[i] / term.sy -
                         term.bs[i] * term.bs[i] / term.sbs;
        for (double &value : result)
          value = std::max(value, 1e-12 * std::max(1.0, gamma_));
        return result;
      }

      double maximum_abs_entry_bound() const
      {
        double bound = std::abs(gamma_);
        for (const auto &term : terms_)
          bound += norm_inf(term.y) * norm_inf(term.y) / std::abs(term.sy) +
                   norm_inf(term.bs) * norm_inf(term.bs) / std::abs(term.sbs);
        return bound;
      }

      bool update(const DenseVector &s, DenseVector y)
      {
        if (s.size() != dimension_ && dimension_ != 0)
          throw std::invalid_argument("L-BFGS secant dimension mismatch");
        dimension_ = s.size();
        const auto bs = apply(s);
        const double sbs = dot(s, bs);
        double sy = dot(s, y);
        if (sbs > 1e-14 && sy < 0.2 * sbs)
          {
            const double theta = 0.8 * sbs / (sbs - sy);
            for (std::size_t i = 0; i < y.size(); ++i)
              y[i] = theta * y[i] + (1.0 - theta) * bs[i];
            sy = dot(s, y);
          }
        const double relative_curvature_floor =
          1e-8 * norm_two(s) * norm_two(y);
        if (!(sbs > 1e-14 &&
              sy > std::max(1e-14, relative_curvature_floor)))
          return false;
        const double yy = dot(y, y);
        const double direct_scale = yy / sy;
        if (std::isfinite(direct_scale) && direct_scale > 1e-12)
          // Use the newest secant's direct Hessian scale; the inverse
          // two-loop recursion uses the reciprocal as its initial metric.
          gamma_ = direct_scale;
        pairs_.emplace_back(s, std::move(y));
        while (pairs_.size() > memory_)
          pairs_.pop_front();
        rebuild_terms();
        return true;
      }

      DenseMatrix materialize() const
      {
        DenseMatrix result(dimension_, DenseVector(dimension_, 0.0));
        for (std::size_t column = 0; column < dimension_; ++column)
          {
            DenseVector basis(dimension_, 0.0);
            basis[column] = 1.0;
            const auto action = apply(basis);
            for (std::size_t row = 0; row < dimension_; ++row)
              result[row][column] = action[row];
          }
        return result;
      }

      std::size_t dimension() const { return dimension_; }
      std::size_t stored_pairs() const { return pairs_.size(); }

    private:
      struct Term
      {
        DenseVector y;
        DenseVector bs;
        double sbs = 0.0;
        double sy = 0.0;
      };
      unsigned int memory_ = 0;
      std::size_t dimension_ = 0;
      double gamma_ = 1.0;
      std::deque<std::pair<DenseVector, DenseVector>> pairs_;
      std::vector<Term> terms_;

      void rebuild_terms()
      {
        const auto previous_pairs = pairs_;
        std::deque<std::pair<DenseVector, DenseVector>> accepted_pairs;
        terms_.clear();
        terms_.reserve(previous_pairs.size());
        for (const auto &[s, y] : previous_pairs)
          {
            DenseVector bs(dimension_);
            for (std::size_t i = 0; i < dimension_; ++i)
              bs[i] = gamma_ * s[i];
            for (const auto &term : terms_)
              {
                const double yv = dot(term.y, s) / term.sy;
                const double bsv = dot(term.bs, s) / term.sbs;
                for (std::size_t i = 0; i < dimension_; ++i)
                  bs[i] += term.y[i] * yv - term.bs[i] * bsv;
              }
            const double sbs = dot(s, bs);
            const double sy = dot(s, y);
            if (sbs > 1e-14 && sy > 1e-14)
              {
                accepted_pairs.emplace_back(s, y);
                terms_.push_back({y, std::move(bs), sbs, sy});
              }
          }
        pairs_ = std::move(accepted_pairs);
      }
    };

    struct GMRESResult
    {
      DenseVector solution;
      unsigned int iterations = 0;
      unsigned int restarts = 0;
      unsigned int matrix_vector_products = 0;
      double relative_residual = std::numeric_limits<double>::infinity();
      double schur_setup_seconds = 0.0;
      double schur_apply_seconds = 0.0;
      unsigned int schur_low_rank_fallbacks = 0;
      bool converged = false;
    };

    inline GMRESResult solve_matrix_free_kkt(
      const std::size_t n, const SparseRows &constraints,
      const DenseVector &rhs, const std::function<DenseVector(const DenseVector &)> &apply_hessian,
      const std::function<DenseVector(const DenseVector &)> &apply_inverse_hessian,
      const DenseVector &hessian_diagonal, const double regularization,
      const MatrixFreeKKTOptions &options, const double scale,
      const SparseSchurPreconditionerFactory &schur_factory,
      const LowRankSparseSchurPreconditionerFactory &low_rank_schur_factory = {},
      const LowRankInverseHessian *low_rank_inverse_hessian = nullptr,
      SparseSchurSetupDiagnostics *schur_setup_diagnostics = nullptr)
    {
      const std::size_t m = constraints.size(), size = n + m;
      const double rhs_norm = norm_two(rhs);
      GMRESResult result;
      result.solution.assign(size, 0.0);
      if (rhs_norm == 0.0)
        {
          result.relative_residual = 0.0;
          result.converged = true;
          return result;
        }
      DenseVector inverse_hessian_diagonal(n), inverse_schur_diagonal(m);
      for (std::size_t i = 0; i < n; ++i)
        inverse_hessian_diagonal[i] = 1.0 /
          std::max(std::abs(hessian_diagonal[i]), 1e-12 * scale);
      for (std::size_t r = 0; r < m; ++r)
        {
          double schur_diagonal = regularization;
          for (const auto &[column, value] : constraints[r])
            schur_diagonal += value * value * inverse_hessian_diagonal[column];
          inverse_schur_diagonal[r] = 1.0 /
            std::max(std::abs(schur_diagonal), 1e-12 * scale);
        }
      SparseSchurSolve solve_schur;
      const auto schur_setup_start = std::chrono::steady_clock::now();
      if (low_rank_schur_factory && low_rank_inverse_hessian)
        solve_schur = low_rank_schur_factory(
          constraints, regularization, *low_rank_inverse_hessian,
          apply_inverse_hessian, schur_setup_diagnostics);
      else if (schur_factory)
        solve_schur = schur_factory(constraints, hessian_diagonal,
                                    regularization, apply_inverse_hessian);
      else
        solve_schur = [inverse_schur_diagonal](const DenseVector &right_hand_side) {
          if (right_hand_side.size() != inverse_schur_diagonal.size())
            throw std::runtime_error("matrix-free Schur preconditioner has wrong size");
          DenseVector result(right_hand_side.size());
          for (std::size_t i = 0; i < result.size(); ++i)
            result[i] = inverse_schur_diagonal[i] * right_hand_side[i];
          return result;
        };
      result.schur_setup_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - schur_setup_start).count();
      const auto apply_schur = [&](const DenseVector &rhs) {
        const auto start = std::chrono::steady_clock::now();
        auto value = solve_schur(rhs);
        result.schur_apply_seconds += std::chrono::duration<double>(
          std::chrono::steady_clock::now() - start).count();
        return value;
      };
      const auto apply_kkt = [&](const DenseVector &v) {
        ++result.matrix_vector_products;
        DenseVector primal(v.begin(), v.begin() + n);
        DenseVector top = apply_hessian(primal);
        if (top.size() != n)
          throw std::runtime_error("Hessian operator returned the wrong size");
        DenseVector bottom(m, 0.0);
        for (std::size_t r = 0; r < m; ++r)
          {
            bottom[r] = -regularization * v[n + r];
            for (const auto &[column, value] : constraints[r])
              {
                top[column] += value * v[n + r];
                bottom[r] += value * primal[column];
              }
          }
        top.insert(top.end(), bottom.begin(), bottom.end());
        return top;
      };
      const auto apply_preconditioner = [&](const DenseVector &v) {
        // Apply the inverse of the upper block-triangular preconditioner
        // [D A^T; 0 -S], where D approximates B and S approximates
        // A D^-1 A^T + δI. The production Schur factory can retain a sparse
        // UMFPACK factorization across all GMRES iterations for this QP.
        DenseVector scaled(size, 0.0);
        DenseVector dual_rhs(v.begin() + n, v.end());
        auto schur_solution = apply_schur(dual_rhs);
        if (schur_solution.size() != m)
          throw std::runtime_error("matrix-free Schur solve returned the wrong size");
        DenseVector primal(v.begin(), v.begin() + n);
        for (std::size_t r = 0; r < m; ++r)
          scaled[n + r] = -schur_solution[r];
        for (std::size_t r = 0; r < m; ++r)
          for (const auto &[column, coefficient] : constraints[r])
            primal[column] += coefficient * schur_solution[r];
        primal = apply_inverse_hessian(primal);
        if (primal.size() != n)
          throw std::runtime_error("inverse Hessian operator returned the wrong size");
        std::copy(primal.begin(), primal.end(), scaled.begin());
        return scaled;
      };
      const auto apply_right_preconditioned = [&](const DenseVector &v) {
        return apply_kkt(apply_preconditioner(v));
      };
      DenseVector z(size, 0.0);
      const unsigned int restart = std::max(1u, options.restart);
      while (result.iterations < options.maximum_iterations)
        {
          DenseVector residual = rhs;
          const auto current = apply_right_preconditioned(z);
          for (std::size_t i = 0; i < size; ++i)
            residual[i] -= current[i];
          const double beta = norm_two(residual);
          result.relative_residual = beta / rhs_norm;
          if (result.relative_residual <= options.relative_tolerance)
            {
              result.solution = apply_preconditioner(z);
              const auto product = apply_kkt(result.solution);
              DenseVector true_residual(rhs.size());
              for (std::size_t i = 0; i < rhs.size(); ++i)
                true_residual[i] = rhs[i] - product[i];
              result.relative_residual = norm_two(true_residual) / rhs_norm;
              result.converged = result.relative_residual <=
                                 options.relative_tolerance;
              if (result.converged)
                return result;
              if (beta == 0.0)
                throw std::runtime_error(
                  "matrix-free KKT GMRES stagnated before true residual tolerance");
            }
          std::vector<DenseVector> basis;
          basis.reserve(restart + 1);
          for (double &v : residual) v /= beta;
          basis.push_back(std::move(residual));
          DenseMatrix h(restart + 1, DenseVector(restart, 0.0));
          DenseVector cosine(restart, 0.0), sine(restart, 0.0);
          DenseVector g(restart + 1, 0.0);
          g[0] = beta;
          unsigned int used = 0;
          bool estimated_converged = false;
          for (unsigned int j = 0; j < restart &&
               result.iterations < options.maximum_iterations; ++j)
            {
              DenseVector w = apply_right_preconditioned(basis[j]);
              // Two-pass modified Gram-Schmidt limits loss of orthogonality
              // for the scaled saddle system across long restarted solves.
              for (unsigned int pass = 0; pass < 2; ++pass)
                for (unsigned int i = 0; i <= j; ++i)
                  {
                    const double projection = dot(w, basis[i]);
                    h[i][j] += projection;
                    for (std::size_t k = 0; k < size; ++k)
                      w[k] -= projection * basis[i][k];
                  }
              h[j + 1][j] = norm_two(w);
              if (h[j + 1][j] > 0.0)
                {
                  for (double &v : w) v /= h[j + 1][j];
                  basis.push_back(std::move(w));
                }
              else
                basis.emplace_back(size, 0.0);
              for (unsigned int i = 0; i < j; ++i)
                {
                  const double first = cosine[i] * h[i][j] + sine[i] * h[i + 1][j];
                  const double second = -sine[i] * h[i][j] + cosine[i] * h[i + 1][j];
                  h[i][j] = first;
                  h[i + 1][j] = second;
                }
              const double denominator = std::hypot(h[j][j], h[j + 1][j]);
              cosine[j] = denominator == 0.0 ? 1.0 : h[j][j] / denominator;
              sine[j] = denominator == 0.0 ? 0.0 : h[j + 1][j] / denominator;
              h[j][j] = cosine[j] * h[j][j] + sine[j] * h[j + 1][j];
              h[j + 1][j] = 0.0;
              g[j + 1] = -sine[j] * g[j];
              g[j] *= cosine[j];
              ++result.iterations;
              used = j + 1;
              if (std::abs(g[j + 1]) / rhs_norm <= options.relative_tolerance ||
                  denominator == 0.0)
                {
                  estimated_converged = true;
                  break;
                }
            }
          DenseVector coefficients(used, 0.0);
          for (std::size_t reverse = used; reverse-- > 0;)
            {
              double value = g[reverse];
              for (std::size_t j = reverse + 1; j < used; ++j)
                value -= h[reverse][j] * coefficients[j];
              if (std::abs(h[reverse][reverse]) <=
                  std::numeric_limits<double>::epsilon() * scale)
                throw std::runtime_error("matrix-free KKT GMRES broke down");
              coefficients[reverse] = value / h[reverse][reverse];
            }
          for (std::size_t j = 0; j < used; ++j)
            for (std::size_t i = 0; i < size; ++i)
              z[i] += coefficients[j] * basis[j][i];
          ++result.restarts;
          (void)estimated_converged;
        }
      DenseVector preconditioned_solution = apply_preconditioner(z);
      const auto final_product = apply_kkt(preconditioned_solution);
      DenseVector final_residual(size);
      for (std::size_t i = 0; i < size; ++i)
        final_residual[i] = rhs[i] - final_product[i];
      result.relative_residual = norm_two(final_residual) / rhs_norm;
      result.solution = std::move(preconditioned_solution);
      result.converged = result.relative_residual <= options.relative_tolerance;
      return result;
    }

    struct QPSolution
    {
      DenseVector step;
      DenseVector multipliers;
      double regularization = 0.0;
      unsigned int linear_iterations = 0;
      unsigned int linear_restarts = 0;
      unsigned int linear_matvecs = 0;
      double relative_linear_residual = 0.0;
      double schur_setup_seconds = 0.0;
      double schur_apply_seconds = 0.0;
      unsigned int schur_low_rank_fallbacks = 0;
      unsigned int regularization_retries = 0;
      unsigned int linear_failures = 0;
    };

    inline constexpr double kkt_regularization_retry_scales[] = {
      0.0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2};

    inline QPSolution qp_step(const DenseMatrix &hessian,
                              const DenseVector &grad,
                              const SparseRows &constraints,
                              const DenseVector &rhs,
                              const DenseKKTLinearSolver &linear_solver,
                              const SparseKKTLinearSolver &sparse_solver,
                              const bool use_matrix_free,
                              const std::function<DenseVector(const DenseVector &)> &apply_hessian,
                              const std::function<DenseVector(const DenseVector &)> &apply_inverse_hessian,
                              const DenseVector &hessian_diagonal,
                              const MatrixFreeKKTOptions &matrix_free_options,
                              const SparseSchurPreconditionerFactory &schur_factory,
                              const LowRankSparseSchurPreconditionerFactory &low_rank_schur_factory = {},
                              const LowRankInverseHessian *low_rank_inverse_hessian = nullptr)
    {
      const std::size_t n = grad.size(), m = constraints.size();
      DenseVector b(n + m, 0.0);
      for (std::size_t i = 0; i < n; ++i)
        b[i] = -grad[i];
      for (std::size_t r = 0; r < m; ++r)
        b[n + r] = rhs[r];
      double matrix_scale = 1.0;
      for (const auto &row : hessian)
        for (const double value : row)
          matrix_scale = std::max(matrix_scale, std::abs(value));
      if (use_matrix_free)
        for (const double value : hessian_diagonal)
          matrix_scale = std::max(matrix_scale, std::abs(value));
      for (const auto &row : constraints)
        for (const auto &[column, value] : row)
          {
            (void)column;
            matrix_scale = std::max(matrix_scale, std::abs(value));
          }
      DenseMatrix base_kkt;
      if (!sparse_solver && !use_matrix_free)
        {
          base_kkt.assign(n + m, DenseVector(n + m, 0.0));
          for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
              base_kkt[i][j] = hessian[i][j];
          for (std::size_t r = 0; r < m; ++r)
            for (const auto &[j, value] : constraints[r])
              base_kkt[j][n + r] = base_kkt[n + r][j] = value;
        }
      DenseVector solution;
      double regularization = 0.0;
      bool solved = false;
      unsigned int linear_failures = 0;
      unsigned int schur_low_rank_fallbacks = 0;
      std::string last_linear_failure;
      GMRESResult iterative_result;
      unsigned int total_iterations = 0, total_restarts = 0, total_matvecs = 0;
      double total_schur_setup_seconds = 0.0, total_schur_apply_seconds = 0.0;
      double final_relative_residual = std::numeric_limits<double>::infinity();
      for (const double retry_scale : kkt_regularization_retry_scales)
        {
          regularization = retry_scale * matrix_scale;
          SparseSchurSetupDiagnostics schur_setup_diagnostics;
          bool fallback_counted = false;
          try
            {
              if (use_matrix_free)
                {
                  iterative_result = solve_matrix_free_kkt(
                    n, constraints, b, apply_hessian, apply_inverse_hessian,
                    hessian_diagonal,
                    regularization, matrix_free_options, matrix_scale,
                    schur_factory, low_rank_schur_factory,
                    low_rank_inverse_hessian, &schur_setup_diagnostics);
                  schur_low_rank_fallbacks +=
                    schur_setup_diagnostics.low_rank_fallback ? 1u : 0u;
                  fallback_counted = true;
                  total_iterations += iterative_result.iterations;
                  total_restarts += iterative_result.restarts;
                  total_matvecs += iterative_result.matrix_vector_products;
                  total_schur_setup_seconds += iterative_result.schur_setup_seconds;
                  total_schur_apply_seconds += iterative_result.schur_apply_seconds;
                  final_relative_residual = iterative_result.relative_residual;
                  if (!iterative_result.converged)
                    throw std::runtime_error(
                      "matrix-free KKT GMRES did not converge: relative residual=" +
                      std::to_string(iterative_result.relative_residual) +
                      ", iterations=" +
                      std::to_string(iterative_result.iterations));
                  solution = iterative_result.solution;
                }
              else if (sparse_solver)
                solution = sparse_solver(hessian, constraints, b, regularization);
              else
                {
                  auto kkt = base_kkt;
                  if (regularization > 0.0)
                    for (std::size_t r = 0; r < m; ++r)
                      kkt[n + r][n + r] = -regularization;
                  solution = linear_solver ? linear_solver(kkt, b) :
                    solve(std::move(kkt), b);
                }
              solved = true;
              break;
            }
          catch (const std::runtime_error &error)
            {
              if (!fallback_counted &&
                  schur_setup_diagnostics.low_rank_fallback)
                ++schur_low_rank_fallbacks;
              ++linear_failures;
              last_linear_failure = error.what();
            }
        }
      if (!solved)
        {
          std::ostringstream failure;
          failure << "dense SQP KKT system failed after regularization retries: "
                  << last_linear_failure
                  << "; retries=" << linear_failures
                  << "; GMRES iterations=" << total_iterations
                  << "; restarts=" << total_restarts
                  << "; matvecs=" << total_matvecs
                  << "; last true relative residual=" << final_relative_residual
                  << "; Schur setup seconds=" << total_schur_setup_seconds
                  << "; Schur apply seconds=" << total_schur_apply_seconds
                  << "; low-rank Schur exact-factor fallbacks="
                  << schur_low_rank_fallbacks;
          throw std::runtime_error(failure.str());
        }
      QPSolution result;
      result.step.assign(solution.begin(), solution.begin() + n);
      result.multipliers.assign(solution.begin() + n, solution.end());
      result.regularization = regularization;
      result.linear_iterations = total_iterations;
      result.linear_restarts = total_restarts;
      result.linear_matvecs = total_matvecs;
      result.relative_linear_residual = final_relative_residual;
      result.linear_failures = linear_failures;
      result.schur_setup_seconds = total_schur_setup_seconds;
      result.schur_apply_seconds = total_schur_apply_seconds;
      result.schur_low_rank_fallbacks = schur_low_rank_fallbacks;
      result.regularization_retries = linear_failures;
      return result;
    }

    inline DenseVector clamp(const DenseVector &x, const DenseVector &lower,
                             const DenseVector &upper)
    {
      DenseVector result(x.size());
      for (std::size_t i = 0; i < x.size(); ++i)
        result[i] = std::max(lower[i], std::min(upper[i], x[i]));
      return result;
    }
  } // namespace dense_sqp_detail

  inline DenseEqualitySQPResult minimize_dense_sand_sqp(
    DenseVector initial, const DenseVector &lower, const DenseVector &upper,
    const DenseEqualitySQPCallbacks &cb,
    const DenseEqualitySQPOptions &options = {})
  {
    using namespace dense_sqp_detail;
    if (initial.empty() || lower.size() != initial.size() ||
        upper.size() != initial.size() || !cb.objective ||
        !cb.objective_gradient || !cb.equalities ||
        (!cb.equality_jacobian && !cb.equality_jacobian_sparse) ||
        options.max_iterations == 0 || options.max_line_search_steps == 0 ||
        !(std::isfinite(options.initial_hessian_diagonal) &&
          options.initial_hessian_diagonal > 0.0) ||
        !(options.feasibility_tolerance > 0.0) ||
        !(options.stationarity_tolerance > 0.0) ||
        std::isnan(options.maximum_hessian_abs_entry_before_reset) ||
        !(options.maximum_hessian_abs_entry_before_reset > 0.0) ||
        !(std::isfinite(options.maximum_step_norm) &&
          options.maximum_step_norm > 0.0) ||
        !(std::isfinite(options.nonlinear_feasibility_allowance) &&
          options.nonlinear_feasibility_allowance >= 0.0) ||
        (options.use_matrix_free_kkt &&
         (options.matrix_free_kkt.restart == 0 ||
          options.matrix_free_kkt.maximum_iterations == 0 ||
          !(std::isfinite(options.matrix_free_kkt.relative_tolerance) &&
            options.matrix_free_kkt.relative_tolerance > 0.0))))
      throw std::invalid_argument("invalid dense equality SQP inputs");
    for (std::size_t i = 0; i < initial.size(); ++i)
      if (std::isnan(lower[i]) || std::isnan(upper[i]) || !(lower[i] < upper[i]) ||
          !std::isfinite(initial[i]))
        throw std::invalid_argument("dense SQP requires non-NaN ordered bounds and finite initial values");
    if (static_cast<bool>(cb.inequalities) !=
        static_cast<bool>(cb.inequality_jacobian))
      throw std::invalid_argument("inequality callback and Jacobian must be paired");
    if ((options.matrix_free_kkt_snapshot_qp != 0 &&
         options.matrix_free_kkt_snapshot_min_iterations != 0) ||
        (static_cast<bool>(options.matrix_free_kkt_selected_snapshot) !=
         (options.matrix_free_kkt_snapshot_qp != 0 ||
          options.matrix_free_kkt_snapshot_min_iterations != 0)) ||
        (options.matrix_free_kkt_selected_snapshot &&
         (!options.use_matrix_free_kkt || options.lbfgs_memory == 0)))
      throw std::invalid_argument("KKT snapshot requires exactly one selector and matrix-free L-BFGS");

    DenseEqualitySQPDiagnostics d;
    d.selected_kkt_snapshot_qp = options.matrix_free_kkt_snapshot_qp;
    if (options.matrix_free_kkt_selected_snapshot)
      d.selected_kkt_snapshot_status = "no_match";
    d.hessian_abs_entry_reset_threshold =
      options.maximum_hessian_abs_entry_before_reset;
    d.kkt_linear_solver = options.use_matrix_free_kkt ? "matrix_free_gmres" :
      (options.sparse_kkt_linear_solver ?
      options.kkt_linear_solver_name : (options.kkt_linear_solver ?
        options.kkt_linear_solver_name : "dense_gaussian"));
    DenseVector x = clamp(initial, lower, upper);
    const std::size_t n = x.size();
    d.variables = static_cast<unsigned int>(n);
    dense_sqp_detail::LimitedMemoryBFGS lbfgs(options.lbfgs_memory);
    const bool use_lbfgs = options.lbfgs_memory > 0;
    d.limited_memory_bfgs = use_lbfgs;
    d.hessian_magnitude_is_upper_bound = use_lbfgs;
    d.bfgs_memory_size = options.lbfgs_memory;
    if (use_lbfgs)
      lbfgs.reset(options.initial_hessian_diagonal, n);
    DenseMatrix bmat;
    if (!use_lbfgs)
      {
        bmat.assign(n, DenseVector(n, 0.0));
        for (std::size_t i = 0; i < n; ++i)
          bmat[i][i] = options.initial_hessian_diagonal;
      }
    auto evaluate = [&](const DenseVector &at, double &f, DenseVector &c,
                        DenseVector &g) {
      f = cb.objective(at);
      ++d.objective_evaluations;
      c = cb.equalities(at);
      g = cb.inequalities ? cb.inequalities(at) : DenseVector{};
      if (!std::isfinite(f)) throw std::runtime_error("dense SQP objective is non-finite");
      for (double v : c) if (!std::isfinite(v)) throw std::runtime_error("non-finite equality");
      for (double v : g) if (!std::isfinite(v)) throw std::runtime_error("non-finite inequality");
    };
    double f = 0.0;
    DenseVector c, g;
    evaluate(x, f, c, g);
    const std::size_t me = c.size();
    d.equalities = static_cast<unsigned int>(me);
    if (me == 0)
      throw std::invalid_argument("dense equality SQP requires at least one equality");
    if ((!options.equality_scales.empty() && options.equality_scales.size() != me) ||
        (!options.inequality_scales.empty() && options.inequality_scales.size() != g.size()))
      throw std::invalid_argument("dense SQP residual scales have the wrong size");
    for (double scale : options.equality_scales)
      if (!(std::isfinite(scale) && scale > 0.0))
        throw std::invalid_argument("equality scales must be positive");
    for (double scale : options.inequality_scales)
      if (!(std::isfinite(scale) && scale > 0.0))
        throw std::invalid_argument("inequality scales must be positive");
    auto scaled_eq_error = [&](const DenseVector &values) {
      double error = 0.0;
      for (std::size_t i = 0; i < values.size(); ++i)
        error = std::max(error, std::abs(values[i]) /
          (options.equality_scales.empty() ? 1.0 : options.equality_scales[i]));
      return error;
    };
    auto scaled_ineq_error = [&](const DenseVector &values) {
      double error = 0.0;
      for (std::size_t i = 0; i < values.size(); ++i)
        error = std::max(error, std::max(0.0, values[i]) /
          (options.inequality_scales.empty() ? 1.0 : options.inequality_scales[i]));
      return error;
    };
    auto scaled_feasibility_l1 = [&](const DenseVector &equalities,
                                     const DenseVector &inequalities) {
      double violation = 0.0;
      for (std::size_t i = 0; i < equalities.size(); ++i)
        violation += std::abs(equalities[i]) /
          (options.equality_scales.empty() ? 1.0 : options.equality_scales[i]);
      for (std::size_t i = 0; i < inequalities.size(); ++i)
        violation += std::max(0.0, inequalities[i]) /
          (options.inequality_scales.empty() ? 1.0 : options.inequality_scales[i]);
      return violation;
    };
    auto eq_scale = [&](std::size_t i) {
      return options.equality_scales.empty() ? 1.0 : options.equality_scales[i];
    };
    auto ineq_scale = [&](std::size_t i) {
      return options.inequality_scales.empty() ? 1.0 : options.inequality_scales[i];
    };
    DenseVector grad = gradient(cb, x);
    unsigned int iteration_linear_iterations = 0;
    unsigned int iteration_linear_restarts = 0;
    unsigned int iteration_linear_matvecs = 0;
    double iteration_kkt_residual = 0.0;
    auto measured_qp_step = [&](const DenseVector &objective_gradient,
                                const SparseRows &constraints,
                                const DenseVector &constraint_rhs) {
      const auto start = std::chrono::steady_clock::now();
      ++d.qp_solves;
      d.maximum_kkt_dimension = std::max(
        d.maximum_kkt_dimension,
        static_cast<unsigned int>(n + constraints.size()));
      const auto apply_hessian = [&](const DenseVector &v) {
        return use_lbfgs ? lbfgs.apply(v) : matvec(bmat, v);
      };
      const auto apply_inverse_hessian = [&](const DenseVector &v) {
        if (use_lbfgs)
          return lbfgs.apply_inverse(v);
        DenseVector result(v.size(), 0.0);
        for (std::size_t i = 0; i < v.size(); ++i)
          result[i] = v[i] / std::max(std::abs(bmat[i][i]), 1e-12);
        return result;
      };
      const LowRankInverseHessian low_rank_inverse_hessian = use_lbfgs ?
        lbfgs.inverse_low_rank_representation() : LowRankInverseHessian{};
      const DenseVector hessian_diagonal = use_lbfgs ? lbfgs.diagonal() :
        [&]() {
          DenseVector diagonal(n);
          for (std::size_t i = 0; i < n; ++i) diagonal[i] = bmat[i][i];
          return diagonal;
        }();
      const auto make_snapshot = [&](const std::string &capture_reason) {
        KKTFailureSnapshot snapshot;
        snapshot.sqp_iteration = d.iterations;
        snapshot.qp_solve_index = d.qp_solves;
        snapshot.capture_reason = capture_reason;
        snapshot.primal_dimension = n;
        snapshot.constraints = constraints;
        snapshot.right_hand_side.assign(n + constraints.size(), 0.0);
        for (std::size_t i = 0; i < n; ++i)
          snapshot.right_hand_side[i] = -objective_gradient[i];
        for (std::size_t row = 0; row < constraints.size(); ++row)
          snapshot.right_hand_side[n + row] = constraint_rhs[row];
        snapshot.hessian_diagonal = hessian_diagonal;
        snapshot.matrix_scale = 1.0;
        for (const double value : hessian_diagonal)
          snapshot.matrix_scale = std::max(snapshot.matrix_scale,
                                           std::abs(value));
        for (const auto &row : constraints)
          for (const auto &[column, value] : row)
            {
              (void)column;
              snapshot.matrix_scale = std::max(snapshot.matrix_scale,
                                               std::abs(value));
            }
        snapshot.lbfgs_initial_scale = lbfgs.initial_scale();
        for (const auto &pair : lbfgs.pairs())
          snapshot.lbfgs_pairs.push_back(pair);
        for (const double retry_scale : kkt_regularization_retry_scales)
          snapshot.regularization_scale_factors.push_back(retry_scale);
        snapshot.gmres_options = options.matrix_free_kkt;
        return snapshot;
      };
      if (options.matrix_free_kkt_selected_snapshot && use_lbfgs &&
          options.use_matrix_free_kkt &&
          options.matrix_free_kkt_snapshot_qp == d.qp_solves)
        {
          d.selected_kkt_snapshot_path =
            options.matrix_free_kkt_selected_snapshot(make_snapshot("selected_qp"));
          d.selected_kkt_snapshot_status = "captured";
        }
      const DenseMatrix hessian = options.use_matrix_free_kkt ? DenseMatrix{} :
        (use_lbfgs ? lbfgs.materialize() : bmat);
      QPSolution result;
      try
        {
          result = qp_step(hessian, objective_gradient, constraints,
                           constraint_rhs, options.kkt_linear_solver,
                           options.sparse_kkt_linear_solver,
                           options.use_matrix_free_kkt, apply_hessian,
                           apply_inverse_hessian,
                           hessian_diagonal, options.matrix_free_kkt,
                           options.sparse_schur_preconditioner_factory,
                           options.low_rank_sparse_schur_preconditioner_factory,
                           use_lbfgs ? &low_rank_inverse_hessian : nullptr);
        }
      catch (const std::runtime_error &error)
        {
          const std::string failure = error.what();
          const std::string retry_failure_prefix =
            "dense SQP KKT system failed after regularization retries:";
          if (options.matrix_free_kkt_failure_snapshot && use_lbfgs &&
              options.use_matrix_free_kkt &&
              failure.compare(0, retry_failure_prefix.size(),
                              retry_failure_prefix) == 0)
            {
              const KKTFailureSnapshot snapshot =
                make_snapshot("terminal_failure");
              std::string snapshot_path;
              try
                {
                  snapshot_path =
                    options.matrix_free_kkt_failure_snapshot(snapshot);
                }
              catch (const std::exception &snapshot_error)
                {
                  throw std::runtime_error(
                    failure + "; writing KKT failure snapshot failed: " +
                    snapshot_error.what());
                }
              if (!snapshot_path.empty())
                throw std::runtime_error(
                  failure + "; replay snapshot saved to " + snapshot_path);
            }
          throw;
        }
      if (options.matrix_free_kkt_selected_snapshot && use_lbfgs &&
          options.use_matrix_free_kkt &&
          options.matrix_free_kkt_snapshot_min_iterations != 0 &&
          d.selected_kkt_snapshot_status == "no_match" &&
          result.linear_iterations >= options.matrix_free_kkt_snapshot_min_iterations)
        {
          d.selected_kkt_snapshot_path = options.matrix_free_kkt_selected_snapshot(
            make_snapshot("iteration_threshold"));
          d.selected_kkt_snapshot_qp = d.qp_solves;
          d.selected_kkt_snapshot_status = "captured";
        }
      d.total_kkt_linear_iterations += result.linear_iterations;
      d.total_kkt_linear_matvecs += result.linear_matvecs;
      d.maximum_kkt_linear_restarts = std::max(
        d.maximum_kkt_linear_restarts, result.linear_restarts);
      d.kkt_linear_failures_recovered += result.linear_failures;
      d.qp_linear_trace.push_back({d.iterations,
                                   static_cast<unsigned int>(constraints.size()),
                                   result.linear_iterations,
                                   result.linear_restarts,
                                   result.linear_matvecs,
                                   result.regularization_retries,
                                   result.regularization,
                                   result.relative_linear_residual,
                                   result.schur_setup_seconds,
                                   result.schur_apply_seconds,
                                   result.schur_low_rank_fallbacks});
      iteration_linear_iterations += result.linear_iterations;
      iteration_linear_restarts += result.linear_restarts;
      iteration_linear_matvecs += result.linear_matvecs;
      iteration_kkt_residual = std::max(
        iteration_kkt_residual, result.relative_linear_residual);
      if (options.use_matrix_free_kkt)
        d.maximum_kkt_relative_residual = std::max(
          d.maximum_kkt_relative_residual, result.relative_linear_residual);
      d.qp_solve_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
      return result;
    };

    for (unsigned int iteration = 0; iteration < options.max_iterations; ++iteration)
      {
        iteration_linear_iterations = 0;
        iteration_linear_restarts = 0;
        iteration_linear_matvecs = 0;
        iteration_kkt_residual = 0.0;
        DenseEqualitySQPDiagnostics::IterationTrace trace;
        trace.iteration = iteration;
        trace.objective = f;
        if (use_lbfgs)
          trace.hessian_max_abs_entry = lbfgs.maximum_abs_entry_bound();
        else
          for (const auto &row : bmat)
            for (const double value : row)
              trace.hessian_max_abs_entry = std::max(
                trace.hessian_max_abs_entry, std::abs(value));
        const auto jacobian_start = std::chrono::steady_clock::now();
        auto je = sparse_jacobian(cb, x, c.size());
        d.equality_jacobian_seconds += std::chrono::duration<double>(
          std::chrono::steady_clock::now() - jacobian_start).count();
        auto ji = cb.inequalities ? jacobian(cb.inequality_jacobian, x, g.size()) : DenseMatrix{};
        SparseRows active = je;
        DenseVector rhs(c.size());
        std::vector<unsigned char> active_is_inequality(c.size(), 0);
        std::vector<unsigned char> active_may_release(c.size(), 0);
        const auto no_inequality = std::numeric_limits<std::size_t>::max();
        std::vector<std::size_t> active_inequality_index(c.size(), no_inequality);
        std::vector<std::size_t> active_bound_index(c.size(), no_inequality);
        for (std::size_t i = 0; i < c.size(); ++i)
          {
            rhs[i] = -c[i] / eq_scale(i);
            for (auto &[column, value] : active[i])
              {
                (void)column;
                value /= eq_scale(i);
              }
          }
        for (std::size_t r = 0; r < g.size(); ++r)
          if (g[r] / ineq_scale(r) >= -options.active_tolerance)
            {
              auto row = sparse_row(ji[r]);
              for (auto &[column, value] : row)
                {
                  (void)column;
                  value /= ineq_scale(r);
                }
              active.push_back(std::move(row));
              rhs.push_back(-g[r] / ineq_scale(r));
              active_is_inequality.push_back(1);
              active_may_release.push_back(g[r] <= 0.0);
              active_inequality_index.push_back(r);
              active_bound_index.push_back(no_inequality);
            }
        trace.active_inequalities = static_cast<unsigned int>(std::count_if(
          active_inequality_index.begin(), active_inequality_index.end(),
          [no_inequality](const std::size_t index) {
            return index != no_inequality;
          }));

        DenseVector step, multipliers;
        unsigned int active_set_tries = 0;
        bool used_identity_hessian_fallback = false;
        double iteration_max_kkt_regularization = 0.0;
        while (true)
          {
            auto qp = measured_qp_step(grad, active, rhs);
            d.maximum_kkt_regularization = std::max(
              d.maximum_kkt_regularization, qp.regularization);
            iteration_max_kkt_regularization = std::max(
              iteration_max_kkt_regularization, qp.regularization);
            step = std::move(qp.step);
            multipliers = std::move(qp.multipliers);
            bool released = false;
            for (std::size_t r = active.size(); r-- > c.size();)
              if (active_is_inequality[r] && active_may_release[r] &&
                  multipliers[r] < -options.active_tolerance)
                {
                  active.erase(active.begin() + r);
                  rhs.erase(rhs.begin() + r);
                  active_is_inequality.erase(active_is_inequality.begin() + r);
                  active_may_release.erase(active_may_release.begin() + r);
                  active_inequality_index.erase(active_inequality_index.begin() + r);
                  active_bound_index.erase(active_bound_index.begin() + r);
                  released = true;
                  ++d.active_set_changes;
                }
            if (released)
              {
                if (++active_set_tries >= options.max_active_set_steps)
                  {
                    auto final_qp = measured_qp_step(grad, active, rhs);
                    d.maximum_kkt_regularization = std::max(
                      d.maximum_kkt_regularization, final_qp.regularization);
                    iteration_max_kkt_regularization = std::max(
                      iteration_max_kkt_regularization,
                      final_qp.regularization);
                    step = std::move(final_qp.step);
                    multipliers = std::move(final_qp.multipliers);
                    break;
                  }
                continue;
              }
            bool changed = false;
            for (std::size_t i = 0; i < n; ++i)
              if (((x[i] <= lower[i] + options.active_tolerance && step[i] < 0.0) ||
                   (x[i] >= upper[i] - options.active_tolerance && step[i] > 0.0)))
                {
                  SparseRow row{{i, step[i] < 0.0 ? -1.0 : 1.0}};
                  const bool already_active = std::find(
                    active_bound_index.begin(), active_bound_index.end(), i) !=
                    active_bound_index.end();
                  if (!already_active)
                    {
                      active.push_back(std::move(row)); rhs.push_back(0.0);
                      active_is_inequality.push_back(1);
                      // A bound row may be removed when its QP multiplier is
                      // negative. The active-set pivot cap limits
                      // release/re-add cycling; a bound that remains active
                      // must satisfy dual feasibility before the SQP can stop.
                      active_may_release.push_back(1);
                      active_inequality_index.push_back(no_inequality);
                      active_bound_index.push_back(i);
                      changed = true; ++d.active_set_changes;
                    }
                }
            for (std::size_t r = 0; r < g.size(); ++r)
              if (g[r] / ineq_scale(r) < -options.active_tolerance)
                {
                  const bool already_active = std::find(
                    active_inequality_index.begin(),
                    active_inequality_index.end(), r) !=
                    active_inequality_index.end();
                  if (already_active)
                    continue;
                  auto scaled_row = sparse_row(ji[r]);
                  for (auto &[column, value] : scaled_row)
                    {
                      (void)column;
                      value /= ineq_scale(r);
                    }
                  const double predicted = g[r] / ineq_scale(r) +
                    row_dot(scaled_row, step);
                  if (predicted > options.active_tolerance)
                    {
                      auto row = sparse_row(ji[r]);
                      for (auto &[column, value] : row)
                        {
                          (void)column;
                          value /= ineq_scale(r);
                        }
                      active.push_back(std::move(row));
                      rhs.push_back(-g[r] / ineq_scale(r));
                      active_is_inequality.push_back(1);
                      active_may_release.push_back(1);
                      active_inequality_index.push_back(r);
                      active_bound_index.push_back(no_inequality);
                      changed = true; ++d.active_set_changes;
                    }
                }
            if (!changed)
              {
                const bool currently_feasible =
                  scaled_eq_error(c) <= options.feasibility_tolerance &&
                  scaled_ineq_error(g) <= options.feasibility_tolerance &&
                  bound_error(x, lower, upper) <=
                    options.feasibility_tolerance;
                const double model_slope = dot(grad, step);
                const double descent_threshold = 1e-10 *
                  std::max(1.0, norm_inf(grad) * norm_two(step));
                if (currently_feasible && model_slope >= -descent_threshold &&
                    !used_identity_hessian_fallback)
                  {
                    // A positive-definite BFGS model should produce a
                    // first-order descent direction on the feasible tangent
                    // space. If numerical conditioning destroys that
                    // property, restart with the identity metric and resolve
                    // the same bounded QP before entering line search.
                    if (use_lbfgs)
                      lbfgs.reset(options.initial_hessian_diagonal, n);
                    else
                      for (std::size_t i = 0; i < n; ++i)
                        {
                          std::fill(bmat[i].begin(), bmat[i].end(), 0.0);
                          bmat[i][i] = options.initial_hessian_diagonal;
                        }
                    // Bound rows were selected using the previous Hessian's
                    // direction. Drop them and let the identity-metric QP
                    // rebuild only the bounds it actually needs.
                    for (std::size_t r = active.size(); r-- > c.size();)
                      if (active_bound_index[r] != no_inequality)
                        {
                          active.erase(active.begin() + r);
                          rhs.erase(rhs.begin() + r);
                          active_is_inequality.erase(
                            active_is_inequality.begin() + r);
                          active_may_release.erase(
                            active_may_release.begin() + r);
                          active_inequality_index.erase(
                            active_inequality_index.begin() + r);
                          active_bound_index.erase(
                            active_bound_index.begin() + r);
                        }
                    used_identity_hessian_fallback = true;
                    ++d.non_descent_hessian_resets;
                    active_set_tries = 0;
                    continue;
                  }
                break;
              }
            if (++active_set_tries >= options.max_active_set_steps)
              {
                auto final_qp = measured_qp_step(grad, active, rhs);
                d.maximum_kkt_regularization = std::max(
                  d.maximum_kkt_regularization, final_qp.regularization);
                iteration_max_kkt_regularization = std::max(
                  iteration_max_kkt_regularization,
                  final_qp.regularization);
                step = std::move(final_qp.step);
                multipliers = std::move(final_qp.multipliers);
                break;
              }
          }
        // The QP's multiplier regularization can leave tiny residuals in
        // active bound rows. Enforce those simple bound equations exactly;
        // the equality residual is checked again after trial restoration.
        for (const auto bound_index : active_bound_index)
          if (bound_index != no_inequality)
            step[bound_index] = 0.0;
        DenseVector lagrangian_gradient = grad;
        double dual_feasibility_violation = 0.0;
        double bound_dual_violation = 0.0;
        double inequality_dual_violation = 0.0;
        int most_violated_bound_index = -1;
        int most_violated_bound_side = 0;
        for (std::size_t r = 0; r < active.size(); ++r)
          {
            for (const auto &[i, value] : active[r])
              lagrangian_gradient[i] += value * multipliers[r];
            if (active_is_inequality[r])
              {
                const double violation = std::max(0.0, -multipliers[r]);
                dual_feasibility_violation = std::max(
                  dual_feasibility_violation, violation);
                if (active_bound_index[r] != no_inequality)
                  {
                    if (violation > bound_dual_violation)
                      {
                        bound_dual_violation = violation;
                        most_violated_bound_index = static_cast<int>(
                          active_bound_index[r]);
                        most_violated_bound_side =
                          !active[r].empty() && active[r].front().second < 0.0 ?
                            -1 : 1;
                      }
                  }
                else
                  inequality_dual_violation = std::max(
                    inequality_dual_violation, violation);
              }
          }
        d.projected_stationarity = std::max(
          norm_inf(lagrangian_gradient), dual_feasibility_violation);
        d.iterations = iteration;
        d.equality_violation = equality_error(c);
        d.scaled_equality_violation = scaled_eq_error(c);
        d.inequality_violation = inequality_error(g);
        d.scaled_inequality_violation = scaled_ineq_error(g);
        d.bound_violation = bound_error(x, lower, upper);
        d.objective = f;
        d.projected_stationarity /= std::max(1.0, norm_inf(grad));
        const double objective_gradient_scale = std::max(1.0, norm_inf(grad));
        trace.active_inequalities = static_cast<unsigned int>(std::count_if(
          active_inequality_index.begin(), active_inequality_index.end(),
          [no_inequality](const std::size_t index) {
            return index != no_inequality;
          }));
        trace.active_bounds = static_cast<unsigned int>(std::count_if(
          active_bound_index.begin(), active_bound_index.end(),
          [no_inequality](const std::size_t index) {
            return index != no_inequality;
          }));
        trace.projected_stationarity = d.projected_stationarity;
        trace.normalized_lagrangian_gradient =
          norm_inf(lagrangian_gradient) / objective_gradient_scale;
        trace.normalized_dual_violation =
          dual_feasibility_violation / objective_gradient_scale;
        trace.normalized_bound_dual_violation =
          bound_dual_violation / objective_gradient_scale;
        trace.normalized_inequality_dual_violation =
          inequality_dual_violation / objective_gradient_scale;
        trace.most_violated_bound_index = most_violated_bound_index;
        trace.most_violated_bound_side = most_violated_bound_side;
        trace.kkt_regularization = iteration_max_kkt_regularization;
        trace.kkt_linear_iterations = iteration_linear_iterations;
        trace.kkt_linear_restarts = iteration_linear_restarts;
        trace.kkt_linear_matvecs = iteration_linear_matvecs;
        trace.kkt_relative_residual = options.use_matrix_free_kkt ?
          iteration_kkt_residual : 0.0;
        trace.scaled_feasibility_l1 = scaled_feasibility_l1(c, g);
        if (d.scaled_equality_violation <= options.feasibility_tolerance &&
            d.scaled_inequality_violation <= options.feasibility_tolerance &&
            d.bound_violation <= options.feasibility_tolerance &&
            d.projected_stationarity <= options.stationarity_tolerance)
          {
            trace.accepted_feasibility_l1 = trace.scaled_feasibility_l1;
            d.converged = true;
            d.stop_reason = "feasible_and_stationary";
            d.iteration_trace.push_back(trace);
            break;
          }
        const double unconstrained_step_norm = norm_two(step);
        d.last_qp_step_norm = unconstrained_step_norm;
        d.trust_region_limited =
          unconstrained_step_norm > options.maximum_step_norm;
        if (d.trust_region_limited)
          {
            ++d.trust_region_capped_steps;
            const double scale = options.maximum_step_norm / unconstrained_step_norm;
            for (double &value : step) value *= scale;
          }
        d.step_norm = norm_two(step);
        d.last_qp_model_directional_derivative = dot(grad, step);
        trace.qp_step_norm = unconstrained_step_norm;
        trace.qp_model_directional_derivative =
          d.last_qp_model_directional_derivative;
        if (norm_inf(step) < options.minimum_step)
          {
            d.stop_reason = "stalled_step";
            d.iteration_trace.push_back(trace);
            break;
          }

        const double current_violation = scaled_feasibility_l1(c, g);
        bool accepted = false;
        double alpha = 1.0;
        d.last_fraction_to_boundary_index =
          std::numeric_limits<unsigned int>::max();
        d.last_fraction_to_boundary_x = 0.0;
        d.last_fraction_to_boundary_bound = 0.0;
        d.last_fraction_to_boundary_step = 0.0;
        // Preserve the QP direction when a trial reaches a variable bound.
        // Componentwise clamping changes the direction and can violate an
        // active linear constraint such as the volume bound.
        for (std::size_t i = 0; i < n; ++i)
          {
            double candidate_alpha = alpha;
            double candidate_bound = 0.0;
            if (step[i] > 0.0 && std::isfinite(upper[i]))
              {
                candidate_alpha = std::max(0.0,
                  (upper[i] - x[i]) / step[i]);
                candidate_bound = upper[i];
              }
            else if (step[i] < 0.0 && std::isfinite(lower[i]))
              {
                candidate_alpha = std::max(0.0,
                  (lower[i] - x[i]) / step[i]);
                candidate_bound = lower[i];
              }
            if (candidate_alpha < alpha)
              {
                alpha = candidate_alpha;
                d.last_fraction_to_boundary_index =
                  static_cast<unsigned int>(i);
                d.last_fraction_to_boundary_x = x[i];
                d.last_fraction_to_boundary_bound = candidate_bound;
                d.last_fraction_to_boundary_step = step[i];
              }
          }
        DenseVector trial;
        double trial_f = f;
        DenseVector trial_c, trial_g;
        for (unsigned int ls = 0; ls < options.max_line_search_steps; ++ls)
          {
            ++trace.line_search_trials;
            d.last_line_search_alpha = alpha;
            d.last_line_search_trial_evaluated = false;
            DenseVector raw(n);
            for (std::size_t i = 0; i < n; ++i)
              raw[i] = x[i] + alpha * step[i];
            trial = clamp(raw, lower, upper);
            if (cb.restore_feasibility)
              {
                const auto residual_before = cb.equalities(trial);
                d.maximum_restoration_residual_before = std::max(
                  d.maximum_restoration_residual_before,
                  norm_inf(residual_before));
                const DenseVector uncorrected = trial;
                const auto restoration_start = std::chrono::steady_clock::now();
                trial = cb.restore_feasibility(x, trial);
                d.feasibility_restoration_seconds += std::chrono::duration<double>(
                  std::chrono::steady_clock::now() - restoration_start).count();
                if (trial.size() != n)
                  throw std::invalid_argument(
                    "equality restoration returned the wrong variable count");
                for (std::size_t i = 0; i < n; ++i)
                  {
                    if (!std::isfinite(trial[i]) ||
                        trial[i] < lower[i] - options.feasibility_tolerance ||
                        trial[i] > upper[i] + options.feasibility_tolerance)
                      throw std::runtime_error(
                        "equality restoration returned a non-finite or out-of-bounds variable");
                    trial[i] = std::max(lower[i], std::min(upper[i], trial[i]));
                  }
                DenseVector correction(n);
                for (std::size_t i = 0; i < n; ++i)
                  correction[i] = trial[i] - uncorrected[i];
                d.maximum_equality_restoration_norm = std::max(
                  d.maximum_equality_restoration_norm, norm_two(correction));
                ++d.equality_restoration_calls;
              }
            // A feasibility correction may enlarge the proposed step. Keep
            // the actual full-space move inside the same trust region.
            DenseVector actual_step(n);
            for (std::size_t i = 0; i < n; ++i)
              actual_step[i] = trial[i] - x[i];
            if (ls == 0)
              d.first_line_search_actual_step_norm = norm_two(actual_step);
            if (norm_two(actual_step) > options.maximum_step_norm * (1.0 + 1e-12))
              {
                alpha *= 0.5;
                ++d.line_search_backtracks;
                continue;
              }
            evaluate(trial, trial_f, trial_c, trial_g);
            const double violation = scaled_feasibility_l1(trial_c, trial_g);
            const double objective_slope = dot(grad, actual_step);
            d.last_line_search_trial_evaluated = true;
            d.last_line_search_objective_change = trial_f - f;
            d.last_line_search_feasibility_l1 = violation;
            trace.last_trial_alpha = alpha;
            trace.last_trial_actual_step_norm = norm_two(actual_step);
            trace.last_trial_directional_derivative = objective_slope;
            trace.last_trial_objective_change = trial_f - f;
            trace.last_trial_feasibility_l1 = violation;
            d.maximum_restoration_residual_after = std::max(
              d.maximum_restoration_residual_after, norm_inf(trial_c));
            d.last_line_search_directional_derivative = objective_slope;
            if (ls == 0)
              {
                d.first_line_search_trial_evaluated = true;
                d.first_line_search_objective_change = trial_f - f;
                d.first_line_search_directional_derivative = objective_slope;
                d.first_line_search_feasibility_l1 = violation;
              }
            const bool objective_accept =
              // actual_step already includes the line-search fraction alpha
              // (and any feasibility retraction), so applying alpha again
              // would make the Armijo decrease quadratic in the step length.
              trial_f <= f + options.armijo * std::min(0.0, objective_slope) &&
              violation <= current_violation +
                std::max(options.feasibility_tolerance, 0.1 * current_violation) +
                options.nonlinear_feasibility_allowance * alpha * alpha *
                  d.step_norm * d.step_norm;
            const bool feasibility_accept =
              violation < current_violation * (1.0 - 1e-3 * alpha);
            if (objective_accept || feasibility_accept)
              {
                accepted = true;
                trace.accepted_alpha = alpha;
                trace.actual_step_norm = norm_two(actual_step);
                trace.actual_directional_derivative = objective_slope;
                trace.accepted_objective_change = trial_f - f;
                trace.accepted_feasibility_l1 = violation;
                break;
              }
            alpha *= 0.5;
            ++d.line_search_backtracks;
          }
        if (!accepted)
          {
            d.stop_reason = "line_search_failed";
            d.iteration_trace.push_back(trace);
            break;
          }
        trace.accepted = true;
        d.iteration_trace.push_back(trace);

        DenseVector new_grad = gradient(cb, trial);
        // Powell-damped BFGS secant for the Lagrangian at the current QP
        // multipliers: y = grad_x L(x_{k+1}, lambda_k) - grad_x L(x_k, lambda_k).
        DenseVector trial_lagrangian_gradient = new_grad;
        const auto trial_je = sparse_jacobian(cb, trial, trial_c.size());
        const auto trial_ji = cb.inequalities ?
          jacobian(cb.inequality_jacobian, trial, trial_g.size()) : DenseMatrix{};
        for (std::size_t r = 0; r < active.size(); ++r)
          {
            SparseRow row;
            if (r < c.size())
              {
                row = trial_je[r];
                for (auto &[column, value] : row)
                  {
                    (void)column;
                    value /= eq_scale(r);
                  }
              }
            else if (active_inequality_index[r] != no_inequality)
              {
                const auto index = active_inequality_index[r];
                row = sparse_row(trial_ji[index]);
                for (auto &[column, value] : row)
                  {
                    (void)column;
                    value /= ineq_scale(index);
                  }
              }
            else
              row = active[r]; // active variable bound: constant Jacobian
            for (const auto &[column, value] : row)
              trial_lagrangian_gradient[column] += value * multipliers[r];
          }
        DenseVector s(n), y(n);
        for (std::size_t i = 0; i < n; ++i)
          {
            s[i] = trial[i] - x[i];
            y[i] = trial_lagrangian_gradient[i] - lagrangian_gradient[i];
          }
        // Reject nearly orthogonal secants. Their rank-two update can produce
        // enormous Hessian entries even when both vectors are finite, which
        // then makes the regularized KKT solve lose the equality tangent.
        const double relative_curvature_floor = 1e-8 * norm_two(s) * norm_two(y);
        if (use_lbfgs)
          lbfgs.update(s, y);
        else
          {
            const auto bs = matvec(bmat, s);
            const double sbs = dot(s, bs);
            double sy = dot(s, y);
            if (sbs > 1e-14 && sy < 0.2 * sbs)
              {
                const double theta = 0.8 * sbs / (sbs - sy);
                for (std::size_t i = 0; i < n; ++i)
                  y[i] = theta * y[i] + (1.0 - theta) * bs[i];
                sy = dot(s, y);
              }
            if (sbs > 1e-14 &&
                sy > std::max(1e-14, relative_curvature_floor))
              for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                  bmat[i][j] += y[i] * y[j] / sy - bs[i] * bs[j] / sbs;
          }
        if (std::isfinite(options.maximum_hessian_abs_entry_before_reset))
          {
            double maximum_hessian_abs_entry = use_lbfgs ?
              lbfgs.maximum_abs_entry_bound() : 0.0;
            if (!use_lbfgs)
              for (const auto &row : bmat)
                for (const double value : row)
                  maximum_hessian_abs_entry = std::max(
                    maximum_hessian_abs_entry, std::abs(value));
            d.maximum_bfgs_hessian_abs_entry = std::max(
              d.maximum_bfgs_hessian_abs_entry, maximum_hessian_abs_entry);
            if (maximum_hessian_abs_entry >
                options.maximum_hessian_abs_entry_before_reset)
              {
                if (use_lbfgs)
                  lbfgs.reset(options.initial_hessian_diagonal, n);
                else
                  for (std::size_t i = 0; i < n; ++i)
                    {
                      std::fill(bmat[i].begin(), bmat[i].end(), 0.0);
                      bmat[i][i] = options.initial_hessian_diagonal;
                    }
                ++d.hessian_magnitude_resets;
                d.iteration_trace.back().hessian_magnitude_reset = true;
              }
          }
        x = std::move(trial); f = trial_f; c = std::move(trial_c);
        g = std::move(trial_g); grad = std::move(new_grad);
      }
    if (d.stop_reason == "not_started") d.stop_reason = "iteration_limit";
    if (d.iterations == 0 && options.max_iterations > 0 && !d.converged)
      d.iterations = options.max_iterations;
    d.objective = f;
    d.equality_violation = equality_error(c);
    d.scaled_equality_violation = scaled_eq_error(c);
    d.inequality_violation = inequality_error(g);
    d.scaled_inequality_violation = scaled_ineq_error(g);
    d.bound_violation = bound_error(x, lower, upper);
    return {std::move(x), std::move(d)};
  }
} // namespace topd2::optimizers
