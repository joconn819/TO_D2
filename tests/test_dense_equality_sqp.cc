#include "../Optimizers/DenseEqualitySQP.hpp"
#include "../Optimizers/SparseUMFPACKKKT.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

int main()
{
  using namespace topd2::optimizers;
  DenseEqualitySQPCallbacks callbacks;
  callbacks.objective = [](const DenseVector &x) {
    return (x[0] - 2.0) * (x[0] - 2.0) + (x[1] + 1.0) * (x[1] + 1.0);
  };
  callbacks.objective_gradient = [](const DenseVector &x) {
    return DenseVector{2.0 * (x[0] - 2.0), 2.0 * (x[1] + 1.0)};
  };
  callbacks.equalities = [](const DenseVector &x) {
    return DenseVector{x[0] + x[1] - 1.0};
  };
  callbacks.equality_jacobian = [](const DenseVector &) {
    return DenseMatrix{{1.0, 1.0}};
  };
  callbacks.inequalities = [](const DenseVector &x) {
    return DenseVector{x[0] - 0.8};
  };
  callbacks.inequality_jacobian = [](const DenseVector &) {
    return DenseMatrix{{1.0, 0.0}};
  };

  DenseEqualitySQPOptions options;
  options.max_iterations = 100;
  options.maximum_step_norm = 0.25;
  options.equality_scales = {4.0};
  options.inequality_scales = {2.0};
  const auto result = minimize_dense_sand_sqp(
    {0.5, 0.5}, {0.0, 0.0}, {1.0, 1.0}, callbacks, options);
  const auto &d = result.diagnostics;
  if (!d.converged || !std::isfinite(d.objective) ||
      std::abs(result.x[0] - 0.8) > 2e-6 ||
      std::abs(result.x[1] - 0.2) > 2e-6 ||
      d.equality_violation > options.feasibility_tolerance ||
      d.scaled_equality_violation > options.feasibility_tolerance ||
      d.inequality_violation > options.feasibility_tolerance ||
      d.scaled_inequality_violation > options.feasibility_tolerance ||
      d.bound_violation > options.feasibility_tolerance ||
      d.projected_stationarity > options.stationarity_tolerance ||
      d.trust_region_capped_steps == 0 ||
      d.step_norm > options.maximum_step_norm + 1e-12)
    {
      std::cerr << "dense equality SQP check failed: x=(" << result.x[0]
                << ", " << result.x[1] << "), objective=" << d.objective
                << ", equality violation=" << d.equality_violation
                << ", inequality violation=" << d.inequality_violation
                << ", projected stationarity=" << d.projected_stationarity
                << ", stop=" << d.stop_reason << '\n';
      return EXIT_FAILURE;
    }

  // Exercise the sparse equality callback and sparse KKT interface without
  // depending on a particular sparse direct solver implementation.
  auto sparse_callbacks = callbacks;
  sparse_callbacks.equality_jacobian = {};
  sparse_callbacks.equality_jacobian_sparse = [](const DenseVector &) {
    return SparseRows{{{0, 1.0}, {1, 1.0}}};
  };
  bool saw_sparse_kkt = false;
  auto sparse_options = options;
  sparse_options.sparse_kkt_linear_solver =
    [&](const DenseMatrix &hessian, const SparseRows &rows,
        const DenseVector &rhs, const double regularization) {
      saw_sparse_kkt = true;
      const std::size_t n = hessian.size(), m = rows.size();
      DenseMatrix matrix(n + m, DenseVector(n + m, 0.0));
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
          matrix[i][j] = hessian[i][j];
      for (std::size_t r = 0; r < m; ++r)
        {
          for (const auto &[column, value] : rows[r])
            matrix[column][n + r] = matrix[n + r][column] = value;
          matrix[n + r][n + r] = -regularization;
        }
      return dense_sqp_detail::solve(std::move(matrix), rhs);
    };
  sparse_options.kkt_linear_solver_name = "test_sparse_kkt";
  const auto sparse_result = minimize_dense_sand_sqp(
    {0.5, 0.5}, {0.0, 0.0}, {1.0, 1.0}, sparse_callbacks, sparse_options);
  if (!saw_sparse_kkt || !sparse_result.diagnostics.converged ||
      sparse_result.diagnostics.kkt_linear_solver != "test_sparse_kkt" ||
      std::abs(sparse_result.x[0] - result.x[0]) > 2e-6 ||
      std::abs(sparse_result.x[1] - result.x[1]) > 2e-6)
    {
      std::cerr << "sparse equality/KKT callback check failed: stop="
                << sparse_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }
  sparse_options.sparse_kkt_linear_solver =
    sparse_umfpack_sparse_kkt_solve;
  sparse_options.kkt_linear_solver_name = "sparse_umfpack";
  const auto umfpack_result = minimize_dense_sand_sqp(
    {0.5, 0.5}, {0.0, 0.0}, {1.0, 1.0}, sparse_callbacks, sparse_options);
  if (!umfpack_result.diagnostics.converged ||
      umfpack_result.diagnostics.kkt_linear_solver != "sparse_umfpack" ||
      std::abs(umfpack_result.x[0] - result.x[0]) > 2e-6 ||
      std::abs(umfpack_result.x[1] - result.x[1]) > 2e-6)
    {
      std::cerr << "sparse UMFPACK KKT integration check failed: stop="
                << umfpack_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }
  const SparseRows known_sparse_matrix{{{0, 4.0}, {1, -1.0}},
                                        {{0, -1.0}, {1, 4.0}, {2, -1.0}},
                                        {{1, -1.0}, {2, 3.0}}};
  const auto sparse_system_solutions = sparse_umfpack_solve(
    3, known_sparse_matrix,
    std::vector<DenseVector>{{2.0, 8.0, -5.0}, {-8.0, -1.0, 9.0}});
  if (sparse_system_solutions.size() != 2 ||
      std::abs(sparse_system_solutions[0][0] - 1.0) > 1e-12 ||
      std::abs(sparse_system_solutions[0][1] - 2.0) > 1e-12 ||
      std::abs(sparse_system_solutions[0][2] + 1.0) > 1e-12 ||
      std::abs(sparse_system_solutions[1][0] + 2.0) > 1e-12 ||
      std::abs(sparse_system_solutions[1][1]) > 1e-12 ||
      std::abs(sparse_system_solutions[1][2] - 3.0) > 1e-12)
    {
      std::cerr << "standalone sparse UMFPACK system check failed\n";
      return EXIT_FAILURE;
    }

  DenseEqualitySQPCallbacks bound_callbacks;
  bound_callbacks.objective = [](const DenseVector &x) {
    return (x[0] - 2.0) * (x[0] - 2.0) + x[1] * x[1];
  };
  bound_callbacks.objective_gradient = [](const DenseVector &x) {
    return DenseVector{2.0 * (x[0] - 2.0), 2.0 * x[1]};
  };
  bound_callbacks.equalities = [](const DenseVector &x) {
    return DenseVector{x[1]};
  };
  bound_callbacks.equality_jacobian = [](const DenseVector &) {
    return DenseMatrix{{0.0, 1.0}};
  };
  auto bound_options = options;
  bound_options.inequality_scales.clear();
  const auto bound_result = minimize_dense_sand_sqp(
    {0.2, 0.3}, {-INFINITY, -INFINITY}, {1.0, INFINITY}, bound_callbacks,
    bound_options);
  if (!bound_result.diagnostics.converged ||
      std::abs(bound_result.x[0] - 1.0) > 2e-6 ||
      std::abs(bound_result.x[1]) > 2e-6 ||
      bound_result.diagnostics.projected_stationarity > bound_options.stationarity_tolerance ||
      bound_result.diagnostics.bound_violation > bound_options.feasibility_tolerance)
    {
      std::cerr << "dense SQP active-bound KKT check failed: x=("
                << bound_result.x[0] << ", " << bound_result.x[1]
                << "), stationarity="
                << bound_result.diagnostics.projected_stationarity
                << ", stop=" << bound_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }

  DenseEqualitySQPCallbacks multiple_lower_bound_callbacks;
  multiple_lower_bound_callbacks.objective = [](const DenseVector &x) {
    return x[0] + 10.0 * x[1] + 9.0 * x[2];
  };
  multiple_lower_bound_callbacks.objective_gradient = [](const DenseVector &) {
    return DenseVector{1.0, 10.0, 9.0};
  };
  multiple_lower_bound_callbacks.equalities = [](const DenseVector &x) {
    return DenseVector{x[0] + x[1] + x[2]};
  };
  multiple_lower_bound_callbacks.equality_jacobian = [](const DenseVector &) {
    return DenseMatrix{{1.0, 1.0, 1.0}};
  };
  auto multiple_lower_bound_options = options;
  multiple_lower_bound_options.max_active_set_steps = 8;
  multiple_lower_bound_options.inequality_scales.clear();
  const auto multiple_lower_bound_result = minimize_dense_sand_sqp(
    {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0},
    multiple_lower_bound_callbacks, multiple_lower_bound_options);
  if (!multiple_lower_bound_result.diagnostics.converged ||
      multiple_lower_bound_result.diagnostics.active_set_changes < 2 ||
      std::abs(multiple_lower_bound_result.x[0]) > 1e-12 ||
      std::abs(multiple_lower_bound_result.x[1]) > 1e-12 ||
      std::abs(multiple_lower_bound_result.x[2]) > 1e-12 ||
      multiple_lower_bound_result.diagnostics.bound_violation >
        multiple_lower_bound_options.feasibility_tolerance ||
      multiple_lower_bound_result.diagnostics.projected_stationarity >
        multiple_lower_bound_options.stationarity_tolerance)
    {
      std::cerr << "dense SQP multiple lower-bound activation failed: x=("
                << multiple_lower_bound_result.x[0] << ", "
                << multiple_lower_bound_result.x[1] << ", "
                << multiple_lower_bound_result.x[2] << "), stationarity="
                << multiple_lower_bound_result.diagnostics.projected_stationarity
                << ", active-set changes="
                << multiple_lower_bound_result.diagnostics.active_set_changes
                << ", stop="
                << multiple_lower_bound_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }

  DenseEqualitySQPCallbacks inactive_constraint_callbacks;
  inactive_constraint_callbacks.objective = [](const DenseVector &x) {
    return (x[0] - 0.2) * (x[0] - 0.2) + x[1] * x[1];
  };
  inactive_constraint_callbacks.objective_gradient = [](const DenseVector &x) {
    return DenseVector{2.0 * (x[0] - 0.2), 2.0 * x[1]};
  };
  inactive_constraint_callbacks.equalities = [](const DenseVector &x) {
    return DenseVector{x[1]};
  };
  inactive_constraint_callbacks.equality_jacobian = [](const DenseVector &) {
    return DenseMatrix{{0.0, 1.0}};
  };
  inactive_constraint_callbacks.inequalities = [](const DenseVector &x) {
    return DenseVector{x[0] - 0.8};
  };
  inactive_constraint_callbacks.inequality_jacobian = [](const DenseVector &) {
    return DenseMatrix{{1.0, 0.0}};
  };
  auto inactive_options = options;
  inactive_options.equality_scales = {1.0};
  inactive_options.inequality_scales = {1.0};
  const auto inactive_result = minimize_dense_sand_sqp(
    {0.8, 0.0}, {-INFINITY, -INFINITY}, {INFINITY, INFINITY},
    inactive_constraint_callbacks, inactive_options);
  if (!inactive_result.diagnostics.converged ||
      std::abs(inactive_result.x[0] - 0.2) > 2e-6 ||
      std::abs(inactive_result.x[1]) > 2e-6 ||
      inactive_result.diagnostics.active_set_changes == 0 ||
      inactive_result.diagnostics.inequality_violation >
        inactive_options.feasibility_tolerance ||
      inactive_result.diagnostics.projected_stationarity >
        inactive_options.stationarity_tolerance)
    {
      std::cerr << "dense SQP inactive-inequality release check failed: x=("
                << inactive_result.x[0] << ", " << inactive_result.x[1]
                << "), stationarity="
                << inactive_result.diagnostics.projected_stationarity
                << ", active-set changes="
                << inactive_result.diagnostics.active_set_changes
                << ", stop=" << inactive_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }

  DenseEqualitySQPCallbacks curved_callbacks;
  curved_callbacks.objective = [](const DenseVector &x) {
    return x[0] * x[0] + (x[1] - 1.0) * (x[1] - 1.0);
  };
  curved_callbacks.objective_gradient = [](const DenseVector &x) {
    return DenseVector{2.0 * x[0], 2.0 * (x[1] - 1.0)};
  };
  curved_callbacks.equalities = [](const DenseVector &x) {
    return DenseVector{x[1] - x[0] * x[0]};
  };
  curved_callbacks.equality_jacobian = [](const DenseVector &x) {
    return DenseMatrix{{-2.0 * x[0], 1.0}};
  };
  DenseEqualitySQPOptions curved_options;
  curved_options.max_iterations = 100;
  curved_options.maximum_step_norm = 0.2;
  const auto curved_result = minimize_dense_sand_sqp(
    {0.5, 0.25}, {-1.0, -1.0}, {1.0, 2.0}, curved_callbacks,
    curved_options);
  const double curved_x = 1.0 / std::sqrt(2.0);
  if (!curved_result.diagnostics.converged ||
      std::abs(curved_result.x[0] - curved_x) > 2e-5 ||
      std::abs(curved_result.x[1] - 0.5) > 2e-5 ||
      curved_result.diagnostics.projected_stationarity >
        curved_options.stationarity_tolerance ||
      curved_result.diagnostics.trust_region_capped_steps == 0)
    {
      std::cerr << "dense SQP curved-equality KKT check failed: x=("
                << curved_result.x[0] << ", " << curved_result.x[1]
                << "), stationarity="
                << curved_result.diagnostics.projected_stationarity
                << ", stop=" << curved_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }

  DenseEqualitySQPCallbacks redundant_callbacks;
  redundant_callbacks.objective = callbacks.objective;
  redundant_callbacks.objective_gradient = callbacks.objective_gradient;
  redundant_callbacks.equalities = callbacks.equalities;
  redundant_callbacks.equality_jacobian = callbacks.equality_jacobian;
  redundant_callbacks.inequalities = [](const DenseVector &x) {
    return DenseVector{x[0] + x[1] - 1.0};
  };
  redundant_callbacks.inequality_jacobian = [](const DenseVector &) {
    return DenseMatrix{{1.0, 1.0}};
  };
  auto redundant_options = options;
  redundant_options.maximum_step_norm = 1.0;
  const auto redundant_result = minimize_dense_sand_sqp(
    {0.5, 0.5}, {-INFINITY, -INFINITY}, {INFINITY, INFINITY},
    redundant_callbacks, redundant_options);
  if (!redundant_result.diagnostics.converged ||
      std::abs(redundant_result.x[0] + redundant_result.x[1] - 1.0) >
        redundant_options.feasibility_tolerance ||
      redundant_result.diagnostics.equality_violation >
        redundant_options.feasibility_tolerance ||
      !(redundant_result.diagnostics.maximum_kkt_regularization > 0.0))
    {
      std::cerr << "dense SQP redundant-row KKT check failed: x=("
                << redundant_result.x[0] << ", " << redundant_result.x[1]
                << "), equality violation="
                << redundant_result.diagnostics.equality_violation
                << ", max KKT regularization="
                << redundant_result.diagnostics.maximum_kkt_regularization
                << ", stop=" << redundant_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }

  auto restored_curved_callbacks = curved_callbacks;
  restored_curved_callbacks.restore_feasibility = [](
    const DenseVector &, const DenseVector &trial) {
    DenseVector restored = trial;
    restored[1] = restored[0] * restored[0];
    return restored;
  };
  auto restored_curved_options = curved_options;
  restored_curved_options.max_iterations = 40;
  const auto restored_curved_result = minimize_dense_sand_sqp(
    {0.5, 0.25}, {-1.0, -1.0}, {1.0, 2.0},
    restored_curved_callbacks, restored_curved_options);
  if (!restored_curved_result.diagnostics.converged ||
      std::abs(restored_curved_result.x[0] - curved_x) > 2e-5 ||
      std::abs(restored_curved_result.x[1] - 0.5) > 2e-5 ||
      restored_curved_result.diagnostics.equality_restoration_calls == 0 ||
      restored_curved_result.diagnostics.maximum_restoration_residual_after >
        1e-12)
    {
      std::cerr << "dense SQP equality restoration check failed: x=("
                << restored_curved_result.x[0] << ", "
                << restored_curved_result.x[1] << "), residual="
                << restored_curved_result.diagnostics.equality_violation
                << ", stop="
                << restored_curved_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }
  return EXIT_SUCCESS;
}
