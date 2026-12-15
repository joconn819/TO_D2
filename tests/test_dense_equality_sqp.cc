#include "../Optimizers/DenseEqualitySQP.hpp"
#include "../Optimizers/SparseUMFPACKKKT.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

int main()
{
  using namespace topd2::optimizers;
  // The represented limited-memory BFGS matrix and its two-loop inverse must
  // agree with dense application and solve, including after scale updates.
  dense_sqp_detail::LimitedMemoryBFGS limited_bfgs(3);
  limited_bfgs.reset(1.2, 3);
  const auto apply_dense = [](const DenseMatrix &matrix, const DenseVector &v) {
    DenseVector result(v.size(), 0.0);
    for (std::size_t i = 0; i < v.size(); ++i)
      for (std::size_t j = 0; j < v.size(); ++j)
        result[i] += matrix[i][j] * v[j];
    return result;
  };
  const std::vector<std::pair<DenseVector, DenseVector>> secants{
    {{1.0, 0.0, 0.0}, {2.0, 0.5, 0.0}},
    {{0.5, 1.0, 0.0}, {0.8, 3.0, 0.4}}};
  for (const auto &[s, raw_y] : secants)
    {
      if (!limited_bfgs.update(s, raw_y))
        {
          std::cerr << "limited-memory BFGS rejected a valid test secant\n";
          return EXIT_FAILURE;
        }
      const DenseVector probe{0.3, -0.7, 1.1};
      const auto dense_model = limited_bfgs.materialize();
      const auto dense_action = apply_dense(dense_model, probe);
      const auto limited_action = limited_bfgs.apply(probe);
      for (std::size_t i = 0; i < probe.size(); ++i)
        if (std::abs(dense_action[i] - limited_action[i]) > 2e-12)
          {
            std::cerr << "limited-memory BFGS action mismatch\n";
            return EXIT_FAILURE;
          }
      const auto dense_inverse = dense_sqp_detail::solve(dense_model, probe);
      const auto limited_inverse = limited_bfgs.apply_inverse(probe);
      for (std::size_t i = 0; i < probe.size(); ++i)
        if (std::abs(dense_inverse[i] - limited_inverse[i]) > 2e-12)
          {
            std::cerr << "limited-memory BFGS inverse action mismatch\n";
            return EXIT_FAILURE;
          }
      const auto round_trip = limited_bfgs.apply_inverse(limited_action);
      for (std::size_t i = 0; i < probe.size(); ++i)
        if (std::abs(round_trip[i] - probe[i]) > 2e-12)
          {
            std::cerr << "limited-memory BFGS actions are inconsistent\n";
            return EXIT_FAILURE;
          }
    }
  const auto low_rank_inverse = limited_bfgs.inverse_low_rank_representation();
  for (std::size_t column = 0; column < 3; ++column)
    {
      DenseVector basis(3, 0.0);
      basis[column] = 1.0;
      DenseVector represented(3, 0.0);
      for (std::size_t i = 0; i < 3; ++i)
        represented[i] = low_rank_inverse.alpha * basis[i];
      for (std::size_t a = 0; a < low_rank_inverse.basis_columns.size(); ++a)
        for (std::size_t b = 0; b < low_rank_inverse.basis_columns.size(); ++b)
          {
            double projection = 0.0;
            for (std::size_t j = 0; j < 3; ++j)
              projection += low_rank_inverse.basis_columns[b][j] * basis[j];
            for (std::size_t i = 0; i < 3; ++i)
              represented[i] += low_rank_inverse.basis_columns[a][i] *
                low_rank_inverse.core[a][b] * projection;
          }
      const auto expected = limited_bfgs.apply_inverse(basis);
      for (std::size_t i = 0; i < 3; ++i)
        if (std::abs(represented[i] - expected[i]) > 2e-12)
          {
            std::cerr << "limited-memory low-rank inverse representation mismatch\n";
            return EXIT_FAILURE;
          }
    }
  dense_sqp_detail::LimitedMemoryBFGS fifo_bfgs(1);
  fifo_bfgs.reset(1.0, 2);
  const bool first_fifo_update = fifo_bfgs.update({1.0, 0.0}, {2.0, 0.0});
  const auto first_fifo_diagonal = fifo_bfgs.diagonal();
  const bool second_fifo_update = fifo_bfgs.update({0.0, 1.0}, {0.0, 3.0});
  const auto fifo_diagonal = fifo_bfgs.diagonal();
  const DenseVector fifo_probe{0.25, -0.75};
  const auto fifo_round_trip = fifo_bfgs.apply_inverse(fifo_bfgs.apply(fifo_probe));
  if (!first_fifo_update || !second_fifo_update ||
      fifo_bfgs.stored_pairs() != 1 ||
      std::abs(first_fifo_diagonal[0] - 2.0) > 1e-12 ||
      std::abs(first_fifo_diagonal[1] - 2.0) > 1e-12 ||
      *std::min_element(fifo_diagonal.begin(), fifo_diagonal.end()) <= 0.0 ||
      std::abs(fifo_round_trip[0] - fifo_probe[0]) > 2e-12 ||
      std::abs(fifo_round_trip[1] - fifo_probe[1]) > 2e-12)
    {
      std::cerr << "limited-memory BFGS history bound or SPD check failed\n";
      return EXIT_FAILURE;
    }

  // Compare matrix-free GMRES against a direct dense KKT solve, including
  // active rows and multiplier-only diagonal regularization.
  const DenseMatrix kkt_hessian{{4.0, 0.5, 0.0},
                                {0.5, 3.0, 0.2},
                                {0.0, 0.2, 2.0}};
  const SparseRows kkt_rows{{{0, 1.0}, {2, -0.5}}, {{1, 1.0}}};
  const DenseVector kkt_rhs{0.7, -0.2, 0.4, 0.1, -0.3};
  constexpr double kkt_regularization = 1e-8;
  const auto hessian_action = [&](const DenseVector &v) {
    return apply_dense(kkt_hessian, v);
  };
  const auto inverse_hessian_action = [](const DenseVector &v) {
    return DenseVector{v[0] / 4.0, v[1] / 3.0, v[2] / 2.0};
  };
  const auto iterative_kkt = dense_sqp_detail::solve_matrix_free_kkt(
    3, kkt_rows, kkt_rhs, hessian_action, inverse_hessian_action,
    DenseVector{4.0, 3.0, 2.0},
    kkt_regularization, MatrixFreeKKTOptions{5, 100, 1e-12}, 4.0,
    [](const SparseRows &rows, const DenseVector &diagonal, const double delta,
       const std::function<DenseVector(const DenseVector &)> &inverse) {
      return make_sparse_umfpack_schur_preconditioner(rows, diagonal, delta,
                                                       inverse);
    });
  DenseMatrix dense_kkt(5, DenseVector(5, 0.0));
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j)
      dense_kkt[i][j] = kkt_hessian[i][j];
  for (std::size_t r = 0; r < kkt_rows.size(); ++r)
    {
      for (const auto &[column, value] : kkt_rows[r])
        dense_kkt[column][3 + r] = dense_kkt[3 + r][column] = value;
      dense_kkt[3 + r][3 + r] = -kkt_regularization;
    }
  const auto direct_kkt = dense_sqp_detail::solve(dense_kkt, kkt_rhs);
  if (iterative_kkt.iterations == 0 || iterative_kkt.matrix_vector_products == 0 ||
      iterative_kkt.relative_residual > 1e-12)
    {
      std::cerr << "matrix-free KKT did not report a converged residual\n";
      return EXIT_FAILURE;
    }
  for (std::size_t i = 0; i < direct_kkt.size(); ++i)
    if (std::abs(iterative_kkt.solution[i] - direct_kkt[i]) > 2e-9)
      {
        std::cerr << "matrix-free KKT solution mismatch\n";
        return EXIT_FAILURE;
      }
  const auto limited_action = [&](const DenseVector &v) {
    return limited_bfgs.apply(v);
  };
  const auto limited_inverse = [&](const DenseVector &v) {
    return limited_bfgs.apply_inverse(v);
  };
  const auto capped_kkt = dense_sqp_detail::solve_matrix_free_kkt(
    3, kkt_rows, kkt_rhs, limited_action, limited_inverse,
    limited_bfgs.diagonal(), kkt_regularization,
    MatrixFreeKKTOptions{1, 1, 1e-14}, 4.0,
    [](const SparseRows &rows, const DenseVector &diagonal, const double delta,
       const std::function<DenseVector(const DenseVector &)> &inverse) {
      return make_sparse_umfpack_schur_preconditioner(rows, diagonal, delta,
                                                       inverse);
    });
  DenseVector capped_residual = kkt_rhs;
  const DenseVector capped_primal(capped_kkt.solution.begin(),
                                  capped_kkt.solution.begin() + 3);
  const DenseVector capped_dual(capped_kkt.solution.begin() + 3,
                                capped_kkt.solution.end());
  auto capped_top = limited_action(capped_primal);
  const auto capped_bottom = [&]() {
    DenseVector result(kkt_rows.size(), 0.0);
    for (std::size_t r = 0; r < kkt_rows.size(); ++r)
      for (const auto &[column, value] : kkt_rows[r])
        {
          result[r] += value * capped_primal[column];
          capped_top[column] += value * capped_dual[r];
        }
    for (std::size_t r = 0; r < result.size(); ++r)
      result[r] -= kkt_regularization * capped_dual[r];
    return result;
  }();
  for (std::size_t i = 0; i < 3; ++i)
    capped_residual[i] -= capped_top[i];
  for (std::size_t i = 0; i < capped_bottom.size(); ++i)
    capped_residual[3 + i] -= capped_bottom[i];
  const double capped_relative_residual = dense_sqp_detail::norm_two(capped_residual) /
    dense_sqp_detail::norm_two(kkt_rhs);
  if (capped_kkt.converged ||
      std::abs(capped_relative_residual - capped_kkt.relative_residual) > 1e-13)
    {
      std::cerr << "matrix-free KKT iteration-limit residual is inconsistent\n";
      return EXIT_FAILURE;
    }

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
  sparse_options.lbfgs_memory = 3;
  sparse_options.use_matrix_free_kkt = true;
  sparse_options.matrix_free_kkt = {8, 100, 1e-11};
  const auto limited_memory_result = minimize_dense_sand_sqp(
    {0.5, 0.5}, {0.0, 0.0}, {1.0, 1.0}, sparse_callbacks, sparse_options);
  if (!limited_memory_result.diagnostics.converged ||
      !limited_memory_result.diagnostics.limited_memory_bfgs ||
      !limited_memory_result.diagnostics.hessian_magnitude_is_upper_bound ||
      limited_memory_result.diagnostics.kkt_linear_solver != "matrix_free_gmres" ||
      limited_memory_result.diagnostics.total_kkt_linear_iterations == 0 ||
      limited_memory_result.diagnostics.qp_linear_trace.empty() ||
      limited_memory_result.diagnostics.qp_linear_trace.front().linear_iterations == 0 ||
      limited_memory_result.diagnostics.qp_linear_trace.front().relative_residual >
        sparse_options.matrix_free_kkt.relative_tolerance ||
      limited_memory_result.diagnostics.maximum_kkt_relative_residual > 1e-11 ||
      std::abs(limited_memory_result.x[0] - result.x[0]) > 2e-6 ||
      std::abs(limited_memory_result.x[1] - result.x[1]) > 2e-6)
    {
      std::cerr << "limited-memory matrix-free SQP integration check failed: stop="
                << limited_memory_result.diagnostics.stop_reason << '\n';
      return EXIT_FAILURE;
    }
  // A threshold equal to the first completed QP must capture exactly once.
  auto capture_options = sparse_options;
  unsigned int captures = 0, captured_index = 0;
  std::string captured_reason;
  capture_options.matrix_free_kkt_selected_snapshot =
    [&](const KKTFailureSnapshot &snapshot) {
      ++captures;
      captured_index = snapshot.qp_solve_index;
      captured_reason = snapshot.capture_reason;
      return std::string("test-snapshot");
    };
  capture_options.matrix_free_kkt_snapshot_min_iterations =
    limited_memory_result.diagnostics.qp_linear_trace.front().linear_iterations;
  auto run_capture = [&]() {
    return minimize_dense_sand_sqp(
      {0.5, 0.5}, {0.0, 0.0}, {1.0, 1.0}, sparse_callbacks, capture_options);
  };
  const auto threshold_result = run_capture();
  if (captures != 1 || captured_index != 1 ||
      captured_reason != "iteration_threshold" ||
      threshold_result.diagnostics.selected_kkt_snapshot_qp != 1 ||
      threshold_result.diagnostics.selected_kkt_snapshot_status != "captured" ||
      std::count_if(threshold_result.diagnostics.qp_linear_trace.begin(),
                    threshold_result.diagnostics.qp_linear_trace.end(),
                    [&](const auto &entry) {
                      return entry.linear_iterations >=
                        capture_options.matrix_free_kkt_snapshot_min_iterations;
                    }) < 2)
    {
      std::cerr << "threshold equality or first-match capture failed\n";
      return EXIT_FAILURE;
    }
  captures = 0;
  capture_options.matrix_free_kkt_snapshot_min_iterations = 1000;
  const auto no_match = run_capture();
  if (captures != 0 ||
      no_match.diagnostics.selected_kkt_snapshot_status != "no_match" ||
      !no_match.diagnostics.selected_kkt_snapshot_path.empty())
    {
      std::cerr << "threshold no-match check failed\n";
      return EXIT_FAILURE;
    }
  capture_options.matrix_free_kkt_snapshot_qp = 2;
  bool conflict_rejected = false;
  try { (void)run_capture(); }
  catch (const std::invalid_argument &) { conflict_rejected = true; }
  if (!conflict_rejected)
    {
      std::cerr << "conflicting selectors were accepted\n";
      return EXIT_FAILURE;
    }
  capture_options.matrix_free_kkt_snapshot_min_iterations = 0;
  const auto fixed_result = run_capture();
  if (captures != 1 || captured_index != 2 || captured_reason != "selected_qp" ||
      fixed_result.diagnostics.selected_kkt_snapshot_qp != 2 ||
      fixed_result.diagnostics.selected_kkt_snapshot_status != "captured")
    {
      std::cerr << "fixed-index capture failed\n";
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
  const auto schur_solver = make_sparse_umfpack_schur_preconditioner(
    SparseRows{{{0, 1.0}, {2, 2.0}}, {{1, 3.0}, {2, 1.0}}},
    DenseVector{2.0, 4.0, 5.0}, 0.1);
  const DenseMatrix dense_schur{{1.4, 0.4}, {0.4, 2.55}};
  for (const DenseVector &rhs : {DenseVector{1.0, -2.0},
                                 DenseVector{-0.5, 0.7}})
    {
      const auto sparse_solution = schur_solver(rhs);
      const auto dense_solution = dense_sqp_detail::solve(dense_schur, rhs);
      if (sparse_solution.size() != dense_solution.size() ||
          std::abs(sparse_solution[0] - dense_solution[0]) > 1e-12 ||
          std::abs(sparse_solution[1] - dense_solution[1]) > 1e-12)
        {
          std::cerr << "sparse UMFPACK Schur solve mismatch\n";
          return EXIT_FAILURE;
        }
    }
  const SparseRows exact_schur_rows{{{0, 1.0}, {2, -0.5}}, {{1, 1.0}}};
  const auto exact_inverse_hessian = [&](const DenseVector &v) {
    return dense_sqp_detail::solve(kkt_hessian, v);
  };
  constexpr double exact_schur_regularization = 1e-6;
  const auto exact_schur_solver = make_sparse_umfpack_schur_preconditioner(
    exact_schur_rows, DenseVector{4.0, 3.0, 2.0},
    exact_schur_regularization, exact_inverse_hessian);
  DenseMatrix expected_schur(exact_schur_rows.size(),
                             DenseVector(exact_schur_rows.size(), 0.0));
  for (std::size_t column_row = 0; column_row < exact_schur_rows.size();
       ++column_row)
    {
      DenseVector transpose_row(kkt_hessian.size(), 0.0);
      for (const auto &[column, value] : exact_schur_rows[column_row])
        transpose_row[column] = value;
      const auto inverse_response = exact_inverse_hessian(transpose_row);
      for (std::size_t row = 0; row < exact_schur_rows.size(); ++row)
        for (const auto &[column, value] : exact_schur_rows[row])
          expected_schur[row][column_row] += value * inverse_response[column];
    }
  for (std::size_t row = 0; row < expected_schur.size(); ++row)
    expected_schur[row][row] += exact_schur_regularization;
  const DenseVector exact_schur_rhs{0.4, -0.8};
  const auto exact_sparse_solution = exact_schur_solver(exact_schur_rhs);
  const auto exact_dense_solution = dense_sqp_detail::solve(
    expected_schur, exact_schur_rhs);
  if (std::abs(exact_sparse_solution[0] - exact_dense_solution[0]) > 1e-12 ||
      std::abs(exact_sparse_solution[1] - exact_dense_solution[1]) > 1e-12)
    {
      std::cerr << "inverse-Hessian sparse Schur solve mismatch\n";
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
