#include "../Optimizers/SparseUMFPACKKKT.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
  using namespace topd2::optimizers;
  using topd2::optimizers::dense_sqp_detail::LimitedMemoryBFGS;
  using topd2::optimizers::dense_sqp_detail::solve_matrix_free_kkt;
  using Clock = std::chrono::steady_clock;

  DenseVector read_vector(const boost::property_tree::ptree &node)
  {
    DenseVector result;
    result.reserve(node.size());
    for (const auto &entry : node)
      result.push_back(entry.second.get_value<double>());
    return result;
  }

  KKTFailureSnapshot read_snapshot(const std::string &path)
  {
    boost::property_tree::ptree root;
    boost::property_tree::read_json(path, root);
    const std::string schema = root.get<std::string>("schema");
    if (schema != "topd2_matrix_free_kkt_failure_v1" &&
        schema != "topd2_matrix_free_kkt_v2")
      throw std::invalid_argument("unsupported KKT snapshot schema");
    if (root.get<std::string>("coordinates") != "optimizer-scaled")
      throw std::invalid_argument("KKT snapshot coordinates are unsupported");
    KKTFailureSnapshot snapshot;
    snapshot.sqp_iteration = root.get<unsigned int>("sqp_iteration");
    snapshot.qp_solve_index = root.get<unsigned int>("qp_solve_index", 0);
    snapshot.capture_reason = root.get<std::string>("capture_reason",
                                                     "terminal_failure");
    if (const auto build = root.get_child_optional("build"))
      {
        snapshot.source_revision = build->get<std::string>(
          "source_revision", "unknown");
        snapshot.tracked_source_changes = build->get<std::string>(
          "tracked_source_changes", "unknown");
        snapshot.compiler_id = build->get<std::string>("compiler_id", "unknown");
        snapshot.compiler_version = build->get<std::string>(
          "compiler_version", "unknown");
        snapshot.build_type = build->get<std::string>("build_type", "unknown");
      }
    snapshot.primal_dimension = root.get<std::size_t>("primal_dimension");
    snapshot.matrix_scale = root.get<double>("matrix_scale");
    snapshot.hessian_diagonal = read_vector(root.get_child("hessian_diagonal"));
    snapshot.right_hand_side = read_vector(root.get_child("rhs"));
    snapshot.lbfgs_initial_scale =
      root.get<double>("lbfgs.initial_scale");
    snapshot.gmres_options.restart = root.get<unsigned int>("gmres.restart");
    snapshot.gmres_options.maximum_iterations =
      root.get<unsigned int>("gmres.maximum_iterations");
    snapshot.gmres_options.relative_tolerance =
      root.get<double>("gmres.relative_tolerance");
    for (const auto &row_node : root.get_child("constraints"))
      {
        SparseRow row;
        for (const auto &entry : row_node.second)
          {
            auto value = entry.second.begin();
            if (value == entry.second.end())
              throw std::invalid_argument("empty sparse constraint entry");
            const std::size_t column =
              value->second.get_value<std::size_t>();
            ++value;
            if (value == entry.second.end())
              throw std::invalid_argument("incomplete sparse constraint entry");
            const double coefficient = value->second.get_value<double>();
            ++value;
            if (value != entry.second.end())
              throw std::invalid_argument("oversized sparse constraint entry");
            row.emplace_back(column, coefficient);
          }
        snapshot.constraints.push_back(std::move(row));
      }
    for (const auto &pair_node : root.get_child("lbfgs.pairs"))
      snapshot.lbfgs_pairs.emplace_back(
        read_vector(pair_node.second.get_child("s")),
        read_vector(pair_node.second.get_child("y")));
    for (const auto &entry : root.get_child("retry_scale_factors"))
      snapshot.regularization_scale_factors.push_back(
        entry.second.get_value<double>());

    const std::size_t n = snapshot.primal_dimension;
    if (n == 0 ||
        root.get<std::size_t>("constraint_rows") != snapshot.constraints.size() ||
        snapshot.hessian_diagonal.size() != n ||
        snapshot.right_hand_side.size() != n + snapshot.constraints.size() ||
        !(std::isfinite(snapshot.matrix_scale) && snapshot.matrix_scale > 0.0) ||
        snapshot.gmres_options.restart == 0 ||
        snapshot.gmres_options.maximum_iterations == 0 ||
        !(std::isfinite(snapshot.gmres_options.relative_tolerance) &&
          snapshot.gmres_options.relative_tolerance > 0.0) ||
        snapshot.lbfgs_pairs.size() > 24)
      throw std::invalid_argument("KKT snapshot dimensions or solver settings are invalid");
    double measured_scale = 1.0;
    for (const double value : snapshot.hessian_diagonal)
      {
        if (!(std::isfinite(value) && value > 0.0))
          throw std::invalid_argument("KKT snapshot Hessian diagonal is invalid");
        measured_scale = std::max(measured_scale, std::abs(value));
      }
    for (const double value : snapshot.right_hand_side)
      if (!std::isfinite(value))
        throw std::invalid_argument("KKT snapshot RHS is non-finite");
    double previous_retry_scale = -1.0;
    for (const double retry_scale : snapshot.regularization_scale_factors)
      {
        if (!(std::isfinite(retry_scale) && retry_scale >= 0.0 &&
              retry_scale > previous_retry_scale))
          throw std::invalid_argument(
            "KKT snapshot retry scales must be finite, nonnegative, and ordered");
        previous_retry_scale = retry_scale;
      }
    for (const auto &row : snapshot.constraints)
      {
        std::size_t previous = 0;
        bool first = true;
        for (const auto &[column, coefficient] : row)
          {
            if (column >= n || !std::isfinite(coefficient) ||
                (!first && column <= previous))
              throw std::invalid_argument(
                "KKT snapshot constraint rows are malformed");
            previous = column;
            first = false;
            measured_scale = std::max(measured_scale, std::abs(coefficient));
          }
      }
    if (std::abs(measured_scale - snapshot.matrix_scale) >
        1e-12 * std::max(measured_scale, snapshot.matrix_scale))
      throw std::invalid_argument("KKT snapshot matrix scale is inconsistent");
    for (const auto &[s, y] : snapshot.lbfgs_pairs)
      for (std::size_t i = 0; i < n; ++i)
        if (!(std::isfinite(s[i]) && std::isfinite(y[i])))
          throw std::invalid_argument("KKT snapshot L-BFGS pair is non-finite");
    return snapshot;
  }

  struct Attempt
  {
    double regularization = 0.0;
    bool converged = false;
    unsigned int iterations = 0;
    unsigned int restarts = 0;
    unsigned int matvecs = 0;
    unsigned int low_rank_fallbacks = 0;
    double residual = 0.0;
    double setup_seconds = 0.0;
    double apply_seconds = 0.0;
  };

  struct Replay
  {
    std::string name;
    bool converged = false;
    unsigned int iterations = 0;
    unsigned int restarts = 0;
    unsigned int matvecs = 0;
    unsigned int low_rank_fallbacks = 0;
    double residual = 0.0;
    double elapsed_seconds = 0.0;
    std::vector<Attempt> attempts;
  };

  Replay run_method(const std::string &name,
                    const KKTFailureSnapshot &snapshot,
                    const LimitedMemoryBFGS &lbfgs,
                    const LowRankInverseHessian &low_rank,
                    const int method)
  {
    Replay replay;
    replay.name = name;
    const auto apply_hessian = [&lbfgs](const DenseVector &v) {
      return lbfgs.apply(v);
    };
    const auto apply_inverse_hessian = [&lbfgs](const DenseVector &v) {
      return lbfgs.apply_inverse(v);
    };
    const auto start = Clock::now();
    for (const double factor : snapshot.regularization_scale_factors)
      {
        Attempt attempt;
        attempt.regularization = factor * snapshot.matrix_scale;
        SparseSchurSetupDiagnostics setup_diagnostics;
        SparseSchurPreconditionerFactory exact_factory;
        LowRankSparseSchurPreconditionerFactory woodbury_factory;
        if (method == 1)
          exact_factory = [](const SparseRows &rows,
                             const DenseVector &diagonal,
                             const double regularization,
                             const std::function<DenseVector(
                               const DenseVector &)> &apply_inverse) {
            return make_sparse_umfpack_schur_preconditioner(
              rows, diagonal, regularization, apply_inverse);
          };
        else if (method == 0)
          woodbury_factory = [](
            const SparseRows &rows, const double regularization,
            const LowRankInverseHessian &inverse,
            const std::function<DenseVector(const DenseVector &)> &apply_inverse,
            SparseSchurSetupDiagnostics *diagnostics) {
            return make_sparse_umfpack_low_rank_schur_preconditioner(
              rows, regularization, inverse, apply_inverse, diagnostics);
          };
        try
          {
            const auto result = solve_matrix_free_kkt(
              snapshot.primal_dimension, snapshot.constraints,
              snapshot.right_hand_side, apply_hessian, apply_inverse_hessian,
              snapshot.hessian_diagonal, attempt.regularization,
              snapshot.gmres_options, snapshot.matrix_scale,
              exact_factory, woodbury_factory, &low_rank,
              &setup_diagnostics);
            attempt.converged = result.converged;
            attempt.iterations = result.iterations;
            attempt.restarts = result.restarts;
            attempt.matvecs = result.matrix_vector_products;
            attempt.low_rank_fallbacks =
              setup_diagnostics.low_rank_fallback ? 1u : 0u;
            attempt.residual = result.relative_residual;
            attempt.setup_seconds = result.schur_setup_seconds;
            attempt.apply_seconds = result.schur_apply_seconds;
          }
        catch (const std::exception &)
          {
            attempt.converged = false;
            attempt.residual = std::numeric_limits<double>::infinity();
          }
        replay.iterations += attempt.iterations;
        replay.restarts += attempt.restarts;
        replay.matvecs += attempt.matvecs;
        replay.low_rank_fallbacks += attempt.low_rank_fallbacks;
        replay.residual = attempt.residual;
        replay.converged = attempt.converged;
        replay.attempts.push_back(attempt);
        if (attempt.converged)
          break;
      }
    replay.elapsed_seconds = std::chrono::duration<double>(
      Clock::now() - start).count();
    return replay;
  }

  void write_replay(const Replay &replay)
  {
    std::cout << "{\"method\":\"" << replay.name
              << "\",\"converged\":"
              << (replay.converged ? "true" : "false")
              << ",\"iterations\":" << replay.iterations
              << ",\"restarts\":" << replay.restarts
              << ",\"matvecs\":" << replay.matvecs
              << ",\"low_rank_fallbacks\":"
              << replay.low_rank_fallbacks
              << ",\"last_relative_residual\":";
    if (std::isfinite(replay.residual))
      std::cout << replay.residual;
    else
      std::cout << "null";
    std::cout
              << ",\"elapsed_seconds\":" << replay.elapsed_seconds
              << ",\"attempts\":[";
    for (std::size_t i = 0; i < replay.attempts.size(); ++i)
      {
        const auto &attempt = replay.attempts[i];
        if (i != 0)
          std::cout << ',';
        std::cout << "{\"regularization\":" << attempt.regularization
                  << ",\"converged\":"
                  << (attempt.converged ? "true" : "false")
                  << ",\"iterations\":" << attempt.iterations
                  << ",\"restarts\":" << attempt.restarts
                  << ",\"matvecs\":" << attempt.matvecs
                  << ",\"low_rank_fallbacks\":"
                  << attempt.low_rank_fallbacks
                  << ",\"residual\":";
        if (std::isfinite(attempt.residual))
          std::cout << attempt.residual;
        else
          std::cout << "null";
        std::cout << ",\"schur_setup_seconds\":"
                  << attempt.setup_seconds
                  << ",\"schur_apply_seconds\":"
                  << attempt.apply_seconds << '}';
      }
    std::cout << "]}";
  }
}

int main(const int argc, char **argv)
{
  try
    {
      if (argc != 2)
        throw std::invalid_argument(
          "usage: kkt_snapshot_replay SNAPSHOT.json");
      const auto snapshot = read_snapshot(argv[1]);
      LimitedMemoryBFGS lbfgs(0);
      lbfgs.restore_state(snapshot.primal_dimension,
                          snapshot.lbfgs_initial_scale,
                          snapshot.lbfgs_pairs);
      const auto low_rank = lbfgs.inverse_low_rank_representation();
      const auto woodbury = run_method(
        "woodbury_exact", snapshot, lbfgs, low_rank, 0);
      const auto explicit_schur = run_method(
        "explicit_exact_schur", snapshot, lbfgs, low_rank, 1);
      const auto diagonal_schur = run_method(
        "diagonal_schur", snapshot, lbfgs, low_rank, 2);
      std::cout << std::setprecision(17)
                << "{\"schema\":\"topd2_matrix_free_kkt_replay_v1\","
                << "\"sqp_iteration\":" << snapshot.sqp_iteration
                << ",\"build\":{\"source_revision\":\""
                << snapshot.source_revision
                << "\",\"tracked_source_changes\":\""
                << snapshot.tracked_source_changes
                << "\",\"compiler_id\":\"" << snapshot.compiler_id
                << "\",\"compiler_version\":\""
                << snapshot.compiler_version << "\",\"build_type\":\""
                << snapshot.build_type << "\"}"
                << ",\"primal_dimension\":" << snapshot.primal_dimension
                << ",\"constraint_rows\":" << snapshot.constraints.size()
                << ",\"methods\":[";
      write_replay(woodbury);
      std::cout << ',';
      write_replay(explicit_schur);
      std::cout << ',';
      write_replay(diagonal_schur);
      std::cout << "]}\n";
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << "kkt_snapshot_replay: " << error.what() << '\n';
      return 1;
    }
}
