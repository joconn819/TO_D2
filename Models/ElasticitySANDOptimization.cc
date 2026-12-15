#include "ElasticitySANDOptimization.hpp"
#include "ElasticitySANDOptimizationCallbacks.hpp"
#include "../Optimizers/SparseUMFPACKKKT.hpp"
#include "TO_D2BuildInfo.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace topd2
{
  namespace
  {
    using DenseMatrix = optimizers::DenseMatrix;
    using DenseVector = optimizers::DenseVector;

    void write_kkt_snapshot(
      const std::filesystem::path &path,
      const optimizers::KKTFailureSnapshot &snapshot)
    {
      if (path.empty())
        throw std::invalid_argument("KKT snapshot path is empty");
      if (std::filesystem::exists(path))
        throw std::runtime_error(
          "KKT snapshot already exists: " + path.string());
      if (!path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());
      const std::filesystem::path temporary_path = path.string() + ".tmp";
      std::ofstream output(temporary_path, std::ios::trunc);
      if (!output)
        throw std::runtime_error(
          "cannot create KKT snapshot: " + temporary_path.string());
      output << std::setprecision(17)
             << "{\n  \"schema\": \"topd2_matrix_free_kkt_v2\","
             << "\n  \"problem\": \"elasticity_sand\","
             << "\n  \"sqp_iteration\": " << snapshot.sqp_iteration
             << ",\n  \"qp_solve_index\": " << snapshot.qp_solve_index
             << ",\n  \"capture_reason\": \"" << snapshot.capture_reason << "\""
             << ",\n  \"build\": {\"source_revision\": \""
             << build_info::source_revision
             << "\", \"tracked_source_changes\": \""
             << build_info::tracked_source_changes
             << "\", \"compiler_id\": \"" << build_info::compiler_id
             << "\", \"compiler_version\": \""
             << build_info::compiler_version << "\", \"build_type\": \""
             << build_info::build_type << "\"}"
             << ",\n  \"primal_dimension\": " << snapshot.primal_dimension
             << ",\n  \"constraint_rows\": " << snapshot.constraints.size()
             << ",\n  \"coordinates\": \"optimizer-scaled\","
             << "\n  \"matrix_scale\": " << snapshot.matrix_scale
             << ",\n  \"hessian_diagonal\": [";
      for (std::size_t i = 0; i < snapshot.hessian_diagonal.size(); ++i)
        output << (i == 0 ? "" : ", ") << snapshot.hessian_diagonal[i];
      output << "],\n  \"rhs\": [";
      for (std::size_t i = 0; i < snapshot.right_hand_side.size(); ++i)
        output << (i == 0 ? "" : ", ") << snapshot.right_hand_side[i];
      output << "],\n  \"constraints\": [\n";
      for (std::size_t row = 0; row < snapshot.constraints.size(); ++row)
        {
          output << "    [";
          for (std::size_t entry = 0;
               entry < snapshot.constraints[row].size(); ++entry)
            {
              const auto &[column, value] = snapshot.constraints[row][entry];
              output << (entry == 0 ? "" : ", ")
                     << "[" << column << ", " << value << "]";
            }
          output << "]" << (row + 1 == snapshot.constraints.size() ? "\n" : ",\n");
        }
      output << "  ],\n  \"lbfgs\": {\n    \"initial_scale\": "
             << snapshot.lbfgs_initial_scale << ",\n    \"pairs\": [\n";
      for (std::size_t pair = 0; pair < snapshot.lbfgs_pairs.size(); ++pair)
        {
          const auto &[s, y] = snapshot.lbfgs_pairs[pair];
          output << "      {\"s\": [";
          for (std::size_t i = 0; i < s.size(); ++i)
            output << (i == 0 ? "" : ", ") << s[i];
          output << "], \"y\": [";
          for (std::size_t i = 0; i < y.size(); ++i)
            output << (i == 0 ? "" : ", ") << y[i];
          output << "]}" << (pair + 1 == snapshot.lbfgs_pairs.size() ? "\n" : ",\n");
        }
      output << "    ]\n  },\n  \"retry_scale_factors\": [";
      for (std::size_t i = 0;
           i < snapshot.regularization_scale_factors.size(); ++i)
        output << (i == 0 ? "" : ", ")
               << snapshot.regularization_scale_factors[i];
      output << "],\n  \"effective_regularizations\": [";
      for (std::size_t i = 0;
           i < snapshot.regularization_scale_factors.size(); ++i)
        output << (i == 0 ? "" : ", ")
               << snapshot.regularization_scale_factors[i] *
                    snapshot.matrix_scale;
      output << "],\n  \"gmres\": {\n    \"restart\": "
             << snapshot.gmres_options.restart
             << ",\n    \"maximum_iterations\": "
             << snapshot.gmres_options.maximum_iterations
             << ",\n    \"relative_tolerance\": "
             << snapshot.gmres_options.relative_tolerance
             << "\n  }\n}\n";
      output.close();
      if (!output)
        {
          std::filesystem::remove(temporary_path);
          throw std::runtime_error("failed while writing KKT snapshot");
        }
      std::filesystem::rename(temporary_path, path);
    }

    double infinity_norm(const DenseVector &values)
    {
      double result = 0.0;
      for (const double value : values)
        result = std::max(result, std::abs(value));
      return result;
    }

    optimizers::SparseRows sparse_state_jacobian(
      const ElasticitySANDOperator2D &model,
      const DenseVector &density)
    {
      const std::size_t dofs = model.n_dofs();
      const DenseVector zero_state(dofs, 0.0);
      const auto full_rows =
        model.assemble_residual_jacobian_rows(zero_state, density);
      const std::size_t cells = model.n_cells();
      optimizers::SparseRows jacobian(dofs);
      for (std::size_t row = 0; row < dofs; ++row)
        for (const auto &[column, value] : full_rows[row])
          if (column >= cells)
            jacobian[row].emplace_back(column - cells, value);
      return jacobian;
    }
  }

  ElasticitySANDOptimizationResult2D optimize_elasticity_sand_2d(
    const ElasticitySANDOptimizationOptions2D &options)
  {
    if (options.problem.subdivisions_x == 0 ||
        options.problem.subdivisions_y == 0)
      throw std::invalid_argument(
        "elasticity SAND requires positive mesh subdivisions");
    const std::size_t cells =
      static_cast<std::size_t>(options.problem.subdivisions_x) *
      options.problem.subdivisions_y;
    const std::size_t dofs = 2ULL *
      (options.problem.subdivisions_x + 1ULL) *
      (options.problem.subdivisions_y + 1ULL);
    if (cells > 512 || dofs > 1122)
      throw std::invalid_argument(
        "elasticity SAND is limited to 512 cells and 1122 state DoFs per load case");
    if (!(options.maximum_iterations > 0 &&
          std::isfinite(options.maximum_volume_fraction) &&
          options.maximum_volume_fraction > options.problem.minimum_density &&
          options.maximum_volume_fraction <= 1.0 &&
          std::isfinite(options.density_filter_radius) &&
          options.density_filter_radius >= 0.0 &&
          std::isfinite(options.feasibility_tolerance) &&
          options.feasibility_tolerance > 0.0 &&
          std::isfinite(options.stationarity_tolerance) &&
          options.stationarity_tolerance > 0.0))
      throw std::invalid_argument("invalid dense elasticity SAND optimization settings");
    if (!options.initial_density.empty())
      {
        if (options.initial_density.size() != cells)
          throw std::invalid_argument(
            "elasticity SAND initial density must contain one value per design cell");
        for (const double value : options.initial_density)
          {
            if (!(std::isfinite(value) &&
                  value >= options.problem.minimum_density && value <= 1.0))
              throw std::invalid_argument(
                "elasticity SAND initial density values must be finite and within [minimum_density, 1]");
          }
      }
    if (options.has_ks_stress_constraint &&
        !options.problem.load_cases.empty() &&
        options.problem.load_cases.size() > 1)
      throw std::invalid_argument(
        "multi-load elasticity SAND does not support stress constraints");
    if (options.has_ks_stress_constraint &&
        !(std::isfinite(options.ks_stress_constraint.upper_bound) &&
          options.ks_stress_constraint.upper_bound > 0.0 &&
          std::isfinite(options.ks_stress_constraint.scale) &&
          options.ks_stress_constraint.scale > 0.0 &&
          std::isfinite(options.ks_stress_constraint.ks_parameter) &&
          options.ks_stress_constraint.ks_parameter > 0.0))
      throw std::invalid_argument("invalid elasticity SAND KS stress constraint");

    const ElasticitySANDOperator2D model(options.problem);
    const internal::ElasticitySANDDensityFilter2D density_filter(
      options.problem.subdivisions_x, options.problem.subdivisions_y,
      options.problem.domain.width, options.problem.domain.height,
      options.density_filter_radius);
    const std::size_t load_count = model.n_load_cases();
    const std::size_t variables = cells + load_count * dofs;
    const std::size_t optimizer_system_dimension =
      variables + load_count * dofs;
    if (optimizer_system_dimension > 5000)
      throw std::invalid_argument(
        "elasticity SAND optimizer system is limited to 5000 dimensions");
    if (variables > 768 && optimizer_system_dimension <= 1000)
      throw std::invalid_argument(
        "dense elasticity SAND is limited to 768 packed variables; larger cases require the matrix-free tier");
    DenseVector initial_design_density = options.initial_density.empty() ?
      DenseVector(cells, options.maximum_volume_fraction) :
      options.initial_density;
    DenseVector initial_density = density_filter.apply(initial_design_density);
    double initial_volume = std::accumulate(
      initial_density.begin(), initial_density.end(), 0.0) / cells;
    if (options.density_filter_radius == 0.0)
      {
        // Preserve the historical identity-map start validation exactly.
        if (initial_volume > options.maximum_volume_fraction +
              options.feasibility_tolerance)
          throw std::invalid_argument(
            "elasticity SAND initial density must satisfy the volume limit");
      }
    else if (initial_volume > options.maximum_volume_fraction)
      {
        // Boundary-normalized filters can change the mean of a nonuniform
        // field. Contract the requested shape toward its minimum density so
        // the physical initial field starts volume-feasible.
        const double target = std::max(
          options.problem.minimum_density,
          options.maximum_volume_fraction -
            0.5 * options.feasibility_tolerance);
        const double alpha = std::clamp(
          (target - options.problem.minimum_density) /
            (initial_volume - options.problem.minimum_density),
          0.0, 1.0);
        for (double &value : initial_design_density)
          value = options.problem.minimum_density + alpha *
            (value - options.problem.minimum_density);
        initial_density = density_filter.apply(initial_design_density);
        initial_volume = std::accumulate(
          initial_density.begin(), initial_density.end(), 0.0) / cells;
        if (initial_volume > options.maximum_volume_fraction +
              options.feasibility_tolerance)
          throw std::runtime_error(
            "elasticity SAND could not make filtered initial density volume-feasible");
      }
    const auto state_jacobian =
      sparse_state_jacobian(model, initial_density);
    std::vector<DenseVector> initial_states(load_count);
    std::vector<DenseVector> zero_residuals(load_count);
    std::vector<DenseVector> initial_right_hand_sides(load_count);
    std::vector<double> state_scales(load_count, 1.0);
    std::vector<ElasticitySANDResponseEvaluation2D> initial_responses(load_count);
    for (std::size_t k = 0; k < load_count; ++k)
      {
        zero_residuals[k] = model.residual(
          DenseVector(dofs, 0.0), initial_density, k);
        initial_right_hand_sides[k].resize(dofs);
        std::transform(zero_residuals[k].begin(), zero_residuals[k].end(),
                       initial_right_hand_sides[k].begin(),
                       [](const double value) { return -value; });
      }
    initial_states = optimizers::sparse_umfpack_solve(
      dofs, state_jacobian, initial_right_hand_sides);
    double load_scale = 1.0;
    double initial_objective = 0.0;
    for (std::size_t k = 0; k < load_count; ++k)
      {
        initial_responses[k] = model.evaluate_compliance_and_volume(
          initial_states[k], initial_density,
          options.maximum_volume_fraction, k);
        initial_objective += options.problem.load_cases.empty() ?
          initial_responses[k].compliance :
          options.problem.load_cases[k].weight * initial_responses[k].compliance;
        double force_l1 = 0.0;
        for (const double value : zero_residuals[k])
          force_l1 += std::abs(value);
        state_scales[k] = std::abs(initial_responses[k].compliance) /
          std::max(force_l1, 1e-12);
        if (!(std::isfinite(state_scales[k]) && state_scales[k] > 0.0))
          throw std::runtime_error(
            "elasticity SAND could not determine finite displacement scales");
        load_scale = std::max(load_scale, infinity_norm(zero_residuals[k]));
      }
    const auto design_density_of = [cells](const DenseVector &x) {
      return DenseVector(x.begin(), x.begin() + cells);
    };
    const auto density_of = [design_density_of, filter = &density_filter](
      const DenseVector &x) {
      return filter->apply(design_density_of(x));
    };
    const auto displacement_of = [cells, dofs, &state_scales](
      const DenseVector &x, const std::size_t k) {
      DenseVector u(x.begin() + cells + k * dofs,
                    x.begin() + cells + (k + 1) * dofs);
      for (double &value : u) value *= state_scales[k];
      return u;
    };
    DenseVector initial(variables, options.maximum_volume_fraction);
    std::copy(initial_design_density.begin(), initial_design_density.end(), initial.begin());
    for (std::size_t k = 0; k < load_count; ++k)
      for (std::size_t i = 0; i < dofs; ++i)
        initial[cells + k * dofs + i] = initial_states[k][i] / state_scales[k];

    DenseVector objective_weights(load_count, 1.0);
    if (!options.problem.load_cases.empty())
      for (std::size_t k = 0; k < load_count; ++k)
        objective_weights[k] = options.problem.load_cases[k].weight;
    auto callbacks = internal::make_elasticity_sand_core_callbacks(
      model, state_scales, objective_weights, options.maximum_volume_fraction,
      density_filter);
    callbacks.restore_feasibility = [&](const DenseVector &current,
                                        const DenseVector &trial) {
      DenseVector restored = trial;
      const auto current_density = density_of(current);
      const auto trial_density = density_of(trial);
      const double current_volume = std::accumulate(current_density.begin(),
        current_density.end(), 0.0) / cells;
      const double trial_volume = std::accumulate(trial_density.begin(),
        trial_density.end(), 0.0) / cells;
      if (current_volume <= options.maximum_volume_fraction &&
          trial_volume > options.maximum_volume_fraction + options.feasibility_tolerance)
        {
          const double fraction = std::clamp(
            (options.maximum_volume_fraction - current_volume) /
            (trial_volume - current_volume), 0.0, 1.0);
          for (std::size_t i = 0; i < restored.size(); ++i)
            restored[i] = current[i] + fraction * (trial[i] - current[i]);
        }
      const auto density = density_of(restored);
      const auto restoration_jacobian = sparse_state_jacobian(model, density);
      std::vector<DenseVector> restoration_right_hand_sides(load_count);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          const auto residual = model.residual(displacement_of(restored, k), density, k);
          restoration_right_hand_sides[k].resize(residual.size());
          std::transform(residual.begin(), residual.end(),
                         restoration_right_hand_sides[k].begin(),
                         [](const double value) { return -value; });
        }
      const auto restoration_corrections = optimizers::sparse_umfpack_solve(
        dofs, restoration_jacobian, restoration_right_hand_sides);
      for (std::size_t k = 0; k < load_count; ++k)
        {
          for (std::size_t i = 0; i < dofs; ++i)
            restored[cells + k * dofs + i] +=
              restoration_corrections[k][i] / state_scales[k];
        }
      return restored;
    };
    callbacks.inequalities = [&](const DenseVector &x) {
      const auto response = model.evaluate_compliance_and_volume(
        displacement_of(x, 0), density_of(x), options.maximum_volume_fraction, 0);
      DenseVector inequalities{response.volume_constraint_residual};
      if (options.has_ks_stress_constraint)
        inequalities.push_back(model.evaluate_ks_maximum_von_mises(
          displacement_of(x, 0), density_of(x),
          options.ks_stress_constraint.ks_parameter).value -
          options.ks_stress_constraint.upper_bound);
      return inequalities;
    };
    callbacks.inequality_jacobian = [&](const DenseVector &x) {
      const auto response = model.evaluate_compliance_and_volume(
        displacement_of(x, 0), density_of(x), options.maximum_volume_fraction, 0);
      DenseVector volume_row(variables, 0.0);
      const auto volume_design_gradient = density_filter.apply_transpose(
        response.volume_density_gradient);
      std::copy(volume_design_gradient.begin(), volume_design_gradient.end(),
                volume_row.begin());
      DenseMatrix rows{std::move(volume_row)};
      if (options.has_ks_stress_constraint)
        {
          const auto stress = model.evaluate_ks_maximum_von_mises(
            displacement_of(x, 0), density_of(x),
            options.ks_stress_constraint.ks_parameter);
          DenseVector stress_row(variables, 0.0);
          const auto stress_design_gradient = density_filter.apply_transpose(
            stress.density_gradient);
          std::copy(stress_design_gradient.begin(), stress_design_gradient.end(),
                    stress_row.begin());
          for (std::size_t i = 0; i < dofs; ++i)
            stress_row[cells + i] = state_scales[0] * stress.displacement_gradient[i];
          rows.push_back(std::move(stress_row));
        }
      return rows;
    };

    optimizers::DenseEqualitySQPOptions sqp;
    sqp.max_iterations = options.maximum_iterations;
    sqp.max_active_set_steps = static_cast<unsigned int>(variables + 1);
    sqp.feasibility_tolerance = options.feasibility_tolerance;
    sqp.stationarity_tolerance = options.stationarity_tolerance;
    // A larger packed-coordinate radius materially improved the unconstrained
    // identity-map 16x8 stationarity diagnostic. The density-filter path has
    // stronger coupling between design coordinates, so retain the smaller
    // qualified radius there as well as for the stress pilot.
    sqp.maximum_step_norm =
      options.has_ks_stress_constraint || options.density_filter_radius > 0.0 ?
        0.05 : 0.25;
    sqp.nonlinear_feasibility_allowance = 0.0;
    // The 16x8 single-load probe escaped its stationarity plateau with a
    // 1e6 reset threshold, while the smaller 8x4 single-load control stalled
    // after an early reset. Keep the qualified 1e8 threshold below 400 packed
    // variables and for the stress-constrained pilot.
    sqp.maximum_hessian_abs_entry_before_reset =
      !options.has_ks_stress_constraint && variables >= 400 ? 1e6 : 1e8;
    // Replace the dense Hessian and KKT storage for the 16x8 two-load tier.
    // The 12-pair, dynamically scaled L-BFGS + matrix-free GMRES path reaches
    // a feasible stationary point here with exact sparse Schur preconditioning.
    if (variables + load_count * dofs > 1000)
      {
        sqp.lbfgs_memory = 12;
        sqp.use_matrix_free_kkt = true;
        sqp.matrix_free_kkt = {150, 10000, 1e-7};
        sqp.sparse_schur_preconditioner_factory =
          [](const optimizers::SparseRows &rows,
             const optimizers::DenseVector &diagonal, const double delta,
             const std::function<optimizers::DenseVector(
               const optimizers::DenseVector &)> &inverse_hessian) {
            return optimizers::make_sparse_umfpack_schur_preconditioner(
              rows, diagonal, delta, inverse_hessian);
          };
        sqp.low_rank_sparse_schur_preconditioner_factory =
          [](const optimizers::SparseRows &rows, const double delta,
             const optimizers::LowRankInverseHessian &inverse_hessian,
             const std::function<optimizers::DenseVector(
               const optimizers::DenseVector &)> &apply_inverse_hessian,
             optimizers::SparseSchurSetupDiagnostics *diagnostics) {
            return optimizers::make_sparse_umfpack_low_rank_schur_preconditioner(
              rows, delta, inverse_hessian, apply_inverse_hessian, diagnostics);
          };
      }
    if (!options.matrix_free_kkt_failure_snapshot_path.empty())
      {
        if (!sqp.use_matrix_free_kkt)
          throw std::invalid_argument(
            "KKT failure snapshots require the matrix-free L-BFGS path");
        const std::filesystem::path snapshot_path =
          options.matrix_free_kkt_failure_snapshot_path;
        sqp.matrix_free_kkt_failure_snapshot =
          [snapshot_path](const optimizers::KKTFailureSnapshot &snapshot) {
            write_kkt_snapshot(snapshot_path, snapshot);
            return snapshot_path.string();
          };
      }
    if (options.matrix_free_kkt_snapshot_qp != 0 ||
        options.matrix_free_kkt_snapshot_min_iterations != 0 ||
        !options.matrix_free_kkt_snapshot_path.empty())
      {
        if (!sqp.use_matrix_free_kkt || sqp.lbfgs_memory == 0 ||
            ((options.matrix_free_kkt_snapshot_qp != 0) ==
             (options.matrix_free_kkt_snapshot_min_iterations != 0)) ||
            options.matrix_free_kkt_snapshot_path.empty())
          throw std::invalid_argument(
            "selected KKT snapshots require one positive selector, path, and "
            "matrix-free L-BFGS path");
        if (options.matrix_free_kkt_snapshot_path ==
            options.matrix_free_kkt_failure_snapshot_path)
          throw std::invalid_argument("selected and failure snapshot paths must differ");
        const std::filesystem::path snapshot_path =
          options.matrix_free_kkt_snapshot_path;
        sqp.matrix_free_kkt_snapshot_qp =
          options.matrix_free_kkt_snapshot_qp;
        sqp.matrix_free_kkt_snapshot_min_iterations =
          options.matrix_free_kkt_snapshot_min_iterations;
        sqp.matrix_free_kkt_selected_snapshot =
          [snapshot_path](const optimizers::KKTFailureSnapshot &snapshot) {
            write_kkt_snapshot(snapshot_path, snapshot);
            return snapshot_path.string();
          };
      }
    sqp.equality_scales.resize(load_count * dofs, 1.0);
    const auto initial_jacobian = callbacks.equality_jacobian_sparse(initial);
    for (std::size_t row = 0; row < load_count * dofs; ++row)
      {
        double row_norm = 0.0;
        for (const auto &[column, value] : initial_jacobian[row])
          {
            (void)column;
          row_norm = std::max(row_norm, std::abs(value));
          }
        sqp.equality_scales[row] = std::max(row_norm, 1e-12);
      }
    sqp.inequality_scales = options.has_ks_stress_constraint ?
      DenseVector{1.0, options.ks_stress_constraint.scale} : DenseVector{1.0};
    DenseVector lower(variables, -std::numeric_limits<double>::infinity());
    DenseVector upper(variables, std::numeric_limits<double>::infinity());
    std::fill(lower.begin(), lower.begin() + cells, options.problem.minimum_density);
    std::fill(upper.begin(), upper.begin() + cells, 1.0);
    const auto optimized = optimizers::minimize_dense_sand_sqp(
      std::move(initial), lower, upper, callbacks, sqp);

    ElasticitySANDOptimizationResult2D result;
    result.optimizer = optimized.diagnostics;
    result.final_density = density_of(optimized.x);
    result.final_displacements.resize(load_count);
    result.displacement_variable_scales = state_scales;
    result.initial_compliance = initial_objective;
    result.load_case_compliances.resize(load_count);
    result.initial_load_case_compliances.resize(load_count);
    result.load_case_pde_residual_inf.resize(load_count);
    result.final_pde_residual_inf = 0.0;
    double final_objective = 0.0;
    for (std::size_t k = 0; k < load_count; ++k)
      {
        result.final_displacements[k] = displacement_of(optimized.x, k);
        const auto response = model.evaluate_compliance_and_volume(
          result.final_displacements[k], result.final_density,
          options.maximum_volume_fraction, k);
        result.load_case_compliances[k] = response.compliance;
        result.initial_load_case_compliances[k] =
          initial_responses[k].compliance;
        const double weight = options.problem.load_cases.empty() ? 1.0 :
          options.problem.load_cases[k].weight;
        final_objective += weight * response.compliance;
        const double residual = infinity_norm(model.residual(
          result.final_displacements[k], result.final_density, k));
        result.load_case_pde_residual_inf[k] = residual;
        result.final_pde_residual_inf = std::max(result.final_pde_residual_inf, residual);
      }
    result.final_displacement = result.final_displacements.front();
    result.displacement_variable_scale = state_scales.front();
    result.final_compliance = final_objective;
    result.final_relative_pde_residual = result.final_pde_residual_inf / load_scale;
    result.final_volume_fraction = std::accumulate(
      result.final_density.begin(), result.final_density.end(), 0.0) / cells;
    if (options.has_ks_stress_constraint)
      {
        const auto initial_stress = model.evaluate_ks_maximum_von_mises(
          initial_states[0], initial_density,
          options.ks_stress_constraint.ks_parameter);
        const auto final_stress = model.evaluate_ks_maximum_von_mises(
          result.final_displacement, result.final_density,
          options.ks_stress_constraint.ks_parameter);
        result.initial_ks_stress = initial_stress.value;
        result.final_ks_stress = final_stress.value;
        result.initial_ks_stress_constraint_residual =
          (initial_stress.value - options.ks_stress_constraint.upper_bound) /
          options.ks_stress_constraint.scale;
        result.final_ks_stress_constraint_residual =
          (final_stress.value - options.ks_stress_constraint.upper_bound) /
          options.ks_stress_constraint.scale;
      }
    const std::uint64_t equality_count = load_count * dofs;
    const std::uint64_t kkt_count = result.optimizer.maximum_kkt_dimension;
    const std::uint64_t doubles = variables * variables +
      equality_count * variables + 2ULL * kkt_count * kkt_count +
      load_count * static_cast<std::uint64_t>(dofs) * dofs;
    result.estimated_dense_numeric_bytes = doubles * sizeof(double);
    if (result.optimizer.converged)
      {
        const auto bounds = std::minmax_element(result.final_density.begin(),
                                                 result.final_density.end());
        const double violation = std::max({0.0,
          options.problem.minimum_density - *bounds.first, *bounds.second - 1.0});
        const char *failure = nullptr;
        if (result.final_relative_pde_residual > options.feasibility_tolerance)
          failure = "physical_pde_residual";
        else if (result.final_volume_fraction > options.maximum_volume_fraction +
                 options.feasibility_tolerance)
          failure = "volume_constraint_violation";
        else if (options.has_ks_stress_constraint &&
                 result.final_ks_stress_constraint_residual > options.feasibility_tolerance)
          failure = "ks_stress_constraint_violation";
        else if (violation > options.feasibility_tolerance)
          failure = "design_bound_violation";
        else if (!(std::isfinite(result.optimizer.projected_stationarity) &&
                   result.optimizer.projected_stationarity <= options.stationarity_tolerance))
          failure = "stationarity_tolerance";
        if (failure) { result.optimizer.converged = false; result.optimizer.stop_reason = failure; }
      }
    return result;
  }

}
