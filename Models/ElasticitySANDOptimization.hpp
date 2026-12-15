#pragma once

#include "ElasticitySAND.hpp"
#include "../Optimizers/DenseEqualitySQP.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace topd2
{
  struct ElasticitySANDKsStressConstraint2D
  {
    double upper_bound = 0.0;
    double scale = 1.0;
    double ks_parameter = 1.0;
  };

  struct ElasticitySANDOptimizationOptions2D
  {
    ElasticitySANDOptions2D problem;
    // Optional starting density in active-cell ordering. Empty preserves the
    // uniform maximum-volume initialization.
    std::vector<double> initial_density;
    unsigned int maximum_iterations = 500;
    double maximum_volume_fraction = 0.4;
    // Row-normalized density-filter radius in physical domain units. Zero
    // preserves the original identity design-to-density mapping.
    double density_filter_radius = 0.0;
    bool has_ks_stress_constraint = false;
    ElasticitySANDKsStressConstraint2D ks_stress_constraint;
    double feasibility_tolerance = 1e-7;
    double stationarity_tolerance = 1e-6;
    // Optional terminal QP snapshot for a later fixed-system KKT replay.
    std::string matrix_free_kkt_failure_snapshot_path;
    // Optional one-based QP solve index to capture before solving it.
    unsigned int matrix_free_kkt_snapshot_qp = 0;
    unsigned int matrix_free_kkt_snapshot_min_iterations = 0;
    std::string matrix_free_kkt_snapshot_path;
  };

  struct ElasticitySANDOptimizationResult2D
  {
    optimizers::DenseEqualitySQPDiagnostics optimizer;
    std::vector<double> final_density;
    std::vector<double> final_displacement;
    std::vector<std::vector<double>> final_displacements;
    std::vector<double> displacement_variable_scales;
    double displacement_variable_scale = 1.0;
    double initial_compliance = 0.0;
    double final_compliance = 0.0;
    double final_pde_residual_inf = 0.0;
    double final_relative_pde_residual = 0.0;
    std::vector<double> load_case_compliances;
    std::vector<double> initial_load_case_compliances;
    std::vector<double> load_case_pde_residual_inf;
    double final_volume_fraction = 0.0;
    double initial_ks_stress = 0.0;
    double final_ks_stress = 0.0;
    double initial_ks_stress_constraint_residual = 0.0;
    double final_ks_stress_constraint_residual = 0.0;
    std::uint64_t estimated_dense_numeric_bytes = 0;
  };

  // Equality-SQP optimizer for generated 2D Q1 plane-strain elasticity.
  // Bounded full-system dimensions protect the dense small tier and the
  // matrix-free L-BFGS tier while it receives progressive mesh qualification.
  ElasticitySANDOptimizationResult2D optimize_elasticity_sand_2d(
    const ElasticitySANDOptimizationOptions2D &options);
}
