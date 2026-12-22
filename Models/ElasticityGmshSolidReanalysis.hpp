#pragma once

#include "Elasticity.hpp"

namespace topd2
{
  struct ElasticityGmshSolidReanalysisProblem
  {
    std::string mesh_file;
    // Binary retained-cell mask in deal.II active_cell_index order.
    std::vector<unsigned char> retained_active_cells;
    unsigned int clamp_boundary_physical_id = 0;
    unsigned int load_boundary_physical_id = 0;
    double young_modulus = 70e9;
    double poisson_ratio = 0.25;
    std::vector<ElasticityGmshOptimizationProblem::Material> materials;
    // Total resultant; the solver integrates a uniform traction over the
    // named physical load group and normalizes it to this value.
    double vertical_resultant = -200e3;
    bool plane_stress = true;
    LinearSolverType solver = LinearSolverType::sparse_direct;
    LinearSolverOptions solver_options;
    bool portable_matrix_free = false;
  };

  struct ElasticityGmshSolidReanalysisResult
  {
    unsigned int dofs = 0;
    unsigned int retained_cells = 0;
    double compliance = 0.0;
    double maximum_displacement = 0.0;
    double applied_vertical_force = 0.0;
    double vertical_support_reaction = 0.0;
    double relative_free_residual = 0.0;
    double relative_vertical_force_imbalance = 0.0;
    double maximum_sampled_von_mises_stress = 0.0;
    unsigned int stress_sample_count = 0;
    unsigned int solver_iterations = 0;
  };

  ElasticityGmshSolidReanalysisResult
  solve_elasticity_gmsh_solid_mask(
    const ElasticityGmshSolidReanalysisProblem &problem);
}
