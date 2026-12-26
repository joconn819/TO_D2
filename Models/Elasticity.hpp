#pragma once

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor_function.h>
#include <deal.II/base/tensor.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/grid/tria.h>

#include "../Solvers/LinearSolver.hpp"
#include "../Optimizers/OptimizerType.hpp"
#include "../Optimizers/OriginalInequalityKKT.hpp"
#include "../Design/DensityProjection.hpp"
#include "../Design/DensityRegularization.hpp"
#include "Material.hpp"
#include "DomainGeometry.hpp"
#include "DomainGeometry3D.hpp"
#include "../Design/DomainRegions.hpp"

#include <string>
#include <cstddef>
#include <vector>
#include <array>
#include <optional>
#include <algorithm>

namespace topd2
{
  inline constexpr DomainGeometry2D canonical_mbb{0., 0., 3., 1.};

  // Center and width are fractions of the 2D cantilever's free-edge height.
  struct ElasticityLoadPatch2D
  {
    double center_y = 0.5;
    double width_y = 0.2;
  };

  // Global Cartesian force per unit volume, sampled on a rectangular grid.
  struct ElasticityBodyForceGrid2D
  {
    std::array<double, 2> lower{}, upper{};
    unsigned int nx = 0, ny = 0;
    std::vector<std::array<double, 2>> values;

    std::array<double, 2> evaluate(const double x, const double y) const
    {
      const double u = std::clamp((x - lower[0]) / (upper[0] - lower[0]),
                                  0.0, 1.0) * (nx - 1);
      const double v = std::clamp((y - lower[1]) / (upper[1] - lower[1]),
                                  0.0, 1.0) * (ny - 1);
      const auto i = std::min(static_cast<unsigned int>(u), nx - 2);
      const auto j = std::min(static_cast<unsigned int>(v), ny - 2);
      const double a = u - i, b = v - j;
      std::array<double, 2> result{};
      for (unsigned int k = 0; k < 2; ++k)
        result[k] = (1-a)*(1-b)*values[j*nx+i][k] +
          a*(1-b)*values[j*nx+i+1][k] +
          (1-a)*b*values[(j+1)*nx+i][k] + a*b*values[(j+1)*nx+i+1][k];
      return result;
    }
  };

  // Faces use the order x_min, x_max, y_min, y_max. The range follows
  // increasing physical tangential coordinate, normalized by the side length.
  struct ElasticityFaceLoading2D
  {
    unsigned int clamp = 0, side = 1;
    std::array<double, 2> range{{0., 1.}}, traction{{0., -1.}};
  };

  struct ElasticityLoadCase2D
  {
    std::string name;
    double weight = 1.0;
    double vertical_traction = -1.0;
    ElasticityLoadPatch2D patch;
    std::optional<ElasticityBodyForceGrid2D> body_force = std::nullopt;
    std::optional<ElasticityFaceLoading2D> faces = std::nullopt;
  };

  struct ElasticityLoadCaseResponse
  {
    std::string name;
    double weight = 1.0;
    double compliance = 0.0;
    std::optional<double> displacement = std::nullopt;
    std::optional<double> ks_stress = std::nullopt;
  };

  struct ElasticityLoadScope
  {
    std::string load_case;
    bool worst_case = false;

    bool applies(const std::string &name) const
    {
      return load_case.empty() || name == load_case;
    }
  };

  struct ElasticityDisplacementProjectionConstraint2D
  {
    std::array<double, 2> point{{1.0, 0.5}};
    std::array<double, 2> direction{{0.0, -1.0}};
    double upper_bound = 0.0;
    double scale = 1.0;
    bool objective = false;
    bool magnitude = false;
    ElasticityLoadScope scope{};
  };

  enum class ElasticityKsStressAggregation
  {
    conservative_maximum,
    volume_normalized_log_mean_exp
  };

  struct ElasticityStressSampling2D
  {
    std::array<double, 4> region{{0., 1., 0., 1.}};
    bool cell_centers = false;
  };

  struct ElasticityKsMaximumStressConstraint2D
  {
    double upper_bound = 0.0;
    double scale = 1.0;
    double ks_parameter = 1.0;
    bool feasible_line_search = false;
    ElasticityKsStressAggregation aggregation =
      ElasticityKsStressAggregation::conservative_maximum;
    ElasticityLoadScope scope{};
    ElasticityStressSampling2D sampling{};
  };

  // Center and width are fractions of the 3D cantilever's end-face height and
  // depth. The default selects a small patch centered on that face.
  struct ElasticityLoadPatch3D
  {
    double center_y = 0.5;
    double center_z = 0.5;
    double width_y = 0.2;
    double width_z = 0.2;
  };

  struct ElasticityBodyForceGrid3D
  {
    std::array<double, 3> lower{}, upper{};
    unsigned int nx = 0, ny = 0, nz = 0;
    std::vector<std::array<double, 3>> values;

    std::array<double, 3> evaluate(const double x, const double y,
                                   const double z) const
    {
      const std::array<double, 3> point{{x, y, z}};
      const std::array<unsigned int, 3> sizes{{nx, ny, nz}};
      std::array<unsigned int, 3> index{};
      std::array<double, 3> fraction{};
      for (unsigned int axis = 0; axis < 3; ++axis)
        {
          const double u = std::clamp((point[axis] - lower[axis]) /
            (upper[axis] - lower[axis]), 0.0, 1.0) * (sizes[axis] - 1);
          index[axis] = std::min(static_cast<unsigned int>(u), sizes[axis] - 2);
          fraction[axis] = u - index[axis];
        }
      std::array<double, 3> result{};
      for (unsigned int k = 0; k < 2; ++k)
        for (unsigned int j = 0; j < 2; ++j)
          for (unsigned int i = 0; i < 2; ++i)
            {
              const double weight = (i ? fraction[0] : 1-fraction[0]) *
                (j ? fraction[1] : 1-fraction[1]) *
                (k ? fraction[2] : 1-fraction[2]);
              const auto &value = values[((index[2]+k)*ny+index[1]+j)*nx+index[0]+i];
              for (unsigned int c = 0; c < 3; ++c)
                result[c] += weight * value[c];
            }
      return result;
    }
  };

  struct ElasticityLoadCase3D
  {
    std::string name;
    double weight = 1.0;
    double vertical_traction = -1.0;
    ElasticityLoadPatch3D patch;
    std::optional<ElasticityBodyForceGrid3D> body_force;
    std::optional<std::array<double, 3>> traction_vector;
  };

  struct ElasticityPatchResult
  {
    unsigned int dofs = 0;
    double       l2_error = 0.0;
  };

  struct ElasticityAnalysisResult
  {
    unsigned int dofs = 0;
    double       compliance = 0.0;
  };

  struct ElasticityGmshReferenceProblem
  {
    std::string mesh_file;
    unsigned int clamp_boundary_physical_id = 0;
    unsigned int load_boundary_physical_id = 0;
    double young_modulus = 1.0;
    double poisson_ratio = 0.3;
    double vertical_traction = -1.0;
    bool plane_stress = false;
  };

  struct ElasticityGmshReferenceResult
  {
    unsigned int dofs = 0;
    double compliance = 0.0;
    double relative_solve_residual = 0.0;
    double applied_vertical_force = 0.0;
  };

  struct ElasticityGmshOptimizationProblem
  {
    std::string mesh_file;
    unsigned int clamp_boundary_physical_id = 0;
    unsigned int load_boundary_physical_id = 0;
    double young_modulus = 70e9;
    double poisson_ratio = 0.25;
    double vertical_resultant = -200e3;
    double horizontal_resultant = 0.;
    bool plane_stress = true;
    struct Material
    {
      unsigned int physical_id;
      double young_modulus;
      double poisson_ratio;
    };
    // Optional overrides keyed by the Gmsh cell physical ID.
    std::vector<Material> materials;
    // Optional fixed-region stress aggregation for the true-notch bracket.
    std::optional<ElasticityKsMaximumStressConstraint2D> stress_constraint;
    // Optional independent load on the same tagged boundary. The primary
    // load drives compliance and stress. The secondary load drives
    // only the displacement inequality.
    std::array<double, 2> secondary_resultant{{0., 0.}};
    std::optional<ElasticityDisplacementProjectionConstraint2D> secondary_displacement;
    std::optional<ElasticityBodyForceGrid2D> body_force;
    double volume_fraction = 0.4;
    double filter_radius = 0.036;
    double simp_penalty = 3.0;
    double minimum_stiffness_ratio = 1e-9;
    double minimum_density = 1e-3;
    double move_limit = 0.2;
    double change_tolerance = 0.0;
    double stationarity_tolerance = 0.0;
    unsigned int maximum_iterations = 20;
    // Optional initial design in active_cell_index order; empty selects a
    // uniform field at volume_fraction. A zero update count is an analysis
    // and sensitivity evaluation only.
    std::vector<double> initial_design_active_cell_order;
    bool initial_design_structured_order = false;
    // Use the portable Q1 operator for state and stress-adjoint solves.
    bool portable_matrix_free = false;
    LinearSolverType solver = LinearSolverType::sparse_direct;
    LinearSolverOptions solver_options;
  };

  struct ElasticityGmshOptimizationIteration
  {
    unsigned int iteration = 0;
    double compliance = 0.0;
    double active_volume_fraction = 0.0;
    double maximum_design_change = 0.0;
    double relative_solve_residual = 0.0;
    double ks_von_mises_stress = 0.0;
    double displacement = 0.0;
  };

  struct ElasticityGmshOptimizationResult
  {
    unsigned int dofs = 0;
    unsigned int active_cells = 0;
    double active_domain_measure = 0.0;
    double requested_vertical_resultant = 0.0;
    double applied_vertical_resultant = 0.0;
    double initial_compliance = 0.0;
    double final_compliance = 0.0;
    double final_active_volume_fraction = 0.0;
    double relative_solve_residual = 0.0;
    double initial_ks_von_mises_stress = 0.0;
    double final_ks_von_mises_stress = 0.0;
    double initial_displacement = 0.0;
    double final_displacement = 0.0;
    std::vector<double> initial_design_objective_gradient;
    std::vector<double> initial_design_stress_gradient;
    std::vector<double> initial_design_displacement_gradient;
    std::vector<double> initial_design_volume_gradient;
    std::size_t filter_neighbor_count = 0;
    unsigned int iterations = 0;
    std::string stop_reason = "iteration_limit";
    std::optional<OriginalInequalityKKTDiagnostics> kkt;
    // The vector index is deal.II active_cell_index for the imported mesh.
    std::vector<double> final_density_active_cell_order;
    std::vector<std::array<double, 2>> final_cell_centers_active_cell_order;
    std::vector<ElasticityGmshOptimizationIteration> history;
  };

  struct ElasticitySolidReanalysisResult
  {
    unsigned int dofs = 0;
    unsigned int retained_cells = 0;
    double       compliance = 0.0;
    double       maximum_displacement = 0.0;
    double       relative_free_residual = 0.0;
    double       relative_vertical_force_imbalance = 0.0;
    double       applied_vertical_force = 0.0;
  };

  struct ElasticitySolidReanalysis3DResult
  {
    unsigned int dofs = 0;
    unsigned int retained_cells = 0;
    double       compliance = 0.0;
    double       maximum_displacement = 0.0;
    double       applied_vertical_force = 0.0;
    double       vertical_support_reaction = 0.0;
    double       relative_free_residual = 0.0;
    double       relative_vertical_force_imbalance = 0.0;
  };

  struct ElasticityMBBResult
  {
    unsigned int dofs = 0;
    double       compliance = 0.0;
    double       vertical_support_reaction = 0.0;
    double       relative_free_residual = 0.0;
    unsigned int constrained_dofs = 0;
    double       applied_vertical_force = 0.0;
    double       load_point_x = 0.0;
    double       load_point_y = 0.0;
    double       horizontal_support_reaction = 0.0;
  };

  struct ElasticityIterationRecord
  {
    unsigned int iteration = 0;
    double       compliance = 0.0;
    double       volume_fraction = 0.0;
    double       max_design_change = 0.0;
    std::string  material_interpolation = "SIMP";
    double       material_parameter = 3.0;
    double       projection_beta = 0.0;
    double       gray_fraction = 0.0;
    double       displacement_projection = 0.0;
    double       displacement_constraint_residual = 0.0;
    double       ks_maximum_von_mises_stress = 0.0;
    double       ks_maximum_von_mises_constraint_residual = 0.0;
    double       beso_local_volume_multiplier_before_update = 0.0;
    double       beso_local_volume_ks_violation = 0.0;
    double       beso_local_volume_max_local_fraction = 0.0;
    double       regularization_weight = 0.0;
    double       second_ks_stress = 0.0;
    double       second_ks_stress_residual = 0.0;
  };

  struct ElasticityLinearSolveRecord
  {
    unsigned int evaluation = 0;
    unsigned int optimization_iteration = 0;
    std::string  phase;
    LinearSolveDiagnostics state_solve;
    std::string solve_role = "state_for_compliance";
  };

  struct BesoCandidateReanalysisRecord
  {
    unsigned int iteration = 0;
    unsigned int add_cell = 0;
    unsigned int remove_cell = 0;
    double filtered_ranking_gain = 0.0;
    double first_order_compliance_change = 0.0;
    double cgm_compliance_change = 0.0;
    unsigned int cgm_iterations = 0;
    double cgm_relative_residual = 0.0;
    double woodbury_compliance_change = 0.0;
    double woodbury_seconds = 0.0;
    double woodbury_factorization_seconds = 0.0;
    double direct_reanalysis_seconds = 0.0;
    double direct_compliance_change = 0.0;
  };

  struct ElasticityOptimizationResult
  {
    unsigned int optimization_dofs = 0;
    std::size_t filter_neighbor_count = 0;
    double       initial_compliance = 0.0;
    double       final_compliance = 0.0;
    double       final_volume_fraction = 0.0;
    // Populated only when maximum-stress reporting is opted in.
    double       maximum_von_mises_stress = 0.0;
    bool has_displacement_constraint = false;
    bool has_displacement_objective = false;
    bool has_displacement_magnitude_constraint = false;
    double initial_displacement_projection = 0.0;
    double final_displacement_projection = 0.0;
    double displacement_constraint_upper_bound = 0.0;
    double displacement_constraint_scale = 1.0;
    double final_displacement_constraint_residual = 0.0;
    bool has_ks_maximum_von_mises_constraint = false;
    double initial_ks_maximum_von_mises_stress = 0.0;
    double final_ks_maximum_von_mises_stress = 0.0;
    double ks_maximum_von_mises_constraint_upper_bound = 0.0;
    double ks_maximum_von_mises_constraint_scale = 1.0;
    double ks_maximum_von_mises_constraint_parameter = 1.0;
    double final_ks_maximum_von_mises_constraint_residual = 0.0;
    double ks_maximum_von_mises_state_reanalysis_relative_gap = 0.0;
    unsigned int iterations = 0;
    std::string  stop_reason = "iteration_limit";
    std::vector<ElasticityIterationRecord> history;
    std::vector<double> final_density;
    std::vector<double> final_design;
    double optimization_loop_seconds = 0.0;
    // Inclusive model/evaluation phases: setup is pre-first-evaluation;
    // gradient evaluation includes the required state/adjoint evaluation.
    double model_setup_seconds = 0.0;
    double projection_volume_correction_seconds = 0.0;
    double gradient_evaluation_seconds = 0.0;
    double optimizer_update_seconds = 0.0;
    bool best_beso_design_restored = false;
    unsigned int best_beso_design_iteration = 0;
    unsigned int beso_cycle_start_iteration = 0;
    unsigned int beso_cycle_period = 0;
    unsigned int beso_local_volume_radius_cells = 0;
    double beso_local_volume_limit_fraction = 0.5;
    double beso_local_volume_multiplier = 0.0;
    double beso_local_volume_violation = 0.0;
    double beso_local_volume_max_fraction = 0.0;
    std::vector<BesoCandidateReanalysisRecord> beso_candidate_reanalysis;
    std::vector<ElasticityLinearSolveRecord> linear_solve_history;
    std::vector<ElasticityLoadCaseResponse> initial_load_case_responses;
    std::vector<ElasticityLoadCaseResponse> final_load_case_responses;
  };

  struct OptimizationCheckpointOptions
  {
    std::string checkpoint_file;
    std::string resume_file;
    std::string identity;
    unsigned int every_updates = 1;
    // A fresh MMA run may start from a structured design without restoring
    // optimizer history or asymptotes.
    std::vector<double> initial_design;
  };

  struct BesoEvolutionOptions
  {
    unsigned int rate_decay_iterations = 0;
    double final_evolutionary_rate = 0.005;
    unsigned int stability_window = 0;
    double volume_evolution_rate = 0.0;
    double maximum_addition_ratio = 0.02;
    double swap_budget_ratio = 0.0;
    unsigned int swap_tabu_updates = 0;
    unsigned int maximum_member_width_cells = 0;
    double maximum_member_width_penalty = 0.0;
    unsigned int local_volume_radius_cells = 0;
    double local_volume_max_fraction = 0.5;
    double local_volume_dual_step = 1.0;
    double local_volume_multiplier_cap = 100.0;
    double local_volume_ks_tolerance = 0.02;
    unsigned int candidate_reanalysis_count = 0;
    unsigned int candidate_reanalysis_state_count = 1;
    unsigned int candidate_reanalysis_state_interval = 10;
    unsigned int candidate_reanalysis_cg_iterations = 40;
    std::string initialization = "full";
    unsigned int initial_seed = 0;
  };

  struct ElasticityComplianceResult
  {
    double compliance = 0.0;
    std::vector<double> design_sensitivities;
    double displacement_projection = 0.0;
    std::vector<double> displacement_projection_sensitivities;
    // Maximum plane-strain von Mises stress sampled at the elasticity
    // quadrature points. This is currently a reported metric, not an
    // optimization response; state-adjoint and design sensitivities are absent.
    double maximum_von_mises_stress = 0.0;
  };

  struct ElasticityKsStressResult
  {
    double value = 0.0;
    std::size_t quadrature_sample_count = 0;
    // Total derivative with respect to the physical density in each cell.
    std::vector<double> physical_density_sensitivities;
    LinearSolveDiagnostics adjoint_solve;
  };

  struct ElasticityFixedDensityAnalysisResult
  {
    unsigned int dofs = 0;
    double compliance = 0.0;
    double relative_free_residual = 0.0;
    LinearSolveDiagnostics state_solve;
  };

  ElasticityPatchResult solve_elasticity_affine_patch(unsigned int subdivisions);
  ElasticityAnalysisResult solve_elasticity_cantilever(unsigned int subdivisions_x,
                                                        unsigned int subdivisions_y,
                                                        double young_modulus,
                                                        double poisson_ratio,
                                                        double vertical_traction,
                                                        LinearSolverType solver = LinearSolverType::sparse_direct,
                                                        const LinearSolverOptions &solver_options = {},
                                                        LinearOperatorRepresentation operator_representation = LinearOperatorRepresentation::assembled);
  ElasticityGmshReferenceResult solve_elasticity_gmsh_reference(
    const ElasticityGmshReferenceProblem &problem);
  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket(
    const ElasticityGmshOptimizationProblem &problem,
    bool use_cuda = false);
  ElasticitySolidReanalysisResult solve_elasticity_solid_mask(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double width,
    double height,
    const std::vector<unsigned char> &cell_mask,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    const ElasticityLoadPatch2D &load_patch = {});
  ElasticitySolidReanalysisResult solve_elasticity_solid_mask(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    const DomainGeometry2D &domain,
    const std::vector<unsigned char> &cell_mask,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    const ElasticityLoadPatch2D &load_patch = {});
  ElasticitySolidReanalysisResult solve_elasticity_solid_mask(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double width,
    double height,
    const std::vector<unsigned char> &cell_mask,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const ElasticityLoadPatch2D &load_patch,
    const DomainGeometry2D &domain);
  // Full-material, plane-stress reanalysis of a thresholded half-MBB cell mask.
  // MBB solid-only reanalysis can use either the half-domain corner load with
  // left-edge horizontal support, or the full-domain center load and corner
  // supports used by the internal full-MBB adaptation.
  ElasticitySolidReanalysisResult solve_elasticity_mbb_solid_mask(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    const std::vector<unsigned char> &cell_mask,
    double young_modulus,
    double poisson_ratio,
    double point_force = -1.0,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    unsigned int polynomial_degree = 1,
    unsigned int refinement_level = 0,
    bool full_domain = false,
    bool q2_memory_probe = false,
    const DomainGeometry2D &domain = canonical_mbb);
  ElasticityAnalysisResult solve_elasticity_cantilever_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    LinearOperatorRepresentation operator_representation =
      LinearOperatorRepresentation::assembled,
    const ElasticityLoadPatch3D &load_patch = {});
  ElasticitySolidReanalysis3DResult solve_elasticity_solid_mask_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    const std::vector<unsigned char> &cell_mask_zyx,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    const ElasticityLoadPatch3D &load_patch = {},
    const DomainGeometry3D &domain = {});
  ElasticityMBBResult solve_elasticity_mbb_half_beam(unsigned int subdivisions_x,
                                                     unsigned int subdivisions_y,
                                                     double young_modulus,
                                                     double poisson_ratio,
                                                     double point_force = -1.0,
                                                     LinearSolverType solver = LinearSolverType::sparse_direct,
                                                     const LinearSolverOptions &solver_options = {});
  // Full 3 by 1 plane-stress rectangle, with a downward point force at the
  // top-center node, a pin at the bottom-left corner, and a vertical roller
  // at the bottom-right corner. This is an internal full-domain MBB-style
  // adaptation until its literature conventions are independently matched.
  ElasticityMBBResult solve_elasticity_mbb_full_beam(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double young_modulus,
    double poisson_ratio,
    double point_force = -1.0,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {});
  ElasticityOptimizationResult optimize_elasticity_mbb_half_beam(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double young_modulus,
    double poisson_ratio,
    double volume_fraction,
    unsigned int iterations,
    double filter_radius,
    double move_limit,
    bool use_cuda = false,
    double point_force = -1.0,
    double penalty = 3.0,
    double minimum_stiffness_ratio = 1e-3,
    double change_tolerance = 0.0,
    double minimum_density = 1e-3,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    OptimizerType optimizer = OptimizerType::optimality_criteria,
    bool sensitivity_filter = false,
    double penalty_final = 3.0,
    unsigned int penalty_continuation_iterations = 0,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double ramp_parameter = 3.0,
    double ramp_parameter_final = -1.0,
    unsigned int ramp_parameter_continuation_iterations = 0,
    const SmoothProjectionOptions &projection = {},
    const DensityRegularizationOptions &regularization = {},
    unsigned int polynomial_degree = 1, bool on_the_fly_filter = false,
    const DomainGeometry2D &domain = canonical_mbb);
  ElasticityOptimizationResult optimize_elasticity_mbb_full_beam(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double young_modulus,
    double poisson_ratio,
    double volume_fraction,
    unsigned int iterations,
    double filter_radius,
    double move_limit,
    bool use_cuda = false,
    double point_force = -1.0,
    double penalty = 3.0,
    double minimum_stiffness_ratio = 1e-3,
    double change_tolerance = 0.0,
    double minimum_density = 1e-3,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    OptimizerType optimizer = OptimizerType::optimality_criteria,
    bool sensitivity_filter = false,
    double penalty_final = 3.0,
    unsigned int penalty_continuation_iterations = 0,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double ramp_parameter = 3.0,
    double ramp_parameter_final = -1.0,
    unsigned int ramp_parameter_continuation_iterations = 0,
    const SmoothProjectionOptions &projection = {},
    const DensityRegularizationOptions &regularization = {},
    unsigned int polynomial_degree = 1,
    bool on_the_fly_filter = false);
  ElasticityOptimizationResult
  optimize_elasticity_cantilever(unsigned int subdivisions_x,
                                 unsigned int subdivisions_y,
                                 double young_modulus,
                                 double poisson_ratio,
                                 double vertical_traction,
                                 double volume_fraction,
                                 unsigned int iterations,
                                 double filter_radius,
                                 double move_limit,
                                 bool use_cuda = false,
                                 LinearSolverType solver = LinearSolverType::sparse_direct,
                                 const LinearSolverOptions &solver_options = {},
                                 LinearOperatorRepresentation operator_representation =
                                   LinearOperatorRepresentation::assembled,
                                 OptimizerType optimizer = OptimizerType::optimality_criteria,
                                 bool sensitivity_filter = false,
                                 double penalty = 3.0,
                                 double penalty_final = 3.0,
                                 unsigned int penalty_continuation_iterations = 0,
                                 MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
                                 double ramp_parameter = 3.0,
                                 double ramp_parameter_final = -1.0,
                                 unsigned int ramp_parameter_continuation_iterations = 0,
                                 const SmoothProjectionOptions &projection = {},
                                 const DensityRegularizationOptions &regularization = {},
                                 double change_tolerance = 0.0,
                                 const ElasticityLoadPatch2D &load_patch = {},
                                 double minimum_stiffness_ratio = 1e-3,
                                 double minimum_density = 1e-3,
                                 const std::vector<ElasticityLoadCase2D> &load_cases = {},
                                 unsigned int polynomial_degree = 1,
                                 DomainGeometry2D domain = {0.0, 0.0, 2.0, 1.0}, bool on_the_fly_filter = false,
                                 const OptimizationCheckpointOptions &checkpoint = {},
                                 const BesoEvolutionOptions &beso_options = {},
                                 const DomainRegions2D &domain_regions = {},
                                 const std::optional<ElasticityDisplacementProjectionConstraint2D> &displacement_constraint = {},
                                 bool report_maximum_von_mises_stress = false,
                                 const std::optional<ElasticityKsMaximumStressConstraint2D> &
                                   ks_stress_constraint = {},
                                 bool worst_case_loads = false,
                                 const std::string &objective_case = {},
                                 const std::optional<ElasticityKsMaximumStressConstraint2D> &
                                   second_ks_stress_constraint = {},
                                 bool oc_line_search = false,
                                 bool spectral_gradient = false,
                                 bool spectral_density_metric = false,
                                 bool spectral_quasi_newton = false);
  ElasticityOptimizationResult optimize_elasticity_cantilever_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    double volume_fraction,
    unsigned int iterations,
    double filter_radius,
    double move_limit,
    bool use_cuda = false,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    LinearOperatorRepresentation operator_representation =
      LinearOperatorRepresentation::assembled,
    OptimizerType optimizer = OptimizerType::optimality_criteria,
    bool sensitivity_filter = false,
    double penalty = 3.0,
    double penalty_final = 3.0,
    unsigned int penalty_continuation_iterations = 0,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double ramp_parameter = 3.0,
    double ramp_parameter_final = -1.0,
    unsigned int ramp_parameter_continuation_iterations = 0,
    const SmoothProjectionOptions &projection = {},
    const DensityRegularizationOptions &regularization = {},
    const ElasticityLoadPatch3D &load_patch = {},
    double change_tolerance = 0.0,
    double minimum_stiffness_ratio = 1e-3,
    double minimum_density = 1e-3,
    const std::vector<ElasticityLoadCase3D> &load_cases = {},
    unsigned int polynomial_degree = 1, bool on_the_fly_filter = false,
    const DomainRegions3D &domain_regions = {},
    const std::vector<double> &initial_design = {},
    const DomainGeometry3D &domain = {},
    bool spectral_gradient = false, bool spectral_quasi_newton = false,
    bool mma_line_search = false, bool mma_scaled_regularization = false);
  void write_elasticity_density_vtu_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    const std::vector<double> &physical_density,
    const std::string &file_path,
    const DomainGeometry3D &domain = {});
  void write_elasticity_optimization_history_csv(
    const ElasticityOptimizationResult &result,
    const std::string &file_path);
  void write_elasticity_linear_solve_history_csv(
    const ElasticityOptimizationResult &result,
    const std::string &file_path);
  void write_elasticity_density_vtu(unsigned int subdivisions_x,
                                    unsigned int subdivisions_y,
                                    const std::vector<double> &physical_density,
                                    const std::string &file_path,
                                    double domain_width = 2.0);
  void write_elasticity_density_vtu(unsigned int subdivisions_x,
                                    unsigned int subdivisions_y,
                                    const std::vector<double> &physical_density,
                                    const std::string &file_path,
                                    const DomainGeometry2D &domain);
  ElasticityComplianceResult
  evaluate_elasticity_cantilever_compliance(unsigned int subdivisions_x,
                                             unsigned int subdivisions_y,
                                             double young_modulus,
                                             double poisson_ratio,
                                             double vertical_traction,
                                             const std::vector<double> &design_density,
                                             double filter_radius,
                                             bool use_cuda = false,
                                             const ElasticityLoadPatch2D &load_patch = {},
                                             const DomainGeometry2D &domain =
                                               DomainGeometry2D{0.0, 0.0, 2.0, 1.0},
                                             const std::optional<ElasticityDisplacementProjectionConstraint2D> &
                                               displacement_constraint = {});
  // Solve the fixed-density Q1 cantilever state with the deal.II NAND path.
  // This is suitable for cross-checking full-space SAND designs, whose state
  // and residual are evaluated by the separate structured SAND operator.
  ElasticityFixedDensityAnalysisResult
  analyze_elasticity_cantilever_fixed_density(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    const std::vector<double> &physical_density,
    double simp_penalty = 3.0,
    double minimum_stiffness_ratio = 1e-6,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    const ElasticityLoadPatch2D &load_patch = {},
    const DomainGeometry2D &domain = DomainGeometry2D{0.0, 0.0, 2.0, 1.0});
  // Conservative KS maximum plane-strain von Mises response and its total
  // derivative with respect to cellwise physical density. It samples every
  // QGauss(polynomial_degree + 1) point without quadrature weights; equal-stress
  // ties receive equal KS partials. The state matrix is reused, so this API is
  // restricted to assembled operators until matrix-free adjoint operators can
  // be retained through the state solve.
  ElasticityKsStressResult evaluate_elasticity_cantilever_ks_maximum_von_mises(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double young_modulus,
    double poisson_ratio,
    double vertical_traction,
    const std::vector<double> &physical_density,
    double ks_parameter,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    LinearOperatorRepresentation operator_representation =
      LinearOperatorRepresentation::assembled,
    double penalty = 3.0,
    double minimum_stiffness_ratio = 1e-3,
    MaterialInterpolation material_interpolation =
      MaterialInterpolation::simp,
    double ramp_parameter = 3.0,
    const ElasticityLoadPatch2D &load_patch = {},
    unsigned int polynomial_degree = 1,
    const DomainGeometry2D &domain =
      DomainGeometry2D{0.0, 0.0, 2.0, 1.0});
  ElasticityComplianceResult evaluate_elasticity_cantilever_compliance_multi(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double young_modulus,
    double poisson_ratio,
    const std::vector<ElasticityLoadCase2D> &load_cases,
    const std::vector<double> &design_density,
    double filter_radius,
    bool use_cuda = false,
    const DomainGeometry2D &domain =
      DomainGeometry2D{0.0, 0.0, 2.0, 1.0});
  ElasticityComplianceResult evaluate_elasticity_cantilever_compliance_multi_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    double young_modulus,
    double poisson_ratio,
    const std::vector<ElasticityLoadCase3D> &load_cases,
    const std::vector<double> &design_density,
    double filter_radius,
    bool use_cuda = false,
    unsigned int polynomial_degree = 1);
  ElasticityComplianceResult evaluate_elasticity_mbb_compliance(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double young_modulus,
    double poisson_ratio,
    const std::vector<double> &design_density,
    double filter_radius,
    bool use_cuda = false,
    double point_force = -1.0);
}
