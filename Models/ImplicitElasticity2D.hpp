#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"

#include <array>
#include <string>
#include <vector>

namespace topd2::models
{
  struct ImplicitElasticityPatchResult2D
  {
    unsigned int background_cells = 0;
    unsigned int active_cells = 0;
    unsigned int intersected_cells = 0;
    unsigned int empty_intersected_cells = 0;
    double selected_box_boundary_measure = 0.0;
    bool manufactured_boundary_complete = true;
    unsigned int degrees_of_freedom = 0;
    double minimum_estimated_intersected_volume_fraction = 0.0;
    std::string linear_solver = "SparseDirectUMFPACK";
    std::string preconditioner = "none";
    unsigned int linear_iterations = 0;
    double preconditioner_setup_seconds = 0.0;
    double linear_solve_seconds = 0.0;
    double minimum_intersected_quadrature_fraction = 0.0;
    double l2_displacement_error = 0.0;
    double relative_algebraic_residual = 0.0;
    double relative_traction_error = 0.0;
    double relative_force_imbalance = 0.0;
    double compliance = 0.0;
    std::vector<double> compliance_shape_nodal_weights;
    std::vector<double> cell_inside_areas;
    std::vector<double> cell_volume_gradient;
    std::vector<double> compliance_density_gradient;
    double design_volume_fraction = 0.0;
  };

  struct ImplicitElasticityReferenceOptions2D
  {
    double young_modulus = 1.0;
    double poisson_ratio = 0.3;
    double nitsche_penalty = 40.0;
    double ghost_penalty = 0.0;
    // One-dimensional quadrature order for cut volume and surface rules.
    unsigned int cut_quadrature_order = 2;
    std::string linear_solver = "SparseDirectUMFPACK";
    double ssor_omega = 1.2;
    unsigned int chebyshev_degree = 4;
    unsigned int maximum_iterations = 1000;
    double relative_tolerance = 1e-10;
    std::array<double, 2> reference_point{{0.08, -0.06}};
    std::array<double, 2> displacement_offset{{0.04, -0.02}};
    // Row-major displacement gradient: [du_x/dx, du_x/dy, du_y/dx, du_y/dy].
    std::array<double, 4> displacement_gradient{{0.03, 0.02, -0.01, -0.025}};
    // Selected background-box sides receive affine displacement data using
    // the same manufactured field. Tags are x_min=10, x_max=11, y_min=12,
    // y_max=13. Unselected clipped portions carry natural zero traction.
    std::vector<unsigned int> dirichlet_box_boundary_tags;
    // Fixed x-min clamp, downward unit traction on x-max, free embedded
    // interface and other box faces. Enables the compliance shape pilot.
    bool free_interface_compliance = false;
    // Optional SIMP densities in retained row-major cell order. Supported
    // with the fixed clamp and traction compliance mode above.
    std::vector<double> active_density;
    double minimum_stiffness_ratio = 0.02;
    double simp_exponent = 3.0;
  };

  ImplicitElasticityPatchResult2D solve_implicit_elasticity_sampled_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticityReferenceOptions2D &options = {});

  // Retained manufactured ellipse wrapper for the fixed-domain patch check.
  ImplicitElasticityPatchResult2D solve_implicit_elasticity_patch_2d();
}
