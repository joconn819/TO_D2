#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"

#include <deal.II/base/point.h>

#include <cstddef>
#include <utility>
#include <vector>

namespace topd2::models
{
  enum class ImplicitHeatPreconditioner2D
  {
    ssor,
    jacobi,
    chebyshev
  };

  inline constexpr unsigned int implicit_heat_box_x_min_tag_2d = 10;
  inline constexpr unsigned int implicit_heat_box_x_max_tag_2d = 11;
  inline constexpr unsigned int implicit_heat_box_y_min_tag_2d = 12;
  inline constexpr unsigned int implicit_heat_box_y_max_tag_2d = 13;

  struct ImplicitHeatCircleOptions2D
  {
    unsigned int subdivisions = 24;
    double background_half_width = 1.2;
    geometry::Point2D center{0.03, -0.02};
    double radius = 0.71;
    double nitsche_penalty = 10.0;
    double ghost_penalty = 0.5;
  };

  struct ImplicitHeatCircleResult2D
  {
    struct CellStiffnessDerivative
    {
      std::vector<std::size_t> dof_indices;
      // Row-major local derivative matrix dK_cell/d(rho_cell).
      std::vector<double> entries;
    };
    unsigned int background_cells = 0;
    unsigned int active_cells = 0;
    unsigned int intersected_cells = 0;
    unsigned int degrees_of_freedom = 0;
    unsigned int cg_iterations = 0;
    double preconditioner_setup_seconds = 0.0;
    double linear_solve_seconds = 0.0;
    unsigned int empty_intersected_cell_count = 0;
    unsigned int implicit_boundary_tag = 0;
    std::size_t interface_components = 0;
    std::size_t closed_interface_components = 0;
    std::size_t nonmanifold_interface_vertices = 0;
    double inside_area = 0.0;
    double minimum_intersected_volume_fraction = 1.0;
    double generated_heat = 0.0;
    double nitsche_boundary_heat_rate = 0.0;
    double relative_heat_balance = 0.0;
    double relative_algebraic_residual = 0.0;
    double l2_error = 0.0;
    double exterior_dirichlet_measure = 0.0;
    double thermal_compliance = 0.0;
    // Continuum Hadamard flux estimate for homogeneous embedded Dirichlet
    // compliance, using the raw finite-element normal gradient.
    double compliance_raw_flux_hadamard_estimate = 0.0;
    // Row-major level-set-node weights for the raw normal-gradient estimate.
    std::vector<double> compliance_raw_flux_hadamard_nodal_weights;
    // Hadamard estimate formed from the symmetric-Nitsche numerical flux
    // grad_n(u)-gamma/h*(u-g), which is the preferred flux recovery here.
    double compliance_nitsche_flux_hadamard_estimate = 0.0;
    // Row-major level-set-node weights whose dot product with nodal outward
    // speed approximates the Nitsche-flux Hadamard estimate.
    std::vector<double> compliance_nitsche_flux_hadamard_nodal_weights;
    double design_volume_fraction = 0.0;
    std::vector<std::size_t> active_background_cell_indices;
    std::vector<double> cell_inside_areas;
    std::vector<double> cell_volume_gradient;
    std::vector<double> compliance_density_gradient;
    // Optional operator data retained for full-space cut-domain optimization.
    // Sparse global rows contain the assembled state Jacobian including the
    // density-independent ghost penalty; the cell blocks contain its local
    // density derivatives.
    std::vector<std::vector<std::pair<std::size_t, double>>>
      state_jacobian_rows;
    std::vector<double> load_vector;
    std::vector<double> state_solution;
    std::vector<CellStiffnessDerivative> cell_stiffness_derivatives;
  };

  struct ImplicitHeatSampledOptions2D
  {
    double nitsche_penalty = 10.0;
    double ghost_penalty = 0.5;
    // Embedded interface metadata tag selecting the manufactured Dirichlet
    // condition. This is not a deal.II exterior-face boundary id.
    unsigned int dirichlet_boundary_tag = 1;
    double solution_offset = 0.0;
    // Selected exterior box-face tags receive Dirichlet Nitsche treatment.
    // Other clipped exterior portions carry the natural zero-flux condition.
    std::vector<unsigned int> dirichlet_box_boundary_tags;
  };

  struct ImplicitHeatDensityOptions2D
  {
    double nitsche_penalty = 10.0;
    double ghost_penalty = 0.5;
    unsigned int cut_quadrature_order = 2;
    unsigned int dirichlet_boundary_tag = 1;
    std::vector<unsigned int> dirichlet_box_boundary_tags;
    // Optional inhomogeneous values keyed by selected exterior box tag.
    // Unspecified selected tags retain homogeneous zero data.
    std::vector<std::pair<unsigned int, double>> dirichlet_box_boundary_values;
    // Optional nodal temperature maps keyed by selected exterior box tag.
    std::vector<std::pair<unsigned int, std::vector<double>>>
      dirichlet_box_boundary_nodal_values;
    double source = 4.0;
    // Optional nonnegative nodal source map on the sampled level-set grid.
    // When provided, bilinear interpolation replaces the constant source.
    std::vector<double> source_nodal_values;
    double minimum_density = 1e-3;
    double minimum_conductivity_ratio = 1e-3;
    double simp_exponent = 3.0;
    ImplicitHeatPreconditioner2D preconditioner =
      ImplicitHeatPreconditioner2D::ssor;
    double ssor_omega = 1.4;
    unsigned int chebyshev_degree = 3;
  };

  /** Solve a manufactured Poisson/heat problem on a sampled implicit disk.
   *
   * This validation fixture uses Q1 background elements, immersed Nitsche
   * enforcement, and ghost-penalty stabilization. It is not case-file or
   * density-optimization support.
   */
  ImplicitHeatCircleResult2D solve_implicit_heat_circle_2d(
    const ImplicitHeatCircleOptions2D &options = {});

  /** Solve a manufactured Poisson problem on a caller-supplied sampled domain.
   *
   * The exact field is `1 + solution_offset - x^2 - y^2`, with source 4 and
   * matching inhomogeneous Nitsche data on the selected embedded-interface
   * tag and selected exterior box-face tags. Unselected clipped box portions
   * use natural zero-flux conditions.
   */
  ImplicitHeatCircleResult2D solve_implicit_heat_sampled_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatSampledOptions2D &options = {});

  /** Fixed-domain density analysis on retained background cells.
   *
   * `active_density` is ordered by the solver's retained row-major cells.
   * It uses SIMP conductivity, homogeneous embedded-interface data, optional
   * prescribed values on selected exterior box tags, and a positive constant
   * volumetric heat source. The reported compliance and its density derivative
   * include cut-volume integration and density-scaled Nitsche terms. A
   * compliance adjoint is solved when any exterior value is nonzero. Ghost
   * stabilization is density-independent in this validation slice.
   */
  ImplicitHeatCircleResult2D solve_implicit_heat_density_2d(
    const geometry::SampledLevelSet2D &level_set,
    const std::vector<double> &active_density,
    const ImplicitHeatDensityOptions2D &options = {});

  /** Evaluate a retained cut-domain state at caller supplied points. */
  std::vector<double> sample_implicit_heat_density_state_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatCircleResult2D &state,
    const std::vector<dealii::Point<2>> &points);

  /** Assemble the cut-domain SAND state operator without solving its state. */
  ImplicitHeatCircleResult2D assemble_implicit_heat_density_system_2d(
    const geometry::SampledLevelSet2D &level_set,
    const std::vector<double> &active_density,
    const ImplicitHeatDensityOptions2D &options = {});
}
