#pragma once

#include "DomainGeometry.hpp"

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace topd2
{
  struct ElasticitySANDLoadCase2D
  {
    std::string name;
    double weight = 1.0;
    double vertical_resultant = -1.0;
    double patch_center_y = 0.5;
    double patch_width_y = 0.2;
  };

  struct ElasticitySANDResponseEvaluation2D
  {
    double compliance = 0.0;
    double volume_fraction = 0.0;
    double volume_constraint_residual = 0.0;
    std::vector<double> compliance_displacement_gradient;
    std::vector<double> compliance_density_gradient;
    std::vector<double> volume_displacement_gradient;
    std::vector<double> volume_density_gradient;
  };

  struct ElasticitySANDStressEvaluation2D
  {
    double value = 0.0;
    unsigned int quadrature_sample_count = 0;
    // Full-space partials at fixed density and fixed displacement,
    // respectively. The density derivative is explicit; it does not include
    // a state adjoint.
    std::vector<double> displacement_gradient;
    std::vector<double> density_gradient;
  };

  using ElasticitySANDJacobianEntry2D = std::pair<unsigned int, double>;
  using ElasticitySANDJacobianRows2D =
    std::vector<std::vector<ElasticitySANDJacobianEntry2D>>;

  struct ElasticitySANDOptions2D
  {
    unsigned int subdivisions_x = 8;
    unsigned int subdivisions_y = 4;
    DomainGeometry2D domain{0.0, 0.0, 2.0, 1.0};
    double young_modulus = 1.0;
    double poisson_ratio = 0.3;
    double simp_penalty = 3.0;
    double minimum_density = 1e-3;
    double minimum_stiffness_ratio = 1e-6;
    double vertical_resultant = -1.0;
    double load_patch_center_y = 0.5;
    double load_patch_width_y = 0.2;
    // When nonempty, these cases replace the legacy single-load fields.
    // Weights must sum to one. Empty preserves the original single-load API.
    std::vector<ElasticitySANDLoadCase2D> load_cases;
  };

  // Full-space residual actions for structured, generated 2D Q1 plane-strain
  // cantilever elasticity. Cell densities are ordered [y][x], with x varying
  // fastest. The left edge is fixed and the right edge receives a uniform
  // vertical resultant over the configured normalized interval.
  class ElasticitySANDOperator2D
  {
  public:
    explicit ElasticitySANDOperator2D(
      const ElasticitySANDOptions2D &options);
    ~ElasticitySANDOperator2D();

    ElasticitySANDOperator2D(ElasticitySANDOperator2D &&) noexcept;
    ElasticitySANDOperator2D &operator=(ElasticitySANDOperator2D &&) noexcept;
    ElasticitySANDOperator2D(const ElasticitySANDOperator2D &) = delete;
    ElasticitySANDOperator2D &operator=(const ElasticitySANDOperator2D &) = delete;

    unsigned int n_dofs() const;
    unsigned int n_cells() const;
    unsigned int n_load_cases() const;

    // R(u,rho) = K(rho)u - f on free rows and u on homogeneous fixed rows.
    std::vector<double> residual(const std::vector<double> &displacement,
                                 const std::vector<double> &density,
                                 unsigned int load_case = 0) const;

    // Assemble the full residual Jacobian by rows. Each row contains sorted,
    // unique (column,value) pairs, with columns ordered [cell densities,
    // displacement DoFs]. The residual itself is load independent in its
    // Jacobian, so no load case is required.
    ElasticitySANDJacobianRows2D assemble_residual_jacobian_rows(
      const std::vector<double> &displacement,
      const std::vector<double> &density) const;

    // Apply R_u v and R_u^T w. The constrained system is symmetric.
    std::vector<double> apply_state_jacobian(
      const std::vector<double> &direction,
      const std::vector<double> &density) const;
    std::vector<double> apply_state_jacobian_transpose(
      const std::vector<double> &direction,
      const std::vector<double> &density) const;

    // Apply R_rho d-rho and R_rho^T w for the cellwise SIMP mapping.
    std::vector<double> apply_design_jacobian(
      const std::vector<double> &displacement,
      const std::vector<double> &density,
      const std::vector<double> &direction) const;
    std::vector<double> apply_design_jacobian_transpose(
      const std::vector<double> &displacement,
      const std::vector<double> &density,
      const std::vector<double> &direction) const;

    // Fixed-load compliance is f^T u. Its full-space state partial is f and
    // its explicit density partial is zero. Volume is the mean cell density.
    ElasticitySANDResponseEvaluation2D evaluate_compliance_and_volume(
      const std::vector<double> &displacement,
      const std::vector<double> &density,
      double maximum_volume_fraction,
      unsigned int load_case = 0) const;

    // KS aggregate of quadrature-sampled plane-strain von Mises stress and
    // its full-space state/design partial derivatives.
    ElasticitySANDStressEvaluation2D evaluate_ks_maximum_von_mises(
      const std::vector<double> &displacement,
      const std::vector<double> &density,
      double ks_parameter) const;

  private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
  };
}
