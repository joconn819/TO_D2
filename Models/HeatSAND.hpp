#pragma once

#include "Heat.hpp"

#include <memory>
#include <vector>

namespace topd2
{
  struct HeatSANDResponseEvaluation2D
  {
    double thermal_compliance = 0.0;
    double volume_constraint_residual = 0.0;
    double mean_temperature_constraint_residual = 0.0;
    std::vector<double> thermal_compliance_temperature_gradient;
    std::vector<double> thermal_compliance_density_gradient;
    std::vector<double> volume_temperature_gradient;
    std::vector<double> volume_density_gradient;
    std::vector<double> mean_temperature_temperature_gradient;
    std::vector<double> mean_temperature_density_gradient;
    double mean_temperature = 0.0;
  };

  // Matrix-free-in-variables full-space residual actions for a structured 2D
  // heat problem. The density argument is physical cell density (any filter
  // or projection map is outside this operator). Cells are ordered [y][x],
  // with x varying fastest.
  // Dirichlet residual rows are T_i-g_i; all other rows are K(rho)T-f.
  // Density interpolation is applied to each cell's solid conductivity, with
  // its void conductivity given by minimum_conductivity_ratio times that value.
  // Source, flux signs, degree 1/2, and rectangular domain follow HeatProblem.
  class HeatSANDOperator2D
  {
  public:
    HeatSANDOperator2D(const HeatProblem &problem,
                       MaterialInterpolation interpolation,
                       double penalty,
                       double ramp_parameter,
                       double minimum_conductivity_ratio);
    ~HeatSANDOperator2D();

    HeatSANDOperator2D(HeatSANDOperator2D &&) noexcept;
    HeatSANDOperator2D &operator=(HeatSANDOperator2D &&) noexcept;
    HeatSANDOperator2D(const HeatSANDOperator2D &) = delete;
    HeatSANDOperator2D &operator=(const HeatSANDOperator2D &) = delete;

    unsigned int n_dofs() const;
    unsigned int n_cells() const;

    // Evaluate R(T,rho) with the source and flux terms from HeatProblem.
    std::vector<double> residual(const std::vector<double> &temperature,
                                 const std::vector<double> &density) const;

    // Apply R_T v and R_T^T w, respectively.
    std::vector<double> apply_state_jacobian(
      const std::vector<double> &direction,
      const std::vector<double> &density) const;
    std::vector<double> apply_state_jacobian_transpose(
      const std::vector<double> &direction,
      const std::vector<double> &density) const;

    // Apply R_rho d-rho and R_rho^T w, respectively.
    std::vector<double> apply_design_jacobian(
      const std::vector<double> &temperature,
      const std::vector<double> &density,
      const std::vector<double> &direction) const;
    std::vector<double> apply_design_jacobian_transpose(
      const std::vector<double> &temperature,
      const std::vector<double> &density,
      const std::vector<double> &direction) const;

    // Evaluate the fixed source/flux work objective and normalized volume
    // inequality. The compliance partials match solve_heat() when prescribed
    // Dirichlet temperatures are homogeneous. Nonzero prescribed temperatures
    // need a separate response convention and are rejected here.
    HeatSANDResponseEvaluation2D evaluate_compliance_and_volume(
      const std::vector<double> &temperature,
      const std::vector<double> &density,
      double maximum_volume_fraction,
      const HeatResponseConstraint *mean_temperature_constraint = nullptr) const;

  private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
  };
}
