#pragma once

#include "Elasticity.hpp"

namespace topd2
{
  struct DisplacementObjective3D
  {
    std::array<double, 3> point{{1.0, 0.5, 0.5}};
    std::array<double, 3> direction{{0.0, -1.0, 0.0}};
    double scale = 1.0;
    bool magnitude = false;
    bool constraint = false;
    double upper_bound = 0.0;
    std::string load_case;
  };

  struct DisplacementEvaluation3D
  {
    double value = 0.0;
    std::vector<double> physical_density_gradient;
  };

  DisplacementEvaluation3D evaluate_elasticity_displacement_3d(
    unsigned int nx, unsigned int ny, unsigned int nz,
    const std::vector<double> &density, const DisplacementObjective3D &objective,
    LinearOperatorRepresentation representation);

  ElasticityOptimizationResult optimize_elasticity_displacement_3d(
    unsigned int nx, unsigned int ny, unsigned int nz,
    double young_modulus, double poisson_ratio, double vertical_traction,
    double volume_fraction, unsigned int iterations, double filter_radius,
    double move_limit, bool use_cuda, LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    LinearOperatorRepresentation representation, double penalty,
    const ElasticityLoadPatch3D &patch, double change_tolerance,
    double minimum_stiffness_ratio, double minimum_density,
    unsigned int polynomial_degree, bool on_the_fly_filter,
    const DisplacementObjective3D &objective, const DomainGeometry3D &domain = {},
    const std::vector<ElasticityLoadCase3D> &load_cases = {},
    const std::string &objective_case = {});
}
