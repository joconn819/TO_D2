#pragma once

#include "LBracketStress3D.hpp"
#include "../Optimizers/OriginalInequalityKKT.hpp"
#include "../Optimizers/ProjectedKKT.hpp"

#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace topd2
{
  struct LBracketStress3DIteration;

  struct LBracketStress3DOptions
  {
    unsigned int subdivisions = 20;
    unsigned int depth_subdivisions = 2;
    unsigned int maximum_iterations = 20;
    double volume_fraction = .4;
    double filter_radius = .075;
    double move_limit = .05;
    // Lower bound for minimum_principal, upper bound for the other measures.
    double stress_bound = 0;
    double stress_scale = 1;
    double ks_parameter = 2;
    bool volume_normalized_log_mean_exp = false;
    bool portable_matrix_free = false;
    double solver_tolerance = 1e-10;
    unsigned int solver_max_iterations = 10000;
    // Zero disables KKT stopping and diagnostics.
    double stationarity_tolerance = 0.;
    bool projected_stationarity_stop = false;
    // Optional design variables in active-cell x-fastest order.
    std::vector<double> initial_design;
    LBracketStressMeasure stress_measure = LBracketStressMeasure::von_mises;
    // Minimize maximum stress, or maximize minimum principal stress.
    bool stress_objective = false;
    std::array<double, 3> primary_resultant{{0., -1., 0.}};
    std::optional<LBracketDisplacement3D> secondary_displacement;
    std::function<void(const LBracketStress3DIteration &)> progress;
  };

  struct LBracketStress3DIteration
  {
    unsigned int iteration = 0;
    double compliance = 0;
    double volume = 0;
    double ks_stress = 0;
    double residual = 0;
    double maximum_change = 0;
    double displacement = 0;
  };

  struct LBracketStress3DOptimizationResult
  {
    LBracketStress3DResult final;
    std::vector<double> design;
    std::vector<double> density;
    std::vector<LBracketStress3DIteration> history;
    std::string stop_reason = "iteration_limit";
    std::optional<OriginalInequalityKKTDiagnostics> kkt;
    // Independent diagnostic using the unit-step projected gradient.
    std::optional<ProjectedKKTDiagnostics> projected_kkt;
  };

  // Bounded MMA pilot on the true-notch 3D bracket.
  LBracketStress3DOptimizationResult optimize_l_bracket_stress_3d(
    const LBracketStress3DOptions &options);
}
