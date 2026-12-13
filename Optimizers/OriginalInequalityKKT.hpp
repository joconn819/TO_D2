#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace topd2
{
  inline double normalized_active_volume_constraint_scale(
    const std::size_t active_cells,
    const double cell_volume,
    const double target_volume_fraction)
  {
    if (active_cells == 0 || !std::isfinite(cell_volume) || cell_volume <= 0.0 ||
        !std::isfinite(target_volume_fraction) ||
        target_volume_fraction <= 0.0)
      throw std::invalid_argument("invalid active-volume constraint scale");
    return static_cast<double>(active_cells) * cell_volume *
      target_volume_fraction;
  }

  struct OriginalInequalityKKTConstraint
  {
    // The convention is g(x) <= 0.
    double residual = 0.0;
    std::vector<double> gradient;
  };

  struct OriginalInequalityKKTDiagnostics
  {
    bool estimated = false;
    bool converged = false;
    std::string method = "projected_nonnegative_least_squares";
    std::vector<double> inequality_multipliers;
    double primal_infeasibility = std::numeric_limits<double>::infinity();
    double dual_infeasibility = std::numeric_limits<double>::infinity();
    double complementarity = std::numeric_limits<double>::infinity();
    double normalized_complementarity = std::numeric_limits<double>::infinity();
    double projected_stationarity = std::numeric_limits<double>::infinity();
    double normalized_projected_stationarity =
      std::numeric_limits<double>::infinity();
    double bound_infeasibility = std::numeric_limits<double>::infinity();
    std::size_t free_variables = 0;
    std::size_t active_lower_bounds = 0;
    std::size_t active_upper_bounds = 0;
    double multiplier_fit_residual = std::numeric_limits<double>::infinity();
  };

  inline OriginalInequalityKKTDiagnostics
  estimate_original_inequality_kkt(
    const std::vector<double> &objective_gradient,
    const std::vector<OriginalInequalityKKTConstraint> &constraints,
    const std::vector<double> &design,
    const double lower_bound,
    const double upper_bound,
    const double bound_tolerance = 1e-8,
    const double convergence_tolerance = 1e-4)
  {
    const std::size_t n = design.size();
    const std::size_t m = constraints.size();
    if (n == 0 || objective_gradient.size() != n ||
        m == 0 || m > 4 || !(std::isfinite(lower_bound) &&
        std::isfinite(upper_bound) && lower_bound < upper_bound &&
        std::isfinite(bound_tolerance) && bound_tolerance >= 0.0 &&
        std::isfinite(convergence_tolerance) &&
        convergence_tolerance > 0.0))
      throw std::invalid_argument("invalid original inequality KKT inputs");

    OriginalInequalityKKTDiagnostics result;
    result.estimated = true;
    result.inequality_multipliers.assign(m, 0.0);
    std::vector<unsigned char> at_lower(n, 0), at_upper(n, 0);
    double objective_scale = 0.0;
    double bound_violation = 0.0;
    for (std::size_t i = 0; i < n; ++i)
      {
        if (!std::isfinite(design[i]) ||
            !std::isfinite(objective_gradient[i]))
          throw std::invalid_argument("non-finite original KKT vector value");
        objective_scale = std::max(objective_scale,
                                   std::abs(objective_gradient[i]));
        bound_violation = std::max(
          bound_violation,
          std::max({0.0, lower_bound - design[i], design[i] - upper_bound}));
        at_lower[i] = design[i] <= lower_bound + bound_tolerance;
        at_upper[i] = design[i] >= upper_bound - bound_tolerance;
        if (at_lower[i]) ++result.active_lower_bounds;
        if (at_upper[i]) ++result.active_upper_bounds;
        if (!at_lower[i] && !at_upper[i]) ++result.free_variables;
      }
    // Normalize stationarity and complementarity by the actual objective
    // gradient scale, so multiplying the objective by a positive constant
    // does not change the reported convergence decision. The all-zero case
    // uses one to avoid a zero denominator.
    if (objective_scale == 0.0)
      objective_scale = 1.0;
    result.bound_infeasibility = bound_violation;

    std::vector<std::vector<double>> scaled_gradients(
      m, std::vector<double>(n, 0.0));
    std::vector<double> gradient_scales(m, 1.0);
    double primal_violation = 0.0;
    for (std::size_t r = 0; r < m; ++r)
      {
        if (constraints[r].gradient.size() != n ||
            !std::isfinite(constraints[r].residual))
          throw std::invalid_argument("invalid original KKT constraint");
        primal_violation = std::max(primal_violation,
                                    std::max(0.0, constraints[r].residual));
        double scale = 0.0;
        for (const double value : constraints[r].gradient)
          {
            if (!std::isfinite(value))
              throw std::invalid_argument("non-finite original KKT gradient");
            scale = std::max(scale, std::abs(value));
          }
        gradient_scales[r] = std::max(scale, 1e-30);
        for (std::size_t i = 0; i < n; ++i)
          scaled_gradients[r][i] = constraints[r].gradient[i] /
            (objective_scale * gradient_scales[r]);
      }
    result.primal_infeasibility = primal_violation;

    // Fit nonnegative multipliers against free variables by enumerating the
    // active sets of this small inequality system. Active box-bound normals
    // are eliminated later by projecting onto the box's feasible tangent.
    std::vector<double> scaled_multipliers(m, 0.0);
    if (result.free_variables > 0)
      {
        std::vector<std::vector<double>> gram(
          m, std::vector<double>(m, 0.0));
        std::vector<double> rhs(m, 0.0);
        double objective_norm_squared = 0.0;
        for (std::size_t r = 0; r < m; ++r)
          for (std::size_t i = 0; i < n; ++i)
            if (!at_lower[i] && !at_upper[i])
              {
                const double scaled_objective =
                  objective_gradient[i] / objective_scale;
                rhs[r] -= scaled_gradients[r][i] * scaled_objective;
                for (std::size_t s = 0; s < m; ++s)
                  gram[r][s] += scaled_gradients[r][i] *
                    scaled_gradients[s][i];
              }
        for (std::size_t i = 0; i < n; ++i)
          if (!at_lower[i] && !at_upper[i])
            {
              const double value = objective_gradient[i] / objective_scale;
              objective_norm_squared += value * value;
            }

        double best_fit = objective_norm_squared;
        const unsigned int active_set_count = 1U << m;
        for (unsigned int mask = 1; mask < active_set_count; ++mask)
          {
            std::vector<std::size_t> active;
            for (std::size_t r = 0; r < m; ++r)
              if (mask & (1U << r)) active.push_back(r);
            const std::size_t k = active.size();
            std::vector<std::vector<double>> system(
              k, std::vector<double>(k + 1, 0.0));
            double system_scale = 0.0;
            for (std::size_t row = 0; row < k; ++row)
              {
                for (std::size_t column = 0; column < k; ++column)
                  {
                    system[row][column] =
                      gram[active[row]][active[column]];
                    system_scale = std::max(
                      system_scale, std::abs(system[row][column]));
                  }
                system[row][k] = rhs[active[row]];
              }
            bool nonsingular = system_scale > 0.0;
            for (std::size_t pivot = 0; pivot < k && nonsingular; ++pivot)
              {
                std::size_t best_row = pivot;
                for (std::size_t row = pivot + 1; row < k; ++row)
                  if (std::abs(system[row][pivot]) >
                      std::abs(system[best_row][pivot]))
                    best_row = row;
                if (std::abs(system[best_row][pivot]) <=
                    1e-14 * system_scale)
                  {
                    nonsingular = false;
                    break;
                  }
                std::swap(system[pivot], system[best_row]);
                const double diagonal = system[pivot][pivot];
                for (std::size_t column = pivot; column <= k; ++column)
                  system[pivot][column] /= diagonal;
                for (std::size_t row = 0; row < k; ++row)
                  if (row != pivot)
                    {
                      const double factor = system[row][pivot];
                      for (std::size_t column = pivot; column <= k; ++column)
                        system[row][column] -= factor * system[pivot][column];
                    }
              }
            if (!nonsingular) continue;
            std::vector<double> candidate(m, 0.0);
            for (std::size_t row = 0; row < k; ++row)
              {
                if (system[row][k] < -1e-12) nonsingular = false;
                candidate[active[row]] = std::max(0.0, system[row][k]);
              }
            if (!nonsingular) continue;
            double fit = objective_norm_squared;
            for (std::size_t r = 0; r < m; ++r)
              {
                fit -= 2.0 * candidate[r] * rhs[r];
                for (std::size_t s = 0; s < m; ++s)
                  fit += candidate[r] * gram[r][s] * candidate[s];
              }
            if (fit < best_fit)
              {
                best_fit = fit;
                scaled_multipliers = std::move(candidate);
              }
          }
      }

    result.dual_infeasibility = 0.0;
    result.complementarity = 0.0;
    for (std::size_t r = 0; r < m; ++r)
      {
        result.inequality_multipliers[r] = scaled_multipliers[r] /
          gradient_scales[r];
        result.dual_infeasibility = std::max(
          result.dual_infeasibility,
          std::max(0.0, -result.inequality_multipliers[r]));
        result.complementarity = std::max(
          result.complementarity,
          std::abs(result.inequality_multipliers[r] *
                   constraints[r].residual));
      }
    result.normalized_complementarity =
      result.complementarity / objective_scale;

    double projected_stationarity = 0.0;
    double multiplier_fit = 0.0;
    for (std::size_t i = 0; i < n; ++i)
      {
        double lagrangian = objective_gradient[i];
        double free_fit = objective_gradient[i] / objective_scale;
        for (std::size_t r = 0; r < m; ++r)
          {
            lagrangian += result.inequality_multipliers[r] *
              constraints[r].gradient[i];
            free_fit += scaled_multipliers[r] * scaled_gradients[r][i];
          }
        double violation = std::abs(lagrangian);
        if (at_lower[i] && !at_upper[i])
          violation = std::max(0.0, -lagrangian);
        else if (at_upper[i] && !at_lower[i])
          violation = std::max(0.0, lagrangian);
        projected_stationarity =
          std::max(projected_stationarity, violation);
        if (!at_lower[i] && !at_upper[i])
          multiplier_fit = std::max(multiplier_fit, std::abs(free_fit));
      }
    result.projected_stationarity = projected_stationarity;
    result.normalized_projected_stationarity =
      projected_stationarity / objective_scale;
    result.multiplier_fit_residual = multiplier_fit;
    result.converged =
      result.primal_infeasibility <= convergence_tolerance &&
      result.dual_infeasibility <= convergence_tolerance &&
      result.normalized_complementarity <= convergence_tolerance &&
      result.bound_infeasibility <= convergence_tolerance &&
      result.normalized_projected_stationarity <= convergence_tolerance;
    return result;
  }
}
