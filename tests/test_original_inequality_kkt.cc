#include "../Optimizers/OriginalInequalityKKT.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace
{
  void require(bool condition, const char *message)
  {
    if (!condition)
      throw std::runtime_error(message);
  }
}

int main()
{
  try
    {
      using topd2::OriginalInequalityKKTConstraint;
      using topd2::estimate_original_inequality_kkt;
      using topd2::normalized_active_volume_constraint_scale;

      require(std::abs(normalized_active_volume_constraint_scale(
                         18, 1.0 / 24.0, 0.4) - 0.3) < 1e-14,
              "active-volume constraint scale ignored passive cells");

      const auto unconstrained = estimate_original_inequality_kkt(
        {0.0, 0.0}, {{-1.0, {1.0, 0.0}}}, {0.5, 0.5}, 0.0, 1.0);
      require(unconstrained.estimated && unconstrained.converged &&
                unconstrained.inequality_multipliers.size() == 1 &&
                unconstrained.inequality_multipliers[0] == 0.0,
              "interior stationary point did not pass original KKT check");

      const auto active_response = estimate_original_inequality_kkt(
        {-1.0}, {{0.0, {1.0}}}, {0.5}, 0.0, 1.0);
      require(active_response.converged &&
                std::abs(active_response.inequality_multipliers[0] - 1.0) < 1e-8 &&
                active_response.normalized_projected_stationarity < 1e-8 &&
                active_response.complementarity < 1e-10,
              "active response multiplier was not recovered");

      const auto active_bounds = estimate_original_inequality_kkt(
        {1.0, -1.0}, {{-1.0, {0.0, 0.0}}}, {0.0, 1.0}, 0.0, 1.0);
      require(active_bounds.converged &&
                active_bounds.active_lower_bounds == 1 &&
                active_bounds.active_upper_bounds == 1 &&
                active_bounds.normalized_projected_stationarity == 0.0,
              "active lower/upper box bounds have incorrect KKT signs");

      const auto infeasible = estimate_original_inequality_kkt(
        {0.0}, {{0.25, {1.0}}}, {0.5}, 0.0, 1.0);
      require(!infeasible.converged &&
                std::abs(infeasible.primal_infeasibility - 0.25) < 1e-14,
              "infeasible inequality was reported as KKT converged");

      const auto nonnegative_fit = estimate_original_inequality_kkt(
        {1.0}, {{-1.0, {1.0}}, {-1.0, {-1.0}}}, {0.5}, 0.0, 1.0);
      require(nonnegative_fit.inequality_multipliers.size() == 2 &&
                nonnegative_fit.inequality_multipliers[0] >= 0.0 &&
                nonnegative_fit.inequality_multipliers[1] >= 0.0 &&
                nonnegative_fit.normalized_projected_stationarity < 1e-8,
              "nonnegative least-squares fit used a negative multiplier");

      const auto scaled_objective = [&](const double scale) {
        return estimate_original_inequality_kkt(
          {-scale}, {{-0.1, {1.0}}}, {0.5}, 0.0, 1.0);
      };
      const auto base_scale = scaled_objective(1.0);
      const auto small_scale = scaled_objective(0.01);
      const auto large_scale = scaled_objective(100.0);
      require(!base_scale.converged && !small_scale.converged &&
                !large_scale.converged &&
                std::abs(base_scale.normalized_projected_stationarity -
                         small_scale.normalized_projected_stationarity) < 1e-12 &&
                std::abs(base_scale.normalized_projected_stationarity -
                         large_scale.normalized_projected_stationarity) < 1e-12 &&
                std::abs(base_scale.normalized_complementarity - 0.1) < 1e-12 &&
                std::abs(small_scale.normalized_complementarity - 0.1) < 1e-12 &&
                std::abs(large_scale.normalized_complementarity - 0.1) < 1e-12 &&
                std::abs(small_scale.complementarity /
                           base_scale.complementarity - 0.01) < 1e-12 &&
                std::abs(large_scale.complementarity /
                           base_scale.complementarity - 100.0) < 1e-12,
              "KKT convergence diagnostics changed under objective rescaling");

      const auto zero_objective = estimate_original_inequality_kkt(
        {0.0}, {{-1.0, {1.0}}}, {0.5}, 0.0, 1.0);
      require(zero_objective.estimated && zero_objective.converged &&
                zero_objective.normalized_complementarity == 0.0,
              "zero objective gradient produced invalid normalization");

      std::cout << "original inequality KKT diagnostics passed\n";
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << "original inequality KKT diagnostic test failed: "
                << error.what() << '\n';
      return 1;
    }
}
