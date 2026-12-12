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
