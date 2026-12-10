#include "../Models/Elasticity.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

namespace
{
  int run_case(const std::string &backend)
  {
    const bool use_cuda = backend == "cuda";
    const auto result = topd2::solve_elasticity_mbb_half_beam(12, 4, 1.0, 0.3);
    if (result.dofs != 2 * 13 * 5 || !(result.compliance > 0.0) ||
        !std::isfinite(result.compliance) ||
        std::abs(result.vertical_support_reaction - 1.0) > 1e-9 ||
        result.relative_free_residual > 1e-9)
      {
        std::cerr << "half-MBB equilibrium check failed: dofs=" << result.dofs
                  << ", compliance=" << result.compliance
                  << ", vertical support reaction="
                  << result.vertical_support_reaction
                  << ", free residual=" << result.relative_free_residual << '\n';
        return EXIT_FAILURE;
      }

    const auto optimized = topd2::optimize_elasticity_mbb_half_beam(
      12, 4, 1.0, 0.3, 0.5, 8, 0.4, 0.2, use_cuda);
    const auto sensitivity_optimized =
      topd2::optimize_elasticity_mbb_half_beam(
        12, 4, 1.0, 0.3, 0.5, 8, 0.4, 0.2, use_cuda, -1.0, 3.0,
        1e-3, 0.0, 0.0, topd2::LinearSolverType::sparse_direct, {},
        topd2::OptimizerType::optimality_criteria, true);
    const auto ramp_optimized =
      topd2::optimize_elasticity_mbb_half_beam(
        12, 4, 1.0, 0.3, 0.5, 2, 0.4, 0.2, use_cuda, -1.0, 3.0,
        1e-3, 0.0, 0.0, topd2::LinearSolverType::sparse_direct, {},
        topd2::OptimizerType::optimality_criteria, false, 3.0, 3,
        topd2::MaterialInterpolation::ramp, 0.4, 2.4, 2);
    topd2::SmoothProjectionOptions robust_projection;
    robust_projection.enabled = true;
    robust_projection.robust = true;
    robust_projection.threshold = 0.5;
    robust_projection.threshold_offset = 0.1;
    robust_projection.beta = 2.0;
    robust_projection.beta_final = 2.0;
    const auto robust_optimized = topd2::optimize_elasticity_mbb_half_beam(
      12, 4, 1.0, 0.3, 0.5, 2, 0.4, 0.2, use_cuda, -1.0,
      3.0, 1e-3, 0.0, 1e-3, topd2::LinearSolverType::sparse_direct, {},
      topd2::OptimizerType::optimality_criteria, false, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, robust_projection);
    const double robust_reported_volume = std::accumulate(
      robust_optimized.final_density.begin(), robust_optimized.final_density.end(),
      0.0) / robust_optimized.final_density.size();
    if (!(optimized.final_compliance < optimized.initial_compliance) ||
        std::abs(optimized.final_volume_fraction - 0.5) > 1e-6 ||
        optimized.iterations != 8 || optimized.history.size() != 9 ||
        optimized.linear_solve_history.size() != optimized.history.size() ||
        optimized.linear_solve_history.front().phase != "initial_design" ||
        optimized.linear_solve_history.back().phase != "updated_design" ||
        std::any_of(optimized.linear_solve_history.begin(),
                    optimized.linear_solve_history.end(),
                    [](const auto &solve) {
                      return solve.state_solve.relative_residual > 1e-8;
                    }) ||
        optimized.final_density.size() != 48 ||
        !(sensitivity_optimized.final_compliance <
          sensitivity_optimized.initial_compliance) ||
        std::abs(sensitivity_optimized.final_volume_fraction - 0.5) > 1e-6 ||
        sensitivity_optimized.final_density.size() != 48 ||
        ramp_optimized.history.size() != 3 ||
        ramp_optimized.history.front().material_interpolation != "RAMP" ||
        std::abs(ramp_optimized.history[0].material_parameter - 0.4) > 1e-12 ||
        std::abs(ramp_optimized.history[1].material_parameter - 1.4) > 1e-12 ||
        std::abs(ramp_optimized.history[2].material_parameter - 2.4) > 1e-12 ||
        std::abs(robust_optimized.final_volume_fraction - 0.5) > 1e-6 ||
        robust_reported_volume >= 0.5 - 1e-5)
      {
        std::cerr << "half-MBB optimization failed on " << backend << ": "
                  << optimized.initial_compliance << " -> "
                  << optimized.final_compliance << ", volume "
                  << optimized.final_volume_fraction << '\n';
        return EXIT_FAILURE;
      }

    std::vector<double> density(48);
    std::vector<double> direction(48);
    for (std::size_t i = 0; i < density.size(); ++i)
      {
        density[i] = 0.3 + 0.4 * static_cast<double>((i * 7) % 47) / 47.0;
        direction[i] = std::sin(0.37 * static_cast<double>(i + 1));
      }
    const auto evaluation = topd2::evaluate_elasticity_mbb_compliance(
      12, 4, 1.0, 0.3, density, 0.4, use_cuda);
    double gradient_dot_direction = 0.0;
    for (std::size_t i = 0; i < direction.size(); ++i)
      gradient_dot_direction += evaluation.design_sensitivities[i] * direction[i];
    constexpr double epsilon = 1e-6;
    std::vector<double> plus = density;
    std::vector<double> minus = density;
    for (std::size_t i = 0; i < direction.size(); ++i)
      {
        plus[i] += epsilon * direction[i];
        minus[i] -= epsilon * direction[i];
      }
    const double finite_difference =
      (topd2::evaluate_elasticity_mbb_compliance(
         12, 4, 1.0, 0.3, plus, 0.4, use_cuda).compliance -
       topd2::evaluate_elasticity_mbb_compliance(
         12, 4, 1.0, 0.3, minus, 0.4, use_cuda).compliance) /
      (2.0 * epsilon);
    const double relative_error =
      std::abs(finite_difference - gradient_dot_direction) /
      std::max(1e-12,
               std::max(std::abs(finite_difference),
                        std::abs(gradient_dot_direction)));
    if (relative_error > 5e-5)
      {
        std::cerr << "half-MBB gradient check failed on " << backend
                  << ": finite difference=" << finite_difference
                  << ", gradient=" << gradient_dot_direction
                  << ", relative error=" << relative_error << '\n';
        return EXIT_FAILURE;
      }

    if (backend == "serial")
      {
        const auto reference = topd2::optimize_elasticity_mbb_half_beam(
          60, 20, 1.0, 0.3, 0.5, 500, 0.075, 0.2, false, -1.0,
          3.0, 1e-9, 0.01, 0.0);
        if (reference.iterations == 0 || reference.iterations >= 500 ||
            reference.history.size() != reference.iterations + 1 ||
            std::abs(reference.final_volume_fraction - 0.5) > 1e-6 ||
            reference.history.back().max_design_change > 0.01)
          {
            std::cerr << "DTU 88-line MBB stopping/volume settings failed: iterations="
                      << reference.iterations << ", volume="
                      << reference.final_volume_fraction << ", final change="
                      << reference.history.back().max_design_change << '\n';
            return EXIT_FAILURE;
          }
      }

    std::cout << "half-MBB mechanics, optimization, and gradient passed on "
              << backend << '\n';
    return EXIT_SUCCESS;
  }
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: elasticity_mbb serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = run_case("serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = run_case("cuda");
#endif
    else
      std::cerr << "requested MBB backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
