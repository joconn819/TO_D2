#include "../Optimizers/ConstrainedMovingAsymptotes.hpp"
#include "../Optimizers/OptimizerCapabilities.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
  template <typename ExecutionSpace>
  bool run_backend(const std::string &backend)
  {
    using Optimizer = topd2::ConstrainedMovingAsymptotes<ExecutionSpace>;
    using View = typename Optimizer::View;
    using Grad = typename Optimizer::ConstraintGradientView;

    static_assert(topd2::supports_optimizer_constraint(
      topd2::OptimizerType::moving_asymptotes, "ks_minimum_principal_stress"));
    static_assert(!topd2::supports_optimizer_constraint(
      topd2::OptimizerType::optimality_criteria, "displacement_magnitude"));
    // Each multiplier affects every candidate. A stale residual from an
    // earlier coordinate must not let the first sweep appear converged.
    {
      View design("coupled_design", 3), objective("coupled_objective", 3);
      View updated("coupled_result", 3);
      Grad gradients("coupled_gradients", 3, 3);
      Kokkos::deep_copy(design, 0.5);
      Kokkos::deep_copy(objective, -1.);
      auto host = Kokkos::create_mirror_view(gradients);
      for (unsigned int j = 0; j < 3; ++j)
        for (unsigned int i = 0; i < 3; ++i)
          host(j, i) = i == j ? 1. : 0.25;
      Kokkos::deep_copy(gradients, host);
      // Symmetry gives three equal positive multipliers. Interpolate
      // all three reciprocal constraints at a common optimum of 0.55.
      const double change = (0.25 * 1.5 + 3.e-8) * (1./0.45 - 2.) +
                            3.e-8 * (1./0.55 - 2.);
      Optimizer optimizer;
      optimizer.update(design, objective, gradients, {-change, -change, -change},
                       updated, 0.2, 0., 1.);
      const auto result = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), updated);
      for (unsigned int i = 0; i < 3; ++i)
        if (!(std::abs(result(i) - 0.55) < 1.e-7))
          {
            std::cerr << backend << ": coupled MMA candidate mismatch at " << i << '\n';
            return false;
          }
    }

    // Two active constraints: minimizing x0+x1 with xi >= 0.4.
    {
      View design("test_mma_design", 2);
      View objective_gradient("test_mma_objective_gradient", 2);
      View updated("test_mma_updated", 2);
      Grad gradients("test_mma_constraint_gradients", 2, 2);
      auto x_host = Kokkos::create_mirror_view(design);
      auto f_host = Kokkos::create_mirror_view(objective_gradient);
      auto g_host = Kokkos::create_mirror_view(gradients);
      x_host(0) = 0.8;
      x_host(1) = 0.8;
      f_host(0) = 1.0;
      f_host(1) = 1.0;
      g_host(0, 0) = -1.0;
      g_host(0, 1) = 0.0;
      g_host(1, 0) = 0.0;
      g_host(1, 1) = -1.0;
      Kokkos::deep_copy(design, x_host);
      Kokkos::deep_copy(objective_gradient, f_host);
      Kokkos::deep_copy(gradients, g_host);
      Optimizer optimizer;
      for (unsigned int iteration = 0; iteration < 40; ++iteration)
        {
          const auto current = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), design);
          optimizer.update(design, objective_gradient, gradients,
                           {0.4 - current(0), 0.4 - current(1)}, updated,
                           0.2, 0.1, 1.0);
          Kokkos::deep_copy(design, updated);
        }
      const auto result = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design);
      if (result(0) < 0.4 - 1e-7 || result(0) > 0.4001 ||
          result(1) < 0.4 - 1e-7 || result(1) > 0.4001)
        {
          std::cerr << backend << ": both-active MMA constraints produced ("
                    << result(0) << ", " << result(1) << ")\n";
          return false;
        }
    }

    // One active and one inactive constraint. The inactive inequality must
    // not hold the second variable below its box bound.
    {
      View design("test_mma_design_one_active", 2);
      View objective_gradient("test_mma_objective_one_active", 2);
      View updated("test_mma_updated_one_active", 2);
      Grad gradients("test_mma_gradients_one_active", 2, 2);
      auto x_host = Kokkos::create_mirror_view(design);
      auto f_host = Kokkos::create_mirror_view(objective_gradient);
      auto g_host = Kokkos::create_mirror_view(gradients);
      x_host(0) = 0.5;
      x_host(1) = 0.5;
      f_host(0) = -1.0;
      f_host(1) = -1.0;
      g_host(0, 0) = 1.0;
      g_host(0, 1) = 0.0;
      g_host(1, 0) = 0.0;
      g_host(1, 1) = 1.0;
      Kokkos::deep_copy(design, x_host);
      Kokkos::deep_copy(objective_gradient, f_host);
      Kokkos::deep_copy(gradients, g_host);
      Optimizer optimizer;
      for (unsigned int iteration = 0; iteration < 40; ++iteration)
        {
          const auto current = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), design);
          optimizer.update(design, objective_gradient, gradients,
                           {current(0) - 0.7, current(1) - 1.2}, updated,
                           0.1, 0.1, 1.0);
          Kokkos::deep_copy(design, updated);
        }
      const auto result = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design);
      if (result(0) > 0.7001 || result(0) < 0.7 - 1e-6 ||
          result(1) < 0.99)
        {
          std::cerr << backend << ": one-active MMA constraints produced ("
                    << result(0) << ", " << result(1) << ")\n";
          return false;
        }
    }

    // Objective rescaling must not change the primal update or make the
    // dual multiplier numerically unresolvable when the response gradient is
    // many orders of magnitude smaller than the objective gradient.
    {
      View design("test_mma_design_scaled_objective", 1);
      View objective_gradient("test_mma_objective_scaled_objective", 1);
      View updated("test_mma_updated_scaled_objective", 1);
      Grad gradients("test_mma_gradients_scaled_objective", 1, 1);
      Kokkos::deep_copy(design, 0.5);
      Kokkos::deep_copy(objective_gradient, -1e30);
      Kokkos::deep_copy(gradients, 1.0);
      Optimizer optimizer;
      optimizer.update(design, objective_gradient, gradients,
                       {-0.05}, updated, 0.1, 0.1, 1.0);
      const auto result = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), updated);
      if (result(0) > 0.550001 || result(0) < 0.51)
        {
          std::cerr << backend
                    << ": constrained MMA objective scaling produced "
                    << result(0) << '\n';
          return false;
        }
    }

    // An infeasible constant inequality has no useful design gradient and
    // must fail instead of returning a silently violating update.
    {
      View design("test_mma_design_infeasible", 1);
      View objective_gradient("test_mma_objective_infeasible", 1);
      View updated("test_mma_updated_infeasible", 1);
      Grad gradients("test_mma_gradients_infeasible", 1, 1);
      Kokkos::deep_copy(design, 0.5);
      Kokkos::deep_copy(objective_gradient, 0.0);
      Kokkos::deep_copy(gradients, 0.0);
      Optimizer optimizer;
      bool rejected = false;
      try
        {
          optimizer.update(design, objective_gradient, gradients, {1.0},
                           updated, 0.2, 0.1, 1.0);
        }
      catch (const std::runtime_error &)
        {
          rejected = true;
        }
      if (!rejected)
        {
          std::cerr << backend << ": infeasible MMA inequality was accepted\n";
          return false;
        }
    }
    return true;
  }
}

int main(int argc, char **argv)
{
  if (argc != 2 || (std::string(argv[1]) != "serial" &&
                    std::string(argv[1]) != "cuda"))
    {
      std::cerr << "usage: test_mma_constraints serial|cuda\n";
      return EXIT_FAILURE;
    }
  const bool use_cuda = std::string(argv[1]) == "cuda";
  Kokkos::initialize(argc, argv);
  bool passed = false;
  try
    {
      if (use_cuda)
        {
#if defined(KOKKOS_ENABLE_CUDA)
          passed = run_backend<Kokkos::Cuda>("CUDA");
#else
          throw std::runtime_error(
            "CUDA test requested from a Kokkos build without CUDA");
#endif
        }
      else
        passed = run_backend<Kokkos::Serial>("Serial");
    }
  catch (const std::exception &error)
    {
      std::cerr << "constrained MMA test failed: " << error.what() << '\n';
      passed = false;
    }
  Kokkos::finalize();
  return passed ? EXIT_SUCCESS : EXIT_FAILURE;
}
