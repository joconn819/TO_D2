#include "../Optimizers/GCMMA.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

template <typename ExecutionSpace>
int check_gcmma(const char *backend)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  using View = Kokkos::View<double *, MemorySpace>;
  using Optimizer =
    topd2::GCMMA<ExecutionSpace>;

  View design("gcmma_design", 3);
  View gradient("gcmma_gradient", 3);
  View volume_gradient("gcmma_volume_gradient", 3);
  View updated("gcmma_updated", 3);
  auto h_design = Kokkos::create_mirror_view(design);
  auto h_gradient = Kokkos::create_mirror_view(gradient);
  auto h_volume = Kokkos::create_mirror_view(volume_gradient);
  h_design(0) = 0.8;
  h_design(1) = 0.7;
  h_design(2) = 0.6;
  h_gradient(0) = -1.0;
  h_gradient(1) = 2.0;
  h_gradient(2) = 1.0;
  for (std::size_t i = 0; i < 3; ++i)
    h_volume(i) = 1.0;
  Kokkos::deep_copy(design, h_design);
  Kokkos::deep_copy(gradient, h_gradient);
  Kokkos::deep_copy(volume_gradient, h_volume);

  const auto linear_objective = [](const std::vector<double> &x) {
    return -x[0] + 2.0 * x[1] + x[2];
  };
  Optimizer optimizer;
  const double initial_objective = linear_objective({0.8, 0.7, 0.6});
  optimizer.update(design,
                   gradient,
                   volume_gradient,
                   updated,
                   initial_objective,
                   1.5,
                   0.2,
                   0.05,
                   1.0,
                   linear_objective);
  const auto h_updated = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), updated);
  double volume = 0.0;
  std::vector<double> candidate(3);
  for (std::size_t i = 0; i < 3; ++i)
    {
      candidate[i] = h_updated(i);
      volume += h_updated(i) * h_volume(i);
      if (!(h_updated(i) >= 0.05 && h_updated(i) <= 1.0 &&
            std::abs(h_updated(i) - h_design(i)) <= 0.2 + 1e-12))
        {
          std::cerr << "GCMMA violated variable or move bounds on " << backend
                    << '\n';
          return EXIT_FAILURE;
        }
    }
  if (volume > 1.5 + 1e-10 ||
      !(linear_objective(candidate) < initial_objective))
    {
      std::cerr << "GCMMA did not improve the objective within volume on "
                << backend << ": volume=" << volume << '\n';
      return EXIT_FAILURE;
    }

  // A strongly convex objective bends upward away from its tangent. A tiny
  // starting curvature underestimates it at the first candidate, so GCMMA
  // must reject that trial, increase curvature, and accept only a conservative
  // inner approximation.
  View nonlinear_design("gcmma_nonlinear_design", 1);
  View nonlinear_gradient("gcmma_nonlinear_gradient", 1);
  View nonlinear_volume("gcmma_nonlinear_volume", 1);
  View nonlinear_updated("gcmma_nonlinear_updated", 1);
  auto h_nonlinear_design = Kokkos::create_mirror_view(nonlinear_design);
  auto h_nonlinear_gradient = Kokkos::create_mirror_view(nonlinear_gradient);
  auto h_nonlinear_volume = Kokkos::create_mirror_view(nonlinear_volume);
  h_nonlinear_design(0) = 0.5;
  h_nonlinear_gradient(0) = 100.0;
  h_nonlinear_volume(0) = 1.0;
  Kokkos::deep_copy(nonlinear_design, h_nonlinear_design);
  Kokkos::deep_copy(nonlinear_gradient, h_nonlinear_gradient);
  Kokkos::deep_copy(nonlinear_volume, h_nonlinear_volume);
  const auto convex_objective = [](const std::vector<double> &x) {
    return 0.1 * (std::exp(1000.0 * (x[0] - 0.5)) - 1.0);
  };
  Optimizer conservative_optimizer;
  conservative_optimizer.update(nonlinear_design,
                                nonlinear_gradient,
                                nonlinear_volume,
                                nonlinear_updated,
                                0.0,
                                1.0,
                                0.2,
                                0.0,
                                1.0,
                                convex_objective);
  const auto h_nonlinear_updated = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), nonlinear_updated);
  const double actual = convex_objective({h_nonlinear_updated(0)});
  if (conservative_optimizer.last_conservativeness_retries() == 0 ||
      conservative_optimizer.last_candidate_objective() != actual ||
      conservative_optimizer.last_approximate_objective() + 1e-8 < actual)
    {
      std::cerr << "GCMMA accepted a nonconservative trial or skipped its "
                   "curvature retry on "
                << backend << '\n';
      return EXIT_FAILURE;
    }

  const auto state = conservative_optimizer.export_state();
  Optimizer resumed;
  resumed.import_state(state, 1);
  if (!resumed.export_state().initialized)
    {
      std::cerr << "GCMMA state round-trip failed on " << backend << '\n';
      return EXIT_FAILURE;
    }

  // An impossible volume target must be rejected before objective evaluation.
  auto h_nonlinear_volume_bad =
    Kokkos::create_mirror_view(nonlinear_volume);
  h_nonlinear_volume_bad(0) = 1.0;
  Kokkos::deep_copy(nonlinear_volume, h_nonlinear_volume_bad);
  h_nonlinear_design(0) = 0.8;
  Kokkos::deep_copy(nonlinear_design, h_nonlinear_design);
  bool rejected_infeasible_volume = false;
  try
    {
      Optimizer infeasible_optimizer;
      infeasible_optimizer.update(nonlinear_design,
                                  nonlinear_gradient,
                                  nonlinear_volume,
                                  nonlinear_updated,
                                  64.0,
                                  0.6,
                                  0.1,
                                  0.5,
                                  1.0,
                                  convex_objective);
    }
  catch (const std::invalid_argument &)
    {
      rejected_infeasible_volume = true;
    }
  if (!rejected_infeasible_volume)
    {
      std::cerr << "GCMMA accepted an infeasible volume target on " << backend
                << '\n';
      return EXIT_FAILURE;
    }
  return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: gcmma_update serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_gcmma<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_gcmma<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested GCMMA backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
