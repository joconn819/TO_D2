#include "../Optimizers/OptimizerUpdate.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

template <typename ExecutionSpace>
int check_mma(const char *backend)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  Kokkos::View<double *, MemorySpace> design("design", 4);
  Kokkos::View<double *, MemorySpace> objective_gradient("objective_gradient", 4);
  Kokkos::View<double *, MemorySpace> volume_gradient("volume_gradient", 4);
  Kokkos::View<double *, MemorySpace> updated("updated", 4);
  auto h_design = Kokkos::create_mirror_view(design);
  auto h_objective_gradient = Kokkos::create_mirror_view(objective_gradient);
  auto h_volume_gradient = Kokkos::create_mirror_view(volume_gradient);
  for (unsigned int i = 0; i < 4; ++i)
    {
      h_design(i) = 0.5;
      h_objective_gradient(i) = -4.0 + i;
      h_volume_gradient(i) = 1.0;
    }
  Kokkos::deep_copy(design, h_design);
  Kokkos::deep_copy(objective_gradient, h_objective_gradient);
  Kokkos::deep_copy(volume_gradient, h_volume_gradient);

  topd2::MovingAsymptotes<ExecutionSpace> optimizer;
  optimizer.update(design, objective_gradient, volume_gradient, updated,
                   1.6, 0.2, 0.001, 1.0);
  const auto h_updated =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), updated);
  double total_volume = 0.0;
  bool within_move = true;
  bool within_bounds = true;
  for (unsigned int i = 0; i < 4; ++i)
    {
      total_volume += h_updated(i) * h_volume_gradient(i);
      within_move = within_move && std::abs(h_updated(i) - h_design(i)) <= 0.2 + 1e-12;
      within_bounds = within_bounds && h_updated(i) >= 0.001 && h_updated(i) <= 1.0;
    }
  if (std::abs(total_volume - 1.6) > 1e-7 || !within_move || !within_bounds ||
      !(h_updated(0) > h_updated(3)))
    {
      std::cerr << "MMA volume-constrained update failed on " << backend
                << ": volume=" << total_volume << '\n';
      return EXIT_FAILURE;
    }

  // Scaling either gradient family must leave the regularized MMA proposal
  // unchanged when its regularization is scaled with that family.
  auto scaled_proposal = [&](const double objective_scale, const double volume_scale) {
    topd2::MovingAsymptotes<ExecutionSpace> scaled_optimizer(true);
    Kokkos::View<double *, MemorySpace> x("scaled_x", 4), g("scaled_g", 4),
      v("scaled_v", 4), next("scaled_next", 4);
    auto hx = Kokkos::create_mirror_view(x);
    auto hg = Kokkos::create_mirror_view(g);
    auto hv = Kokkos::create_mirror_view(v);
    for (unsigned int i = 0; i < 4; ++i)
      {
        hx(i) = 0.5;
        hg(i) = (-4.0 + i) * objective_scale;
        hv(i) = volume_scale;
      }
    Kokkos::deep_copy(x, hx);
    Kokkos::deep_copy(g, hg);
    Kokkos::deep_copy(v, hv);
    for (unsigned int iteration = 0; iteration < 3; ++iteration)
      {
        scaled_optimizer.update(x, g, v, next, 1.6 * volume_scale, 0.2, 0.001, 1.0);
        Kokkos::deep_copy(x, next);
      }
    return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), x);
  };
  const auto reference_scaled = scaled_proposal(1.0, 1.0);
  const auto small_scaled = scaled_proposal(1e-6, 1e-2);
  const auto large_scaled = scaled_proposal(1e6, 1e2);
  for (unsigned int i = 0; i < 4; ++i)
    if (std::abs(reference_scaled(i) - small_scaled(i)) > 1e-7 ||
        std::abs(reference_scaled(i) - large_scaled(i)) > 1e-7)
      {
        std::cerr << "Scaled MMA regularization changed the proposal on " << backend << '\n';
        return EXIT_FAILURE;
      }

  // A checkpoint round-trip must retain the adaptive asymptotes and the two
  // previous designs, not merely the current density.
  const auto mma_state = optimizer.export_state();
  topd2::MovingAsymptotes<ExecutionSpace> resumed_optimizer;
  resumed_optimizer.import_state(mma_state, 4);
  Kokkos::View<double *, MemorySpace> continuous_next("continuous_next", 4);
  Kokkos::View<double *, MemorySpace> resumed_next("resumed_next", 4);
  optimizer.update(updated, objective_gradient, volume_gradient,
                   continuous_next, 1.6, 0.2, 0.001, 1.0);
  resumed_optimizer.update(updated, objective_gradient, volume_gradient,
                            resumed_next, 1.6, 0.2, 0.001, 1.0);
  const auto h_continuous_next = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), continuous_next);
  const auto h_resumed_next = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), resumed_next);
  for (unsigned int i = 0; i < 4; ++i)
    if (h_continuous_next(i) != h_resumed_next(i))
      {
        std::cerr << "MMA optimizer-state restore changed the next update on "
                  << backend << '\n';
        return EXIT_FAILURE;
      }
  bool rejects_bad_checkpoint_size = false;
  try
    {
      resumed_optimizer.import_state(mma_state, 5);
    }
  catch (const std::invalid_argument &)
    {
      rejects_bad_checkpoint_size = true;
    }
  if (!rejects_bad_checkpoint_size)
    {
      std::cerr << "MMA accepted a checkpoint with the wrong design size on "
                << backend << '\n';
      return EXIT_FAILURE;
    }

  bool rejects_infeasible_bounds = false;
  try
    {
      optimizer.update(design, objective_gradient, volume_gradient, updated,
                       0.0, 0.2, 0.001, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_infeasible_bounds = true;
    }
  if (!rejects_infeasible_bounds)
    {
      std::cerr << "MMA accepted an infeasible volume target on " << backend << '\n';
      return EXIT_FAILURE;
    }

  auto h_bad_volume_gradient = Kokkos::create_mirror_view(volume_gradient);
  for (unsigned int i = 0; i < 4; ++i)
    h_bad_volume_gradient(i) = 1.0;
  h_bad_volume_gradient(0) = -1.0;
  Kokkos::deep_copy(volume_gradient, h_bad_volume_gradient);
  topd2::MovingAsymptotes<ExecutionSpace> invalid_input_optimizer;
  bool rejects_negative_volume_gradient = false;
  try
    {
      invalid_input_optimizer.update(design, objective_gradient, volume_gradient,
                                     updated, 1.6, 0.2, 0.001, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_negative_volume_gradient = true;
    }
  if (!rejects_negative_volume_gradient)
    {
      std::cerr << "MMA accepted a negative volume gradient on " << backend << '\n';
      return EXIT_FAILURE;
    }

  topd2::OptimalityCriteria<ExecutionSpace> oc;
  topd2::MovingAsymptotes<ExecutionSpace> mma;
  bool rejects_unknown_optimizer = false;
  try
    {
      topd2::update_design(static_cast<topd2::OptimizerType>(99), oc, mma,
                           design, objective_gradient, volume_gradient, updated,
                           1.6, 0.2, 0.001, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_unknown_optimizer = true;
    }
  if (!rejects_unknown_optimizer)
    {
      std::cerr << "optimizer dispatch accepted an unknown optimizer on "
                << backend << '\n';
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
      std::cerr << "usage: mma serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_mma<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_mma<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested MMA backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
