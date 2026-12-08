#include "../Optimizers/OptimalityCriteria.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

template <typename ExecutionSpace>
int check_oc(const char *backend)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  Kokkos::View<double *, MemorySpace> design("design", 4);
  Kokkos::View<double *, MemorySpace> sensitivity("sensitivity", 4);
  Kokkos::View<double *, MemorySpace> cell_volume("cell_volume", 4);
  Kokkos::View<double *, MemorySpace> updated("updated", 4);
  auto h_design = Kokkos::create_mirror_view(design);
  auto h_sensitivity = Kokkos::create_mirror_view(sensitivity);
  auto h_volume = Kokkos::create_mirror_view(cell_volume);
  for (int i = 0; i < 4; ++i)
    {
      h_design(i) = 0.5;
      h_sensitivity(i) = -1.0 - i;
      h_volume(i) = 1.0;
    }
  Kokkos::deep_copy(design, h_design);
  Kokkos::deep_copy(sensitivity, h_sensitivity);
  Kokkos::deep_copy(cell_volume, h_volume);

  topd2::OptimalityCriteria<ExecutionSpace> optimizer;
  optimizer.update(design, sensitivity, cell_volume, updated, 1.6, 0.2);

  bool rejected_infeasible_volume = false;
  try
    {
      optimizer.update(design, sensitivity, cell_volume, updated, 0.0, 0.2);
    }
  catch (const std::invalid_argument &)
    {
      rejected_infeasible_volume = true;
    }

  const auto h_updated =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), updated);
  double total_volume = 0.0;
  bool respects_move = true;
  bool respects_bounds = true;
  for (int i = 0; i < 4; ++i)
    {
      total_volume += h_updated(i) * h_volume(i);
      respects_move = respects_move && std::abs(h_updated(i) - 0.5) <= 0.2 + 1e-12;
      respects_bounds = respects_bounds && h_updated(i) >= 0.001 && h_updated(i) <= 1.0;
    }
  if (!rejected_infeasible_volume || std::abs(total_volume - 1.6) > 1e-6 ||
      !respects_move || !respects_bounds ||
      !(h_updated(0) < h_updated(3)))
    {
      std::cerr << "OC update check failed on " << backend << ": volume="
                << total_volume << '\n';
      return EXIT_FAILURE;
    }

  for (int i = 0; i < 4; ++i)
    h_sensitivity(i) = 0.0;
  Kokkos::deep_copy(sensitivity, h_sensitivity);
  optimizer.update(design, sensitivity, cell_volume, updated, 2.0, 0.2);
  const auto h_zero_gradient_update =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), updated);
  for (int i = 0; i < 4; ++i)
    if (h_zero_gradient_update(i) != h_design(i))
      {
        std::cerr << "OC changed a feasible design with zero descent gradient on "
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
      std::cerr << "usage: optimality_criteria serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_oc<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_oc<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested OC backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
