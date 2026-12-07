#include "../Design/DensityFilter3D.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

template <typename ExecutionSpace>
int check_filter(const char *backend)
{
  constexpr int nx = 3;
  constexpr int ny = 2;
  constexpr int nz = 2;
  constexpr int cells = nx * ny * nz;
  topd2::DensityFilter3D<ExecutionSpace> filter(
    nx, ny, nz, 1.0, 1.0, 1.0, 1.5);
  using MemorySpace = typename ExecutionSpace::memory_space;
  Kokkos::View<double *, MemorySpace> design("design", cells);
  Kokkos::View<double *, MemorySpace> filtered("filtered", cells);
  Kokkos::View<double *, MemorySpace> gradient("gradient", cells);
  Kokkos::View<double *, MemorySpace> filtered_gradient("filtered_gradient", cells);
  Kokkos::View<double *, MemorySpace> sensitivity_filtered(
    "sensitivity_filtered", cells);
  Kokkos::View<double *, MemorySpace> design_times_gradient(
    "design_times_gradient", cells);
  Kokkos::View<double *, MemorySpace> expected_sensitivity("expected_sensitivity",
                                                           cells);
  auto host_design = Kokkos::create_mirror_view(design);
  auto host_gradient = Kokkos::create_mirror_view(gradient);
  for (int i = 0; i < cells; ++i)
    {
      host_design(i) = 0.2 + 0.04 * i;
      host_gradient(i) = 0.25 + 0.1 * i;
    }
  host_design(0) = 0.0;
  Kokkos::deep_copy(design, host_design);
  Kokkos::deep_copy(gradient, host_gradient);
  auto host_design_times_gradient =
    Kokkos::create_mirror_view(design_times_gradient);
  for (int i = 0; i < cells; ++i)
    host_design_times_gradient(i) = host_design(i) * host_gradient(i);
  Kokkos::deep_copy(design_times_gradient, host_design_times_gradient);
  filter.apply(design, filtered);
  filter.apply(design_times_gradient, expected_sensitivity);
  filter.apply_sensitivity(design, gradient, sensitivity_filtered, 1e-6);
  filter.apply_transpose(gradient, filtered_gradient);
  const auto host_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered);
  const auto host_filtered_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered_gradient);
  const auto host_sensitivity_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), sensitivity_filtered);
  const auto host_expected_sensitivity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), expected_sensitivity);
  double lhs = 0.0;
  double rhs = 0.0;
  bool sensitivity_matches = true;
  for (int i = 0; i < cells; ++i)
    {
      lhs += host_filtered(i) * host_gradient(i);
      rhs += host_design(i) * host_filtered_gradient(i);
      sensitivity_matches = sensitivity_matches &&
        std::abs(host_sensitivity_filtered(i) -
                 host_expected_sensitivity(i) /
                   std::max(host_design(i), 1e-6)) <
          1e-10 * std::max(
            1.0, std::abs(host_expected_sensitivity(i) /
                          std::max(host_design(i), 1e-6)));
    }
  bool rejects_zero_minimum_density = false;
  try
    {
      filter.apply_sensitivity(design, gradient, sensitivity_filtered, 0.0);
    }
  catch (const std::invalid_argument &)
    {
      rejects_zero_minimum_density = true;
    }
  if (std::abs(lhs - rhs) > 1e-12 || !sensitivity_matches ||
      !rejects_zero_minimum_density ||
      !(host_filtered(4) > 0.0) ||
      !std::isfinite(host_filtered_gradient(4)))
    {
      std::cerr << "3D density filter transpose check failed on " << backend
                << ": sensitivity=" << sensitivity_matches
                << " invalid-minimum=" << rejects_zero_minimum_density
                << " transpose-error=" << std::abs(lhs - rhs)
                << " neighborhood=" << host_filtered(4)
                << " gradient=" << host_filtered_gradient(4) << '\n';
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
      std::cerr << "usage: density_filter_3d serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_filter<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_filter<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested density filter backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
