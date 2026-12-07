#include "../Design/DensityFilter3D.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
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
  auto host_design = Kokkos::create_mirror_view(design);
  auto host_gradient = Kokkos::create_mirror_view(gradient);
  for (int i = 0; i < cells; ++i)
    {
      host_design(i) = i == 4 ? 1.0 : 0.0;
      host_gradient(i) = 0.25 + 0.1 * i;
    }
  Kokkos::deep_copy(design, host_design);
  Kokkos::deep_copy(gradient, host_gradient);
  filter.apply(design, filtered);
  filter.apply_transpose(gradient, filtered_gradient);
  const auto host_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered);
  const auto host_filtered_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered_gradient);
  double lhs = 0.0;
  double rhs = 0.0;
  for (int i = 0; i < cells; ++i)
    {
      lhs += host_filtered(i) * host_gradient(i);
      rhs += host_design(i) * host_filtered_gradient(i);
    }
  if (std::abs(lhs - rhs) > 1e-12 || !(host_filtered(4) > 0.0) ||
      !std::isfinite(host_filtered_gradient(4)))
    {
      std::cerr << "3D density filter transpose check failed on " << backend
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
