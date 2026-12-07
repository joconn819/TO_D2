#include "../Design/DensityFilter.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

template <typename ExecutionSpace>
int check_filter(const char *backend)
{
  constexpr int cells = 9;
  topd2::DensityFilter<ExecutionSpace> filter(3, 3, 1.0, 1.0, 1.5);
  using MemorySpace = typename ExecutionSpace::memory_space;
  Kokkos::View<double *, MemorySpace> constant("constant", cells);
  Kokkos::View<double *, MemorySpace> constant_filtered("constant_filtered", cells);
  Kokkos::View<double *, MemorySpace> design("design", cells);
  Kokkos::View<double *, MemorySpace> filtered("filtered", cells);
  Kokkos::View<double *, MemorySpace> gradient("gradient", cells);
  Kokkos::View<double *, MemorySpace> filtered_gradient("filtered_gradient", cells);
  auto h_constant = Kokkos::create_mirror_view(constant);
  auto h_design = Kokkos::create_mirror_view(design);
  auto h_gradient = Kokkos::create_mirror_view(gradient);
  for (int i = 0; i < cells; ++i)
    {
      h_constant(i) = 0.4;
      h_design(i) = i == 4 ? 1.0 : 0.0;
      h_gradient(i) = 0.25 + 0.1 * i;
    }
  Kokkos::deep_copy(constant, h_constant);
  Kokkos::deep_copy(design, h_design);
  Kokkos::deep_copy(gradient, h_gradient);

  filter.apply(constant, constant_filtered);
  filter.apply(design, filtered);
  filter.apply_transpose(gradient, filtered_gradient);
  const auto h_filtered =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), filtered);
  const auto h_filtered_gradient =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), filtered_gradient);
  const auto h_constant_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), constant_filtered);
  const auto h_gradient_copy = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), gradient);
  double output_dot = 0.0;
  double input_dot = 0.0;
  bool constant_preserved = true;
  for (int i = 0; i < cells; ++i)
    {
      output_dot += h_filtered(i) * h_gradient_copy(i);
      input_dot += h_design(i) * h_filtered_gradient(i);
      constant_preserved = constant_preserved &&
                           std::abs(h_constant_filtered(i) - 0.4) < 1e-12;
    }

  if (!constant_preserved || std::abs(output_dot - input_dot) > 1e-12 ||
      !(h_filtered(4) > h_filtered(1) && h_filtered(1) > 0.0) ||
      !std::isfinite(h_filtered_gradient(4)))
    {
      std::cerr << "density filter check failed on " << backend << '\n';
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
      std::cerr << "usage: density_filter serial|cuda\n";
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
