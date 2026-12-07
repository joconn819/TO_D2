#include "../Models/Material.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

template <typename ExecutionSpace>
int check_material_law(const char *backend)
{
  constexpr double solid = 1.0;
  constexpr double void_stiffness = 1e-6;
  constexpr double penalty = 3.0;
  constexpr double density = 0.37;
  constexpr double step = 1e-6;
  const double finite_difference =
    (topd2::simp_stiffness(density + step, solid, void_stiffness, penalty) -
     topd2::simp_stiffness(density - step, solid, void_stiffness, penalty)) /
    (2.0 * step);

  using MemorySpace = typename ExecutionSpace::memory_space;
  Kokkos::View<double *, MemorySpace> stiffness("stiffness", 3);
  Kokkos::View<double *, MemorySpace> derivative("derivative", 3);
  Kokkos::parallel_for(
    "simp_material_values",
    Kokkos::RangePolicy<ExecutionSpace>(0, 3),
    KOKKOS_LAMBDA(const int i) {
      const double rho = i == 0 ? 1.0 : (i == 1 ? 0.0 : density);
      stiffness(i) = topd2::simp_stiffness(rho, solid, void_stiffness, penalty);
      derivative(i) =
        topd2::simp_stiffness_derivative(rho, solid, void_stiffness, penalty);
    });
  ExecutionSpace().fence();
  const auto host_stiffness =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), stiffness);
  const auto host_derivative =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), derivative);
  if (std::abs(host_stiffness(0) - solid) > 1e-14 ||
      std::abs(host_stiffness(1) - void_stiffness) > 1e-14 ||
      std::abs(host_derivative(2) - finite_difference) > 1e-8)
    {
      std::cerr << "SIMP check failed on " << backend << '\n';
      return EXIT_FAILURE;
    }
  return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    const bool schedule_ok =
      std::abs(topd2::simp_continuation_penalty(1.0, 3.0, 4, 0) - 1.0) < 1e-14 &&
      std::abs(topd2::simp_continuation_penalty(1.0, 3.0, 4, 2) - 2.0) < 1e-14 &&
      std::abs(topd2::simp_continuation_penalty(1.0, 3.0, 4, 4) - 3.0) < 1e-14 &&
      std::abs(topd2::simp_continuation_penalty(1.0, 3.0, 4, 8) - 3.0) < 1e-14 &&
      std::abs(topd2::simp_continuation_penalty(2.0, 3.0, 0, 0) - 2.0) < 1e-14;
    if (!schedule_ok)
      std::cerr << "SIMP continuation schedule check failed\n";
    if (argc != 2)
      std::cerr << "usage: simp_material serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_material_law<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_material_law<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested SIMP backend is unavailable\n";
    if (!schedule_ok)
      result = EXIT_FAILURE;
  }
  Kokkos::finalize();
  return result;
}
