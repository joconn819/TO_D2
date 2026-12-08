#include "../Models/Heat.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace
{
  struct KokkosGuard
  {
    ~KokkosGuard()
    {
      if (Kokkos::is_initialized())
        Kokkos::finalize();
    }
  };
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  KokkosGuard kokkos_guard;
  const unsigned int nx = 12;
  const unsigned int ny = 10;
  const std::vector<unsigned char> full_solid(
    static_cast<std::size_t>(nx) * ny, 1);
  const std::vector<unsigned char> full_sink(ny, 1);
  const auto direct = topd2::solve_heat_solid_mask_2d(
    nx, ny, full_solid, full_sink, 1.0, 1.0,
    topd2::LinearSolverType::sparse_direct);
  const auto iterative = topd2::solve_heat_solid_mask_2d(
    nx, ny, full_solid, full_sink, 1.0, 1.0,
    topd2::LinearSolverType::cg_jacobi);
  if (direct.retained_cells != nx * ny ||
      std::abs(direct.generated_heat - 1.0) > 1e-14 ||
      direct.relative_free_residual > 1e-10 ||
      direct.relative_heat_imbalance > 1e-10 ||
      std::abs(direct.thermal_compliance - iterative.thermal_compliance) > 1e-9 ||
      std::abs(direct.sink_heat_rate - 1.0) > 1e-9)
    {
      std::cerr << "2D solid heat direct/iterative balance check failed\n";
      return EXIT_FAILURE;
    }

  std::vector<unsigned char> disconnected(
    static_cast<std::size_t>(nx) * ny, 0);
  for (unsigned int y = 0; y < ny; ++y)
    disconnected[static_cast<std::size_t>(y) * nx] = 1;
  disconnected[static_cast<std::size_t>(ny - 1) * nx + nx - 1] = 1;
  try
    {
      (void)topd2::solve_heat_solid_mask_2d(
        nx, ny, disconnected, full_sink, 1.0, 1.0,
        topd2::LinearSolverType::cg_jacobi);
      std::cerr << "2D solid heat accepted material disconnected from its sink\n";
      return EXIT_FAILURE;
    }
  catch (const std::invalid_argument &)
    {}

  std::vector<unsigned char> missing_sink = full_solid;
  missing_sink[0] = 0;
  try
    {
      (void)topd2::solve_heat_solid_mask_2d(
        nx, ny, missing_sink, full_sink, 1.0, 1.0,
        topd2::LinearSolverType::sparse_direct);
      std::cerr << "2D solid heat accepted a missing sink cell\n";
      return EXIT_FAILURE;
    }
  catch (const std::invalid_argument &)
    {}

  std::cout << "2D solid heat direct/iterative and connectivity checks passed\n";
  return EXIT_SUCCESS;
}
