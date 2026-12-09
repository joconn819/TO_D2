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

  // Reanalysis on a translated anisotropic box must preserve normalized
  // source regions and integrate heat over the physical area.
  const topd2::DomainGeometry2D domain{3.0, -2.0, 2.0, 0.5};
  const topd2::HeatSourceRegions centered_source{{
    "center", {{0.25, 0.25, 0.0}}, {{0.75, 0.75, 1.0}}, 2.0}};
  const auto translated = topd2::solve_heat_solid_mask_2d(
    nx, ny, full_solid, full_sink, 1.0, 1.0,
    topd2::LinearSolverType::sparse_direct, {}, centered_source, domain);
  if (std::abs(translated.generated_heat - 1.5) > 1e-12 ||
      std::abs(translated.sink_heat_rate - translated.generated_heat) > 1e-9 ||
      translated.relative_heat_imbalance > 1e-10)
    {
      std::cerr << "translated anisotropic 2D heat domain check failed\n";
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
