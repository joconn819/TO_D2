#include "../Optimizers/ConnectedBidirectionalEvolution.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

template <typename ExecutionSpace>
int check_connected_beso(const char *backend)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  using View = Kokkos::View<double *, MemorySpace>;
  constexpr unsigned int nx = 10;
  constexpr unsigned int ny = 10;
  constexpr std::size_t n = nx * ny;
  View design("connected_beso_design", n);
  View gradient("connected_beso_gradient", n);
  View cell_volume("connected_beso_cell_volume", n);
  View updated("connected_beso_updated", n);
  auto h_design = Kokkos::create_mirror_view(design);
  auto h_gradient = Kokkos::create_mirror_view(gradient);
  auto h_volume = Kokkos::create_mirror_view(cell_volume);
  for (std::size_t i = 0; i < n; ++i)
    {
      const unsigned int x = static_cast<unsigned int>(i % nx);
      const unsigned int y = static_cast<unsigned int>(i / nx);
      h_design(i) = 1.0;
      h_gradient(i) = -(1.0 + 0.01 * static_cast<double>(i));
      h_volume(i) = 1.0;
      if (x == 0 || (x + 1 == nx && (y == 4 || y == 5)))
        h_gradient(i) = -1e30;
    }
  Kokkos::deep_copy(design, h_design);
  Kokkos::deep_copy(gradient, h_gradient);
  Kokkos::deep_copy(cell_volume, h_volume);

  topd2::ConnectedBidirectionalEvolution<ExecutionSpace> optimizer;
  bool exchanged_after_target = false;
  for (unsigned int iteration = 0; iteration < 40; ++iteration)
    {
      if (iteration == 10)
        {
          for (std::size_t i = 0; i < n; ++i)
            if (h_gradient(i) > -1e20)
              h_gradient(i) = -(1.0 + 0.01 * static_cast<double>(n - 1 - i));
          Kokkos::deep_copy(gradient, h_gradient);
        }
      optimizer.update(design, gradient, cell_volume, updated,
                       80.0, 0.2, 0.0, 1.0, nx, ny);
      const auto h_updated = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), updated);
      std::size_t flips = 0;
      std::size_t solids = 0;
      bool binary = true;
      for (std::size_t i = 0; i < n; ++i)
        {
          binary = binary && (h_updated(i) == 0.0 || h_updated(i) == 1.0);
          flips += h_updated(i) != h_design(i);
          solids += h_updated(i) >= 0.5;
        }
      const std::size_t expected_solids =
        std::max<std::size_t>(80, 100 - 2 * (iteration + 1));
      if (!binary || flips > 2 || solids != expected_solids)
        {
          std::cerr << "BESO_CONNECTED violated binary volume/move gates on "
                    << backend << " at update " << iteration + 1 << ": flips="
                    << flips << " solids=" << solids << '\n';
          return EXIT_FAILURE;
        }
      if (iteration >= 10 && flips > 0)
        exchanged_after_target = true;

      bool attachments_retained = true;
      for (unsigned int y = 0; y < ny; ++y)
        attachments_retained = attachments_retained &&
          h_updated(y * nx) == 1.0;
      attachments_retained = attachments_retained &&
        h_updated(4 * nx + (nx - 1)) == 1.0 &&
        h_updated(5 * nx + (nx - 1)) == 1.0;
      if (!attachments_retained)
        {
          std::cerr << "BESO_CONNECTED removed a mandatory attachment on "
                    << backend << '\n';
          return EXIT_FAILURE;
        }

      std::size_t seed = n;
      for (std::size_t i = 0; i < n; ++i)
        if (h_updated(i) >= 0.5)
          {
            seed = i;
            break;
          }
      std::vector<unsigned char> seen(n, 0);
      std::queue<std::size_t> queue;
      seen[seed] = 1;
      queue.push(seed);
      std::size_t connected_count = 0;
      while (!queue.empty())
        {
          const std::size_t cell = queue.front();
          queue.pop();
          ++connected_count;
          const unsigned int x = static_cast<unsigned int>(cell % nx);
          const unsigned int y = static_cast<unsigned int>(cell / nx);
          const std::size_t neighbors[4] = {
            x > 0 ? cell - 1 : n,
            x + 1 < nx ? cell + 1 : n,
            y > 0 ? cell - nx : n,
            y + 1 < ny ? cell + nx : n};
          for (const auto neighbor : neighbors)
            if (neighbor < n && h_updated(neighbor) >= 0.5 && !seen[neighbor])
              {
                seen[neighbor] = 1;
                queue.push(neighbor);
              }
        }
      if (connected_count != solids)
        {
          std::cerr << "BESO_CONNECTED produced disconnected solids on "
                    << backend << " at update " << iteration + 1 << '\n';
          return EXIT_FAILURE;
        }
      Kokkos::deep_copy(design, updated);
      h_design = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design);
    }

  if (!exchanged_after_target)
    {
      std::cerr << "BESO_CONNECTED did not exchange cells after reaching target volume on "
                << backend << '\n';
      return EXIT_FAILURE;
    }

  bool rejected_bad_dimensions = false;
  try
    {
      optimizer.update(design, gradient, cell_volume, updated,
                       80.0, 0.2, 0.0, 1.0, 9, 10);
    }
  catch (const std::invalid_argument &)
    {
      rejected_bad_dimensions = true;
    }
  if (!rejected_bad_dimensions)
    {
      std::cerr << "BESO_CONNECTED accepted inconsistent grid dimensions on "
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
      std::cerr << "usage: beso_connected serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_connected_beso<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_connected_beso<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested BESO_CONNECTED backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
