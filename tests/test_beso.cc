#include "../Optimizers/BidirectionalEvolution.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

template <typename ExecutionSpace>
int check_beso(const char *backend)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  using View = Kokkos::View<double *, MemorySpace>;
  View design("beso_design", 8);
  View objective_gradient("beso_gradient", 8);
  View cell_volume("beso_cell_volume", 8);
  View updated("beso_updated", 8);
  auto h_design = Kokkos::create_mirror_view(design);
  auto h_gradient = Kokkos::create_mirror_view(objective_gradient);
  auto h_volume = Kokkos::create_mirror_view(cell_volume);
  for (std::size_t i = 0; i < 8; ++i)
    {
      h_design(i) = 1.0;
      h_gradient(i) = -8.0 + static_cast<double>(i);
      h_volume(i) = 1.0;
    }
  Kokkos::deep_copy(design, h_design);
  Kokkos::deep_copy(objective_gradient, h_gradient);
  Kokkos::deep_copy(cell_volume, h_volume);

  topd2::BidirectionalEvolution<ExecutionSpace> optimizer;
  optimizer.update(design, objective_gradient, cell_volume, updated,
                   4.0, 1.0, 0.0, 1.0);
  Kokkos::deep_copy(design, updated);
  optimizer.update(design, objective_gradient, cell_volume, updated,
                   4.0, 1.0, 0.0, 1.0);
  auto h_updated = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), updated);
  double volume = 0.0;
  bool binary = true;
  for (std::size_t i = 0; i < 8; ++i)
    {
      volume += h_updated(i) * h_volume(i);
      binary = binary && (h_updated(i) == 0.0 || h_updated(i) == 1.0);
    }
  bool best_cells_retained = true;
  for (std::size_t i = 0; i < 8; ++i)
    best_cells_retained = best_cells_retained &&
      (h_updated(i) == (i < 4 ? 1.0 : 0.0));
  if (!binary || std::abs(volume - 4.0) > 1e-12 || !best_cells_retained)
    {
      std::cerr << "BESO binary ranking or volume update failed on " << backend
                << ": volume=" << volume << '\n';
      return EXIT_FAILURE;
    }

  // Once the target set is reached and the score order is unchanged, the
  // update must be stationary rather than making arbitrary equal-volume swaps.
  optimizer.update(design, objective_gradient, cell_volume, updated,
                   4.0, 1.0, 0.0, 1.0);
  const auto h_stationary =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), updated);
  for (std::size_t i = 0; i < 8; ++i)
    if (h_stationary(i) != h_updated(i))
      {
        std::cerr << "BESO changed a stable ranking on " << backend << '\n';
        return EXIT_FAILURE;
      }

  auto h_nonuniform_volume = Kokkos::create_mirror_view(cell_volume);
  for (std::size_t i = 0; i < 8; ++i)
    h_nonuniform_volume(i) = 1.0;
  h_nonuniform_volume(0) = 2.0;
  Kokkos::deep_copy(cell_volume, h_nonuniform_volume);
  bool rejected_nonuniform_cells = false;
  try
    {
      optimizer.update(design, objective_gradient, cell_volume, updated,
                       4.0, 1.0, 0.0, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      rejected_nonuniform_cells = true;
    }
  if (!rejected_nonuniform_cells)
    {
      std::cerr << "BESO accepted nonuniform cell volumes on " << backend << '\n';
      return EXIT_FAILURE;
    }

  constexpr std::size_t swap_cells = 200;
  View swap_design("beso_swap_design", swap_cells);
  View swap_gradient("beso_swap_gradient", swap_cells);
  View swap_volume("beso_swap_volume", swap_cells);
  View swap_updated("beso_swap_updated", swap_cells);
  auto h_swap_design = Kokkos::create_mirror_view(swap_design);
  auto h_swap_gradient = Kokkos::create_mirror_view(swap_gradient);
  auto h_swap_volume = Kokkos::create_mirror_view(swap_volume);
  for (std::size_t i = 0; i < swap_cells; ++i)
    {
      h_swap_design(i) = i < swap_cells / 2 ? 1.0 : 0.0;
      h_swap_gradient(i) = i < swap_cells / 2 ? -0.1 : -1.0;
      h_swap_volume(i) = 1.0;
    }
  Kokkos::deep_copy(swap_design, h_swap_design);
  Kokkos::deep_copy(swap_gradient, h_swap_gradient);
  Kokkos::deep_copy(swap_volume, h_swap_volume);
  const auto changed_cells = [&](const double maximum_addition_ratio,
                                 const double swap_budget_ratio) {
    topd2::BidirectionalEvolution<ExecutionSpace> swap_optimizer;
    swap_optimizer.update(swap_design, swap_gradient, swap_volume,
                          swap_updated, 100.0, 0.2, 0.0, 1.0, nullptr,
                          maximum_addition_ratio, swap_budget_ratio);
    const auto h_result = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), swap_updated);
    std::size_t changes = 0;
    for (std::size_t i = 0; i < swap_cells; ++i)
      changes += h_result(i) != h_swap_design(i);
    return changes;
  };
  if (changed_cells(-1.0, 0.0) != 4 ||
      changed_cells(0.02, 0.02) != 8 ||
      changed_cells(0.005, 0.02) != 2)
    {
      std::cerr << "BESO did not enforce independent swap and addition budgets on "
                << backend << '\n';
      return EXIT_FAILURE;
    }
  return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
  const auto close_rate = [](const double actual, const double expected) {
    return std::abs(actual - expected) <= 1e-12;
  };
  if (!close_rate(topd2::beso_evolutionary_rate(0.2, 0.005, 0, 10), 0.02) ||
      !close_rate(topd2::beso_evolutionary_rate(0.2, 0.005, 5, 0), 0.02) ||
      !close_rate(topd2::beso_evolutionary_rate(0.2, 0.005, 5, 2), 0.0125) ||
      !close_rate(topd2::beso_evolutionary_rate(0.2, 0.005, 5, 4), 0.005) ||
      !close_rate(topd2::beso_evolutionary_rate(0.008, 0.005, 5, 9), 0.005))
    {
      std::cerr << "BESO rate schedule endpoints or interpolation failed\n";
      return EXIT_FAILURE;
    }
  if (!close_rate(topd2::beso_historical_average(2.0, 0.0, false), 2.0) ||
      !close_rate(topd2::beso_historical_average(6.0, 2.0, true), 4.0) ||
      !close_rate(topd2::beso_historical_average(10.0, 6.0, true), 8.0))
    {
      std::cerr << "BESO must average the current and previous raw sensitivities\n";
      return EXIT_FAILURE;
    }
  if (!close_rate(topd2::beso_next_target_volume(1.0, 0.4, 0.01), 0.99) ||
      !close_rate(topd2::beso_next_target_volume(0.41, 0.4, 0.01), 0.4059) ||
      !close_rate(topd2::beso_next_target_volume(0.399, 0.4, 0.01), 0.4) ||
      topd2::beso_swap_budget(200, 0.2, -1.0, 0.0) != 2 ||
      topd2::beso_swap_budget(200, 0.2, 0.02, 0.01) != 2 ||
      topd2::beso_swap_budget(200, 0.2, 0.02, 0.02) != 4 ||
      topd2::beso_swap_budget(200, 0.2, 0.005, 0.02) != 1)
    {
      std::cerr << "BESO volume, addition, or swap budgets are incorrect\n";
      return EXIT_FAILURE;
    }
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: beso serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_beso<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_beso<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested BESO backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
