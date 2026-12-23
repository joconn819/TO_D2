#include "../Optimizers/ConnectedBidirectionalEvolution.hpp"
#include "../Optimizers/BesoInitialDesign.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

template <typename HostView>
bool has_checkerboard(const HostView &field,
                      const unsigned int nx,
                      const unsigned int ny)
{
  for (unsigned int y = 0; y + 1 < ny; ++y)
    for (unsigned int x = 0; x + 1 < nx; ++x)
      {
        const auto lower_left = field(y * nx + x) >= 0.5;
        const auto lower_right = field(y * nx + x + 1) >= 0.5;
        const auto upper_left = field((y + 1) * nx + x) >= 0.5;
        const auto upper_right = field((y + 1) * nx + x + 1) >= 0.5;
        if (lower_left == upper_right && lower_right == upper_left &&
            lower_left != lower_right)
          return true;
      }
  return false;
}

bool check_seeded_initial_design(const char *backend)
{
  constexpr unsigned int nx = 10;
  constexpr unsigned int ny = 10;
  constexpr double target_volume = 0.4;
  // The two outer faces overlap by only 0.005 each. At 22 cells the
  // clamp, four loaded cells and eight interior path cells exhaust the budget.
  const auto clipped = topd2::make_connected_random_beso_initial_design(
    nx, ny, 0.22, 0.5, 0.21, 17);
  for (unsigned int y = 0; y < ny; ++y)
    if (bool(clipped[y * nx + nx - 1]) != (y >= 3 && y <= 6))
      {
        std::cerr << "seeded BESO lost a partially loaded face on " << backend << '\n';
        return false;
      }
  const auto aligned = topd2::boundary_patch_rows(ny, 0.5, 0.2);
  if (std::count(aligned.begin(), aligned.end(), 1) != 2 || !aligned[4] || !aligned[5])
    return false;
  const auto first = topd2::make_connected_random_beso_initial_design(
    nx, ny, target_volume, 0.5, 0.2, 17);
  const auto repeated = topd2::make_connected_random_beso_initial_design(
    nx, ny, target_volume, 0.5, 0.2, 17);
  const auto alternate = topd2::make_connected_random_beso_initial_design(
    nx, ny, target_volume, 0.5, 0.2, 29);
  if (first != repeated || first == alternate ||
      std::count(first.begin(), first.end(), static_cast<unsigned char>(1)) != 40 ||
      topd2::beso_mask_has_checkerboard(first, nx, ny))
    {
      std::cerr << "seeded BESO initialization is not reproducible, distinct, "
                   "exact-volume, and well-composed on " << backend << '\n';
      return false;
    }
  for (unsigned int y = 0; y < ny; ++y)
    if (!first[static_cast<std::size_t>(y) * nx])
      {
        std::cerr << "seeded BESO initialization removed a clamp cell on "
                  << backend << '\n';
        return false;
      }

  std::vector<unsigned int> load_rows;
  for (unsigned int y = 0; y < ny; ++y)
    if (std::abs((static_cast<double>(y) + 0.5) / ny - 0.5) <= 0.1 + 1e-12)
      load_rows.push_back(y);
  for (const auto y : load_rows)
    if (!first[static_cast<std::size_t>(y) * nx + nx - 1])
      {
        std::cerr << "seeded BESO initialization removed a load attachment on "
                  << backend << '\n';
        return false;
      }

  const auto start = static_cast<std::size_t>(
    std::find(first.begin(), first.end(), static_cast<unsigned char>(1)) -
    first.begin());
  std::vector<unsigned char> visited(first.size(), 0);
  std::queue<std::size_t> queue;
  queue.push(start);
  visited[start] = 1;
  while (!queue.empty())
    {
      const auto cell = queue.front();
      queue.pop();
      const unsigned int x = cell % nx;
      const unsigned int y = cell / nx;
      auto visit = [&](const std::size_t neighbor) {
        if (first[neighbor] && !visited[neighbor])
          {
            visited[neighbor] = 1;
            queue.push(neighbor);
          }
      };
      if (x > 0) visit(cell - 1);
      if (x + 1 < nx) visit(cell + 1);
      if (y > 0) visit(cell - nx);
      if (y + 1 < ny) visit(cell + nx);
    }
  std::size_t reachable_solids = 0;
  for (std::size_t i = 0; i < first.size(); ++i)
    reachable_solids += first[i] && visited[i];
  if (reachable_solids != 40)
    {
      std::cerr << "seeded BESO initialization is disconnected on "
                << backend << '\n';
      return false;
    }
  bool rejected_small_target = false;
  try
    {
      (void)topd2::make_connected_random_beso_initial_design(
        nx, ny, 0.1, 0.5, 0.2, 17);
    }
  catch (const std::invalid_argument &)
    {
      rejected_small_target = true;
    }
  if (!rejected_small_target)
    {
      std::cerr << "seeded BESO initialization accepted an infeasible target on "
                << backend << '\n';
      return false;
    }
  return true;
}

template <typename ExecutionSpace>
int check_connected_beso(const char *backend)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  using View = Kokkos::View<double *, MemorySpace>;
  constexpr unsigned int nx = 10;
  constexpr unsigned int ny = 10;
  constexpr std::size_t n = nx * ny;
  if (!check_seeded_initial_design(backend))
    return EXIT_FAILURE;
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
      if (has_checkerboard(h_updated, nx, ny))
        {
          std::cerr << "BESO_CONNECTED created a non-manifold point contact on "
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

  // Removing the low-ranked middle cell would turn this square into two
  // diagonally touching material cells. There is another legal removal, so
  // topology safety must reject the attractive but non-manifold deletion.
  constexpr unsigned int manifold_nx = 5;
  constexpr unsigned int manifold_ny = 5;
  constexpr std::size_t manifold_n = manifold_nx * manifold_ny;
  View manifold_design("connected_beso_manifold_design", manifold_n);
  View manifold_gradient("connected_beso_manifold_gradient", manifold_n);
  View manifold_volume("connected_beso_manifold_volume", manifold_n);
  View manifold_updated("connected_beso_manifold_updated", manifold_n);
  auto h_manifold_design = Kokkos::create_mirror_view(manifold_design);
  auto h_manifold_gradient = Kokkos::create_mirror_view(manifold_gradient);
  auto h_manifold_volume = Kokkos::create_mirror_view(manifold_volume);
  for (unsigned int y = 0; y < manifold_ny; ++y)
    for (unsigned int x = 0; x < manifold_nx; ++x)
      {
        const auto cell = static_cast<std::size_t>(y) * manifold_nx + x;
        const bool clamp = x == 0;
        const bool load = x == manifold_nx - 1 && y == 2;
        const bool active = clamp || load ||
          (x == 1 && (y == 0 || y == 1)) ||
          (x == 2 && (y == 0 || y == 1 || y == 2)) ||
          (x == 3 && y <= 2);
        h_manifold_design(cell) = active ? 1.0 : 0.0;
        h_manifold_volume(cell) = 1.0;
        h_manifold_gradient(cell) = clamp || load ? -1e30 :
          (cell == 7 ? -0.001 : (active ? -1.0 : -0.01));
      }
  Kokkos::deep_copy(manifold_design, h_manifold_design);
  Kokkos::deep_copy(manifold_gradient, h_manifold_gradient);
  Kokkos::deep_copy(manifold_volume, h_manifold_volume);
  topd2::ConnectedBidirectionalEvolution<ExecutionSpace> manifold_optimizer;
  manifold_optimizer.update(manifold_design, manifold_gradient, manifold_volume,
                            manifold_updated, 13.0, 0.2, 0.0, 1.0,
                            manifold_nx, manifold_ny);
  const auto h_manifold_updated = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), manifold_updated);
  const std::size_t point_contact_candidate = 1 * manifold_nx + 2;
  const std::size_t manifold_solids = static_cast<std::size_t>(std::count_if(
    h_manifold_updated.data(), h_manifold_updated.data() + manifold_n,
    [](const double value) { return value >= 0.5; }));
  if (h_manifold_updated(point_contact_candidate) < 0.5 ||
      manifold_solids != 13 ||
      has_checkerboard(h_manifold_updated, manifold_nx, manifold_ny))
    {
      std::cerr << "BESO_CONNECTED failed to reject a point-contact deletion on "
                << backend << '\n';
      return EXIT_FAILURE;
    }

  // The connected gate must use the same temporally smoothed ranking as the
  // classic proposal. Prime A above B, then reverse only their raw ordering;
  // both remain in the desired target set, so the next connected swap must
  // choose A by its smoothed score rather than B by its raw score.
  View ranking_design("connected_beso_ranking_design", n);
  View ranking_gradient("connected_beso_ranking_gradient", n);
  View ranking_volume("connected_beso_ranking_volume", n);
  View ranking_updated("connected_beso_ranking_updated", n);
  auto h_ranking_design = Kokkos::create_mirror_view(ranking_design);
  auto h_ranking_gradient = Kokkos::create_mirror_view(ranking_gradient);
  auto h_ranking_volume = Kokkos::create_mirror_view(ranking_volume);
  for (std::size_t i = 0; i < n; ++i)
    {
      const unsigned int x = static_cast<unsigned int>(i % nx);
      const unsigned int y = static_cast<unsigned int>(i / nx);
      const bool required = x == 0 || (x + 1 == nx && (y == 4 || y == 5));
      const bool in_initial_design = y < 8 || x == 0;
      const bool low_active_cell = y == 0 && x >= 6;
      h_ranking_design(i) = in_initial_design ? 1.0 : 0.0;
      h_ranking_volume(i) = 1.0;
      h_ranking_gradient(i) = required ? -1e30 :
        (in_initial_design && !low_active_cell ? -10.0 :
         (low_active_cell ? 10.0 : 0.0));
    }
  // Two desirable void frontier cells rank A > B in the initial call.
  constexpr std::size_t candidate_a = 8 * nx + 7;
  constexpr std::size_t candidate_b = 8 * nx + 9;
  h_ranking_gradient(candidate_a) = -100.0;
  h_ranking_gradient(candidate_b) = -90.0;
  Kokkos::deep_copy(ranking_design, h_ranking_design);
  Kokkos::deep_copy(ranking_gradient, h_ranking_gradient);
  Kokkos::deep_copy(ranking_volume, h_ranking_volume);
  topd2::ConnectedBidirectionalEvolution<ExecutionSpace> ranking_optimizer;
  ranking_optimizer.update(ranking_design, ranking_gradient, ranking_volume,
                           ranking_updated, 80.0, 0.2, 0.0, 1.0, nx, ny);
  Kokkos::deep_copy(ranking_design, ranking_updated);

  // Raw ranking now prefers B (81 > 80), while the smoothed ranking remains
  // A (90 > 85.5). The update budget permits exactly one connected swap.
  h_ranking_gradient(candidate_a) = -80.0;
  h_ranking_gradient(candidate_b) = -81.0;
  Kokkos::deep_copy(ranking_gradient, h_ranking_gradient);
  ranking_optimizer.update(ranking_design, ranking_gradient, ranking_volume,
                           ranking_updated, 80.0, 0.2, 0.0, 1.0, nx, ny);
  const auto h_ranking_before = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), ranking_design);
  const auto h_ranking_updated = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), ranking_updated);
  std::size_t ranking_solids = 0;
  std::size_t ranking_flips = 0;
  bool ranking_binary = true;
  for (std::size_t i = 0; i < n; ++i)
    {
      ranking_binary = ranking_binary &&
        (h_ranking_updated(i) == 0.0 || h_ranking_updated(i) == 1.0);
      ranking_solids += h_ranking_updated(i) >= 0.5;
      ranking_flips += h_ranking_updated(i) != h_ranking_before(i);
    }
  bool ranking_attachments = true;
  for (unsigned int y = 0; y < ny; ++y)
    ranking_attachments = ranking_attachments &&
      h_ranking_updated(y * nx) == 1.0;
  ranking_attachments = ranking_attachments &&
    h_ranking_updated(4 * nx + (nx - 1)) == 1.0 &&
    h_ranking_updated(5 * nx + (nx - 1)) == 1.0;

  std::size_t ranking_seed = n;
  for (std::size_t i = 0; i < n; ++i)
    if (h_ranking_updated(i) >= 0.5)
      {
        ranking_seed = i;
        break;
      }
  std::vector<unsigned char> ranking_seen(n, 0);
  std::queue<std::size_t> ranking_queue;
  ranking_seen[ranking_seed] = 1;
  ranking_queue.push(ranking_seed);
  std::size_t ranking_connected_count = 0;
  while (!ranking_queue.empty())
    {
      const std::size_t cell = ranking_queue.front();
      ranking_queue.pop();
      ++ranking_connected_count;
      const unsigned int x = static_cast<unsigned int>(cell % nx);
      const unsigned int y = static_cast<unsigned int>(cell / nx);
      const std::size_t neighbors[4] = {
        x > 0 ? cell - 1 : n,
        x + 1 < nx ? cell + 1 : n,
        y > 0 ? cell - nx : n,
        y + 1 < ny ? cell + nx : n};
      for (const auto neighbor : neighbors)
        if (neighbor < n && h_ranking_updated(neighbor) >= 0.5 &&
            !ranking_seen[neighbor])
          {
            ranking_seen[neighbor] = 1;
            ranking_queue.push(neighbor);
          }
    }
  if (h_ranking_updated(candidate_a) != 1.0 ||
      h_ranking_updated(candidate_b) != 0.0 || !ranking_binary ||
      ranking_solids != 80 || ranking_flips > 2 || !ranking_attachments ||
      ranking_connected_count != ranking_solids)
    {
      std::cerr << "BESO_CONNECTED violated its smoothed ranking or topology gates on "
                << backend << ": solids=" << ranking_solids
                << " flips=" << ranking_flips
                << " connected=" << ranking_connected_count << '\n';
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

  constexpr unsigned int budget_nx = 20;
  constexpr unsigned int budget_ny = 10;
  constexpr std::size_t budget_n = budget_nx * budget_ny;
  View budget_design("connected_beso_budget_design", budget_n);
  View budget_gradient("connected_beso_budget_gradient", budget_n);
  View budget_volume("connected_beso_budget_volume", budget_n);
  View budget_updated("connected_beso_budget_updated", budget_n);
  auto h_budget_design = Kokkos::create_mirror_view(budget_design);
  auto h_budget_gradient = Kokkos::create_mirror_view(budget_gradient);
  auto h_budget_volume = Kokkos::create_mirror_view(budget_volume);
  for (std::size_t i = 0; i < budget_n; ++i)
    {
      const unsigned int x = i % budget_nx;
      const unsigned int y = i / budget_nx;
      const bool required = x == 0 ||
        (x + 1 == budget_nx && (y == 4 || y == 5));
      const bool hole = y == 5 && x >= 8 && x <= 11;
      h_budget_design(i) = hole ? 0.0 : 1.0;
      h_budget_gradient(i) = required ? -1e30 : (hole ? -10.0 : -0.1);
      h_budget_volume(i) = 1.0;
    }
  Kokkos::deep_copy(budget_design, h_budget_design);
  Kokkos::deep_copy(budget_gradient, h_budget_gradient);
  Kokkos::deep_copy(budget_volume, h_budget_volume);
  topd2::ConnectedBidirectionalEvolution<ExecutionSpace> budget_optimizer;
  budget_optimizer.update(budget_design, budget_gradient, budget_volume,
                          budget_updated, 196.0, 0.2, 0.0, 1.0,
                          budget_nx, budget_ny, 0.01, 0.02, 4);
  const auto h_budget_updated = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), budget_updated);
  std::size_t budget_changes = 0;
  std::size_t budget_solids = 0;
  for (std::size_t i = 0; i < budget_n; ++i)
    {
      budget_changes += h_budget_updated(i) != h_budget_design(i);
      budget_solids += h_budget_updated(i) >= 0.5;
    }
  if (budget_changes != 4 || budget_solids != 196)
    {
      std::cerr << "BESO_CONNECTED did not independently cap additions and swaps on "
                << backend << ": changes=" << budget_changes
                << " solids=" << budget_solids << '\n';
      return EXIT_FAILURE;
    }
  if (!budget_optimizer.has_active_swap_tabu())
    {
      std::cerr << "BESO_CONNECTED did not mark swapped cells as temporarily tabu on "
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
