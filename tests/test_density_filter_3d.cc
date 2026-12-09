#include "../Design/DensityFilter3D.hpp"
#include "../Design/DensityFilterOnTheFly.hpp"
#include "../Design/DensityProjection.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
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
  const bool stored_neighbor_count = filter.neighbor_count() == 96;
  bool oversized_neighborhood_rejected = false;
  try
    {
      topd2::DensityFilter3D<ExecutionSpace> oversized(
        50000, 40, 1, 1e-6, 1e-6, 1e-6, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      oversized_neighborhood_rejected = true;
    }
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
  topd2::DensityFilter3D<ExecutionSpace> identity_filter(
    nx, ny, nz, 1.0, 1.0, 1.0, 0.0);
  const bool identity_neighbor_count = identity_filter.neighbor_count() == 0;
  Kokkos::View<double *, MemorySpace> identity_output("identity_output", cells);
  Kokkos::View<double *, MemorySpace> identity_gradient_output(
    "identity_gradient_output", cells);
  identity_filter.apply(design, identity_output);
  identity_filter.apply_transpose(gradient, identity_gradient_output);
  const auto host_identity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), identity_output);
  const auto host_identity_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), identity_gradient_output);
  bool identity_mapping = true;
  for (int i = 0; i < cells; ++i)
    identity_mapping = identity_mapping &&
      std::abs(host_identity(i) - host_design(i)) < 1e-14 &&
      std::abs(host_identity_gradient(i) - host_gradient(i)) < 1e-14;
  const auto host_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered);
  const auto host_filtered_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered_gradient);
  const auto host_sensitivity_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), sensitivity_filtered);
  const auto host_expected_sensitivity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), expected_sensitivity);
  topd2::DensityFilterOnTheFly<ExecutionSpace> on_the_fly_filter(
    nx, ny, nz, 1.0, 1.0, 1.0, 1.5);
  topd2::DensityFilter3D<ExecutionSpace> selected_on_the_fly_filter(
    nx, ny, nz, 1.0, 1.0, 1.0, 1.5, true);
  Kokkos::View<double *, MemorySpace> on_the_fly_filtered(
    "on_the_fly_filtered", cells);
  Kokkos::View<double *, MemorySpace> selected_on_the_fly_filtered(
    "selected_on_the_fly_filtered", cells);
  Kokkos::View<double *, MemorySpace> on_the_fly_transpose(
    "on_the_fly_transpose", cells);
  Kokkos::View<double *, MemorySpace> on_the_fly_sensitivity(
    "on_the_fly_sensitivity", cells);
  on_the_fly_filter.apply(design, on_the_fly_filtered);
  selected_on_the_fly_filter.apply(design, selected_on_the_fly_filtered);
  on_the_fly_filter.apply_transpose(gradient, on_the_fly_transpose);
  on_the_fly_filter.apply_sensitivity(
    design, gradient, on_the_fly_sensitivity, 1e-6);
  const auto host_on_the_fly_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), on_the_fly_filtered);
  const auto host_selected_on_the_fly_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), selected_on_the_fly_filtered);
  const auto host_on_the_fly_transpose = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), on_the_fly_transpose);
  const auto host_on_the_fly_sensitivity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), on_the_fly_sensitivity);
  bool low_storage_matches = on_the_fly_filter.neighbor_count() == 0 &&
    selected_on_the_fly_filter.neighbor_count() == 0 &&
    selected_on_the_fly_filter.uses_on_the_fly_traversal();
  double lhs = 0.0;
  double rhs = 0.0;
  double on_the_fly_lhs = 0.0;
  double on_the_fly_rhs = 0.0;
  bool sensitivity_matches = true;
  for (int i = 0; i < cells; ++i)
    {
      lhs += host_filtered(i) * host_gradient(i);
      rhs += host_design(i) * host_filtered_gradient(i);
      low_storage_matches = low_storage_matches &&
        std::abs(host_on_the_fly_filtered(i) - host_filtered(i)) < 1e-13 &&
        std::abs(host_on_the_fly_transpose(i) - host_filtered_gradient(i)) < 1e-13 &&
        std::abs(host_on_the_fly_sensitivity(i) -
                 host_sensitivity_filtered(i)) < 1e-13 &&
        std::abs(host_selected_on_the_fly_filtered(i) -
                 host_filtered(i)) < 1e-13;
      on_the_fly_lhs += host_on_the_fly_filtered(i) * host_gradient(i);
      on_the_fly_rhs += host_design(i) * host_on_the_fly_transpose(i);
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
  Kokkos::deep_copy(design, 1.0);
  filter.apply_density(design, filtered, 1e-3, 1.0);
  const auto host_solid_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered);
  bool solid_density_is_bounded = true;
  bool solid_density_is_preserved = true;
  for (int i = 0; i < cells; ++i)
    {
      solid_density_is_bounded = solid_density_is_bounded &&
        host_solid_filtered(i) <= 1.0;
      solid_density_is_preserved = solid_density_is_preserved &&
        std::abs(host_solid_filtered(i) - 1.0) <= 1e-14;
    }
  Kokkos::deep_copy(design, 1e-3);
  filter.apply_density(design, filtered, 1e-3, 1.0);
  const auto host_void_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), filtered);
  bool void_density_is_bounded = true;
  bool void_density_is_preserved = true;
  for (int i = 0; i < cells; ++i)
    {
      void_density_is_bounded = void_density_is_bounded &&
        host_void_filtered(i) >= 1e-3;
      void_density_is_preserved = void_density_is_preserved &&
        std::abs(host_void_filtered(i) - 1e-3) <= 1e-14;
    }
  auto host_invalid_density = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), design);
  host_invalid_density(0) = std::numeric_limits<double>::quiet_NaN();
  Kokkos::deep_copy(design, host_invalid_density);
  bool rejects_nonfinite_density = false;
  try
    {
      filter.apply_density(design, filtered);
    }
  catch (const std::invalid_argument &)
    {
      rejects_nonfinite_density = true;
    }
  host_invalid_density(0) = 1.01;
  Kokkos::deep_copy(design, host_invalid_density);
  bool rejects_out_of_range_density = false;
  try
    {
      filter.apply_density(design, filtered);
    }
  catch (const std::invalid_argument &)
    {
      rejects_out_of_range_density = true;
    }
  if (std::abs(lhs - rhs) > 1e-12 || !sensitivity_matches ||
      std::abs(on_the_fly_lhs - on_the_fly_rhs) > 1e-12 ||
      !identity_mapping ||
      !stored_neighbor_count || !identity_neighbor_count ||
      !oversized_neighborhood_rejected ||
      !low_storage_matches ||
      !rejects_zero_minimum_density ||
      !rejects_nonfinite_density || !rejects_out_of_range_density ||
      !solid_density_is_bounded || !solid_density_is_preserved ||
      !void_density_is_bounded || !void_density_is_preserved ||
      !(host_filtered(4) > 0.0) ||
      !std::isfinite(host_filtered_gradient(4)))
    {
      std::cerr << "3D density filter transpose check failed on " << backend
                << ": sensitivity=" << sensitivity_matches
                << " identity=" << identity_mapping
                << " stored-neighbors=" << filter.neighbor_count()
                << " oversized-rejected=" << oversized_neighborhood_rejected
                << " low-storage-matches=" << low_storage_matches
                << " identity-neighbors=" << identity_filter.neighbor_count()
                << " invalid-minimum=" << rejects_zero_minimum_density
                << " nonfinite-rejected=" << rejects_nonfinite_density
                << " out-of-range-rejected=" << rejects_out_of_range_density
                << " solid-density-bounded=" << solid_density_is_bounded
                << " solid-density-preserved=" << solid_density_is_preserved
                << " void-density-bounded=" << void_density_is_bounded
                << " void-density-preserved=" << void_density_is_preserved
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
