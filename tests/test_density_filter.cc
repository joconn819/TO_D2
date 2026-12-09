#include "../Design/DensityFilter.hpp"
#include "../Design/DensityFilterOnTheFly.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

template <typename ExecutionSpace>
int check_filter(const char *backend)
{
  constexpr int cells = 9;
  topd2::DensityFilter<ExecutionSpace> filter(3, 3, 1.0, 1.0, 1.5);
  const bool stored_neighbor_count = filter.neighbor_count() == 49;
  bool oversized_neighborhood_rejected = false;
  try
    {
      topd2::DensityFilter<ExecutionSpace> oversized(
        50000, 40, 1e-6, 1e-6, 1.0);
    }
  catch (const std::invalid_argument &)
    {
      oversized_neighborhood_rejected = true;
    }
  using MemorySpace = typename ExecutionSpace::memory_space;
  Kokkos::View<double *, MemorySpace> constant("constant", cells);
  Kokkos::View<double *, MemorySpace> constant_filtered("constant_filtered", cells);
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
  auto h_constant = Kokkos::create_mirror_view(constant);
  auto h_design = Kokkos::create_mirror_view(design);
  auto h_gradient = Kokkos::create_mirror_view(gradient);
  for (int i = 0; i < cells; ++i)
    {
      h_constant(i) = 0.4;
      h_design(i) = 0.2 + 0.07 * i;
      h_gradient(i) = 0.25 + 0.1 * i;
    }
  h_design(0) = 0.0;
  Kokkos::deep_copy(constant, h_constant);
  Kokkos::deep_copy(design, h_design);
  Kokkos::deep_copy(gradient, h_gradient);
  auto h_design_times_gradient = Kokkos::create_mirror_view(design_times_gradient);
  for (int i = 0; i < cells; ++i)
    h_design_times_gradient(i) = h_design(i) * h_gradient(i);
  Kokkos::deep_copy(design_times_gradient, h_design_times_gradient);

  filter.apply(constant, constant_filtered);
  Kokkos::View<double *, MemorySpace> bounded_density(
    "bounded_density", cells);
  filter.apply_density(constant, bounded_density, 0.1, 0.9);
  Kokkos::View<double *, MemorySpace> invalid_density(
    "invalid_density", cells);
  auto host_invalid_density = Kokkos::create_mirror_view(constant);
  Kokkos::deep_copy(host_invalid_density, h_constant);
  host_invalid_density(0) = std::numeric_limits<double>::quiet_NaN();
  Kokkos::deep_copy(invalid_density, host_invalid_density);
  bool rejects_nonfinite_density = false;
  try
    {
      filter.apply_density(invalid_density, bounded_density);
    }
  catch (const std::invalid_argument &)
    {
      rejects_nonfinite_density = true;
    }
  host_invalid_density(0) = 1.01;
  Kokkos::deep_copy(invalid_density, host_invalid_density);
  bool rejects_out_of_range_density = false;
  try
    {
      filter.apply_density(invalid_density, bounded_density);
    }
  catch (const std::invalid_argument &)
    {
      rejects_out_of_range_density = true;
    }
  filter.apply(design, filtered);
  filter.apply(design_times_gradient, expected_sensitivity);
  filter.apply_sensitivity(design, gradient, sensitivity_filtered, 1e-6);
  filter.apply_transpose(gradient, filtered_gradient);
  topd2::DensityFilter<ExecutionSpace> identity_filter(
    3, 3, 1.0, 1.0, 0.0);
  const bool identity_neighbor_count = identity_filter.neighbor_count() == 0;
  Kokkos::View<double *, MemorySpace> identity_output("identity_output", cells);
  Kokkos::View<double *, MemorySpace> identity_gradient_output(
    "identity_gradient_output", cells);
  identity_filter.apply(design, identity_output);
  identity_filter.apply_transpose(gradient, identity_gradient_output);
  const auto identity_design = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), identity_output);
  const auto identity_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), identity_gradient_output);
  bool identity_mapping = true;
  for (int i = 0; i < cells; ++i)
    identity_mapping = identity_mapping &&
      std::abs(identity_design(i) - h_design(i)) < 1e-14 &&
      std::abs(identity_gradient(i) - h_gradient(i)) < 1e-14;
  const auto h_filtered =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), filtered);
  const auto h_filtered_gradient =
    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), filtered_gradient);
  const auto h_constant_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), constant_filtered);
  const auto h_bounded_density = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), bounded_density);
  const auto h_gradient_copy = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), gradient);
  const auto h_sensitivity_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), sensitivity_filtered);
  topd2::DensityFilterOnTheFly<ExecutionSpace> on_the_fly_filter(
    3, 3, 1.0, 1.0, 1.5);
  topd2::DensityFilter<ExecutionSpace> selected_on_the_fly_filter(
    3, 3, 1.0, 1.0, 1.5, true);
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
  const auto h_on_the_fly_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), on_the_fly_filtered);
  const auto h_selected_on_the_fly_filtered = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), selected_on_the_fly_filtered);
  const auto h_on_the_fly_transpose = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), on_the_fly_transpose);
  const auto h_on_the_fly_sensitivity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), on_the_fly_sensitivity);
  bool low_storage_matches = on_the_fly_filter.neighbor_count() == 0 &&
    selected_on_the_fly_filter.neighbor_count() == 0 &&
    selected_on_the_fly_filter.uses_on_the_fly_traversal();
  double on_the_fly_output_dot = 0.0;
  double on_the_fly_input_dot = 0.0;
  for (int i = 0; i < cells; ++i)
    {
      low_storage_matches = low_storage_matches &&
        std::abs(h_on_the_fly_filtered(i) - h_filtered(i)) < 1e-13 &&
        std::abs(h_on_the_fly_transpose(i) - h_filtered_gradient(i)) < 1e-13 &&
        std::abs(h_on_the_fly_sensitivity(i) - h_sensitivity_filtered(i)) < 1e-13 &&
        std::abs(h_selected_on_the_fly_filtered(i) - h_filtered(i)) < 1e-13;
      on_the_fly_output_dot += h_on_the_fly_filtered(i) * h_gradient(i);
      on_the_fly_input_dot += h_design(i) * h_on_the_fly_transpose(i);
    }
  low_storage_matches = low_storage_matches &&
    std::abs(on_the_fly_output_dot - on_the_fly_input_dot) < 1e-12;
  const auto h_expected_sensitivity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), expected_sensitivity);
  double output_dot = 0.0;
  double input_dot = 0.0;
  bool constant_preserved = true;
  bool density_bounds_preserved = true;
  bool sensitivity_matches = true;
  for (int i = 0; i < cells; ++i)
    {
      output_dot += h_filtered(i) * h_gradient_copy(i);
      input_dot += h_design(i) * h_filtered_gradient(i);
      constant_preserved = constant_preserved &&
                           std::abs(h_constant_filtered(i) - 0.4) < 1e-12;
      density_bounds_preserved = density_bounds_preserved &&
                                 h_bounded_density(i) >= 0.1 &&
                                 h_bounded_density(i) <= 0.9 &&
                                 std::abs(h_bounded_density(i) - 0.4) < 1e-12;
      sensitivity_matches = sensitivity_matches &&
        std::abs(h_sensitivity_filtered(i) -
                 h_expected_sensitivity(i) / std::max(h_design(i), 1e-6)) <
          1e-10 * std::max(
            1.0, std::abs(h_expected_sensitivity(i) /
                          std::max(h_design(i), 1e-6)));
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

  if (!constant_preserved || !density_bounds_preserved ||
      !rejects_nonfinite_density || !rejects_out_of_range_density ||
      !sensitivity_matches ||
      !identity_mapping ||
      !stored_neighbor_count || !identity_neighbor_count ||
      !oversized_neighborhood_rejected ||
      !low_storage_matches ||
      !rejects_zero_minimum_density ||
      std::abs(output_dot - input_dot) > 1e-12 ||
      !(h_filtered(4) > h_filtered(1) && h_filtered(1) > 0.0) ||
      !std::isfinite(h_filtered_gradient(4)))
    {
      std::cerr << "density filter check failed on " << backend << '\n';
      std::cerr << "constant=" << constant_preserved
                << " density-bounds=" << density_bounds_preserved
                << " nonfinite-rejected=" << rejects_nonfinite_density
                << " out-of-range-rejected=" << rejects_out_of_range_density
                << " sensitivity=" << sensitivity_matches
                << " identity=" << identity_mapping
                << " stored-neighbors=" << filter.neighbor_count()
                << " oversized-rejected=" << oversized_neighborhood_rejected
                << " low-storage-matches=" << low_storage_matches
                << " identity-neighbors=" << identity_filter.neighbor_count()
                << " invalid-minimum=" << rejects_zero_minimum_density
                << " transpose-error=" << std::abs(output_dot - input_dot)
                << " neighborhood=" << h_filtered(4) << ',' << h_filtered(1)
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
