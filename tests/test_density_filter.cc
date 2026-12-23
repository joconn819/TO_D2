#include "../Design/DensityFilter.hpp"
#include "../Design/DensityFilterOnTheFly.hpp"
#include "../Design/DensityFilterFromPoints.hpp"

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

template <typename ExecutionSpace>
bool check_point_filter()
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  using Point2 = typename topd2::DensityFilterFromPoints<ExecutionSpace, 2>::Point;
  // Six active cells form an L. Cells absent from the re-entrant notch never
  // enter the filter graph.
  const std::vector<Point2> centers = {
    Point2{{0.0, 0.0}}, Point2{{1.0, 0.0}}, Point2{{2.0, 0.0}},
    Point2{{0.0, 1.0}}, Point2{{1.0, 1.0}}, Point2{{0.0, 2.0}}};
  const std::vector<double> measures{1., 2., .5, .75, 3., 1.25};
  topd2::DensityFilterFromPoints<ExecutionSpace, 2> filter(
    centers, measures, 1.1);
  constexpr int count = 6;
  Kokkos::View<double *, MemorySpace> input("point_input", count);
  Kokkos::View<double *, MemorySpace> output("point_output", count);
  Kokkos::View<double *, MemorySpace> gradient("point_gradient", count);
  Kokkos::View<double *, MemorySpace> transposed("point_transpose", count);
  Kokkos::View<double *, MemorySpace> sensitivity("point_sensitivity", count);
  auto host_input = Kokkos::create_mirror_view(input);
  auto host_gradient = Kokkos::create_mirror_view(gradient);
  for (int i = 0; i < count; ++i)
    {
      host_input(i) = 0.2 + 0.1 * i;
      host_gradient(i) = 0.4 - 0.03 * i;
    }
  Kokkos::deep_copy(input, host_input);
  Kokkos::deep_copy(gradient, host_gradient);
  filter.apply(input, output);
  filter.apply_transpose(gradient, transposed);
  filter.apply_sensitivity(input, gradient, sensitivity, 1e-6);
  auto host_output = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), output);
  auto host_transposed = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), transposed);
  const auto host_sensitivity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), sensitivity);
  bool aliased_views_rejected = false;
  try
    {
      filter.apply(input, input);
    }
  catch (const std::invalid_argument &)
    {
      aliased_views_rejected = true;
    }
  double left = 0.0, right = 0.0;
  bool sensitivity_finite = true;
  for (int i = 0; i < count; ++i)
    {
      left += host_output(i) * host_gradient(i);
      right += host_input(i) * host_transposed(i);
      sensitivity_finite = sensitivity_finite && std::isfinite(host_sensitivity(i));
    }

  Kokkos::deep_copy(input, 0.37);
  filter.apply(input, output);
  host_output = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), output);
  bool constant_preserved = true;
  for (int i = 0; i < count; ++i)
    constant_preserved = constant_preserved &&
      std::abs(host_output(i) - 0.37) < 1e-14;

  topd2::DensityFilterFromPoints<ExecutionSpace, 2> identity(
    centers, measures, 0.0);
  identity.apply(input, output);
  auto host_identity = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), output);
  bool identity_preserved = identity.neighbor_count() == 0;
  for (int i = 0; i < count; ++i)
    identity_preserved = identity_preserved &&
      std::abs(host_identity(i) - 0.37) < 1e-14;

  // Nonuniform cell measures change the normalized average as specified.
  using Point1 = typename topd2::DensityFilterFromPoints<ExecutionSpace, 1>::Point;
  topd2::DensityFilterFromPoints<ExecutionSpace, 1> weighted(
    std::vector<Point1>{Point1{{0.0}}, Point1{{0.5}}},
    std::vector<double>{1.0, 3.0}, 1.0);
  Kokkos::View<double *, MemorySpace> weighted_input("weighted_input", 2);
  Kokkos::View<double *, MemorySpace> weighted_output("weighted_output", 2);
  Kokkos::deep_copy(weighted_input, 0.0);
  auto host_weighted_input = Kokkos::create_mirror_view(weighted_input);
  host_weighted_input(0) = 0.0;
  host_weighted_input(1) = 1.0;
  Kokkos::deep_copy(weighted_input, host_weighted_input);
  weighted.apply(weighted_input, weighted_output);
  const auto host_weighted_output = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), weighted_output);

  using Point3 = typename topd2::DensityFilterFromPoints<ExecutionSpace, 3>::Point;
  topd2::DensityFilterFromPoints<ExecutionSpace, 3> volume_filter(
    std::vector<Point3>{Point3{{0.0, 0.0, 0.0}}, Point3{{1.0, 0.0, 0.0}},
                        Point3{{0.0, 0.0, 1.0}}},
    std::vector<double>{1.0, 1.0, 1.0}, 1.1);
  Kokkos::View<double *, MemorySpace> volume_input("volume_input", 3);
  Kokkos::View<double *, MemorySpace> volume_output("volume_output", 3);
  Kokkos::deep_copy(volume_input, 0.63);
  volume_filter.apply(volume_input, volume_output);
  const auto host_volume_output = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), volume_output);
  bool volume_constant_preserved = volume_filter.neighbor_count() == 7;
  for (int i = 0; i < 3; ++i)
    volume_constant_preserved = volume_constant_preserved &&
      std::abs(host_volume_output(i) - 0.63) < 1e-14;

  bool oversized_coordinate_ratio_rejected = false;
  try
    {
      topd2::DensityFilterFromPoints<ExecutionSpace, 1> invalid_geometry(
        std::vector<Point1>{Point1{{1.0}}}, std::vector<double>{1.0}, 1e-30);
    }
  catch (const std::invalid_argument &)
    {
      oversized_coordinate_ratio_rejected = true;
    }

  const bool passed = filter.neighbor_count() < centers.size() * centers.size() &&
    constant_preserved && identity_preserved && sensitivity_finite &&
    aliased_views_rejected &&
    std::abs(left - right) < 1e-12 &&
    std::abs(host_weighted_output(0) - 0.6) < 1e-14 &&
    volume_constant_preserved && oversized_coordinate_ratio_rejected;
  if (!passed)
    std::cerr << "point-filter checks: neighbors=" << filter.neighbor_count()
              << " constant=" << constant_preserved
              << " identity=" << identity_preserved
              << " sensitivity=" << sensitivity_finite
              << " alias-rejected=" << aliased_views_rejected
              << " transpose=" << std::abs(left - right)
              << " weighted=" << host_weighted_output(0)
              << " volume-neighbors=" << volume_filter.neighbor_count()
              << " volume-constant=" << volume_constant_preserved
              << " coordinate-guard=" << oversized_coordinate_ratio_rejected
              << '\n';
  return passed;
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
    if (result == EXIT_SUCCESS)
      {
        const bool point_filter_ok = std::string(argv[1]) == "serial" ?
          check_point_filter<Kokkos::Serial>() :
#if defined(KOKKOS_ENABLE_CUDA)
          check_point_filter<Kokkos::Cuda>();
#else
          false;
#endif
        if (!point_filter_ok)
          {
            std::cerr << "active-cell point density filter check failed on "
                      << argv[1] << '\n';
            result = EXIT_FAILURE;
          }
      }
  }
  Kokkos::finalize();
  return result;
}
