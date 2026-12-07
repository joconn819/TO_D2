#include "../Design/DensityProjection.hpp"
#include "../Design/DensityFilter.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

template <typename ExecutionSpace>
int check_projection(const char *backend)
{
  constexpr double beta = 4.0;
  constexpr double threshold = 0.5;
  constexpr double density = 0.37;
  constexpr double step = 1e-6;
  const auto robust_thresholds =
    topd2::robust_projection_thresholds(0.5, 0.1);
  const bool robust_ordering =
    std::abs(robust_thresholds.eroded - 0.6) < 1e-14 &&
    std::abs(robust_thresholds.intermediate - 0.5) < 1e-14 &&
    std::abs(robust_thresholds.dilated - 0.4) < 1e-14;
  bool rejects_invalid_robust_thresholds = false;
  try
    {
      (void)topd2::robust_projection_thresholds(0.95, 0.1);
    }
  catch (const std::invalid_argument &)
    {
      rejects_invalid_robust_thresholds = true;
    }
  const double robust_density = 0.53;
  const double robust_beta = 6.0;
  const double eroded_density = topd2::smooth_heaviside_projection(
    robust_density, robust_beta, robust_thresholds.eroded);
  const double intermediate_density = topd2::smooth_heaviside_projection(
    robust_density, robust_beta, robust_thresholds.intermediate);
  const double dilated_density = topd2::smooth_heaviside_projection(
    robust_density, robust_beta, robust_thresholds.dilated);
  const bool robust_field_ordering = eroded_density <= intermediate_density &&
                                     intermediate_density <= dilated_density;
  const double robust_fd =
    (topd2::smooth_heaviside_projection(
       robust_density + step, robust_beta, robust_thresholds.eroded) -
     topd2::smooth_heaviside_projection(
       robust_density - step, robust_beta, robust_thresholds.eroded)) /
    (2.0 * step);
  const bool robust_derivative = std::abs(
    robust_fd - topd2::smooth_heaviside_projection_derivative(
                  robust_density, robust_beta, robust_thresholds.eroded)) < 1e-8;
  const double dilated_fd =
    (topd2::smooth_heaviside_projection(
       robust_density + step, robust_beta, robust_thresholds.dilated) -
     topd2::smooth_heaviside_projection(
       robust_density - step, robust_beta, robust_thresholds.dilated)) /
    (2.0 * step);
  const bool dilated_derivative = std::abs(
    dilated_fd - topd2::smooth_heaviside_projection_derivative(
                   robust_density, robust_beta, robust_thresholds.dilated)) < 1e-8;
  const double finite_difference =
    (topd2::smooth_heaviside_projection(density + step, beta, threshold) -
     topd2::smooth_heaviside_projection(density - step, beta, threshold)) /
    (2.0 * step);

  using MemorySpace = typename ExecutionSpace::memory_space;
  Kokkos::View<double *, MemorySpace> density_values("density", 3);
  Kokkos::View<double *, MemorySpace> projected("projected", 3);
  Kokkos::View<double *, MemorySpace> derivative("derivative", 3);
  Kokkos::View<double *, MemorySpace> floor_filtered("floor_filtered", 2);
  Kokkos::View<double *, MemorySpace> floor_projected("floor_projected", 2);
  Kokkos::View<double *, MemorySpace> floor_gradient("floor_gradient", 2);
  auto host_density = Kokkos::create_mirror_view(density_values);
  host_density(0) = 0.0;
  host_density(1) = density;
  host_density(2) = 1.0;
  Kokkos::deep_copy(density_values, host_density);
  Kokkos::parallel_for(
    "smooth_heaviside_projection_test",
    Kokkos::RangePolicy<ExecutionSpace>(0, 3),
    KOKKOS_LAMBDA(const int i) {
      projected(i) = topd2::smooth_heaviside_projection(
        density_values(i), beta, threshold);
      derivative(i) = topd2::smooth_heaviside_projection_derivative(
        density_values(i), beta, threshold);
    });
  ExecutionSpace().fence();
  const auto host_projected = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), projected);
  const auto host_derivative = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), derivative);
  const bool endpoints = std::abs(host_projected(0)) < 1e-14 &&
                        std::abs(host_projected(2) - 1.0) < 1e-14;
  const bool derivative_matches =
    std::abs(host_derivative(1) - finite_difference) < 1e-8;
  auto host_floor_filtered = Kokkos::create_mirror_view(floor_filtered);
  auto host_floor_projected = Kokkos::create_mirror_view(floor_projected);
  auto host_floor_gradient = Kokkos::create_mirror_view(floor_gradient);
  host_floor_filtered(0) = 0.2;
  host_floor_filtered(1) = 0.6;
  host_floor_projected(0) = 0.0005;
  host_floor_projected(1) = 0.2;
  host_floor_gradient(0) = 1.0;
  host_floor_gradient(1) = 1.0;
  Kokkos::deep_copy(floor_filtered, host_floor_filtered);
  Kokkos::deep_copy(floor_projected, host_floor_projected);
  Kokkos::deep_copy(floor_gradient, host_floor_gradient);
  topd2::apply_smooth_heaviside_derivative_with_floor<ExecutionSpace>(
    floor_filtered, floor_projected, floor_gradient, beta, threshold, 0.001);
  const auto host_floor_derivative = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), floor_gradient);
  const bool floor_derivative = std::abs(host_floor_derivative(0)) < 1e-14 &&
    std::abs(host_floor_derivative(1) -
             topd2::smooth_heaviside_projection_derivative(0.6, beta, threshold)) <
      1e-14;
  const bool monotone = host_projected(0) < host_projected(1) &&
                        host_projected(1) < host_projected(2);
  const bool schedule =
    std::abs(topd2::projection_continuation_beta(1.0, 5.0, 4, 0) - 1.0) <
      1e-14 &&
    std::abs(topd2::projection_continuation_beta(1.0, 5.0, 4, 2) - 3.0) <
      1e-14 &&
    std::abs(topd2::projection_continuation_beta(1.0, 5.0, 4, 4) - 5.0) <
      1e-14 &&
    std::abs(topd2::projection_continuation_beta(2.0, 5.0, 0, 0) - 2.0) <
      1e-14;
  Kokkos::View<double *, MemorySpace> design("design", 2);
  Kokkos::View<double *, MemorySpace> volume_gradient("volume_gradient", 2);
  auto host_design = Kokkos::create_mirror_view(design);
  auto host_volume_gradient = Kokkos::create_mirror_view(volume_gradient);
  host_design(0) = 0.2;
  host_design(1) = 0.5;
  host_volume_gradient(0) = 2.0;
  host_volume_gradient(1) = 4.0;
  Kokkos::deep_copy(design, host_design);
  Kokkos::deep_copy(volume_gradient, host_volume_gradient);
  const double linearized_target =
    topd2::projection_linearized_volume_target<ExecutionSpace>(
      design, volume_gradient, 1.0, 1.5);
  const bool linearized_constraint = std::abs(linearized_target - 2.9) < 1e-14;
  Kokkos::View<double *, MemorySpace> original_design("original_design", 4);
  Kokkos::View<double *, MemorySpace> candidate_design("candidate_design", 4);
  Kokkos::View<double *, MemorySpace> filtered_design("filtered_design", 4);
  Kokkos::View<double *, MemorySpace> physical_design("physical_design", 4);
  Kokkos::View<double *, MemorySpace> cell_volumes("cell_volumes", 4);
  auto host_original = Kokkos::create_mirror_view(original_design);
  auto host_candidate = Kokkos::create_mirror_view(candidate_design);
  auto host_cell_volumes = Kokkos::create_mirror_view(cell_volumes);
  for (int i = 0; i < 4; ++i)
    {
      host_original(i) = 0.4;
      host_candidate(i) = 0.4;
      host_cell_volumes(i) = 0.25;
    }
  Kokkos::deep_copy(original_design, host_original);
  Kokkos::deep_copy(candidate_design, host_candidate);
  Kokkos::deep_copy(cell_volumes, host_cell_volumes);
  topd2::DensityFilter<ExecutionSpace> filter(2, 2, 1.0, 1.0, 1.5);
  topd2::correct_projected_design_volume<ExecutionSpace>(
    filter, original_design, candidate_design, filtered_design, physical_design,
    cell_volumes, 0.6, 0.2, 0.001, 1.0, beta, threshold);
  const auto host_physical_design = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), physical_design);
  const auto host_corrected_design = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), candidate_design);
  double corrected_volume = 0.0;
  bool correction_respects_move = true;
  for (int i = 0; i < 4; ++i)
    {
      corrected_volume += host_physical_design(i) * host_cell_volumes(i);
      correction_respects_move = correction_respects_move &&
        std::abs(host_corrected_design(i) - host_original(i)) <= 0.2 + 1e-14;
    }
  const bool volume_correction = std::abs(corrected_volume - 0.6) < 1e-12 &&
                                 correction_respects_move;
  std::vector<double> chain_design_values{0.27, 0.43, 0.58, 0.72};
  const std::vector<double> chain_direction{0.3, -0.2, 0.1, -0.4};
  const std::vector<double> response_weights{0.2, 0.4, 0.1, 0.3};
  Kokkos::View<double *, MemorySpace> chain_design("chain_design", 4);
  Kokkos::View<double *, MemorySpace> chain_filtered("chain_filtered", 4);
  Kokkos::View<double *, MemorySpace> chain_physical("chain_physical", 4);
  Kokkos::View<double *, MemorySpace> chain_gradient("chain_gradient", 4);
  Kokkos::View<double *, MemorySpace> design_gradient("design_gradient", 4);
  Kokkos::View<double *, MemorySpace> chain_weights("chain_weights", 4);
  auto host_chain_design = Kokkos::create_mirror_view(chain_design);
  auto host_chain_weights = Kokkos::create_mirror_view(chain_weights);
  for (int i = 0; i < 4; ++i)
    {
      host_chain_design(i) = chain_design_values[i];
      host_chain_weights(i) = response_weights[i];
    }
  Kokkos::deep_copy(chain_design, host_chain_design);
  Kokkos::deep_copy(chain_weights, host_chain_weights);
  filter.apply(chain_design, chain_filtered);
  topd2::apply_smooth_heaviside_projection<ExecutionSpace>(
    chain_filtered, chain_physical, beta, robust_thresholds.eroded);
  Kokkos::deep_copy(chain_gradient, chain_weights);
  topd2::apply_smooth_heaviside_derivative<ExecutionSpace>(
    chain_filtered, chain_gradient, beta, robust_thresholds.eroded);
  filter.apply_transpose(chain_gradient, design_gradient);
  const auto host_design_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), design_gradient);
  double chain_directional_derivative = 0.0;
  for (int i = 0; i < 4; ++i)
    chain_directional_derivative += host_design_gradient(i) * chain_direction[i];
  auto mapped_response = [&](const std::vector<double> &values,
                             const double response_threshold) {
    auto host_values = Kokkos::create_mirror_view(chain_design);
    for (int i = 0; i < 4; ++i)
      host_values(i) = values[i];
    Kokkos::deep_copy(chain_design, host_values);
    filter.apply(chain_design, chain_filtered);
    topd2::apply_smooth_heaviside_projection<ExecutionSpace>(
      chain_filtered, chain_physical, beta, response_threshold);
    const auto host_values_physical = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), chain_physical);
    double value = 0.0;
    for (int i = 0; i < 4; ++i)
      value += response_weights[i] * host_values_physical(i);
    return value;
  };
  constexpr double chain_step = 1e-6;
  auto chain_plus = chain_design_values;
  auto chain_minus = chain_design_values;
  for (int i = 0; i < 4; ++i)
    {
      chain_plus[i] += chain_step * chain_direction[i];
      chain_minus[i] -= chain_step * chain_direction[i];
    }
  const double chain_finite_difference =
    (mapped_response(chain_plus, robust_thresholds.eroded) -
     mapped_response(chain_minus, robust_thresholds.eroded)) /
    (2.0 * chain_step);
  const bool chain_derivative =
    std::abs(chain_directional_derivative - chain_finite_difference) < 1e-8;
  Kokkos::deep_copy(chain_design, host_chain_design);
  filter.apply(chain_design, chain_filtered);
  Kokkos::deep_copy(chain_gradient, chain_weights);
  topd2::apply_smooth_heaviside_derivative<ExecutionSpace>(
    chain_filtered, chain_gradient, beta, robust_thresholds.dilated);
  filter.apply_transpose(chain_gradient, design_gradient);
  const auto host_robust_volume_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), design_gradient);
  double volume_directional_derivative = 0.0;
  for (int i = 0; i < 4; ++i)
    volume_directional_derivative +=
      host_robust_volume_gradient(i) * chain_direction[i];
  const double volume_finite_difference =
    (mapped_response(chain_plus, robust_thresholds.dilated) -
     mapped_response(chain_minus, robust_thresholds.dilated)) /
    (2.0 * chain_step);
  const bool volume_chain_derivative = std::abs(
    volume_directional_derivative - volume_finite_difference) < 2e-6;
  if (!robust_ordering || !rejects_invalid_robust_thresholds ||
      !robust_field_ordering || !robust_derivative || !dilated_derivative ||
      !endpoints || !derivative_matches || !floor_derivative || !monotone || !schedule ||
      !linearized_constraint || !volume_correction || !chain_derivative ||
      !volume_chain_derivative)
    {
      std::cerr << "density projection failed on " << backend
                << ": endpoints=" << endpoints
                << " robust_thresholds=" << robust_ordering
                << " invalid_threshold_rejected="
                << rejects_invalid_robust_thresholds
                << " robust_fields=" << robust_field_ordering
                << " robust_derivative=" << robust_derivative
                << " dilated_derivative=" << dilated_derivative
                << " derivative=" << derivative_matches
                << " floor_derivative=" << floor_derivative
                << " monotone=" << monotone
                << " schedule=" << schedule
                << " linearized_constraint=" << linearized_constraint
                << " volume_correction=" << volume_correction
                << " chain_derivative=" << chain_derivative << '\n';
      std::cerr << " volume_chain_derivative=" << volume_chain_derivative << '\n';
      std::cerr << " volume gradient/fd=" << volume_directional_derivative << '/'
                << volume_finite_difference << '\n';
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
      std::cerr << "usage: density_projection serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_projection<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_projection<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested projection backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
