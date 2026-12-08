#include "../Design/DensityRegularization.hpp"
#include "../Design/DensityFilter.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

template <typename ExecutionSpace>
bool check_regularization_dimension(const char *backend,
                                   const unsigned int nx,
                                   const unsigned int ny,
                                   const unsigned int nz)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  const std::size_t count = static_cast<std::size_t>(nx) * ny * nz;
  const double dx = 0.7;
  const double dy = 0.8;
  const double dz = 0.9;
  const double cell_volume = dx * dy * (nz > 1 ? dz : 1.0);
  std::vector<double> input(count);
  std::vector<double> direction(count);
  for (std::size_t i = 0; i < count; ++i)
    {
      input[i] = 0.18 + 0.64 * static_cast<double>((i * 7 + 3) % 19) / 18.0;
      direction[i] = std::sin(0.43 * static_cast<double>(i + 1));
    }
  Kokkos::View<double *, MemorySpace> density("regularization_density", count);
  Kokkos::View<double *, MemorySpace> gradient("regularization_gradient", count);
  auto host_density = Kokkos::create_mirror_view(density);
  for (std::size_t i = 0; i < count; ++i)
    host_density(i) = input[i];
  Kokkos::deep_copy(density, host_density);

  bool valid = true;
  const std::vector<topd2::DensityRegularizationType> methods = {
    topd2::DensityRegularizationType::gradient,
    topd2::DensityRegularizationType::double_well,
    topd2::DensityRegularizationType::phase_field};
  constexpr double epsilon = 1e-4;
  for (const auto method : methods)
    {
      for (std::size_t i = 0; i < count; ++i)
        host_density(i) = input[i];
      Kokkos::deep_copy(density, host_density);
      topd2::DensityRegularizationOptions options;
      options.type = method;
      options.weight = 0.7;
      options.length_scale = 0.35;
      const double value = topd2::evaluate_density_regularization<ExecutionSpace>(
        density, gradient, nx, ny, nz, dx, dy, dz, cell_volume, options);
      const auto host_gradient = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), gradient);
      double directional_derivative = 0.0;
      for (std::size_t i = 0; i < count; ++i)
        directional_derivative += host_gradient(i) * direction[i];
      auto evaluate_shifted = [&](const double shift) {
        auto host_shifted = Kokkos::create_mirror_view(density);
        for (std::size_t i = 0; i < count; ++i)
          host_shifted(i) = input[i] + shift * direction[i];
        Kokkos::deep_copy(density, host_shifted);
        Kokkos::View<double *, MemorySpace> unused_gradient(
          "unused_regularization_gradient", count);
        return topd2::evaluate_density_regularization<ExecutionSpace>(
          density, unused_gradient, nx, ny, nz, dx, dy, dz,
          cell_volume, options);
      };
      const double finite_difference =
        (evaluate_shifted(epsilon) - evaluate_shifted(-epsilon)) /
        (2.0 * epsilon);
      const bool method_valid = value > 0.0 && std::isfinite(value) &&
        std::abs(directional_derivative - finite_difference) <
          2e-7 * std::max({1.0, std::abs(directional_derivative),
                           std::abs(finite_difference)});
      if (!method_valid)
        std::cerr << "  method=" << static_cast<int>(method)
                  << " value=" << value
                  << " directional=" << directional_derivative
                  << " finite_difference=" << finite_difference << '\n';
      valid = valid && method_valid;
    }
  if (!valid)
    std::cerr << "density regularization derivative failed on " << backend
              << " for " << nx << 'x' << ny << 'x' << nz << '\n';
  return valid;
}

template <typename ExecutionSpace>
bool check_filter_projection_chain(const char *backend)
{
  using MemorySpace = typename ExecutionSpace::memory_space;
  constexpr unsigned int nx = 3;
  constexpr unsigned int ny = 2;
  constexpr std::size_t count = nx * ny;
  constexpr double dx = 0.5;
  constexpr double dy = 0.5;
  constexpr double cell_volume = dx * dy;
  constexpr double beta = 3.0;
  constexpr double threshold = 0.5;
  constexpr double epsilon = 1e-5;
  const std::vector<double> base{0.24, 0.38, 0.52, 0.47, 0.63, 0.78};
  const std::vector<double> direction{0.2, -0.4, 0.1, 0.3, -0.2, 0.15};
  Kokkos::View<double *, MemorySpace> design("regularization_chain_design", count);
  Kokkos::View<double *, MemorySpace> filtered("regularization_chain_filtered", count);
  Kokkos::View<double *, MemorySpace> physical("regularization_chain_physical", count);
  Kokkos::View<double *, MemorySpace> physical_gradient(
    "regularization_chain_physical_gradient", count);
  Kokkos::View<double *, MemorySpace> design_gradient(
    "regularization_chain_design_gradient", count);
  topd2::DensityFilter<ExecutionSpace> filter(nx, ny, dx, dy, 0.8);
  topd2::DensityRegularizationOptions options;
  options.type = topd2::DensityRegularizationType::phase_field;
  options.weight = 0.3;
  options.length_scale = 0.4;
  auto assign_design = [&](const std::vector<double> &values) {
    auto host = Kokkos::create_mirror_view(design);
    for (std::size_t i = 0; i < count; ++i)
      host(i) = values[i];
    Kokkos::deep_copy(design, host);
    filter.apply(design, filtered);
    topd2::apply_smooth_heaviside_projection<ExecutionSpace>(
      filtered, physical, beta, threshold);
  };
  assign_design(base);
  (void)topd2::evaluate_density_regularization_design_gradient<ExecutionSpace>(
    filter, filtered, physical, physical_gradient, design_gradient,
    nx, ny, 1, dx, dy, 1.0, cell_volume, options, false, true, beta,
    threshold);
  const auto host_gradient = Kokkos::create_mirror_view_and_copy(
    Kokkos::HostSpace(), design_gradient);
  double directional_derivative = 0.0;
  for (std::size_t i = 0; i < count; ++i)
    directional_derivative += host_gradient(i) * direction[i];
  auto response = [&](const double shift) {
    auto values = base;
    for (std::size_t i = 0; i < count; ++i)
      values[i] += shift * direction[i];
    assign_design(values);
    Kokkos::View<double *, MemorySpace> scratch(
      "regularization_chain_scratch", count);
    return topd2::evaluate_density_regularization<ExecutionSpace>(
      physical, scratch, nx, ny, 1, dx, dy, 1.0, cell_volume, options);
  };
  const double finite_difference =
    (response(epsilon) - response(-epsilon)) / (2.0 * epsilon);
  const bool valid = std::abs(directional_derivative - finite_difference) <
    3e-6 * std::max({1.0, std::abs(directional_derivative),
                     std::abs(finite_difference)});
  if (!valid)
    std::cerr << "regularization filter/projection chain failed on " << backend
              << ": gradient=" << directional_derivative
              << ", finite difference=" << finite_difference << '\n';
  return valid;
}

template <typename ExecutionSpace>
int check_backend(const char *backend)
{
  return check_regularization_dimension<ExecutionSpace>(backend, 3, 2, 1) &&
         check_regularization_dimension<ExecutionSpace>(backend, 2, 2, 2) &&
         check_filter_projection_chain<ExecutionSpace>(backend) ?
    EXIT_SUCCESS : EXIT_FAILURE;
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: density_regularization serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_backend<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_backend<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested regularization backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
