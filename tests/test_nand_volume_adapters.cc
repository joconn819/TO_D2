#include "../Optimizers/NandVolumeAdapters.hpp"
#include "../Optimizers/OptimizerUpdate.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace
{
  template <typename T>
  concept HasResponseConstraintInputs = requires(T value) {
    value.constraint_values;
    value.constraint_gradients;
  };

  template <typename T>
  concept HasActualObjectiveCallback = requires(T value) {
    value.evaluate_actual_objective;
  };

  template <typename T>
  concept HasBinaryTopologyInputs = requires(T value) {
    value.cells_x;
    value.cells_y;
    value.attachment_cells;
  };

  static_assert(!HasResponseConstraintInputs<
                topd2::NandVolumeUpdateProblem<Kokkos::Serial>>);
  static_assert(!HasActualObjectiveCallback<
                topd2::NandVolumeUpdateProblem<Kokkos::Serial>>);
  static_assert(!HasBinaryTopologyInputs<
                topd2::NandVolumeUpdateProblem<Kokkos::Serial>>);

  template <typename ExecutionSpace>
  int check_adapters(const char *backend)
  {
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;
    View design("adapter_design", 4);
    View objective_gradient("adapter_objective_gradient", 4);
    View volume_coefficients("adapter_volume_coefficients", 4);
    View updated("adapter_updated", 4);

    auto host_design = Kokkos::create_mirror_view(design);
    auto host_gradient = Kokkos::create_mirror_view(objective_gradient);
    auto host_volume = Kokkos::create_mirror_view(volume_coefficients);
    for (std::size_t i = 0; i < 4; ++i)
      {
        host_design(i) = 0.5;
        host_gradient(i) = -1.0 - static_cast<double>(i);
        host_volume(i) = 1.0;
      }
    Kokkos::deep_copy(design, host_design);
    Kokkos::deep_copy(objective_gradient, host_gradient);
    Kokkos::deep_copy(volume_coefficients, host_volume);

    topd2::NandVolumeUpdateProblem<ExecutionSpace> problem{
      design, objective_gradient, volume_coefficients, updated};
    const topd2::NandVolumeUpdateOptions options{1.6, 0.2, 0.001, 1.0};

    topd2::OptimalityCriteria<ExecutionSpace> direct_oc;
    topd2::OptimalityCriteria<ExecutionSpace> adapted_oc;
    View direct_oc_updated("direct_oc_updated", 4);
    View adapted_oc_updated("adapted_oc_updated", 4);
    direct_oc.update(design, objective_gradient, volume_coefficients,
                     direct_oc_updated, 1.6, 0.2, 0.001, 1.0);
    problem.updated = adapted_oc_updated;
    topd2::OptimalityCriteriaNandVolumeAdapter{}.update(
      adapted_oc, problem, options);

    const auto host_direct_oc = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), direct_oc_updated);
    const auto host_adapted_oc = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), adapted_oc_updated);
    for (std::size_t i = 0; i < 4; ++i)
      if (host_direct_oc(i) != host_adapted_oc(i))
        {
          std::cerr << "OC adapter changed the direct update on " << backend
                    << '\n';
          return EXIT_FAILURE;
        }

    topd2::OptimalityCriteria<ExecutionSpace> dispatched_oc;
    topd2::MovingAsymptotes<ExecutionSpace> unused_mma;
    View dispatched_oc_updated("dispatched_oc_updated", 4);
    topd2::update_design(
      topd2::OptimizerType::optimality_criteria, dispatched_oc, unused_mma,
      design, objective_gradient, volume_coefficients, dispatched_oc_updated,
      1.6, 0.2, 0.001, 1.0);
    const auto host_dispatched_oc = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), dispatched_oc_updated);
    for (std::size_t i = 0; i < 4; ++i)
      if (host_direct_oc(i) != host_dispatched_oc(i))
        {
          std::cerr << "OC production dispatch changed the adapter result on "
                    << backend << '\n';
          return EXIT_FAILURE;
        }

    topd2::MovingAsymptotes<ExecutionSpace> direct_mma;
    topd2::MovingAsymptotes<ExecutionSpace> adapted_mma;
    View direct_mma_updated("direct_mma_updated", 4);
    View adapted_mma_updated("adapted_mma_updated", 4);
    direct_mma.update(design, objective_gradient, volume_coefficients,
                      direct_mma_updated, 1.6, 0.2, 0.001, 1.0);
    problem.updated = adapted_mma_updated;
    topd2::MovingAsymptotesNandVolumeAdapter{}.update(
      adapted_mma, problem, options);

    const auto host_direct_mma = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), direct_mma_updated);
    const auto host_adapted_mma = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), adapted_mma_updated);
    for (std::size_t i = 0; i < 4; ++i)
      if (host_direct_mma(i) != host_adapted_mma(i))
        {
          std::cerr << "MMA adapter changed the direct update on " << backend
                    << '\n';
          return EXIT_FAILURE;
        }

    topd2::OptimalityCriteria<ExecutionSpace> unused_oc;
    topd2::MovingAsymptotes<ExecutionSpace> dispatched_mma;
    View dispatched_mma_updated("dispatched_mma_updated", 4);
    topd2::update_design(
      topd2::OptimizerType::moving_asymptotes, unused_oc, dispatched_mma,
      design, objective_gradient, volume_coefficients, dispatched_mma_updated,
      1.6, 0.2, 0.001, 1.0);
    const auto host_dispatched_mma = Kokkos::create_mirror_view_and_copy(
      Kokkos::HostSpace(), dispatched_mma_updated);
    for (std::size_t i = 0; i < 4; ++i)
      if (host_direct_mma(i) != host_dispatched_mma(i))
        {
          std::cerr << "MMA production dispatch changed the adapter result on "
                    << backend << '\n';
          return EXIT_FAILURE;
        }

    bool rejected_missing_volume_coefficients = false;
    auto missing_volume = problem;
    missing_volume.volume_coefficients = View{};
    try
      {
        topd2::MovingAsymptotesNandVolumeAdapter{}.update(
          adapted_mma, missing_volume, options);
      }
    catch (const std::invalid_argument &)
      {
        rejected_missing_volume_coefficients = true;
      }

    bool rejected_mismatched_view = false;
    auto mismatched = problem;
    mismatched.objective_gradient = View("short_gradient", 3);
    try
      {
        topd2::OptimalityCriteriaNandVolumeAdapter{}.update(
          adapted_oc, mismatched, options);
      }
    catch (const std::invalid_argument &)
      {
        rejected_mismatched_view = true;
      }

    bool rejected_aliasing_output = false;
    auto aliased = problem;
    aliased.updated = design;
    try
      {
        topd2::OptimalityCriteriaNandVolumeAdapter{}.update(
          adapted_oc, aliased, options);
      }
    catch (const std::invalid_argument &)
      {
        rejected_aliasing_output = true;
      }

    bool rejected_irrelevant_unset_options = false;
    auto missing_option = options;
    missing_option.upper_bound = std::numeric_limits<double>::quiet_NaN();
    try
      {
        topd2::MovingAsymptotesNandVolumeAdapter{}.update(
          adapted_mma, problem, missing_option);
      }
    catch (const std::invalid_argument &)
      {
        rejected_irrelevant_unset_options = true;
      }

    if (!rejected_missing_volume_coefficients || !rejected_mismatched_view ||
        !rejected_aliasing_output || !rejected_irrelevant_unset_options)
      {
        std::cerr << "adapter input validation failed on " << backend << '\n';
        return EXIT_FAILURE;
      }
    return EXIT_SUCCESS;
  }
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: nand_volume_adapters serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_adapters<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_adapters<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "requested adapter backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
