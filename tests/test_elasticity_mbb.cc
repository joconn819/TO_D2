#include "../Models/Elasticity.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <numeric>
#include <string>
#include <queue>
#include <vector>

namespace
{
  int run_case(const std::string &backend)
  {
    const bool use_cuda = backend == "cuda";
    const auto full_domain = topd2::solve_elasticity_mbb_full_beam(12, 4, 1.0, 0.3);
    if (full_domain.dofs != 2 * 13 * 5 || full_domain.constrained_dofs != 3 ||
        !std::isfinite(full_domain.compliance) || !(full_domain.compliance > 0.0) ||
        std::abs(full_domain.load_point_x - 1.5) > 1e-12 ||
        std::abs(full_domain.load_point_y - 1.0) > 1e-12 ||
        std::abs(full_domain.applied_vertical_force + 1.0) > 1e-12 ||
        std::abs(full_domain.vertical_support_reaction - 1.0) > 1e-9 ||
        std::abs(full_domain.horizontal_support_reaction) > 1e-9 ||
        full_domain.relative_free_residual > 1e-9)
      {
        std::cerr << "full-domain MBB adaptation equilibrium check failed: dofs="
                  << full_domain.dofs << ", constraints="
                  << full_domain.constrained_dofs << ", compliance="
                  << full_domain.compliance << ", vertical reaction="
                  << full_domain.vertical_support_reaction << ", free residual="
                  << full_domain.relative_free_residual << '\n';
        return EXIT_FAILURE;
      }
    const auto result = topd2::solve_elasticity_mbb_half_beam(12, 4, 1.0, 0.3);
    if (result.dofs != 2 * 13 * 5 || !(result.compliance > 0.0) ||
        !std::isfinite(result.compliance) ||
        std::abs(result.vertical_support_reaction - 1.0) > 1e-9 ||
        result.relative_free_residual > 1e-9)
      {
        std::cerr << "half-MBB equilibrium check failed: dofs=" << result.dofs
                  << ", compliance=" << result.compliance
                  << ", vertical support reaction="
                  << result.vertical_support_reaction
                  << ", free residual=" << result.relative_free_residual << '\n';
        return EXIT_FAILURE;
      }

    const std::vector<unsigned char> full_mask(12 * 4, 1);
    const auto full_solid = topd2::solve_elasticity_mbb_solid_mask(
      12, 4, full_mask, 1.0, 0.3, -1.0);
    const auto full_domain_solid = topd2::solve_elasticity_mbb_solid_mask(
      12, 4, full_mask, 1.0, 0.3, -1.0,
      topd2::LinearSolverType::sparse_direct, {}, 1, 0, true);
    if (full_domain_solid.dofs != 2 * 13 * 5 ||
        full_domain_solid.retained_cells != 48 ||
        !std::isfinite(full_domain_solid.compliance) ||
        !(full_domain_solid.compliance > 0.0) ||
        full_domain_solid.relative_free_residual > 1e-9 ||
        full_domain_solid.relative_vertical_force_imbalance > 1e-9)
      {
        std::cerr << "full-domain MBB solid reanalysis check failed: dofs="
                  << full_domain_solid.dofs << ", compliance="
                  << full_domain_solid.compliance << ", free residual="
                  << full_domain_solid.relative_free_residual << '\n';
        return EXIT_FAILURE;
      }
    const auto full_solid_q2 = topd2::solve_elasticity_mbb_solid_mask(
      12, 4, full_mask, 1.0, 0.3, -1.0,
      topd2::LinearSolverType::sparse_direct, {}, 2);
    const auto full_solid_q2_refined =
      topd2::solve_elasticity_mbb_solid_mask(
        12, 4, full_mask, 1.0, 0.3, -1.0,
        topd2::LinearSolverType::sparse_direct, {}, 2, 1);
    const auto full_solid_q2_refined_level_two =
      topd2::solve_elasticity_mbb_solid_mask(
        12, 4, full_mask, 1.0, 0.3, -1.0,
        topd2::LinearSolverType::sparse_direct, {}, 2, 2);
    bool rejected_q3_solid = false;
    try
      {
        (void)topd2::solve_elasticity_mbb_solid_mask(
          12, 4, full_mask, 1.0, 0.3, -1.0,
          topd2::LinearSolverType::sparse_direct, {}, 3);
      }
    catch (const std::invalid_argument &)
      {
        rejected_q3_solid = true;
      }
    const auto full_solid_refined_level_three =
      topd2::solve_elasticity_mbb_solid_mask(
        12, 4, full_mask, 1.0, 0.3, -1.0,
        topd2::LinearSolverType::sparse_direct, {}, 1, 3);
    const auto full_solid_refined_level_four =
      topd2::solve_elasticity_mbb_solid_mask(
        12, 4, full_mask, 1.0, 0.3, -1.0,
        topd2::LinearSolverType::sparse_direct, {}, 1, 4);
    bool rejected_excessive_solid_refinement = false;
    try
      {
        (void)topd2::solve_elasticity_mbb_solid_mask(
          12, 4, full_mask, 1.0, 0.3, -1.0,
          topd2::LinearSolverType::sparse_direct, {}, 2, 3);
      }
    catch (const std::invalid_argument &)
      {
        rejected_excessive_solid_refinement = true;
      }
    std::vector<unsigned char> perforated_mask = full_mask;
    perforated_mask[2 * 12 + 6] = 0;
    const auto perforated_solid = topd2::solve_elasticity_mbb_solid_mask(
      12, 4, perforated_mask, 1.0, 0.3, -1.0);
    bool rejected_missing_loaded_corner = false;
    auto missing_loaded_corner = full_mask;
    missing_loaded_corner[0] = 0;
    try
      {
        (void)topd2::solve_elasticity_mbb_solid_mask(
          12, 4, missing_loaded_corner, 1.0, 0.3, -1.0);
      }
    catch (const std::invalid_argument &)
      {
        rejected_missing_loaded_corner = true;
      }
    if (full_solid.retained_cells != full_mask.size() ||
        full_solid.dofs != result.dofs ||
        std::abs(full_solid.compliance - result.compliance) > 1e-10 ||
        full_solid.relative_free_residual > 1e-10 ||
        full_solid.relative_vertical_force_imbalance > 1e-10 ||
        full_solid_q2.dofs != 2 * 25 * 9 ||
        full_solid_q2.retained_cells != full_mask.size() ||
        !std::isfinite(full_solid_q2.compliance) ||
        full_solid_q2.relative_free_residual > 1e-10 ||
        full_solid_q2.relative_vertical_force_imbalance > 1e-10 ||
        full_solid_q2_refined.dofs != 2 * 49 * 17 ||
        full_solid_q2_refined.retained_cells != 4 * full_mask.size() ||
        !std::isfinite(full_solid_q2_refined.compliance) ||
        full_solid_q2_refined.relative_free_residual > 1e-10 ||
        full_solid_q2_refined.relative_vertical_force_imbalance > 1e-10 ||
        full_solid_q2_refined_level_two.retained_cells !=
          16 * full_mask.size() ||
        full_solid_q2_refined_level_two.dofs != 2 * 97 * 33 ||
        !std::isfinite(full_solid_q2_refined_level_two.compliance) ||
        full_solid_q2_refined_level_two.relative_free_residual > 1e-10 ||
        full_solid_q2_refined_level_two.relative_vertical_force_imbalance > 1e-10 ||
        full_solid_refined_level_three.retained_cells != 64 * full_mask.size() ||
        full_solid_refined_level_three.dofs != 2 * 97 * 33 ||
        !std::isfinite(full_solid_refined_level_three.compliance) ||
        full_solid_refined_level_three.relative_free_residual > 1e-10 ||
        full_solid_refined_level_three.relative_vertical_force_imbalance > 1e-10 ||
        full_solid_refined_level_four.retained_cells != 256 * full_mask.size() ||
        full_solid_refined_level_four.dofs != 2 * 193 * 65 ||
        !std::isfinite(full_solid_refined_level_four.compliance) ||
        full_solid_refined_level_four.relative_free_residual > 1e-10 ||
        full_solid_refined_level_four.relative_vertical_force_imbalance > 1e-10 ||
        !rejected_q3_solid ||
        !rejected_excessive_solid_refinement ||
        perforated_solid.retained_cells + 1 != full_solid.retained_cells ||
        !(perforated_solid.compliance > full_solid.compliance) ||
        perforated_solid.relative_free_residual > 1e-10 ||
        perforated_solid.relative_vertical_force_imbalance > 1e-10 ||
        !rejected_missing_loaded_corner)
      {
        std::cerr << "half-MBB solid-mask reanalysis failed on " << backend
                  << ": full compliance=" << full_solid.compliance
                  << ", reference compliance=" << result.compliance
                  << ", perforated compliance=" << perforated_solid.compliance
                  << ", missing load rejected="
                  << rejected_missing_loaded_corner << '\n';
        return EXIT_FAILURE;
      }

    const auto optimized = topd2::optimize_elasticity_mbb_half_beam(
      12, 4, 1.0, 0.3, 0.5, 8, 0.4, 0.2, use_cuda);
    const auto sensitivity_optimized =
      topd2::optimize_elasticity_mbb_half_beam(
        12, 4, 1.0, 0.3, 0.5, 8, 0.4, 0.2, use_cuda, -1.0, 3.0,
        1e-3, 0.0, 0.0, topd2::LinearSolverType::sparse_direct, {},
        topd2::OptimizerType::optimality_criteria, true);
    const auto ramp_optimized =
      topd2::optimize_elasticity_mbb_half_beam(
        12, 4, 1.0, 0.3, 0.5, 2, 0.4, 0.2, use_cuda, -1.0, 3.0,
        1e-3, 0.0, 0.0, topd2::LinearSolverType::sparse_direct, {},
        topd2::OptimizerType::optimality_criteria, false, 3.0, 3,
        topd2::MaterialInterpolation::ramp, 0.4, 2.4, 2);
    topd2::SmoothProjectionOptions robust_projection;
    robust_projection.enabled = true;
    robust_projection.robust = true;
    robust_projection.threshold = 0.5;
    robust_projection.threshold_offset = 0.1;
    robust_projection.beta = 2.0;
    robust_projection.beta_final = 2.0;
    const auto robust_optimized = topd2::optimize_elasticity_mbb_half_beam(
      12, 4, 1.0, 0.3, 0.5, 2, 0.4, 0.2, use_cuda, -1.0,
      3.0, 1e-3, 0.0, 1e-3, topd2::LinearSolverType::sparse_direct, {},
      topd2::OptimizerType::optimality_criteria, false, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, robust_projection);
    const double robust_reported_volume = std::accumulate(
      robust_optimized.final_density.begin(), robust_optimized.final_density.end(),
      0.0) / robust_optimized.final_density.size();
    if (!(optimized.final_compliance < optimized.initial_compliance) ||
        std::abs(optimized.final_volume_fraction - 0.5) > 1e-6 ||
        optimized.iterations != 8 || optimized.history.size() != 9 ||
        optimized.linear_solve_history.size() != optimized.history.size() ||
        optimized.linear_solve_history.front().phase != "initial_design" ||
        optimized.linear_solve_history.back().phase != "updated_design" ||
        std::any_of(optimized.linear_solve_history.begin(),
                    optimized.linear_solve_history.end(),
                    [](const auto &solve) {
                      return solve.state_solve.relative_residual > 1e-8;
                    }) ||
        optimized.final_density.size() != 48 ||
        !(sensitivity_optimized.final_compliance <
          sensitivity_optimized.initial_compliance) ||
        std::abs(sensitivity_optimized.final_volume_fraction - 0.5) > 1e-6 ||
        sensitivity_optimized.final_density.size() != 48 ||
        ramp_optimized.history.size() != 3 ||
        ramp_optimized.history.front().material_interpolation != "RAMP" ||
        std::abs(ramp_optimized.history[0].material_parameter - 0.4) > 1e-12 ||
        std::abs(ramp_optimized.history[1].material_parameter - 1.4) > 1e-12 ||
        std::abs(ramp_optimized.history[2].material_parameter - 2.4) > 1e-12 ||
        std::abs(robust_optimized.final_volume_fraction - 0.5) > 1e-6 ||
        robust_reported_volume >= 0.5 - 1e-5)
      {
        std::cerr << "half-MBB optimization failed on " << backend << ": "
                  << optimized.initial_compliance << " -> "
                  << optimized.final_compliance << ", volume "
                  << optimized.final_volume_fraction << '\n';
        return EXIT_FAILURE;
      }

    std::vector<double> density(48);
    std::vector<double> direction(48);
    for (std::size_t i = 0; i < density.size(); ++i)
      {
        density[i] = 0.3 + 0.4 * static_cast<double>((i * 7) % 47) / 47.0;
        direction[i] = std::sin(0.37 * static_cast<double>(i + 1));
      }
    const auto evaluation = topd2::evaluate_elasticity_mbb_compliance(
      12, 4, 1.0, 0.3, density, 0.4, use_cuda);
    double gradient_dot_direction = 0.0;
    for (std::size_t i = 0; i < direction.size(); ++i)
      gradient_dot_direction += evaluation.design_sensitivities[i] * direction[i];
    constexpr double epsilon = 1e-6;
    std::vector<double> plus = density;
    std::vector<double> minus = density;
    for (std::size_t i = 0; i < direction.size(); ++i)
      {
        plus[i] += epsilon * direction[i];
        minus[i] -= epsilon * direction[i];
      }
    const double finite_difference =
      (topd2::evaluate_elasticity_mbb_compliance(
         12, 4, 1.0, 0.3, plus, 0.4, use_cuda).compliance -
       topd2::evaluate_elasticity_mbb_compliance(
         12, 4, 1.0, 0.3, minus, 0.4, use_cuda).compliance) /
      (2.0 * epsilon);
    const double relative_error =
      std::abs(finite_difference - gradient_dot_direction) /
      std::max(1e-12,
               std::max(std::abs(finite_difference),
                        std::abs(gradient_dot_direction)));
    if (relative_error > 5e-5)
      {
        std::cerr << "half-MBB gradient check failed on " << backend
                  << ": finite difference=" << finite_difference
                  << ", gradient=" << gradient_dot_direction
                  << ", relative error=" << relative_error << '\n';
        return EXIT_FAILURE;
      }

    if (backend == "serial")
      {
        const auto reference = topd2::optimize_elasticity_mbb_half_beam(
          60, 20, 1.0, 0.3, 0.5, 500, 0.075, 0.2, false, -1.0,
          3.0, 1e-9, 0.01, 0.0);
        if (reference.iterations == 0 || reference.iterations >= 500 ||
            reference.history.size() != reference.iterations + 1 ||
            std::abs(reference.final_volume_fraction - 0.5) > 1e-6 ||
            reference.history.back().max_design_change > 0.01)
          {
            std::cerr << "DTU 88-line MBB stopping/volume settings failed: iterations="
                      << reference.iterations << ", volume="
                      << reference.final_volume_fraction << ", final change="
                      << reference.history.back().max_design_change << '\n';
            return EXIT_FAILURE;
          }

        constexpr unsigned int nx = 60;
        constexpr unsigned int ny = 20;
        std::vector<unsigned char> threshold_mask(nx * ny, 0);
        for (std::size_t i = 0; i < reference.final_density.size(); ++i)
          threshold_mask[i] = reference.final_density[i] >= 0.5;
        const unsigned int threshold_cells = std::accumulate(
          threshold_mask.begin(), threshold_mask.end(), 0u);
        unsigned int attachment_cells = 0;
        for (const unsigned int corner : {0u, nx * ny - 1})
          if (!threshold_mask[corner])
            {
              threshold_mask[corner] = 1;
              ++attachment_cells;
            }
        std::vector<unsigned char> connected(nx * ny, 0);
        std::queue<unsigned int> pending;
        pending.push(0);
        connected[0] = 1;
        while (!pending.empty())
          {
            const unsigned int cell = pending.front();
            pending.pop();
            const int x = static_cast<int>(cell % nx);
            const int y = static_cast<int>(cell / nx);
            for (const auto &[dx, dy] :
                 {std::pair<int, int>{-1, 0}, {1, 0}, {0, -1}, {0, 1}})
              {
                const int next_x = x + dx;
                const int next_y = y + dy;
                if (next_x < 0 || next_y < 0 || next_x >= static_cast<int>(nx) ||
                    next_y >= static_cast<int>(ny))
                  continue;
                const unsigned int next =
                  static_cast<unsigned int>(next_y) * nx +
                  static_cast<unsigned int>(next_x);
                if (threshold_mask[next] && !connected[next])
                  {
                    connected[next] = 1;
                    pending.push(next);
                  }
              }
          }
        if (!connected.back())
          {
            std::cerr << "thresholded half-MBB misses connection to roller\n";
            return EXIT_FAILURE;
          }
        unsigned int island_cells = 0;
        for (std::size_t i = 0; i < threshold_mask.size(); ++i)
          if (!connected[i] && threshold_mask[i])
            {
              threshold_mask[i] = 0;
              ++island_cells;
            }
        const auto realized = topd2::solve_elasticity_mbb_solid_mask(
          nx, ny, threshold_mask, 1.0, 0.3, -1.0);
        if (realized.retained_cells + island_cells !=
              threshold_cells + attachment_cells ||
            realized.dofs == 0 || !std::isfinite(realized.compliance) ||
            realized.relative_free_residual > 1e-8 ||
            realized.relative_vertical_force_imbalance > 1e-8)
          {
            std::cerr << "thresholded half-MBB solid reanalysis failed: "
                      << "cells=" << realized.retained_cells
                      << ", dofs=" << realized.dofs
                      << ", compliance=" << realized.compliance
                      << ", residual=" << realized.relative_free_residual
                      << ", force imbalance="
                      << realized.relative_vertical_force_imbalance << '\n';
            return EXIT_FAILURE;
          }
        std::cout << std::setprecision(15)
                  << "half-MBB threshold solid: " << realized.retained_cells
                  << " connected cells, " << attachment_cells
                  << " endpoint attachments, " << island_cells
                  << " removed island cells, compliance "
                  << realized.compliance << ", " << realized.dofs
                  << " DoFs, residual " << realized.relative_free_residual
                  << ", force imbalance "
                  << realized.relative_vertical_force_imbalance
                  << ", max displacement " << realized.maximum_displacement
                  << '\n';
      }

    std::cout << "half-MBB mechanics, optimization, and gradient passed on "
              << backend << '\n';
    return EXIT_SUCCESS;
  }
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: elasticity_mbb serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = run_case("serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = run_case("cuda");
#endif
    else
      std::cerr << "requested MBB backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
