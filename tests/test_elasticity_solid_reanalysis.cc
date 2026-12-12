#include "../Models/Elasticity.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

int main()
{
  constexpr unsigned int nx = 8;
  constexpr unsigned int ny = 4;
  const std::vector<unsigned char> full_mask(nx * ny, 1);
  const topd2::ElasticityLoadPatch2D full_edge_patch{0.5, 1.0};
  const topd2::ElasticityLoadPatch2D center_patch{0.5, 0.2};
  const auto solid = topd2::solve_elasticity_solid_mask(
    nx, ny, 2.0, 1.0, full_mask, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::sparse_direct, {}, full_edge_patch);
  const auto reference = topd2::solve_elasticity_cantilever(
    nx, ny, 1.0, 0.3, -1.0);
  const auto localized = topd2::solve_elasticity_solid_mask(
    nx, ny, 2.0, 1.0, full_mask, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::sparse_direct, {}, center_patch);
  const topd2::DomainGeometry2D translated_domain{1.25, -0.75, 2.0, 1.0};
  const auto translated = topd2::solve_elasticity_solid_mask(
    nx, ny, 2.0, 1.0, full_mask, 1.0, 0.3, -1.0,
    topd2::LinearSolverType::sparse_direct, {}, center_patch,
    translated_domain);
  const auto coarse_cut_patch = topd2::solve_elasticity_solid_mask(
    16, 8, 2.0, 1.0, std::vector<unsigned char>(16 * 8, 1), 1.0, 0.3,
    -1.0, topd2::LinearSolverType::sparse_direct, {}, center_patch);
  const auto refined_cut_patch = topd2::solve_elasticity_solid_mask(
    80, 40, 2.0, 1.0, std::vector<unsigned char>(80 * 40, 1), 1.0, 0.3,
    -1.0, topd2::LinearSolverType::sparse_direct, {}, center_patch);

  if (solid.dofs == 0 || solid.retained_cells != nx * ny ||
      !std::isfinite(solid.compliance) || solid.compliance <= 0.0 ||
      !std::isfinite(solid.maximum_displacement) ||
      solid.maximum_displacement <= 0.0 ||
      solid.relative_free_residual > 1e-8 ||
      solid.relative_vertical_force_imbalance > 1e-6 ||
      std::abs(localized.applied_vertical_force + 0.2) > 1e-13 ||
      std::abs(translated.applied_vertical_force + 0.2) > 1e-13 ||
      std::abs(coarse_cut_patch.applied_vertical_force + 0.2) > 1e-13 ||
      std::abs(refined_cut_patch.applied_vertical_force + 0.2) > 1e-13 ||
      std::abs(coarse_cut_patch.applied_vertical_force -
               refined_cut_patch.applied_vertical_force) > 1e-13 ||
      coarse_cut_patch.relative_vertical_force_imbalance > 1e-6 ||
      refined_cut_patch.relative_vertical_force_imbalance > 1e-6 ||
      std::abs(localized.compliance - solid.compliance) < 1e-8 ||
      std::abs(translated.compliance - localized.compliance) >
        1e-10 * localized.compliance ||
      translated.relative_free_residual > 1e-8 ||
      translated.relative_vertical_force_imbalance > 1e-6 ||
      std::abs(solid.compliance - reference.compliance) >
        1e-10 * reference.compliance)
    {
      std::cerr << "invalid full-solid reanalysis: compliance "
                << solid.compliance << ", reference " << reference.compliance
                << ", residual " << solid.relative_free_residual
                << ", force imbalance "
                << solid.relative_vertical_force_imbalance << '\n';
      return 1;
    }

  std::vector<unsigned char> holed_mask(3 * 3, 1);
  holed_mask[4] = 0;
  const auto holed = topd2::solve_elasticity_solid_mask(
    3, 3, 2.0, 1.0, holed_mask, 1.0, 0.3, -1.0);
  if (holed.retained_cells != 8 || !(holed.compliance > 0.0) ||
      !(holed.maximum_displacement > 0.0) ||
      holed.relative_free_residual > 1e-8 ||
      holed.relative_vertical_force_imbalance > 1e-6)
    {
      std::cerr << "invalid perforated solid reanalysis\n";
      return 1;
    }

  try
    {
      const std::vector<unsigned char> empty_mask(nx * ny, 0);
      (void)topd2::solve_elasticity_solid_mask(
        nx, ny, 2.0, 1.0, empty_mask, 1.0, 0.3, -1.0);
      std::cerr << "empty solid mask was accepted\n";
      return 1;
    }
  catch (const std::invalid_argument &)
    {}

  try
    {
      const std::vector<unsigned char> disconnected_mask = {
        1, 0, 1,
      };
      (void)topd2::solve_elasticity_solid_mask(
        3, 1, 2.0, 1.0, disconnected_mask, 1.0, 0.3, -1.0);
      std::cerr << "disconnected solid mask was accepted\n";
      return 1;
    }
  catch (const std::invalid_argument &)
    {}

  return 0;
}
