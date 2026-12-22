#include "../Models/Elasticity.hpp"
#include "../Models/ElasticityGmshSolidReanalysis.hpp"

#include <deal.II/grid/grid_in.h>
#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace
{
  bool close(const double a, const double b, const double tolerance)
  {
    return std::abs(a - b) <= tolerance * std::max(1.0, std::abs(b));
  }
}

int main()
{
  Kokkos::ScopeGuard guard;
  using namespace dealii;
  const std::string mesh = std::string(TO_D2_TEST_SOURCE_DIR) +
    "/../cases/meshes/l-bracket-40x40.msh";

  Triangulation<2> triangulation;
  std::ifstream input(mesh);
  if (!input)
    {
      std::cerr << "could not open L-bracket mesh\n";
      return 1;
    }
  GridIn<2> grid_in;
  grid_in.attach_triangulation(triangulation);
  grid_in.read_msh(input);

  topd2::ElasticityGmshSolidReanalysisProblem problem;
  problem.mesh_file = mesh;
  problem.retained_active_cells.assign(triangulation.n_active_cells(), 1);
  problem.clamp_boundary_physical_id = 1;
  problem.load_boundary_physical_id = 2;
  problem.young_modulus = 70e9;
  problem.poisson_ratio = 0.25;
  problem.vertical_resultant = -200e3;
  problem.plane_stress = true;

  topd2::ElasticityGmshReferenceProblem reference_problem;
  reference_problem.mesh_file = mesh;
  reference_problem.clamp_boundary_physical_id = 1;
  reference_problem.load_boundary_physical_id = 2;
  reference_problem.young_modulus = problem.young_modulus;
  reference_problem.poisson_ratio = problem.poisson_ratio;
  reference_problem.vertical_traction = -4e6;
  reference_problem.plane_stress = problem.plane_stress;
  const auto reference =
    topd2::solve_elasticity_gmsh_reference(reference_problem);
  const auto full_solid = topd2::solve_elasticity_gmsh_solid_mask(problem);
  if (full_solid.dofs != reference.dofs ||
      full_solid.retained_cells != triangulation.n_active_cells() ||
      !close(full_solid.compliance, reference.compliance, 1e-9) ||
      !close(full_solid.applied_vertical_force,
             reference.applied_vertical_force, 1e-12) ||
      full_solid.stress_sample_count !=
        4 * triangulation.n_active_cells() ||
      !(full_solid.maximum_sampled_von_mises_stress > 0.0) ||
      full_solid.relative_free_residual > 1e-10 ||
      full_solid.relative_vertical_force_imbalance > 1e-9)
    {
      std::cerr << "all-solid reanalysis differs from Gmsh reference: "
                << "compliance " << full_solid.compliance << " vs "
                << reference.compliance << ", force "
                << full_solid.applied_vertical_force << ", residual "
                << full_solid.relative_free_residual << ", imbalance "
                << full_solid.relative_vertical_force_imbalance << '\n';
      return 1;
    }

  unsigned int removed_cell = triangulation.n_active_cells();
  for (const auto &cell : triangulation.active_cell_iterators())
    {
      bool touches_named_boundary = false;
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary() &&
            (face->boundary_id() == problem.clamp_boundary_physical_id ||
             face->boundary_id() == problem.load_boundary_physical_id))
          touches_named_boundary = true;
      if (!touches_named_boundary)
        {
          removed_cell = cell->active_cell_index();
          break;
        }
    }
  if (removed_cell == triangulation.n_active_cells())
    {
      std::cerr << "fixture has no cell away from named boundaries\n";
      return 1;
    }

  problem.retained_active_cells[removed_cell] = 0;
  const auto reduced_direct =
    topd2::solve_elasticity_gmsh_solid_mask(problem);
  problem.vertical_resultant *= 2.0;
  const auto doubled_load =
    topd2::solve_elasticity_gmsh_solid_mask(problem);
  problem.vertical_resultant /= 2.0;
  if (!close(doubled_load.maximum_sampled_von_mises_stress,
             2.0 * reduced_direct.maximum_sampled_von_mises_stress, 1e-9))
    {
      std::cerr << "sampled stress does not scale with applied load\n";
      return 1;
    }
  problem.solver = topd2::LinearSolverType::cg_jacobi;
  problem.solver_options.relative_tolerance = 1e-11;
  const auto reduced_cg_jacobi =
    topd2::solve_elasticity_gmsh_solid_mask(problem);
  problem.solver = topd2::LinearSolverType::cg_ssor;
  const auto reduced_cg_ssor =
    topd2::solve_elasticity_gmsh_solid_mask(problem);
  if (reduced_direct.retained_cells + 1 != triangulation.n_active_cells() ||
      reduced_direct.dofs != reference.dofs ||
      reduced_direct.stress_sample_count != 4 * reduced_direct.retained_cells ||
      !(reduced_direct.maximum_sampled_von_mises_stress > 0.0) ||
      !std::isfinite(reduced_direct.maximum_displacement) ||
      reduced_direct.maximum_displacement <= 0.0 ||
      !close(reduced_cg_jacobi.compliance, reduced_direct.compliance, 1e-8) ||
      !close(reduced_cg_ssor.compliance, reduced_direct.compliance, 1e-8) ||
      !close(reduced_cg_jacobi.maximum_sampled_von_mises_stress,
             reduced_direct.maximum_sampled_von_mises_stress, 1e-8) ||
      !close(reduced_cg_ssor.maximum_sampled_von_mises_stress,
             reduced_direct.maximum_sampled_von_mises_stress, 1e-8) ||
      reduced_cg_jacobi.relative_free_residual > 1e-8 ||
      reduced_cg_ssor.relative_free_residual > 1e-8 ||
      reduced_cg_jacobi.relative_vertical_force_imbalance > 1e-8 ||
      reduced_cg_ssor.relative_vertical_force_imbalance > 1e-8)
    {
      std::cerr << "reduced solid direct/iterative reanalysis failed: compliance "
                << reduced_direct.compliance << " vs "
                << reduced_cg_jacobi.compliance << " / "
                << reduced_cg_ssor.compliance << ", residual "
                << reduced_cg_jacobi.relative_free_residual << " / "
                << reduced_cg_ssor.relative_free_residual << ", imbalance "
                << reduced_cg_jacobi.relative_vertical_force_imbalance << " / "
                << reduced_cg_ssor.relative_vertical_force_imbalance
                << '\n';
      return 1;
    }
  problem.portable_matrix_free = true;
  try
    {
      topd2::solve_elasticity_gmsh_solid_mask(problem);
      std::cerr << "matrix-free SSOR should be rejected\n";
      return 1;
    }
  catch (const std::invalid_argument &)
    {}
  for (const auto solver : {topd2::LinearSolverType::cg,
                            topd2::LinearSolverType::cg_jacobi})
    {
      problem.solver = solver;
      problem.solver_options.maximum_iterations = 4000;
      problem.solver_options.relative_tolerance = 1e-10;
      const auto result = topd2::solve_elasticity_gmsh_solid_mask(problem);
      if (result.solver_iterations == 0 ||
          !close(result.compliance, reduced_direct.compliance, 1e-8) ||
          !close(result.maximum_sampled_von_mises_stress,
                 reduced_direct.maximum_sampled_von_mises_stress, 1e-8) ||
          result.relative_free_residual > 1e-8 ||
          result.relative_vertical_force_imbalance > 1e-8)
        {
          std::cerr << "matrix-free solid differs from direct reanalysis\n";
          return 1;
        }
    }
  return 0;
}
