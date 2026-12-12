#include "../Models/Elasticity.hpp"

#include <cmath>
#include <iostream>
#include <string>

int main()
{
  const auto coarse = topd2::solve_elasticity_cantilever(8, 4, 1.0, 0.3, -1.0);
  const auto fine = topd2::solve_elasticity_cantilever(16, 8, 1.0, 0.3, -1.0);
  if (coarse.dofs == 0 || fine.dofs <= coarse.dofs ||
      !std::isfinite(coarse.compliance) || !std::isfinite(fine.compliance) ||
      coarse.compliance <= 0.0 || fine.compliance <= coarse.compliance)
    {
      std::cerr << "invalid cantilever result, coarse compliance "
                << coarse.compliance << ", fine compliance " << fine.compliance
                << '\n';
      return 1;
    }

  const auto generated =
    topd2::solve_elasticity_cantilever(1, 1, 1.0, 0.3, -1.0);
  for (const std::string version : {"v2", "v4"})
    {
      topd2::ElasticityGmshReferenceProblem imported;
      imported.mesh_file = std::string(TO_D2_TEST_SOURCE_DIR) +
        "/fixtures/gmsh/elasticity-cantilever-" + version + ".msh";
      imported.clamp_boundary_physical_id = 1;
      imported.load_boundary_physical_id = 2;
      const auto result = topd2::solve_elasticity_gmsh_reference(imported);
      if (result.dofs != generated.dofs ||
          std::abs(result.compliance - generated.compliance) > 1e-11 ||
          std::abs(result.applied_vertical_force + 1.0) > 1e-12 ||
          result.relative_solve_residual > 1e-10)
        {
          std::cerr << "imported Gmsh elasticity " << version
                    << " disagrees with generated cantilever: dofs "
                    << result.dofs << " vs " << generated.dofs
                    << ", compliance " << result.compliance << " vs "
                    << generated.compliance << ", load "
                    << result.applied_vertical_force << ", residual "
                    << result.relative_solve_residual << '\n';
          return 1;
        }
    }

  topd2::ElasticityGmshReferenceProblem l_bracket;
  l_bracket.mesh_file = std::string(TO_D2_TEST_SOURCE_DIR) +
    "/../cases/meshes/l-bracket-20x20.msh";
  l_bracket.clamp_boundary_physical_id = 1;
  l_bracket.load_boundary_physical_id = 2;
  l_bracket.young_modulus = 70e9;
  l_bracket.poisson_ratio = 0.25;
  l_bracket.vertical_traction = -4e6;
  l_bracket.plane_stress = true;
  const auto l_bracket_result =
    topd2::solve_elasticity_gmsh_reference(l_bracket);
  if (l_bracket_result.dofs != 594 ||
      !std::isfinite(l_bracket_result.compliance) ||
      l_bracket_result.compliance <= 0.0 ||
      std::abs(l_bracket_result.applied_vertical_force + 200000.0) > 1e-7 ||
      l_bracket_result.relative_solve_residual > 1e-10)
    {
      std::cerr << "L-bracket Gmsh import failed its fixed-density smoke: dofs "
                << l_bracket_result.dofs << ", compliance "
                << l_bracket_result.compliance << ", load "
                << l_bracket_result.applied_vertical_force << ", residual "
                << l_bracket_result.relative_solve_residual << '\n';
      return 1;
    }
  return 0;
}
