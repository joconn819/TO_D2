#include "../Models/Heat.hpp"

#include <cmath>
#include <iostream>
#include <string>

namespace
{
  bool has_second_order_l2_convergence(const double coarse,
                                       const double medium,
                                       const double fine)
  {
    return coarse > medium && medium > fine && coarse / medium > 2.8 &&
           medium / fine > 2.8;
  }
}

int main()
{
  const auto coarse = topd2::solve_heat_manufactured_solution(4);
  const auto medium = topd2::solve_heat_manufactured_solution(8);
  const auto fine = topd2::solve_heat_manufactured_solution(16);

  if (!has_second_order_l2_convergence(coarse.l2_error,
                                       medium.l2_error,
                                       fine.l2_error))
    {
      std::cerr << "manufactured heat solution did not converge under refinement\n";
      return 1;
    }

  const auto mixed_result = [](const unsigned int nx, const unsigned int ny) {
    topd2::HeatProblem problem;
    problem.subdivisions_x = nx;
    problem.subdivisions_y = ny;
    problem.source = [](const dealii::Point<2> &) { return -4.0; };
    problem.exact_temperature = [](const dealii::Point<2> &point) {
      return point[0] * point[0] + point[1] * point[1];
    };
    problem.boundaries = {
      {0,
       topd2::HeatBoundaryType::dirichlet,
       [](const dealii::Point<2> &point) { return point[1] * point[1]; }},
      {1, topd2::HeatBoundaryType::flux, [](const dealii::Point<2> &) { return 2.0; }},
      {2, topd2::HeatBoundaryType::insulated, {}},
      {3, topd2::HeatBoundaryType::flux, [](const dealii::Point<2> &) { return 2.0; }}};
    return topd2::solve_heat(problem);
  };
  const auto mixed_coarse = mixed_result(4, 4);
  const auto mixed_medium = mixed_result(8, 8);
  const auto mixed_fine = mixed_result(16, 16);
  if (!has_second_order_l2_convergence(mixed_coarse.l2_error,
                                       mixed_medium.l2_error,
                                       mixed_fine.l2_error))
    {
      std::cerr << "mixed flux/insulated heat solution did not show expected L2 order: "
                << mixed_coarse.l2_error << " -> " << mixed_medium.l2_error
                << " -> " << mixed_fine.l2_error << '\n';
      return 1;
    }

  if (std::abs(mixed_fine.source_integral + 4.0) > 1e-12 ||
      std::abs(mixed_fine.prescribed_boundary_flux - 4.0) > 1e-12)
    {
      std::cerr << "manufactured source or prescribed boundary flux integral is incorrect\n";
      return 1;
    }
  if (!(std::abs(mixed_fine.heat_balance_error) <
        std::abs(mixed_coarse.heat_balance_error)))
    {
      std::cerr << "computed heat balance did not improve under refinement: "
                << mixed_coarse.heat_balance_error << " -> "
                << mixed_fine.heat_balance_error << '\n';
      return 1;
    }

  const auto rectangular = mixed_result(3, 5);
  if (!(std::isfinite(rectangular.l2_error) && rectangular.l2_error > 0.0))
    {
      std::cerr << "rectangular non-power-of-two heat mesh was not solved\n";
      return 1;
    }

  topd2::HeatProblem generated_reference;
  generated_reference.source = [](const dealii::Point<2> &) { return 1.0; };
  generated_reference.boundaries = {
    {0, topd2::HeatBoundaryType::dirichlet,
     [](const dealii::Point<2> &) { return 0.0; }},
    {1, topd2::HeatBoundaryType::insulated, {}},
    {2, topd2::HeatBoundaryType::insulated, {}},
    {3, topd2::HeatBoundaryType::insulated, {}}};
  generated_reference.return_state_solution = true;
  const auto generated_heat = topd2::solve_heat(generated_reference);
  auto imported_reference = generated_reference;
  imported_reference.gmsh_mesh_file =
    std::string(TO_D2_TEST_SOURCE_DIR) + "/fixtures/gmsh/heat-square-v2.msh";
  imported_reference.gmsh_boundary_id_remapping = {
    {1, 0}, {2, 1}, {3, 2}, {4, 3}};
  imported_reference.subdivisions_x = 0;
  imported_reference.subdivisions_y = 0;
  const auto imported_heat = topd2::solve_heat(imported_reference);
  double imported_state_difference = 0.0;
  if (imported_heat.state_solution.size() ==
      generated_heat.state_solution.size())
    for (std::size_t i = 0; i < imported_heat.state_solution.size(); ++i)
      imported_state_difference = std::max(
        imported_state_difference,
        std::abs(imported_heat.state_solution[i] -
                 generated_heat.state_solution[i]));
  if (imported_heat.dofs != generated_heat.dofs ||
      std::abs(imported_heat.compliance - generated_heat.compliance) > 1e-12 ||
      std::abs(imported_heat.source_integral - 1.0) > 1e-12 ||
      imported_state_difference > 1e-12)
    {
      std::cerr << "Gmsh heat solve disagrees with the equivalent generated Q1 mesh: "
                << imported_heat.compliance << " vs "
                << generated_heat.compliance << ", state difference "
                << imported_state_difference << ", source "
                << imported_heat.source_integral << '\n';
      return 1;
    }
  imported_reference.gmsh_mesh_file =
    std::string(TO_D2_TEST_SOURCE_DIR) + "/fixtures/gmsh/heat-square-v4.msh";
  const auto imported_v4_heat = topd2::solve_heat(imported_reference);
  double imported_v4_state_difference = 0.0;
  if (imported_v4_heat.state_solution.size() ==
      generated_heat.state_solution.size())
    for (std::size_t i = 0; i < imported_v4_heat.state_solution.size(); ++i)
      imported_v4_state_difference = std::max(
        imported_v4_state_difference,
        std::abs(imported_v4_heat.state_solution[i] -
                 generated_heat.state_solution[i]));
  if (imported_v4_heat.dofs != generated_heat.dofs ||
      std::abs(imported_v4_heat.compliance - generated_heat.compliance) > 1e-12 ||
      imported_v4_state_difference > 1e-12)
    {
      std::cerr << "Gmsh 4.x heat solve disagrees with generated Q1 mesh: "
                << imported_v4_heat.compliance << " vs "
                << generated_heat.compliance << ", state difference "
                << imported_v4_state_difference << '\n';
      return 1;
    }

  std::cout << "manufactured heat convergence passed: " << coarse.l2_error
            << " -> " << medium.l2_error << " -> " << fine.l2_error << '\n';
  return 0;
}
