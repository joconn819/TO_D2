#include "../Models/Heat.hpp"
#include "../Models/DesignMetrics.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <sstream>
#include <utility>
#include <vector>

namespace
{
  template <typename Evaluate>
  double directional_gradient_error(Evaluate &&evaluate,
                                    const std::vector<double> &density,
                                    const std::vector<double> &direction,
                                    const double epsilon)
  {
    const auto base = evaluate(density);
    double predicted = 0.0;
    std::vector<double> plus = density;
    std::vector<double> minus = density;
    for (std::size_t i = 0; i < density.size(); ++i)
      {
        predicted += base.second[i] * direction[i];
        plus[i] += epsilon * direction[i];
        minus[i] -= epsilon * direction[i];
      }
    const double finite_difference =
      (evaluate(plus).first - evaluate(minus).first) / (2.0 * epsilon);
    return std::abs(finite_difference - predicted) /
      std::max({1e-12, std::abs(finite_difference), std::abs(predicted)});
  }

  int run_case(const std::string &backend)
  {
    {
      // Verify the conductivity and source terms of the mean-temperature adjoint.
      topd2::HeatProblem3D dependent;
      dependent.subdivisions_x = 4;
      dependent.subdivisions_y = 3;
      dependent.subdivisions_z = 2;
      dependent.source = [](const dealii::Point<3> &) { return 1.; };
      dependent.boundaries = {
        {0, topd2::HeatBoundaryType::dirichlet,
         [](const dealii::Point<3> &) { return 0.; }},
        {1, topd2::HeatBoundaryType::insulated, {}},
        {2, topd2::HeatBoundaryType::insulated, {}},
        {3, topd2::HeatBoundaryType::insulated, {}},
        {4, topd2::HeatBoundaryType::insulated, {}},
        {5, topd2::HeatBoundaryType::insulated, {}}};
      dependent.mean_temperature_region = {"interior", .25, .75, 0., 1., 0., 1.};
#if defined(KOKKOS_ENABLE_CUDA)
      if (backend == "cuda")
        {
          dependent.operator_representation =
            topd2::LinearOperatorRepresentation::matrix_free_portable;
          dependent.linear_solver = topd2::LinearSolverType::cg_jacobi;
        }
#endif
      const auto dependent_response = [&](const std::vector<double> &rho) {
        auto problem = dependent;
        problem.cell_conductivity.resize(rho.size());
        problem.cell_sources.resize(rho.size());
        for (std::size_t i = 0; i < rho.size(); ++i)
          {
            problem.cell_conductivity[i] = 1. + 499. * std::pow(rho[i], 3);
            problem.cell_sources[i] = 1. - std::pow(rho[i], 3);
          }
        return topd2::solve_heat_3d(problem);
      };
      std::vector<double> rho(24), direction(24);
      for (std::size_t i = 0; i < rho.size(); ++i)
        {
          rho[i] = .3 + .03 * std::cos(i + .5);
          direction[i] = std::sin(i + .7);
        }
      const auto base = dependent_response(rho);
      double prediction = 0.;
      auto plus = rho, minus = rho;
      for (std::size_t i = 0; i < rho.size(); ++i)
        {
          prediction += direction[i] * 3. * rho[i] * rho[i] *
            (499. * base.cell_conductivity_sensitivities[i] -
             base.cell_source_sensitivities[i]);
          plus[i] += 1e-6 * direction[i];
          minus[i] -= 1e-6 * direction[i];
        }
      const double finite_difference = (dependent_response(plus).mean_temperature -
                                        dependent_response(minus).mean_temperature) / 2e-6;
      if (std::abs(finite_difference - prediction) >
          2e-5 * std::max({1e-12, std::abs(finite_difference), std::abs(prediction)}))
        throw std::runtime_error("design-dependent heat source gradient failed");
    }
    topd2::HeatProblem gmsh_flux_reference;
    gmsh_flux_reference.subdivisions_x = 32;
    gmsh_flux_reference.subdivisions_y = 32;
    gmsh_flux_reference.source = [](const dealii::Point<2> &) { return 0.0; };
    gmsh_flux_reference.gmsh_mesh_file =
      std::string(TO_D2_CASES_DIR) + "/heat-l-shaped-32x32.msh";
    gmsh_flux_reference.gmsh_boundary_id_remapping = {
      {3, 1}, {2, 2}, {1, 4}};
    gmsh_flux_reference.boundaries = {
      {0, topd2::HeatBoundaryType::insulated, {}},
      {1, topd2::HeatBoundaryType::insulated, {}},
      {2, topd2::HeatBoundaryType::flux,
       [](const dealii::Point<2> &) { return 100.0; }},
      {3, topd2::HeatBoundaryType::insulated, {}},
      {4, topd2::HeatBoundaryType::dirichlet,
       [](const dealii::Point<2> &) { return 0.0; }}};
    const auto gmsh_flux_coarse = topd2::solve_heat(gmsh_flux_reference);
    auto gmsh_flux_fine_reference = gmsh_flux_reference;
    gmsh_flux_fine_reference.subdivisions_x = 64;
    gmsh_flux_fine_reference.subdivisions_y = 64;
    const auto gmsh_flux_fine =
      topd2::solve_heat(gmsh_flux_fine_reference);
    if (gmsh_flux_coarse.dofs != 833 || gmsh_flux_fine.dofs != 3201 ||
        std::abs(gmsh_flux_fine.source_integral) > 1e-12 ||
        std::abs(gmsh_flux_fine.prescribed_boundary_flux - 50.0) > 1e-10 ||
        gmsh_flux_fine.compliance <= 0.0 ||
        std::abs(gmsh_flux_fine.heat_balance_error) >=
          std::abs(gmsh_flux_coarse.heat_balance_error) ||
        std::abs(gmsh_flux_fine.heat_balance_error) > 50.0 * 5e-5)
      {
        std::cerr << "Gmsh L-shaped boundary-flux reference failed on "
                  << backend << ": flux="
                  << gmsh_flux_fine.prescribed_boundary_flux
                  << ", coarse/fine balance="
                  << gmsh_flux_coarse.heat_balance_error << '/'
                  << gmsh_flux_fine.heat_balance_error
                  << ", compliance=" << gmsh_flux_fine.compliance << '\n';
        return EXIT_FAILURE;
      }

    std::vector<double> independent_conductivity;
    std::vector<double> independent_ks_sensitivity;
    {
      std::ifstream reference_file(
        std::string(TO_D2_TEST_SOURCE_DIR) +
        "/fixtures/heat-l-shaped-ks-reference.csv");
      std::string line;
      if (!reference_file || !std::getline(reference_file, line))
        throw std::runtime_error(
          "cannot read independent L-shaped KS reference fixture");
      std::size_t expected_index = 0;
      while (std::getline(reference_file, line))
        {
          std::istringstream row(line);
          std::string index_text, conductivity_text, sensitivity_text;
          if (!std::getline(row, index_text, ',') ||
              !std::getline(row, conductivity_text, ',') ||
              !std::getline(row, sensitivity_text, ','))
            throw std::runtime_error(
              "malformed independent L-shaped KS reference row");
          if (std::stoul(index_text) != expected_index)
            throw std::runtime_error(
              "independent L-shaped KS cells are not in contiguous order");
          independent_conductivity.push_back(std::stod(conductivity_text));
          independent_ks_sensitivity.push_back(std::stod(sensitivity_text));
          ++expected_index;
        }
    }
    auto gmsh_ks_reference = gmsh_flux_reference;
    gmsh_ks_reference.cell_conductivity = independent_conductivity;
    gmsh_ks_reference.mean_temperature_region = {
      "central-half-internal-adaptation", 0.25, 0.75, 0.25, 0.75,
      "ks_maximum_temperature", 2.0};
    const auto gmsh_ks_result = topd2::solve_heat(gmsh_ks_reference);
#if defined(KOKKOS_ENABLE_CUDA)
    const bool test_portable_heat = backend == "cuda";
#else
    const bool test_portable_heat = backend == "serial";
#endif
    if (test_portable_heat)
      {
        topd2::HeatProblem3D cube;
        cube.subdivisions_x = 4;
        cube.subdivisions_y = 3;
        cube.subdivisions_z = 2;
        cube.source = [](const dealii::Point<3> &p) { return 1. + p[1]; };
        cube.boundaries = {
          {0, topd2::HeatBoundaryType::dirichlet,
           [](const dealii::Point<3> &) { return 0.; }},
          {1, topd2::HeatBoundaryType::insulated, {}},
          {2, topd2::HeatBoundaryType::insulated, {}},
          {3, topd2::HeatBoundaryType::insulated, {}},
          {4, topd2::HeatBoundaryType::insulated, {}},
          {5, topd2::HeatBoundaryType::insulated, {}}};
        cube.mean_temperature_region = {
          "hot", 0.25, 0.75, 0., 1., 0., 1.};
        for (unsigned int i = 0; i < 24; ++i)
          cube.cell_conductivity.push_back(0.3 + 0.02*i);
        const auto cube_reference = topd2::solve_heat_3d(cube);
        cube.operator_representation =
          topd2::LinearOperatorRepresentation::matrix_free_portable;
        cube.linear_solver = topd2::LinearSolverType::cg_jacobi;
        const auto cube_portable = topd2::solve_heat_3d(cube);
        const auto cube_gap = [](double a, double b) {
          return std::abs(a-b)/std::max(1., std::abs(b));
        };
        double cube_energy_gap = 0., cube_sensitivity_gap = 0.;
        for (unsigned int i = 0; i < 24; ++i)
          {
            cube_energy_gap = std::max(cube_energy_gap, cube_gap(
              cube_portable.cell_gradient_energy[i], cube_reference.cell_gradient_energy[i]));
            cube_sensitivity_gap = std::max(cube_sensitivity_gap, cube_gap(
              cube_portable.cell_conductivity_sensitivities[i],
              cube_reference.cell_conductivity_sensitivities[i]));
          }
        const double cube_objective_gap = cube_gap(cube_portable.compliance, cube_reference.compliance);
        const double cube_response_gap = cube_gap(cube_portable.mean_temperature, cube_reference.mean_temperature);
        if (cube_objective_gap > 1e-7 || cube_response_gap > 1e-7 ||
            cube_energy_gap > 1e-6 || cube_sensitivity_gap > 1e-6 ||
            cube_portable.state_solve_diagnostics.relative_residual > 1e-10 ||
            cube_portable.adjoint_solve_diagnostics.relative_residual > 1e-10)
          throw std::runtime_error("portable 3D heat response mismatch");
        std::cout << "portable_heat_3d_compliance_gap=" << cube_objective_gap
                  << " portable_heat_3d_response_gap=" << cube_response_gap
                  << " portable_heat_3d_energy_gap=" << cube_energy_gap
                  << " portable_heat_3d_sensitivity_gap=" << cube_sensitivity_gap
                  << " portable_heat_3d_residual="
                  << cube_portable.state_solve_diagnostics.relative_residual << '\n';
        auto portable_problem = gmsh_ks_reference;
        portable_problem.operator_representation =
          topd2::LinearOperatorRepresentation::matrix_free_portable;
        portable_problem.linear_solver = topd2::LinearSolverType::cg_jacobi;
        portable_problem.linear_solver_options.maximum_iterations = 10000;
        const auto portable = topd2::solve_heat(portable_problem);
        const auto gap = [](double a, double b) {
          return std::abs(a-b)/std::max(1., std::abs(b));
        };
        double energy_gap = 0., sensitivity_gap = 0.;
        for (unsigned int i = 0; i < gmsh_ks_result.cell_gradient_energy.size(); ++i)
          {
            energy_gap = std::max(energy_gap, gap(portable.cell_gradient_energy[i],
                                                 gmsh_ks_result.cell_gradient_energy[i]));
            sensitivity_gap = std::max(sensitivity_gap,
              gap(portable.cell_conductivity_sensitivities[i],
                  gmsh_ks_result.cell_conductivity_sensitivities[i]));
          }
        if (gap(portable.compliance, gmsh_ks_result.compliance) > 1e-7 ||
            gap(portable.ks_maximum_temperature, gmsh_ks_result.ks_maximum_temperature) > 1e-7 ||
            energy_gap > 1e-6 || sensitivity_gap > 1e-6 ||
            portable.state_solve_diagnostics.relative_residual > 1e-10 ||
            portable.adjoint_solve_diagnostics.relative_residual > 1e-10)
          throw std::runtime_error("portable imported heat response mismatch");
        std::cout << "portable_heat_compliance_gap="
                  << gap(portable.compliance, gmsh_ks_result.compliance)
                  << " portable_heat_ks_gap="
                  << gap(portable.ks_maximum_temperature, gmsh_ks_result.ks_maximum_temperature)
                  << " portable_heat_energy_gap=" << energy_gap
                  << " portable_heat_sensitivity_gap=" << sensitivity_gap
                  << " portable_heat_residual="
                  << portable.state_solve_diagnostics.relative_residual << '\n';
      }
    double maximum_sensitivity_error = 0.0;
    double sensitivity_error_squared = 0.0;
    double reference_sensitivity_squared = 0.0;
    if (gmsh_ks_result.cell_conductivity_sensitivities.size() !=
          independent_ks_sensitivity.size())
      throw std::runtime_error(
        "imported L-shaped KS sensitivity count differs from its reference");
    for (std::size_t cell = 0;
         cell < independent_ks_sensitivity.size(); ++cell)
      {
        const double error =
          gmsh_ks_result.cell_conductivity_sensitivities[cell] -
          independent_ks_sensitivity[cell];
        maximum_sensitivity_error =
          std::max(maximum_sensitivity_error, std::abs(error));
        sensitivity_error_squared += error * error;
        reference_sensitivity_squared +=
          independent_ks_sensitivity[cell] * independent_ks_sensitivity[cell];
      }
    const double relative_sensitivity_error = std::sqrt(
      sensitivity_error_squared /
      std::max(1e-30, reference_sensitivity_squared));
    const double ks_reference_error = std::abs(
      gmsh_ks_result.ks_maximum_temperature - 273.7588008931056);
    std::cout << "Independent L-shaped KS reference on " << backend
              << ": response absolute error=" << ks_reference_error
              << ", maximum conductivity-gradient error="
              << maximum_sensitivity_error
              << ", relative gradient L2 error="
              << relative_sensitivity_error << '\n';
    if (ks_reference_error > 2e-6 ||
        maximum_sensitivity_error > 2e-6 ||
        relative_sensitivity_error > 2e-8)
      {
        std::cerr << "independent imported L-shaped KS value/sensitivity "
                     "reference failed on " << backend
                  << ": value=" << gmsh_ks_result.ks_maximum_temperature
                  << ", max sensitivity error=" << maximum_sensitivity_error
                  << ", relative sensitivity error="
                  << relative_sensitivity_error << '\n';
        return EXIT_FAILURE;
      }

    topd2::HeatProblem unsupported_heat_solver;
    unsupported_heat_solver.subdivisions_x = 4;
    unsupported_heat_solver.subdivisions_y = 3;
    unsupported_heat_solver.source = [](const dealii::Point<2> &) {
      return 1.0;
    };
    for (unsigned int boundary_id = 0; boundary_id < 4; ++boundary_id)
      unsupported_heat_solver.boundaries.push_back(
        {boundary_id,
         boundary_id == 0 ? topd2::HeatBoundaryType::dirichlet :
                            topd2::HeatBoundaryType::insulated,
         [](const dealii::Point<2> &) { return 0.0; }});
    unsupported_heat_solver.linear_solver = topd2::LinearSolverType::cg_mg;
    unsupported_heat_solver.operator_representation =
      topd2::LinearOperatorRepresentation::matrix_free;
    bool rejects_matrix_free_cgmg = false;
    try
      {
        (void)topd2::solve_heat(unsupported_heat_solver);
      }
    catch (const std::invalid_argument &error)
      {
        rejects_matrix_free_cgmg =
          std::string(error.what()).find("CGMG") != std::string::npos;
      }
    if (!rejects_matrix_free_cgmg)
      {
        std::cerr << "generic matrix-free heat did not reject CGMG on "
                  << backend << '\n';
        return EXIT_FAILURE;
      }

    topd2::HeatProblem direct_heat_reference;
    direct_heat_reference.subdivisions_x = 16;
    direct_heat_reference.subdivisions_y = 8;
    direct_heat_reference.source = [](const dealii::Point<2> &) {
      return 1.0;
    };
    for (unsigned int boundary_id = 0; boundary_id < 4; ++boundary_id)
      direct_heat_reference.boundaries.push_back(
        {boundary_id,
         topd2::HeatBoundaryType::insulated,
         [](const dealii::Point<2> &) { return 0.0; }});
    direct_heat_reference.boundaries.push_back(
      {4, topd2::HeatBoundaryType::dirichlet,
       [](const dealii::Point<2> &) { return 0.0; }});
    direct_heat_reference.boundary_id_selector =
      [](const dealii::Point<2> &point, const unsigned int geometric_id) {
        return geometric_id == 0 && point[1] >= 0.4 && point[1] <= 0.6 ?
          4u : geometric_id;
      };
    direct_heat_reference.cell_conductivity.resize(16 * 8);
    for (unsigned int y = 0; y < 8; ++y)
      for (unsigned int x = 0; x < 16; ++x)
        direct_heat_reference.cell_conductivity[y * 16 + x] =
          0.5 + 0.2 * ((x + 2 * y) % 7);
    direct_heat_reference.mean_temperature_region =
      {"interior", 0.1, 0.9, 0.2, 0.8};
    const auto direct_heat = topd2::solve_heat(direct_heat_reference);
    auto mg_heat_case = direct_heat_reference;
    mg_heat_case.linear_solver = topd2::LinearSolverType::cg;
    mg_heat_case.operator_representation =
      topd2::LinearOperatorRepresentation::matrix_free;
    mg_heat_case.linear_solver_options.relative_tolerance = 1e-10;
    mg_heat_case.linear_solver_options.preconditioner =
      topd2::LinearPreconditionerType::geometric_multigrid;
    const auto mg_heat = topd2::solve_heat(mg_heat_case);
    double maximum_sensitivity_difference = 0.0;
    if (direct_heat.cell_conductivity_sensitivities.size() ==
          mg_heat.cell_conductivity_sensitivities.size())
      for (unsigned int cell = 0;
           cell < direct_heat.cell_conductivity_sensitivities.size();
           ++cell)
        maximum_sensitivity_difference = std::max(
          maximum_sensitivity_difference,
          std::abs(direct_heat.cell_conductivity_sensitivities[cell] -
                   mg_heat.cell_conductivity_sensitivities[cell]));
    else
      maximum_sensitivity_difference =
        std::numeric_limits<double>::infinity();
    if (std::abs(direct_heat.compliance - mg_heat.compliance) >
          1e-9 * std::max(1.0, std::abs(direct_heat.compliance)) ||
        std::abs(direct_heat.mean_temperature - mg_heat.mean_temperature) >
          1e-9 * std::max(1.0, std::abs(direct_heat.mean_temperature)) ||
        !direct_heat.has_adjoint_solve || !mg_heat.has_adjoint_solve ||
        mg_heat.adjoint_solve_diagnostics.relative_residual > 1e-9 ||
        maximum_sensitivity_difference > 1e-8 ||
        mg_heat.state_solve_diagnostics.relative_residual > 1e-9 ||
        mg_heat.state_solve_diagnostics.preconditioner_setup_seconds <= 0.0 ||
        mg_heat.state_solve_diagnostics.iterations >=
          direct_heat.dofs / 4)
      {
        std::cerr << "geometric MG heat solve failed the direct reference check on "
                  << backend << ": residual="
                  << mg_heat.state_solve_diagnostics.relative_residual
                  << ", iterations="
                  << mg_heat.state_solve_diagnostics.iterations
                  << ", direct_compliance=" << direct_heat.compliance
                  << ", mg_compliance=" << mg_heat.compliance
                  << ", direct_mean_temperature="
                  << direct_heat.mean_temperature
                  << ", mg_mean_temperature=" << mg_heat.mean_temperature
                  << ", maximum_sensitivity_difference="
                  << maximum_sensitivity_difference
                  << ", adjoint_residual="
                  << mg_heat.adjoint_solve_diagnostics.relative_residual
                  << ", setup_seconds="
                  << mg_heat.state_solve_diagnostics.preconditioner_setup_seconds
                  << '\n';
        return EXIT_FAILURE;
      }

    topd2::HeatSourceRegion sampled_grid;
    sampled_grid.name = "__sampled_grid";
    sampled_grid.is_sampled_grid = true;
    sampled_grid.sampled_nx = 2;
    sampled_grid.sampled_ny = 2;
    sampled_grid.sampled_values = {0.0, 1.0, 2.0, 3.0};
    const topd2::DomainGeometry2D sampled_domain{-2.0, 3.0, 4.0, 2.0};
    const auto sampled_source = topd2::make_heat_source_field_2d(
      5.0, {sampled_grid}, sampled_domain);
    if (std::abs(sampled_source(dealii::Point<2>(-2.0, 3.0)) - 5.0) > 1e-14 ||
        std::abs(sampled_source(dealii::Point<2>(2.0, 5.0)) - 8.0) > 1e-14 ||
        std::abs(sampled_source(dealii::Point<2>(0.0, 4.0)) - 6.5) > 1e-14)
      {
        std::cerr << "sampled heat source bilinear interpolation failed on "
                  << backend << '\n';
        return EXIT_FAILURE;
      }
    bool rejected_outside_domain = false;
    try
      {
        (void)sampled_source(dealii::Point<2>(2.01, 4.0));
      }
    catch (const std::out_of_range &)
      {
        rejected_outside_domain = true;
      }
    if (!rejected_outside_domain)
      {
        std::cerr << "sampled heat source accepted an out-of-domain query on "
                  << backend << '\n';
        return EXIT_FAILURE;
      }

    topd2::HeatSourceRegion sampled_grid_3d;
    sampled_grid_3d.name = "__sampled_grid";
    sampled_grid_3d.is_sampled_grid = true;
    sampled_grid_3d.sampled_nx = 2;
    sampled_grid_3d.sampled_ny = 2;
    sampled_grid_3d.sampled_nz = 2;
    sampled_grid_3d.sampled_values = {0.0, 1.0, 2.0, 3.0,
                                      4.0, 5.0, 6.0, 7.0};
    const auto sampled_source_3d =
      topd2::make_heat_source_field_3d(0.0, {sampled_grid_3d});
    if (std::abs(sampled_source_3d(dealii::Point<3>(0.25, 0.5, 0.75)) -
                 4.25) > 1e-14)
      {
        std::cerr << "sampled heat source trilinear interpolation failed on "
                  << backend << '\n';
        return EXIT_FAILURE;
      }
    bool rejected_outside_unit_cube = false;
    try
      {
        (void)sampled_source_3d(dealii::Point<3>(0.5, 0.5, 1.01));
      }
    catch (const std::out_of_range &)
      {
        rejected_outside_unit_cube = true;
      }
    if (!rejected_outside_unit_cube)
      {
        std::cerr << "sampled 3D heat source accepted an out-of-domain query on "
                  << backend << '\n';
        return EXIT_FAILURE;
      }

    for (const double density : {0.1, 0.4, 0.9})
      {
        const double void_value = 0.025;
        const double solid_value = 2.0;
        const double linear_value = void_value +
          (solid_value - void_value) * density;
        if (std::abs(topd2::ramp_stiffness(
                       density, solid_value, void_value, 0.0) -
                     linear_value) > 1e-14 ||
            std::abs(topd2::ramp_stiffness_derivative(
                       density, solid_value, void_value, 0.0) -
                     (solid_value - void_value)) > 1e-14)
          {
            std::cerr << "RAMP q=0 is not the linear interpolation limit on "
                      << backend << '\n';
            return EXIT_FAILURE;
          }
      }

    const double gray_fraction = topd2::gray_fraction({0.0, 0.2, 0.5, 0.9, 1.0});
    const double roundoff_epsilon = std::numeric_limits<double>::epsilon();
    const double boundary_gray_fraction = topd2::gray_fraction(
      {0.1 + 8.0 * roundoff_epsilon, 0.1 + 128.0 * roundoff_epsilon, 0.5,
       0.9 - 128.0 * roundoff_epsilon, 0.9 - 8.0 * roundoff_epsilon});
    if (std::abs(gray_fraction - 0.4) > 1e-12 ||
        std::abs(boundary_gray_fraction - 0.6) > 1e-12)
      {
        std::cerr << "gray-fraction metric failed on " << backend << '\n';
        return EXIT_FAILURE;
      }
    const bool use_cuda = backend == "cuda";
    const auto result = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda);
    const auto early_stopped = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.9);
    const auto raised_floor = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 2, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.0, 0.2);
    const auto explicit_default_floor = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {},
      0.0, 1e-3, 1e-3);
    const auto raised_conductivity_ratio = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 1, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {},
      0.0, 1e-3, 0.05);
    const auto sensitivity_result = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, true);
    const auto alternate_simp = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 1, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 2.0);
    const auto continued_simp = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 2, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 1.0, 2.0, 2);
    const auto ramp_result = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 2, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::ramp, 0.4, 2.4, 2);
    topd2::SmoothProjectionOptions projection;
    projection.enabled = true;
    projection.threshold = 0.5;
    projection.beta = 1.0;
    projection.beta_final = 5.0;
    projection.continuation_iterations = 2;
    projection.robust = true;
    projection.threshold_offset = 0.1;
    const auto projected_result = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection);
    topd2::DensityRegularizationOptions regularization;
    regularization.type = topd2::DensityRegularizationType::gradient;
    regularization.weight = 0.08;
    regularization.length_scale = 0.25;
    const auto regularized_result = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, 0, projection,
      regularization);
    if (!(result.final_objective < result.initial_objective) ||
        std::abs(result.final_volume_fraction - 0.4) > 1e-6 ||
        result.iterations != 8 || result.history.size() != result.iterations + 1 ||
        result.stop_reason != "iteration_limit" ||
        early_stopped.iterations != 1 || early_stopped.history.size() != 2 ||
        early_stopped.stop_reason != "change_tolerance" ||
        !std::equal(result.final_density.begin(), result.final_density.end(),
                    explicit_default_floor.final_density.begin(),
                    [](const double lhs, const double rhs) {
                      return std::abs(lhs - rhs) <= 1e-12;
                    }) ||
        *std::min_element(result.final_density.begin(), result.final_density.end()) <
          1e-3 - 1e-12 ||
        *std::min_element(raised_floor.final_density.begin(),
                          raised_floor.final_density.end()) < 0.2 - 1e-12 ||
        std::abs(result.initial_objective -
                 explicit_default_floor.initial_objective) > 1e-12 ||
        std::abs(result.initial_objective -
                 raised_conductivity_ratio.initial_objective) <=
          1e-8 * std::max(1.0, std::abs(result.initial_objective)) ||
        !std::isfinite(result.optimization_loop_seconds) ||
        !(result.optimization_loop_seconds > 0.0) ||
        result.final_density.size() != 32 ||
        !(sensitivity_result.final_objective <
          sensitivity_result.initial_objective) ||
        std::abs(sensitivity_result.final_volume_fraction - 0.4) > 1e-6 ||
        sensitivity_result.final_density.size() != 32)
      {
        std::cerr << "heat optimization did not reduce thermal compliance or satisfy volume on "
                  << backend << ": " << result.initial_objective << " -> "
                  << result.final_objective << ", volume "
                  << result.final_volume_fraction << '\n';
        return EXIT_FAILURE;
      }
    if (std::abs(alternate_simp.initial_objective - result.initial_objective) <
        1e-8 * std::max(1.0, std::abs(result.initial_objective)))
      {
        std::cerr << "heat SIMP exponent did not affect the physical response on "
                  << backend << '\n';
        return EXIT_FAILURE;
      }
    if (continued_simp.history.size() != 3 ||
        std::abs(continued_simp.history[0].material_parameter - 1.0) > 1e-12 ||
        std::abs(continued_simp.history[1].material_parameter - 1.5) > 1e-12 ||
        std::abs(continued_simp.history[2].material_parameter - 2.0) > 1e-12 ||
        continued_simp.history[2].gray_fraction < 0.0 ||
        continued_simp.history[2].gray_fraction > 1.0)
      {
        std::cerr << "heat SIMP continuation history failed on " << backend << '\n';
        return EXIT_FAILURE;
      }
    if (ramp_result.history.size() != 3 ||
        ramp_result.history[0].material_interpolation != "RAMP" ||
        std::abs(ramp_result.history[0].material_parameter - 0.4) > 1e-12 ||
        std::abs(ramp_result.history[1].material_parameter - 1.4) > 1e-12 ||
        std::abs(ramp_result.history[2].material_parameter - 2.4) > 1e-12 ||
        std::abs(ramp_result.initial_objective - result.initial_objective) <
          1e-8 * std::max(1.0, std::abs(result.initial_objective)))
      {
        std::cerr << "RAMP heat interpolation failed on " << backend << '\n';
        return EXIT_FAILURE;
      }
    if (projected_result.history.size() != 9 ||
        std::abs(projected_result.history[0].projection_beta - 1.0) > 1e-12 ||
        std::abs(projected_result.history[1].projection_beta - 3.0) > 1e-12 ||
        std::abs(projected_result.history[2].projection_beta - 5.0) > 1e-12 ||
        std::abs(projected_result.final_volume_fraction - 0.4) > 1e-6 ||
        std::abs(regularized_result.final_objective -
                 projected_result.final_objective) < 1e-8 ||
        std::abs(regularized_result.final_volume_fraction - 0.4) > 1e-6 ||
        std::accumulate(projected_result.final_density.begin(),
                        projected_result.final_density.end(), 0.0) /
            projected_result.final_density.size() >= 0.4 - 1e-5)
      {
        std::cerr << "heat projected-density optimization failed on " << backend
                  << ": history=" << projected_result.history.size()
                  << " volume=" << projected_result.final_volume_fraction;
        for (const auto &record : projected_result.history)
          std::cerr << " [beta=" << record.projection_beta
                    << ", volume=" << record.volume_fraction << ']';
        std::cerr << '\n';
        return EXIT_FAILURE;
      }

    const std::vector<double> density = {
      0.24, 0.28, 0.33, 0.38, 0.44, 0.49, 0.54, 0.60,
      0.29, 0.34, 0.39, 0.43, 0.48, 0.53, 0.58, 0.63,
      0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.64, 0.69,
      0.41, 0.46, 0.51, 0.56, 0.61, 0.66, 0.71, 0.76};
    const auto evaluation = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda);
    std::vector<double> direction(density.size());
    double gradient_dot_direction = 0.0;
    double direction_norm = 0.0;
    for (std::size_t i = 0; i < direction.size(); ++i)
      {
        direction[i] = std::sin(0.71 * static_cast<double>(i + 1));
        gradient_dot_direction +=
          evaluation.design_sensitivities[i] * direction[i];
        direction_norm += direction[i] * direction[i];
      }
    const double epsilon = 1e-6;
    std::vector<double> plus = density;
    std::vector<double> minus = density;
    for (std::size_t i = 0; i < direction.size(); ++i)
      {
        plus[i] += epsilon * direction[i];
        minus[i] -= epsilon * direction[i];
      }
    const double finite_difference =
      (topd2::evaluate_heat_volume_to_sink(8, 4, 1.0, 1.0, plus, 0.35, use_cuda)
         .compliance -
       topd2::evaluate_heat_volume_to_sink(8, 4, 1.0, 1.0, minus, 0.35, use_cuda)
         .compliance) /
      (2.0 * epsilon);
    const double relative_error =
      std::abs(finite_difference - gradient_dot_direction) /
      std::max({1e-12, std::abs(finite_difference),
                std::abs(gradient_dot_direction)});
    if (relative_error > 3e-5 || direction_norm == 0.0)
      {
        std::cerr << "heat design gradient check failed on " << backend
                  << ": finite difference " << finite_difference
                  << ", adjoint gradient " << gradient_dot_direction
                  << ", relative error " << relative_error << '\n';
        return EXIT_FAILURE;
      }

    const topd2::HeatDomainRegions heat_domain_regions{
      {"right_attachment", topd2::HeatDomainRegionRole::nondesign_solid,
       {0.75, 0.0}, {1.0, 1.0}},
      {"lower_keepout", topd2::HeatDomainRegionRole::nondesign_void,
       {0.25, 0.0}, {0.5, 0.25}}};
    const auto evaluate_regional_heat = [&](const std::vector<double> &field) {
      return topd2::evaluate_heat_volume_to_sink(
        8, 4, 1.0, 1.0, field, 0.35, use_cuda, 1e-3,
        topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {}, {},
        topd2::HeatLoadCaseAggregation::weighted_sum, {}, heat_domain_regions);
    };
    const auto regional_evaluation = evaluate_regional_heat(density);
    std::vector<double> regional_direction(density.size(), 0.0);
    std::vector<double> changed_passive_density = density;
    double regional_gradient_dot_direction = 0.0;
    for (unsigned int y = 0; y < 4; ++y)
      for (unsigned int x = 0; x < 8; ++x)
        {
          const unsigned int cell = y * 8 + x;
          const bool fixed_solid = x >= 6;
          const bool fixed_void = x >= 2 && x < 4 && y == 0;
          if (fixed_solid || fixed_void)
            {
              if (regional_evaluation.design_sensitivities[cell] != 0.0)
                {
                  std::cerr << "passive heat cell has nonzero sensitivity on "
                            << backend << '\n';
                  return EXIT_FAILURE;
                }
              changed_passive_density[cell] = fixed_solid ? 0.27 : 0.93;
            }
          else
            {
              regional_direction[cell] =
                std::sin(0.71 * static_cast<double>(cell + 1));
              regional_gradient_dot_direction +=
                regional_evaluation.design_sensitivities[cell] *
                regional_direction[cell];
            }
        }
    std::vector<double> regional_plus = density;
    std::vector<double> regional_minus = density;
    for (std::size_t i = 0; i < density.size(); ++i)
      {
        regional_plus[i] += epsilon * regional_direction[i];
        regional_minus[i] -= epsilon * regional_direction[i];
      }
    const double regional_finite_difference =
      (evaluate_regional_heat(regional_plus).compliance -
       evaluate_regional_heat(regional_minus).compliance) /
      (2.0 * epsilon);
    const double regional_relative_error =
      std::abs(regional_finite_difference - regional_gradient_dot_direction) /
      std::max({1e-12, std::abs(regional_finite_difference),
                std::abs(regional_gradient_dot_direction)});
    if (regional_relative_error > 3e-5 ||
        std::abs(evaluate_regional_heat(changed_passive_density).compliance -
                 regional_evaluation.compliance) > 1e-12)
      {
        std::cerr << "heat regional filter-interface gradient failed on "
                  << backend << ": relative error=" << regional_relative_error
                  << '\n';
        return EXIT_FAILURE;
      }

    auto scaled_regions = heat_domain_regions;
    scaled_regions[0].material_scale = 4.0;
    scaled_regions.push_back({"design_material", topd2::HeatDomainRegionRole::design,
                              {0.0, 0.25}, {0.25, 1.0}, 2.0});
    const auto evaluate_scaled_heat = [&](const std::vector<double> &field) {
      return topd2::evaluate_heat_volume_to_sink(
        8, 4, 1.0, 1.0, field, 0.35, use_cuda, 1e-3,
        topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {}, {},
        topd2::HeatLoadCaseAggregation::weighted_sum, {}, scaled_regions);
    };
    const auto scaled_evaluation = evaluate_scaled_heat(density);
    double scaled_directional_gradient = 0.0;
    for (std::size_t i = 0; i < density.size(); ++i)
      scaled_directional_gradient +=
        scaled_evaluation.design_sensitivities[i] * regional_direction[i];
    const double scaled_difference =
      (evaluate_scaled_heat(regional_plus).compliance -
       evaluate_scaled_heat(regional_minus).compliance) / (2.0 * epsilon);
    if (std::abs(scaled_difference - scaled_directional_gradient) >
        3e-5 * std::max({1e-12, std::abs(scaled_difference),
                         std::abs(scaled_directional_gradient)}))
      {
        std::cerr << "scaled heat material gradient failed on " << backend << '\n';
        return EXIT_FAILURE;
      }
    const topd2::HeatDomainRegions uniform_scale{
      {"all", topd2::HeatDomainRegionRole::design, {0.0, 0.0}, {1.0, 1.0}, 2.0}};
    const auto twice_conductivity = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda, 1e-3,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {}, {},
      topd2::HeatLoadCaseAggregation::weighted_sum, {}, uniform_scale);
    const auto uniform = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda);
    if (std::abs(2.0 * twice_conductivity.compliance - uniform.compliance) >
        1e-10 * std::abs(uniform.compliance))
      {
        std::cerr << "uniform conductivity scaling failed on " << backend << '\n';
        return EXIT_FAILURE;
      }

    const auto regional_optimization = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 20, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::optimality_criteria, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.0,
      1e-3, 1e-3, {}, {}, topd2::HeatLoadCaseAggregation::weighted_sum, {},
      1, {}, false, heat_domain_regions);
    double design_volume = 0.0;
    unsigned int design_cells = 0;
    bool regional_density_failure = false;
    for (unsigned int y = 0; y < 4; ++y)
      for (unsigned int x = 0; x < 8; ++x)
        {
          const unsigned int cell = y * 8 + x;
          if (x >= 6)
            regional_density_failure = regional_density_failure ||
              std::abs(regional_optimization.final_density[cell] - 1.0) > 1e-12;
          else if (x >= 2 && x < 4 && y == 0)
            regional_density_failure = regional_density_failure ||
              std::abs(regional_optimization.final_density[cell] - 1e-3) >
                1e-12;
          else
            {
              ++design_cells;
              design_volume += regional_optimization.final_density[cell];
            }
        }
    if (regional_density_failure || design_cells != 22 ||
        std::abs(regional_optimization.final_volume_fraction - 0.4) > 1e-6 ||
        std::abs(design_volume / design_cells - 0.4) > 1e-6)
      {
        std::cerr << "heat passive-region volume or density failed on "
                  << backend << ": volume="
                  << regional_optimization.final_volume_fraction
                  << " design_average=" << design_volume / design_cells
                  << " passive_density_failure=" << regional_density_failure
                  << " design_cells=" << design_cells << '\n';
        return EXIT_FAILURE;
      }
    const auto regional_mma_optimization = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::moving_asymptotes, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.0,
      1e-3, 1e-3, {}, {}, topd2::HeatLoadCaseAggregation::weighted_sum, {},
      1, {}, false, heat_domain_regions);
    if (std::abs(regional_mma_optimization.final_volume_fraction - 0.4) > 1e-6)
      {
        std::cerr << "heat regional MMA volume correction failed on "
                  << backend << ": volume="
                  << regional_mma_optimization.final_volume_fraction << '\n';
        return EXIT_FAILURE;
      }

    const std::vector<topd2::HeatLoadCase> weighted_heat_cases{
      {"upper-source", 0.4, 1.0,
       {{"upper", {{0.55, 0.5, 0.0}}, {{1.0, 1.0, 1.0}}, 2.0}}},
      {"lower-source", 0.6, 1.0,
       {{"lower", {{0.55, 0.0, 0.0}}, {{1.0, 0.5, 1.0}}, 2.0}}}};
    const auto weighted_heat_evaluator = [&](const std::vector<double> &field) {
      const auto result = topd2::evaluate_heat_volume_to_sink(
        8, 4, 1.0, 1.0, field, 0.35, use_cuda, 1e-3,
        topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
        weighted_heat_cases);
      return std::make_pair(result.compliance, result.design_sensitivities);
    };
    const double weighted_heat_error = directional_gradient_error(
      weighted_heat_evaluator, density, direction, epsilon);
    if (weighted_heat_error > 3e-5)
      {
        std::cerr << "weighted heat-source gradient check failed on " << backend
                  << ": relative error " << weighted_heat_error << '\n';
        return EXIT_FAILURE;
      }

    auto case_sink_heat_cases = weighted_heat_cases;
    case_sink_heat_cases[0].has_sink_patch = true;
    case_sink_heat_cases[0].sink_bounds = {{0.1, 0.35, 0.0, 1.0}};
    case_sink_heat_cases[1].has_sink_patch = true;
    case_sink_heat_cases[1].sink_bounds = {{0.65, 0.9, 0.0, 1.0}};
    const auto case_sink_heat_evaluator = [&](const std::vector<double> &field) {
      const auto result = topd2::evaluate_heat_volume_to_sink(
        8, 4, 1.0, 1.0, field, 0.35, use_cuda, 1e-3,
        topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
        case_sink_heat_cases);
      return std::make_pair(result.compliance, result.design_sensitivities);
    };
    const double case_sink_heat_error = directional_gradient_error(
      case_sink_heat_evaluator, density, direction, epsilon);
    auto shared_sink_heat_cases = case_sink_heat_cases;
    for (auto &load_case : shared_sink_heat_cases)
      load_case.has_sink_patch = false;
    const auto shared_sink_heat_result = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda, 1e-3,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
      shared_sink_heat_cases);
    const double case_sink_response_change = std::abs(
      case_sink_heat_evaluator(density).first -
      shared_sink_heat_result.compliance);
    if (case_sink_heat_error > 3e-5 || case_sink_response_change < 1e-6)
      {
        std::cerr << "case-specific sink heat gradient check failed on " << backend
                  << ": relative error " << case_sink_heat_error
                  << ", response change vs shared sink "
                  << case_sink_response_change << '\n';
        return EXIT_FAILURE;
      }

    auto worst_case_heat_cases = weighted_heat_cases;
    worst_case_heat_cases[0].source_regions[0].additional_intensity = 20.0;
    const auto worst_case_heat_evaluator = [&](const std::vector<double> &field) {
      const auto result = topd2::evaluate_heat_volume_to_sink(
        8, 4, 1.0, 1.0, field, 0.35, use_cuda, 1e-3,
        topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {},
        worst_case_heat_cases, topd2::HeatLoadCaseAggregation::worst_case);
      return std::make_pair(result.compliance, result.design_sensitivities);
    };
    const double worst_case_heat_error = directional_gradient_error(
      worst_case_heat_evaluator, density, direction, epsilon);
    if (worst_case_heat_error > 3e-5)
      {
        std::cerr << "worst-case heat-source gradient check failed on " << backend
                  << ": relative error " << worst_case_heat_error << '\n';
        return EXIT_FAILURE;
      }
    auto tied_heat_cases = worst_case_heat_cases;
    tied_heat_cases[1] = tied_heat_cases[0];
    tied_heat_cases[1].name = "identical-second-source";
    tied_heat_cases[1].weight = 1.0 - tied_heat_cases[0].weight;
    const auto tied_worst_heat = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda, 1e-3,
      topd2::MaterialInterpolation::simp, 3.0, 3.0, {}, {}, tied_heat_cases,
      topd2::HeatLoadCaseAggregation::worst_case);
    const auto first_tied_heat = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda, 1e-3,
      topd2::MaterialInterpolation::simp, 3.0, 3.0,
      tied_heat_cases[0].source_regions);
    double tied_gradient_difference = 0.0;
    for (std::size_t i = 0; i < density.size(); ++i)
      tied_gradient_difference = std::max(
        tied_gradient_difference,
        std::abs(tied_worst_heat.design_sensitivities[i] -
                 first_tied_heat.design_sensitivities[i]));
    if (std::abs(tied_worst_heat.compliance - first_tied_heat.compliance) > 1e-12 ||
        tied_gradient_difference > 1e-12)
      {
        std::cerr << "worst-case exact tie did not select the first declared "
                  << "heat case on " << backend << '\n';
        return EXIT_FAILURE;
      }

    const topd2::HeatRegion region{"hot-side", 0.5, 1.0, 0.0, 1.0};
    const auto mean_temperature = topd2::evaluate_heat_mean_temperature(
      8, 4, 1.0, 1.0, density, 0.35, region, use_cuda);
    double mean_gradient_dot_direction = 0.0;
    for (std::size_t i = 0; i < direction.size(); ++i)
      mean_gradient_dot_direction +=
        mean_temperature.design_sensitivities[i] * direction[i];
    const double mean_temperature_fd =
      (topd2::evaluate_heat_mean_temperature(8, 4, 1.0, 1.0, plus, 0.35,
                                             region, use_cuda).mean_temperature -
       topd2::evaluate_heat_mean_temperature(8, 4, 1.0, 1.0, minus, 0.35,
                                             region, use_cuda).mean_temperature) /
      (2.0 * epsilon);
    const double mean_relative_error =
      std::abs(mean_temperature_fd - mean_gradient_dot_direction) /
      std::max({1e-12, std::abs(mean_temperature_fd),
                std::abs(mean_gradient_dot_direction)});
    if (mean_temperature.name != region.name ||
        !(mean_temperature.mean_temperature > 0.0) ||
        mean_relative_error > 3e-5)
      {
        std::cerr << "named-region mean-temperature adjoint check failed on "
                  << backend << ": finite difference " << mean_temperature_fd
                  << ", adjoint gradient " << mean_gradient_dot_direction
                  << ", relative error " << mean_relative_error << '\n';
        return EXIT_FAILURE;
      }

    auto ks_region = region;
    ks_region.response_type = "ks_maximum_temperature";
    ks_region.ks_parameter = 2.0;
    const auto ks_temperature = topd2::evaluate_heat_mean_temperature(
      8, 4, 1.0, 1.0, density, 0.35, ks_region, use_cuda);
    double ks_gradient_dot_direction = 0.0;
    for (std::size_t i = 0; i < direction.size(); ++i)
      ks_gradient_dot_direction +=
        ks_temperature.design_sensitivities[i] * direction[i];
    const double ks_temperature_fd =
      (topd2::evaluate_heat_mean_temperature(
         8, 4, 1.0, 1.0, plus, 0.35, ks_region, use_cuda)
           .ks_maximum_temperature -
       topd2::evaluate_heat_mean_temperature(
         8, 4, 1.0, 1.0, minus, 0.35, ks_region, use_cuda)
           .ks_maximum_temperature) /
      (2.0 * epsilon);
    const double ks_relative_error =
      std::abs(ks_temperature_fd - ks_gradient_dot_direction) /
      std::max({1e-12, std::abs(ks_temperature_fd),
                std::abs(ks_gradient_dot_direction)});
    if (ks_temperature.name != ks_region.name ||
        !(ks_temperature.ks_maximum_temperature >
          mean_temperature.mean_temperature) ||
        ks_relative_error > 3e-5)
      {
        std::cerr << "KS maximum-temperature adjoint check failed on "
                  << backend << ": finite difference " << ks_temperature_fd
                  << ", adjoint gradient " << ks_gradient_dot_direction
                  << ", relative error " << ks_relative_error << '\n';
        return EXIT_FAILURE;
      }

    for (const double conductivity_ratio : {0.025, 0.2, 0.8})
      {
        const auto floor_evaluation = topd2::evaluate_heat_volume_to_sink(
          8, 4, 1.0, 1.0, density, 0.35, use_cuda, conductivity_ratio);
        double floor_gradient_dot_direction = 0.0;
        for (std::size_t i = 0; i < direction.size(); ++i)
          floor_gradient_dot_direction +=
            floor_evaluation.design_sensitivities[i] * direction[i];
        const double floor_fd =
          (topd2::evaluate_heat_volume_to_sink(
             8, 4, 1.0, 1.0, plus, 0.35, use_cuda, conductivity_ratio)
             .compliance -
           topd2::evaluate_heat_volume_to_sink(
             8, 4, 1.0, 1.0, minus, 0.35, use_cuda, conductivity_ratio)
             .compliance) /
          (2.0 * epsilon);
        const double floor_error =
          std::abs(floor_fd - floor_gradient_dot_direction) /
          std::max({1e-12, std::abs(floor_fd),
                    std::abs(floor_gradient_dot_direction)});

        const auto floor_mean = topd2::evaluate_heat_mean_temperature(
          8, 4, 1.0, 1.0, density, 0.35, region, use_cuda,
          conductivity_ratio);
        double floor_mean_gradient_dot_direction = 0.0;
        for (std::size_t i = 0; i < direction.size(); ++i)
          floor_mean_gradient_dot_direction +=
            floor_mean.design_sensitivities[i] * direction[i];
        const double floor_mean_fd =
          (topd2::evaluate_heat_mean_temperature(
             8, 4, 1.0, 1.0, plus, 0.35, region, use_cuda,
             conductivity_ratio).mean_temperature -
           topd2::evaluate_heat_mean_temperature(
             8, 4, 1.0, 1.0, minus, 0.35, region, use_cuda,
             conductivity_ratio).mean_temperature) /
          (2.0 * epsilon);
        const double floor_mean_error =
          std::abs(floor_mean_fd - floor_mean_gradient_dot_direction) /
          std::max({1e-12, std::abs(floor_mean_fd),
                    std::abs(floor_mean_gradient_dot_direction)});
        if (floor_error > 3e-5 || floor_mean_error > 3e-5 ||
            std::abs(floor_evaluation.compliance - evaluation.compliance) <
              1e-8 ||
            std::abs(floor_mean.mean_temperature -
                     mean_temperature.mean_temperature) < 1e-8)
          {
            std::cerr << "raised conductivity-floor derivative failed on "
                      << backend << " at ratio " << conductivity_ratio
                      << ": compliance error=" << floor_error
                      << ", mean-temperature error=" << floor_mean_error
                      << '\n';
            return EXIT_FAILURE;
          }
      }

    const auto ramp_compliance_at_025 = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda, 0.025,
      topd2::MaterialInterpolation::ramp, 3.0, 2.4);
    const auto simp_compliance_at_025 = topd2::evaluate_heat_volume_to_sink(
      8, 4, 1.0, 1.0, density, 0.35, use_cuda, 0.025);
    const auto ramp_mean_at_025 = topd2::evaluate_heat_mean_temperature(
      8, 4, 1.0, 1.0, density, 0.35, region, use_cuda, 0.025,
      topd2::MaterialInterpolation::ramp, 3.0, 2.4);
    const auto simp_mean_at_025 = topd2::evaluate_heat_mean_temperature(
      8, 4, 1.0, 1.0, density, 0.35, region, use_cuda, 0.025);
    for (const double ramp_parameter : {0.0, 2.4})
      for (const double conductivity_ratio : {0.025, 0.2, 0.8})
      {
        const auto compliance_evaluator = [&](const std::vector<double> &field) {
          const auto result = topd2::evaluate_heat_volume_to_sink(
            8, 4, 1.0, 1.0, field, 0.35, use_cuda, conductivity_ratio,
            topd2::MaterialInterpolation::ramp, 3.0, ramp_parameter);
          return std::make_pair(result.compliance,
                                result.design_sensitivities);
        };
        const auto mean_evaluator = [&](const std::vector<double> &field) {
          const auto result = topd2::evaluate_heat_mean_temperature(
            8, 4, 1.0, 1.0, field, 0.35, region, use_cuda,
            conductivity_ratio, topd2::MaterialInterpolation::ramp, 3.0,
            ramp_parameter);
          return std::make_pair(result.mean_temperature,
                                result.design_sensitivities);
        };
        const double compliance_error = directional_gradient_error(
          compliance_evaluator, density, direction, epsilon);
        const double mean_error = directional_gradient_error(
          mean_evaluator, density, direction, epsilon);
        if (compliance_error > 3e-5 || mean_error > 3e-5 ||
            (conductivity_ratio == 0.025 && ramp_parameter == 2.4 &&
             (std::abs(ramp_compliance_at_025.compliance -
                       simp_compliance_at_025.compliance) < 1e-8 ||
              std::abs(ramp_mean_at_025.mean_temperature -
                       simp_mean_at_025.mean_temperature) < 1e-8)))
          {
            std::cerr << "RAMP heat sensitivity check failed on " << backend
                      << " at conductivity ratio " << conductivity_ratio
                      << " and RAMP q=" << ramp_parameter
                      << ": compliance error=" << compliance_error
                      << ", mean-temperature error=" << mean_error << '\n';
            return EXIT_FAILURE;
          }
      }

    for (const double invalid_ratio :
         {0.0, 1.0, std::numeric_limits<double>::quiet_NaN()})
      {
        bool rejected = false;
        try
          {
            (void)topd2::evaluate_heat_volume_to_sink(
              8, 4, 1.0, 1.0, density, 0.35, use_cuda, invalid_ratio);
          }
        catch (const std::invalid_argument &)
          {
            rejected = true;
          }
        if (!rejected)
          {
            std::cerr << "invalid heat conductivity ratio was accepted on "
                      << backend << '\n';
            return EXIT_FAILURE;
          }
      }

    const auto mean_optimization = topd2::optimize_heat_mean_temperature(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, region, use_cuda);
    if (!(mean_optimization.final_objective <
          mean_optimization.initial_objective) ||
        std::abs(mean_optimization.final_volume_fraction - 0.4) > 1e-6 ||
        mean_optimization.iterations != 8)
      {
        std::cerr << "mean-temperature optimization failed on " << backend
                  << ": " << mean_optimization.initial_objective << " -> "
                  << mean_optimization.final_objective << ", volume "
                  << mean_optimization.final_volume_fraction << '\n';
        return EXIT_FAILURE;
      }
    const auto ks_optimization = topd2::optimize_heat_mean_temperature(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, ks_region, use_cuda);
    if (!(ks_optimization.final_objective <
          ks_optimization.initial_objective) ||
        std::abs(ks_optimization.final_volume_fraction - 0.4) > 1e-6 ||
        ks_optimization.iterations != 8)
      {
        std::cerr << "KS maximum-temperature objective optimization failed on "
                  << backend << ": " << ks_optimization.initial_objective
                  << " -> " << ks_optimization.final_objective
                  << ", volume " << ks_optimization.final_volume_fraction
                  << '\n';
        return EXIT_FAILURE;
      }

    const std::vector<double> uniform_initial_design(8 * 4, 0.4);
    const double initial_hot_side_temperature =
      topd2::evaluate_heat_mean_temperature(
        8, 4, 1.0, 1.0, uniform_initial_design, 0.35, region, use_cuda)
        .mean_temperature;
    topd2::HeatResponseConstraint temperature_cap;
    temperature_cap.name = region.name;
    temperature_cap.lower = {{region.x_min, region.y_min, 0.0}};
    temperature_cap.upper = {{region.x_max, region.y_max, 1.0}};
    temperature_cap.upper_bound = 0.99 * initial_hot_side_temperature;
    temperature_cap.scale = initial_hot_side_temperature;
    const auto constrained = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::moving_asymptotes, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.0,
      1e-3, 1e-3, {}, {}, topd2::HeatLoadCaseAggregation::weighted_sum,
      {temperature_cap});
    if (constrained.initial_response_constraint_residuals.size() != 1 ||
        constrained.final_response_constraint_residuals.size() != 1 ||
        constrained.initial_response_constraint_residuals.front() <= 0.0 ||
        constrained.final_response_constraint_residuals.front() > 2e-3 ||
        std::abs(constrained.final_volume_fraction - 0.4) > 2e-3 ||
        !constrained.has_original_inequality_kkt ||
        !constrained.original_inequality_kkt.estimated ||
        constrained.original_inequality_kkt.inequality_multipliers.size() != 2 ||
        !std::isfinite(constrained.original_inequality_kkt
                         .normalized_projected_stationarity) ||
        !std::isfinite(constrained.original_inequality_kkt.complementarity))
      {
        std::cerr << "MMA response constraint failed on " << backend
                  << ": residual "
                  << (constrained.final_response_constraint_residuals.empty() ?
                        std::numeric_limits<double>::infinity() :
                        constrained.final_response_constraint_residuals.front())
                  << ", volume " << constrained.final_volume_fraction
                  << ", KKT diagnostic present="
                  << constrained.has_original_inequality_kkt << '\n';
        return EXIT_FAILURE;
      }

    topd2::HeatResponseConstraint ks_temperature_cap = temperature_cap;
    ks_temperature_cap.type = "ks_maximum_temperature";
    ks_temperature_cap.ks_parameter = ks_region.ks_parameter;
    ks_temperature_cap.upper_bound =
      0.99 * topd2::evaluate_heat_mean_temperature(
        8, 4, 1.0, 1.0, uniform_initial_design, 0.35, ks_region, use_cuda)
               .ks_maximum_temperature;
    ks_temperature_cap.scale = ks_temperature_cap.upper_bound / 0.99;
    const auto ks_constrained = topd2::optimize_heat_volume_to_sink(
      8, 4, 1.0, 1.0, 0.4, 8, 0.35, 0.2, use_cuda,
      topd2::LinearSolverType::sparse_direct, {},
      topd2::LinearOperatorRepresentation::assembled,
      topd2::OptimizerType::moving_asymptotes, false, 3.0, 3.0, 0,
      topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.0,
      1e-3, 1e-3, {}, {}, topd2::HeatLoadCaseAggregation::weighted_sum,
      {ks_temperature_cap});
    if (ks_constrained.initial_response_constraint_residuals.size() != 1 ||
        ks_constrained.final_response_constraint_residuals.size() != 1 ||
        ks_constrained.initial_response_constraint_residuals.front() <= 0.0 ||
        ks_constrained.final_response_constraint_residuals.front() > 2e-3 ||
        std::abs(ks_constrained.final_volume_fraction - 0.4) > 2e-3 ||
        !ks_constrained.has_original_inequality_kkt ||
        !ks_constrained.original_inequality_kkt.estimated ||
        ks_constrained.original_inequality_kkt.inequality_multipliers.size() != 2 ||
        !std::isfinite(ks_constrained.original_inequality_kkt
                         .normalized_projected_stationarity) ||
        !std::isfinite(ks_constrained.original_inequality_kkt.complementarity))
      {
        std::cerr << "MMA KS temperature constraint failed on " << backend
                  << ": residual "
                  << (ks_constrained.final_response_constraint_residuals.empty() ?
                        std::numeric_limits<double>::infinity() :
                        ks_constrained.final_response_constraint_residuals.front())
                  << ", volume " << ks_constrained.final_volume_fraction
                  << ", KKT diagnostic present="
                  << ks_constrained.has_original_inequality_kkt
                  << '\n';
        return EXIT_FAILURE;
      }

    std::vector<double> warm_start_design(8 * 4);
    for (std::size_t i = 0; i < warm_start_design.size(); ++i)
      warm_start_design[i] = 0.3 + 0.005 * static_cast<double>(i);
    const auto optimize_from_design = [&](const std::vector<double> &initial) {
      return topd2::optimize_heat_volume_to_sink(
        8, 4, 1.0, 1.0, 0.4, 0, 0.35, 0.2, use_cuda,
        topd2::LinearSolverType::sparse_direct, {},
        topd2::LinearOperatorRepresentation::assembled,
        topd2::OptimizerType::moving_asymptotes, false, 3.0, 3.0, 0,
        topd2::MaterialInterpolation::simp, 3.0, -1.0, 0, {}, {}, {}, 0.0,
        1e-3, 1e-3, {}, {}, topd2::HeatLoadCaseAggregation::weighted_sum,
        {}, 1, {}, false, {}, {}, "", {}, {}, initial);
    };
    const auto warm_started = optimize_from_design(warm_start_design);
    bool rejected_wrong_warm_start_size = false;
    try
      {
        (void)optimize_from_design({0.4});
      }
    catch (const std::invalid_argument &)
      {
        rejected_wrong_warm_start_size = true;
      }
    if (warm_started.final_design.size() != warm_start_design.size() ||
        !std::equal(warm_started.final_design.begin(),
                    warm_started.final_design.end(),
                    warm_start_design.begin(),
                    [](double actual, double expected) {
                      return std::abs(actual - expected) < 1e-14;
                    }) || !rejected_wrong_warm_start_size)
      {
        std::cerr << "heat design warm-start round trip failed on " << backend
                  << '\n';
        return EXIT_FAILURE;
      }

    std::cout << "heat NAND optimization and response gradients passed on "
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
      std::cerr << "usage: heat_optimization serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = run_case("serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = run_case("cuda");
#endif
    else
      std::cerr << "requested heat optimization backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
