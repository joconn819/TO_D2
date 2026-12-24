#include "../Models/ElasticityGmshDesignExport.hpp"
#include <Kokkos_Core.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int status = 0;
  try
    {
      topd2::ElasticityGmshOptimizationProblem problem;
      problem.mesh_file = std::string(TO_D2_TEST_SOURCE_DIR) +
        "/../cases/meshes/l-bracket-20x20.msh";
      problem.clamp_boundary_physical_id = 1;
      problem.load_boundary_physical_id = 2;
      problem.young_modulus = 1;
      problem.poisson_ratio = .25;
      problem.vertical_resultant = -1;
      problem.filter_radius = .075;
      problem.minimum_stiffness_ratio = .001;
      problem.move_limit = .05;
      problem.maximum_iterations = 0;
      problem.stress_constraint = topd2::ElasticityKsMaximumStressConstraint2D{
        32.71891177986164, 27.26575981655137, 2.};
      problem.stress_constraint->aggregation =
        topd2::ElasticityKsStressAggregation::volume_normalized_log_mean_exp;
      const auto base = topd2::optimize_elasticity_gmsh_l_bracket(problem, false);
      auto kkt_problem = problem;
      kkt_problem.maximum_iterations = 1;
      kkt_problem.stationarity_tolerance = .99;
      const auto loose = topd2::optimize_elasticity_gmsh_l_bracket(kkt_problem, false);
      if (!loose.kkt || !loose.kkt->converged || loose.stop_reason != "stationarity_tolerance" ||
          loose.iterations != 0)
        throw std::runtime_error("2D initial KKT stop failed");
      kkt_problem.stationarity_tolerance = 1e-12;
      kkt_problem.maximum_iterations = 0;
      const auto strict = topd2::optimize_elasticity_gmsh_l_bracket(kkt_problem, false);
      if (!strict.kkt || strict.kkt->converged || strict.stop_reason != "iteration_limit")
        throw std::runtime_error("2D strict KKT diagnostic failed");
      kkt_problem.maximum_iterations = 2;
      kkt_problem.stress_constraint->feasible_line_search = true;
      const auto volume_corrected = topd2::optimize_elasticity_gmsh_l_bracket(
        kkt_problem, false);
      if (volume_corrected.iterations == 0)
        throw std::runtime_error("2D KKT volume correction did not advance");
      for (const auto &record : volume_corrected.history)
        if (record.active_volume_fraction > kkt_problem.volume_fraction + 1e-12)
          throw std::runtime_error("2D KKT trial exceeded the volume bound");
      for (const auto selection : {topd2::PrincipalStress::maximum,
                                    topd2::PrincipalStress::minimum})
        {
          const bool maximum = selection == topd2::PrincipalStress::maximum;
          const auto principal = topd2::optimize_elasticity_gmsh_l_bracket_principal(
            problem, false, selection);
          if (std::abs(principal.initial_ks_von_mises_stress -
                       (maximum ? 27.551154003973707 : -23.200100697276902)) > 1e-7)
            throw std::runtime_error("2D principal reference mismatch");
          auto p = problem, m = problem;
          constexpr double h = 1e-6;
          double derivative = 0;
          for (unsigned int i = 0; i < principal.active_cells; ++i)
            {
              const double direction = std::sin(.37*(i+1));
              p.initial_design_active_cell_order.push_back(.4+h*direction);
              m.initial_design_active_cell_order.push_back(.4-h*direction);
              derivative += principal.initial_design_stress_gradient[i]*direction;
            }
          const auto plus = topd2::optimize_elasticity_gmsh_l_bracket_principal(p,false,selection);
          const auto minus = topd2::optimize_elasticity_gmsh_l_bracket_principal(m,false,selection);
          const double fd = (plus.initial_ks_von_mises_stress -
                             minus.initial_ks_von_mises_stress)/(2*h);
          if (std::abs(derivative-fd) > 2e-5*std::max(1.,std::abs(fd)))
            throw std::runtime_error("2D principal adjoint mismatch");
          std::cout << "principal maximum=" << maximum << " derivative=" << derivative
                    << " finite difference=" << fd << '\n';
        }
      auto portable_problem = problem;
      portable_problem.portable_matrix_free = true;
      portable_problem.solver = topd2::LinearSolverType::cg_jacobi;
      portable_problem.solver_options.relative_tolerance = 1e-9;
      portable_problem.solver_options.maximum_iterations = 10000;
#if defined(KOKKOS_ENABLE_CUDA)
      constexpr bool portable_cuda = true;
#else
      constexpr bool portable_cuda = false;
#endif
      const auto portable = topd2::optimize_elasticity_gmsh_l_bracket(
        portable_problem, portable_cuda);
      const auto relative_gap = [](double a, double b) {
        return std::abs(a-b) / std::max(1., std::abs(b));
      };
      double objective_gradient_gap = 0., stress_gradient_gap = 0.;
      if (relative_gap(portable.initial_compliance, base.initial_compliance) > 1e-7 ||
          relative_gap(portable.initial_ks_von_mises_stress,
                       base.initial_ks_von_mises_stress) > 1e-7)
        throw std::runtime_error("portable Gmsh response mismatch");
      for (unsigned int i = 0; i < base.active_cells; ++i)
        {
          objective_gradient_gap = std::max(objective_gradient_gap,
            relative_gap(portable.initial_design_objective_gradient[i],
                         base.initial_design_objective_gradient[i]));
          stress_gradient_gap = std::max(stress_gradient_gap,
            relative_gap(portable.initial_design_stress_gradient[i],
                         base.initial_design_stress_gradient[i]));
        }
      if (objective_gradient_gap > 1e-6 || stress_gradient_gap > 1e-6)
        throw std::runtime_error("portable Gmsh sensitivity mismatch");
      std::cout << std::setprecision(12)
                << "portable_compliance_gap="
                << relative_gap(portable.initial_compliance, base.initial_compliance)
                << " portable_stress_gap="
                << relative_gap(portable.initial_ks_von_mises_stress,
                                base.initial_ks_von_mises_stress)
                << " portable_objective_gradient_gap=" << objective_gradient_gap
                << " portable_stress_gradient_gap=" << stress_gradient_gap
                << " portable_residual=" << portable.relative_solve_residual << '\n';
      portable_problem.maximum_iterations = 2;
      const auto portable_updates = topd2::optimize_elasticity_gmsh_l_bracket(
        portable_problem, portable_cuda);
      if (portable_updates.history.size() != 3 ||
          portable_updates.final_compliance >= portable_updates.initial_compliance)
        throw std::runtime_error("portable Gmsh repeated solve failed");
      auto strain_problem = problem;
      strain_problem.plane_stress = false;
      strain_problem.stress_constraint.reset();
      for (unsigned int i = 0; i < base.active_cells; ++i)
        strain_problem.initial_design_active_cell_order.push_back(
          .4 + .05 * std::sin(.37 * (i+1)));
      const auto strain_reference = topd2::optimize_elasticity_gmsh_l_bracket(
        strain_problem, false);
      strain_problem.portable_matrix_free = true;
      strain_problem.solver = topd2::LinearSolverType::cg;
      strain_problem.solver_options.relative_tolerance = 1e-9;
      strain_problem.solver_options.maximum_iterations = 10000;
      const auto strain_portable = topd2::optimize_elasticity_gmsh_l_bracket(
        strain_problem, portable_cuda);
      double strain_gradient_gap = 0.;
      for (unsigned int i = 0; i < base.active_cells; ++i)
        strain_gradient_gap = std::max(strain_gradient_gap,
          relative_gap(strain_portable.initial_design_objective_gradient[i],
                       strain_reference.initial_design_objective_gradient[i]));
      const double strain_gap = relative_gap(strain_portable.initial_compliance,
                                             strain_reference.initial_compliance);
      if (strain_gap > 1e-7 || strain_gradient_gap > 1e-6)
        throw std::runtime_error("portable plane strain mismatch");
      std::cout << "portable_plane_strain_gap=" << strain_gap
                << " portable_plane_strain_gradient_gap=" << strain_gradient_gap << '\n';
      if (std::abs(base.initial_ks_von_mises_stress -
                   27.26575981655137) > 1e-8)
        throw std::runtime_error("independent stress reference mismatch");
      auto conservative_problem = problem;
      conservative_problem.stress_constraint->aggregation =
        topd2::ElasticityKsStressAggregation::conservative_maximum;
      const auto conservative = topd2::optimize_elasticity_gmsh_l_bracket(
        conservative_problem, false);
      const double sample_count_shift = std::log(904.0) / 2.0;
      if (std::abs(conservative.initial_ks_von_mises_stress -
                   base.initial_ks_von_mises_stress - sample_count_shift) >
          1e-8)
        throw std::runtime_error("conservative KS aggregation changed");
      auto plus = problem, minus = problem;
      constexpr double h = 1e-6;
      double derivative = 0;
      for (unsigned int i = 0; i < base.active_cells; ++i)
        {
          const double direction = std::sin(.37 * (i+1));
          plus.initial_design_active_cell_order.push_back(.4 + h*direction);
          minus.initial_design_active_cell_order.push_back(.4 - h*direction);
          derivative += base.initial_design_stress_gradient[i] * direction;
        }
      const auto p = topd2::optimize_elasticity_gmsh_l_bracket(plus, false);
      const auto m = topd2::optimize_elasticity_gmsh_l_bracket(minus, false);
      const double fd = (p.initial_ks_von_mises_stress -
                         m.initial_ks_von_mises_stress) / (2*h);
      const double error = std::abs(fd-derivative) / std::abs(fd);
      if (error > 2e-5)
        throw std::runtime_error("stress filtered adjoint mismatch");
      problem.maximum_iterations = 100;
      const auto optimized = topd2::optimize_elasticity_gmsh_l_bracket(problem, false);
      if (optimized.history.size() != 101 ||
          !std::isfinite(optimized.final_ks_von_mises_stress) ||
          optimized.final_active_volume_fraction > .401 ||
          optimized.final_ks_von_mises_stress >
            1.001 * problem.stress_constraint->upper_bound ||
          optimized.final_compliance >= optimized.initial_compliance)
        throw std::runtime_error("stress optimization smoke failed");
      problem.stress_constraint->feasible_line_search = true;
      problem.maximum_iterations = 30;
      const auto feasible = topd2::optimize_elasticity_gmsh_l_bracket(problem, false);
      if (feasible.history.size() < 2 ||
          feasible.final_compliance >= feasible.initial_compliance)
        throw std::runtime_error("feasible stress optimization made no progress");
      for (const auto &row : feasible.history)
        if (row.active_volume_fraction > .400000001 ||
            row.ks_von_mises_stress > problem.stress_constraint->upper_bound +
                                     1e-6 * problem.stress_constraint->scale)
          throw std::runtime_error("stress line search accepted an infeasible step");
      std::cout << std::setprecision(12) << "stress "
                << base.initial_ks_von_mises_stress << ", gradient error "
                << error << ", optimized stress " << optimized.final_ks_von_mises_stress
                << ", volume " << optimized.final_active_volume_fraction << '\n';
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      status = 1;
    }
  Kokkos::finalize();
  return status;
}
