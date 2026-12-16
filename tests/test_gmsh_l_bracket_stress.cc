#include "../Models/Elasticity.hpp"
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
