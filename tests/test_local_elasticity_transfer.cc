#include "../Models/LocalElasticityTransfer.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace
{
  void require(bool condition, const char *message)
  {
    if (!condition)
      throw std::runtime_error(message);
  }
}

int main()
{
  try
    {
      {
        topd2::LocalElasticityTransferProblem bridge;
        bridge.nx = 20; bridge.ny = 4;
        bridge.width = 5; bridge.height = 1;
        bridge.filter_radius = .3;
        bridge.roles.assign(80, 0);
        for (unsigned int i = 60; i < 80; ++i) bridge.roles[i] = 1;
        bridge.bridge_support = true;
        bridge.vertical_traction = -.2;
        const auto result = topd2::evaluate_local_elasticity_transfer(
          bridge, "coarse", std::vector<double>(60, .3));
        require(std::abs(result.vertical_resultant+1) < 1e-12 &&
                result.free_residual < 1e-9 && result.compliance > 0,
                "bridge load or equilibrium mismatch");
      }
      topd2::LocalElasticityTransferProblem problem;
      problem.nx = 6;
      problem.ny = 4;
      problem.width = 2;
      problem.height = 1;
      problem.filter_radius = .45;
      problem.roles.assign(24, 0);
      problem.roles[6] = problem.roles[12] = 1;
      problem.roles[0] = -1;
      std::vector<double> design(21), plus(21), minus(21);
      constexpr double h = 1e-6;
      for (unsigned int i = 0; i < design.size(); ++i)
        {
          design[i] = .4 + .02*std::sin(i*.7);
          plus[i] = design[i] + h*std::cos(i*.7);
          minus[i] = design[i] - h*std::cos(i*.7);
        }
      const auto coarse = topd2::evaluate_local_elasticity_transfer(problem, "coarse", design);
      const auto local = topd2::evaluate_local_elasticity_transfer(problem, "local", design);
      const auto hp = topd2::evaluate_local_elasticity_transfer(problem, "hp", design);
      const auto uniform = topd2::evaluate_local_elasticity_transfer(problem, "uniform", design);
      const auto p = topd2::evaluate_local_elasticity_transfer(problem, "p", design);
      const auto adaptive_hp = topd2::evaluate_local_elasticity_transfer(problem, "adaptive_hp", design);
      const auto adaptive_hp_plus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive_hp", plus);
      const auto adaptive_hp_minus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive_hp", minus);
      require(adaptive_hp.q2_cells > 0 &&
              adaptive_hp.free_residual < 1e-9 &&
              adaptive_hp_plus.selected_parents == adaptive_hp.selected_parents &&
              adaptive_hp_minus.selected_parents == adaptive_hp.selected_parents,
              "adaptive hp selection mismatch");
      double hp_adaptive_derivative = 0;
      for (unsigned int i = 0; i < design.size(); ++i)
        hp_adaptive_derivative += adaptive_hp.gradient[i]*std::cos(i*.7);
      const double hp_adaptive_fd = (adaptive_hp_plus.compliance-adaptive_hp_minus.compliance)/(2*h);
      require(std::abs(hp_adaptive_fd-hp_adaptive_derivative) < 1e-5*std::abs(hp_adaptive_fd),
              "adaptive hp derivative mismatch");
      const auto adaptive = topd2::evaluate_local_elasticity_transfer(problem, "adaptive", design);
      const auto adaptive_plus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive", plus);
      const auto adaptive_minus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive", minus);
      require(adaptive.selected_parents.size() == 6 && adaptive.free_residual < 1e-9 &&
              adaptive_plus.selected_parents == adaptive.selected_parents &&
              adaptive_minus.selected_parents == adaptive.selected_parents,
              "adaptive elasticity selection mismatch");
      double adaptive_derivative = 0;
      for (unsigned int i = 0; i < design.size(); ++i)
        adaptive_derivative += adaptive.gradient[i]*std::cos(i*.7);
      const double adaptive_fd = (adaptive_plus.compliance-adaptive_minus.compliance)/(2*h);
      require(std::abs(adaptive_fd-adaptive_derivative) < 1e-5*std::abs(adaptive_fd),
              "adaptive elasticity derivative mismatch");
      for (const auto *r : {&coarse, &local, &hp, &uniform, &p})
        require(r->free_residual < 1e-9 && r->design_cells == 21 &&
                std::abs(r->volume-coarse.volume) < 1e-12 &&
                std::abs(r->loaded_length-1) < 1e-12 &&
                std::abs(r->vertical_resultant+1) < 1e-12,
                "local elasticity transfer or equilibrium mismatch");
      require(coarse.analysis_cells == 24 && local.analysis_cells > 24 &&
              local.hanging_nodes > 0 && hp.q2_cells > 0 &&
              hp.degrees_of_freedom < uniform.degrees_of_freedom &&
              local.compliance >= coarse.compliance-1e-8 &&
              hp.compliance >= local.compliance-1e-8 &&
              uniform.compliance >= local.compliance-1e-8,
              "local elasticity refinement mismatch");
      const auto high = topd2::evaluate_local_elasticity_transfer(problem, "hp", plus);
      const auto low = topd2::evaluate_local_elasticity_transfer(problem, "hp", minus);
      const double fd = (high.compliance-low.compliance)/(2*h);
      const double volume_fd = (high.volume-low.volume)/(2*h);
      double derivative = 0, volume_derivative = 0;
      for (unsigned int i = 0; i < design.size(); ++i)
        {
          derivative += hp.gradient[i]*std::cos(i*.7);
          volume_derivative += hp.volume_gradient[i]*std::cos(i*.7);
        }
      require(std::abs(fd-derivative) < 1e-5*std::abs(fd) &&
              std::abs(volume_fd-volume_derivative) < 1e-8,
              "local elasticity filtered derivative mismatch");
      std::cout << std::setprecision(15)
                << "{\"coarse\":" << coarse.compliance
                << ",\"local\":" << local.compliance
                << ",\"hp\":" << hp.compliance
                << ",\"uniform\":" << uniform.compliance
                << ",\"p\":" << p.compliance
                << ",\"hp_dofs\":" << hp.degrees_of_freedom
                << ",\"uniform_dofs\":" << uniform.degrees_of_freedom
                << ",\"hp_residual\":" << hp.free_residual
                << ",\"gradient_relative_error\":" << std::abs(fd-derivative)/std::abs(fd)
                << ",\"volume_gradient_error\":" << std::abs(volume_fd-volume_derivative)
                << "}\n";
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
