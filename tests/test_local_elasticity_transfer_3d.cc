#include "../Models/LocalElasticityTransfer3D.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace
{
  void require(const bool condition, const char *message)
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
        topd2::LocalElasticityTransferProblem3D bridge;
        bridge.nx = 20; bridge.ny = 1; bridge.nz = 2;
        bridge.width = 5; bridge.height = 1; bridge.depth = 1;
        bridge.filter_radius = .3;
        bridge.roles.assign(40, 0);
        for (unsigned int i = 20; i < 40; ++i) bridge.roles[i] = 1;
        bridge.bridge_support = true;
        bridge.vertical_traction = -.2;
        const auto result = topd2::evaluate_local_elasticity_transfer(
          bridge, "coarse", std::vector<double>(20, .3));
        require(std::abs(result.vertical_resultant+1) < 1e-12 &&
                result.free_residual < 1e-9 && result.compliance > 0,
                "bridge load or equilibrium mismatch");
      }
      topd2::LocalElasticityTransferProblem3D problem;
      problem.width = 2;
      problem.height = 1;
      problem.depth = .75;
      problem.filter_radius = .42;
      problem.roles.assign(64, 0);
      problem.roles[0] = 1;
      problem.roles[3] = -1;
      std::vector<double> x(62), plus(62), minus(62);
      constexpr double h = 1e-6;
      for (unsigned int i = 0; i < x.size(); ++i)
        {
          x[i] = .4 + .02*std::sin(i*.3);
          plus[i] = x[i] + h*std::cos(i*.3);
          minus[i] = x[i] - h*std::cos(i*.3);
        }
      const auto coarse = topd2::evaluate_local_elasticity_transfer(problem, "coarse", x);
      const auto local = topd2::evaluate_local_elasticity_transfer(problem, "local", x);
      const auto hp = topd2::evaluate_local_elasticity_transfer(problem, "hp", x);
      const auto uniform = topd2::evaluate_local_elasticity_transfer(problem, "uniform", x);
      const auto adaptive_hp = topd2::evaluate_local_elasticity_transfer(problem, "adaptive_hp", x);
      const auto adaptive_hp_plus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive_hp", plus);
      const auto adaptive_hp_minus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive_hp", minus);
      require(adaptive_hp.q2_cells > 0 &&
              adaptive_hp.free_residual < 1e-9 &&
              adaptive_hp_plus.selected_parents == adaptive_hp.selected_parents &&
              adaptive_hp_minus.selected_parents == adaptive_hp.selected_parents,
              "adaptive hp selection mismatch");
      double hp_adaptive_derivative = 0;
      for (unsigned int i = 0; i < x.size(); ++i)
        hp_adaptive_derivative += adaptive_hp.gradient[i]*std::cos(i*.3);
      const double hp_adaptive_fd = (adaptive_hp_plus.compliance-adaptive_hp_minus.compliance)/(2*h);
      require(std::abs(hp_adaptive_fd-hp_adaptive_derivative) < 1e-5*std::abs(hp_adaptive_fd),
              "adaptive hp derivative mismatch");
      const auto adaptive = topd2::evaluate_local_elasticity_transfer(problem, "adaptive", x);
      const auto adaptive_plus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive", plus);
      const auto adaptive_minus = topd2::evaluate_local_elasticity_transfer(problem, "adaptive", minus);
      require(adaptive.selected_parents.size() == 8 && adaptive.free_residual < 1e-9 &&
              adaptive_plus.selected_parents == adaptive.selected_parents &&
              adaptive_minus.selected_parents == adaptive.selected_parents,
              "3D adaptive elasticity selection mismatch");
      double adaptive_derivative = 0;
      for (unsigned int i = 0; i < x.size(); ++i)
        adaptive_derivative += adaptive.gradient[i]*std::cos(i*.3);
      const double adaptive_fd = (adaptive_plus.compliance-adaptive_minus.compliance)/(2*h);
      require(std::abs(adaptive_fd-adaptive_derivative) < 1e-5*std::abs(adaptive_fd),
              "3D adaptive elasticity derivative mismatch");
      require(coarse.analysis_cells == 64 && local.analysis_cells == 120 &&
              local.hanging_nodes > 0 && hp.q2_cells == 8 &&
              hp.degrees_of_freedom < uniform.degrees_of_freedom &&
              local.compliance >= coarse.compliance-1e-8 &&
              hp.compliance >= local.compliance-1e-8 &&
              uniform.compliance >= local.compliance-1e-8,
              "3D elasticity refinement mismatch");
      for (const auto *r : {&coarse, &local, &hp, &uniform})
        require(r->free_residual < 1e-9 && r->design_cells == 62 &&
                std::abs(r->volume-coarse.volume) < 1e-12 &&
                std::abs(r->loaded_area-.75) < 1e-12 &&
                std::abs(r->vertical_resultant+.75) < 1e-12,
                "3D elasticity transfer or load mismatch");
      const auto high = topd2::evaluate_local_elasticity_transfer(problem, "hp", plus);
      const auto low = topd2::evaluate_local_elasticity_transfer(problem, "hp", minus);
      const double fd = (high.compliance-low.compliance)/(2*h);
      const double volume_fd = (high.volume-low.volume)/(2*h);
      double derivative = 0, volume_derivative = 0;
      for (unsigned int i = 0; i < x.size(); ++i)
        {
          derivative += hp.gradient[i]*std::cos(i*.3);
          volume_derivative += hp.volume_gradient[i]*std::cos(i*.3);
        }
      require(std::abs(fd-derivative) < 1e-5*std::abs(fd) &&
              std::abs(volume_fd-volume_derivative) < 1e-8,
              "3D elasticity filtered derivative mismatch");
      std::cout << std::setprecision(12) << "3D elasticity hp compliance " << hp.compliance
                << ", DoFs " << hp.degrees_of_freedom << ", uniform " << uniform.compliance
                << ", DoFs " << uniform.degrees_of_freedom << ", gradient error "
                << std::abs(fd-derivative)/std::abs(fd) << '\n';
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
