#include "../Models/LocalHeatTransfer3D.hpp"

#include <cmath>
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
      topd2::LocalHeatTransferProblem3D problem;
      problem.width = 2;
      problem.height = 1;
      problem.depth = .75;
      problem.filter_radius = .42;
      problem.roles.assign(64, 0);
      problem.roles[0] = 1;
      problem.roles[3] = -1;
      std::vector<double> x(62), plus(62), minus(62), direction(62);
      constexpr double h = 1e-6;
      for (unsigned int i = 0; i < x.size(); ++i)
        {
          x[i] = .4 + .02 * std::sin(i * .3);
          direction[i] = std::cos(i * .3);
          plus[i] = x[i] + h * direction[i];
          minus[i] = x[i] - h * direction[i];
        }
      const auto coarse = topd2::evaluate_local_heat_transfer(problem, "coarse", x);
      const auto local = topd2::evaluate_local_heat_transfer(problem, "local", x);
      const auto uniform = topd2::evaluate_local_heat_transfer(problem, "uniform", x);
      const auto p = topd2::evaluate_local_heat_transfer(problem, "p", x);
      const auto hp = topd2::evaluate_local_heat_transfer(problem, "hp", x);
      const auto adaptive_hp = topd2::evaluate_local_heat_transfer(problem, "adaptive_hp", x);
      const auto adaptive_hp_plus = topd2::evaluate_local_heat_transfer(problem, "adaptive_hp", plus);
      const auto adaptive_hp_minus = topd2::evaluate_local_heat_transfer(problem, "adaptive_hp", minus);
      require(adaptive_hp.q2_cells > 0 &&
              adaptive_hp.free_residual < 1e-9 &&
              adaptive_hp_plus.selected_parents == adaptive_hp.selected_parents &&
              adaptive_hp_minus.selected_parents == adaptive_hp.selected_parents,
              "adaptive hp selection mismatch");
      double hp_adaptive_derivative = 0;
      for (unsigned int i = 0; i < x.size(); ++i)
        hp_adaptive_derivative += adaptive_hp.gradient[i]*direction[i];
      const double hp_adaptive_fd = (adaptive_hp_plus.compliance-adaptive_hp_minus.compliance)/(2*h);
      require(std::abs(hp_adaptive_fd-hp_adaptive_derivative) < 1e-5*std::abs(hp_adaptive_fd),
              "adaptive hp derivative mismatch");
      const auto adaptive = topd2::evaluate_local_heat_transfer(problem, "adaptive", x);
      const auto weighted = topd2::evaluate_local_heat_transfer(problem, "adaptive_weighted", x);
      const auto weighted_plus = topd2::evaluate_local_heat_transfer(problem, "adaptive_weighted", plus);
      const auto weighted_minus = topd2::evaluate_local_heat_transfer(problem, "adaptive_weighted", minus);
      require(weighted.selected_parents.size() == 8 && weighted.free_residual < 1e-9 &&
              weighted_plus.selected_parents == weighted.selected_parents &&
              weighted_minus.selected_parents == weighted.selected_parents,
              "weighted adaptive selection mismatch");
      double weighted_derivative = 0;
      for (unsigned int i = 0; i < x.size(); ++i)
        weighted_derivative += weighted.gradient[i]*direction[i];
      const double weighted_fd = (weighted_plus.compliance-weighted_minus.compliance)/(2*h);
      require(std::abs(weighted_fd-weighted_derivative) < 1e-5*std::abs(weighted_fd),
              "weighted adaptive derivative mismatch");
      const auto adaptive_plus = topd2::evaluate_local_heat_transfer(problem, "adaptive", plus);
      const auto adaptive_minus = topd2::evaluate_local_heat_transfer(problem, "adaptive", minus);
      require(adaptive.selected_parents.size() == 8 && adaptive.analysis_cells == 120 &&
              adaptive.free_residual < 1e-9 &&
              adaptive_plus.selected_parents == adaptive.selected_parents &&
              adaptive_minus.selected_parents == adaptive.selected_parents,
              "3D adaptive selection mismatch");
      double adaptive_analytic = 0;
      for (unsigned int i = 0; i < x.size(); ++i)
        adaptive_analytic += adaptive.gradient[i]*direction[i];
      const double adaptive_fd = (adaptive_plus.compliance-adaptive_minus.compliance)/(2*h);
      require(std::abs(adaptive_fd-adaptive_analytic) < 1e-5*std::abs(adaptive_fd),
              "3D adaptive gradient mismatch");
      require(coarse.analysis_cells == 64 && local.analysis_cells == 120 &&
              uniform.analysis_cells == 512 && p.q2_cells == 64 && hp.q2_cells == 8 &&
              local.hanging_nodes > 0 && hp.degrees_of_freedom < uniform.degrees_of_freedom,
              "3D refinement counts mismatch");
      for (const auto *r : {&coarse, &local, &uniform, &p, &hp})
        require(r->free_residual < 1e-9 && std::abs(r->sink_area - .75) < 1e-12 &&
                std::abs(r->volume - coarse.volume) < 1e-12 && r->design_cells == 62,
                "3D heat transfer mismatch");
      require(local.compliance >= coarse.compliance - 1e-10 &&
              uniform.compliance >= local.compliance - 1e-10 &&
              hp.compliance >= local.compliance - 1e-10,
              "3D heat response ordering mismatch");
      const auto rp = topd2::evaluate_local_heat_transfer(problem, "hp", plus);
      const auto rm = topd2::evaluate_local_heat_transfer(problem, "hp", minus);
      double analytic = 0, volume_analytic = 0;
      for (unsigned int i = 0; i < x.size(); ++i)
        {
          analytic += hp.gradient[i] * direction[i];
          volume_analytic += hp.volume_gradient[i] * direction[i];
        }
      const double fd = (rp.compliance - rm.compliance) / (2*h);
      const double volume_fd = (rp.volume - rm.volume) / (2*h);
      require(std::abs(fd - analytic) < 1e-5 * std::abs(fd) &&
              std::abs(volume_fd - volume_analytic) < 1e-8,
              "3D heat gradient mismatch");
      std::cout << "3D heat hp compliance " << hp.compliance << ", DoFs "
                << hp.degrees_of_freedom << ", uniform " << uniform.compliance
                << ", DoFs " << uniform.degrees_of_freedom
                << ", gradient error " << std::abs(fd-analytic)/std::abs(fd) << '\n';
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what() << '\n';
      return 1;
    }
}
