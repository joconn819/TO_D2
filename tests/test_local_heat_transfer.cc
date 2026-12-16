#include "../Models/LocalHeatTransfer.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace
{
  void require(bool condition, const char *message)
  {
    if (!condition)
      throw std::runtime_error(message);
  }

  std::vector<double> step(const std::string &policy, const std::vector<double> &x)
  {
    const auto evaluation = topd2::evaluate_local_heat_transfer(policy, x);
    double scale = 0;
    for (const double v : evaluation.gradient)
      scale = std::max(scale, std::abs(v));
    // The filter is row normalized. Compute its transpose acting on uniform
    // physical volume weights on the unchanged design grid.
    const std::vector<unsigned int> parents{0, 1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14};
    std::vector<double> volume_gradient(13, 0.);
    for (unsigned int i = 0; i < 13; ++i)
      {
        std::vector<double> weights(13);
        double sum = 0;
        for (unsigned int j = 0; j < 13; ++j)
          {
            const double dx = (int(parents[i] % 4) - int(parents[j] % 4)) / 4.;
            const double dy = (int(parents[i] / 4) - int(parents[j] / 4)) / 4.;
            sum += weights[j] = std::max(0., .38 - std::hypot(dx, dy));
          }
        for (unsigned int j = 0; j < 13; ++j)
          volume_gradient[j] += weights[j] / (13 * sum);
      }
    std::vector<double> trial(13), candidate(13);
    for (unsigned int i = 0; i < 13; ++i)
      trial[i] = x[i] - .05 * evaluation.gradient[i] / scale;
    double lo = -100, hi = 100;
    for (unsigned int iteration = 0; iteration < 100; ++iteration)
      {
        const double mid = (lo + hi) / 2;
        double volume = 0;
        for (unsigned int i = 0; i < 13; ++i)
          volume += volume_gradient[i] * std::clamp(
            trial[i] - mid * volume_gradient[i], .001, 1.);
        if (volume > .4)
          lo = mid;
        else
          hi = mid;
      }
    for (unsigned int i = 0; i < 13; ++i)
      candidate[i] = std::clamp(trial[i] - hi * volume_gradient[i], .001, 1.);
    return candidate;
  }
}

int main()
{
  try
    {
      std::vector<double> x(13), direction(13), plus(13), minus(13);
      constexpr double h = 1e-6;
      for (unsigned int i = 0; i < 13; ++i)
        {
          x[i] = .4 + .03 * std::sin(i * .7);
          direction[i] = std::cos(i * .7);
          plus[i] = x[i] + h * direction[i];
          minus[i] = x[i] - h * direction[i];
        }
      const auto coarse = topd2::evaluate_local_heat_transfer("coarse", x);
      const auto local = topd2::evaluate_local_heat_transfer("local", x);
      const auto uniform = topd2::evaluate_local_heat_transfer("uniform", x);
      const auto p = topd2::evaluate_local_heat_transfer("p", x);
      const auto hp = topd2::evaluate_local_heat_transfer("hp", x);
      const auto adaptive_hp = topd2::evaluate_local_heat_transfer("adaptive_hp", x);
      const auto adaptive_hp_plus = topd2::evaluate_local_heat_transfer("adaptive_hp", plus);
      const auto adaptive_hp_minus = topd2::evaluate_local_heat_transfer("adaptive_hp", minus);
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
      const auto adaptive = topd2::evaluate_local_heat_transfer("adaptive", x);
      require(adaptive.selected_parents.size() == 4 &&
              adaptive.analysis_cells == 28 && adaptive.free_residual < 1e-9 &&
              std::abs(adaptive.volume-coarse.volume) < 1e-12,
              "adaptive heat selection or transfer mismatch");
      const auto adaptive_plus = topd2::evaluate_local_heat_transfer("adaptive", plus);
      const auto adaptive_minus = topd2::evaluate_local_heat_transfer("adaptive", minus);
      require(adaptive_plus.selected_parents == adaptive.selected_parents &&
              adaptive_minus.selected_parents == adaptive.selected_parents,
              "adaptive gradient fixture crosses a selection boundary");
      double adaptive_analytic = 0;
      for (unsigned int i = 0; i < 13; ++i)
        adaptive_analytic += adaptive.gradient[i]*direction[i];
      const double adaptive_fd = (adaptive_plus.compliance-adaptive_minus.compliance)/(2*h);
      require(std::abs(adaptive_fd-adaptive_analytic)/std::abs(adaptive_fd) < 1e-5,
              "adaptive filtered gradient mismatch");
      const auto weighted = topd2::evaluate_local_heat_transfer("adaptive_weighted", x);
      const auto weighted_plus = topd2::evaluate_local_heat_transfer("adaptive_weighted", plus);
      const auto weighted_minus = topd2::evaluate_local_heat_transfer("adaptive_weighted", minus);
      require(weighted.selected_parents.size() == 4 && weighted.free_residual < 1e-9 &&
              weighted_plus.selected_parents == weighted.selected_parents &&
              weighted_minus.selected_parents == weighted.selected_parents,
              "weighted adaptive selection mismatch");
      double weighted_analytic = 0;
      for (unsigned int i = 0; i < 13; ++i)
        weighted_analytic += weighted.gradient[i]*direction[i];
      const double weighted_fd = (weighted_plus.compliance-weighted_minus.compliance)/(2*h);
      require(std::abs(weighted_fd-weighted_analytic)/std::abs(weighted_fd) < 1e-5,
              "weighted adaptive derivative mismatch");
      require(coarse.analysis_cells == 16 && local.analysis_cells == 28 &&
              uniform.analysis_cells == 64 && local.hanging_nodes == 4,
              "unexpected refinement counts");
      require(p.q2_cells == 16 && hp.q2_cells == 4 &&
              hp.degrees_of_freedom < p.degrees_of_freedom &&
              hp.compliance >= local.compliance - 1e-10 &&
              p.compliance >= coarse.compliance - 1e-10 &&
              std::abs(p.compliance - 3.3584599571572014) < 1e-10,
              "unexpected hp refinement results");
      require(std::abs(coarse.compliance - 3.021413230922972) < 1e-10 &&
              std::abs(local.compliance - 3.171623050069593) < 1e-10 &&
              std::abs(uniform.compliance - 3.2736769609284564) < 1e-10,
              "independent Q1 response mismatch");
      for (const auto *r : {&coarse, &local, &uniform, &p, &hp})
        require(r->free_residual < 1e-9 &&
                std::abs(r->sink_length - 1) < 1e-12 &&
                std::abs(r->volume - coarse.volume) < 1e-12 &&
                r->design_cells == 13, "transfer or equilibrium mismatch");
      const double fd = (topd2::evaluate_local_heat_transfer("local", plus).compliance -
                         topd2::evaluate_local_heat_transfer("local", minus).compliance) / (2*h);
      double analytic = 0;
      for (unsigned int i = 0; i < 13; ++i)
        analytic += local.gradient[i] * direction[i];
      require(std::abs(fd - analytic) / std::abs(fd) < 1e-5,
              "local filtered gradient mismatch");
      const double hp_fd = (topd2::evaluate_local_heat_transfer("hp", plus).compliance -
                            topd2::evaluate_local_heat_transfer("hp", minus).compliance) / (2*h);
      double hp_analytic = 0;
      for (unsigned int i = 0; i < 13; ++i)
        hp_analytic += hp.gradient[i] * direction[i];
      require(std::abs(hp_fd - hp_analytic) / std::abs(hp_fd) < 1e-5,
              "hp filtered gradient mismatch");
      topd2::LocalHeatTransferProblem rectangle;
      rectangle.nx = 6;
      rectangle.ny = 4;
      rectangle.width = 2;
      rectangle.height = 1;
      rectangle.filter_radius = .45;
      rectangle.conductivity = 2;
      rectangle.source = .7;
      rectangle.roles.assign(24, 0);
      rectangle.roles[0] = 1;
      rectangle.roles[5] = -1;
      std::vector<double> rx(22), rp(22), rm(22);
      for (unsigned int i = 0; i < rx.size(); ++i)
        {
          rx[i] = .4 + .02 * std::sin(i * .3);
          rp[i] = rx[i] + h * std::cos(i * .3);
          rm[i] = rx[i] - h * std::cos(i * .3);
        }
      const auto rectangular = topd2::evaluate_local_heat_transfer(rectangle, "hp", rx);
      const auto rectangular_plus = topd2::evaluate_local_heat_transfer(rectangle, "hp", rp);
      const auto rectangular_minus = topd2::evaluate_local_heat_transfer(rectangle, "hp", rm);
      double rectangular_derivative = 0, volume_derivative = 0;
      for (unsigned int i = 0; i < rx.size(); ++i)
        {
          rectangular_derivative += rectangular.gradient[i] * std::cos(i * .3);
          volume_derivative += rectangular.volume_gradient[i] * std::cos(i * .3);
        }
      const double rectangular_fd =
        (rectangular_plus.compliance - rectangular_minus.compliance) / (2*h);
      const double volume_fd = (rectangular_plus.volume - rectangular_minus.volume) / (2*h);
      require(rectangular.design_cells == 22 && rectangular.free_residual < 1e-9 &&
              std::abs(rectangular.sink_length - 1) < 1e-12 &&
              std::abs(rectangular_fd - rectangular_derivative) <
                1e-5 * std::abs(rectangular_fd) &&
              std::abs(volume_fd - volume_derivative) < 1e-8,
              "rectangular local heat transfer mismatch");
      const auto first = step("coarse", x);
      std::stringstream checkpoint;
      checkpoint << "1 coarse local 13 " << std::setprecision(17);
      for (const double v : first)
        checkpoint << v << ' ';
      unsigned int version, size;
      std::string source, target;
      checkpoint >> version >> source >> target >> size;
      require(version == 1 && source == "coarse" && target == "local" && size == 13,
              "checkpoint identity mismatch");
      std::vector<double> restored(size);
      for (double &v : restored)
        checkpoint >> v;
      require(bool(checkpoint), "invalid checkpoint");
      const auto uninterrupted = step("local", step("local", first));
      const auto replay = step("local", step("local", restored));
      require(uninterrupted == replay, "checkpoint replay mismatch");
      std::cout << std::setprecision(12)
                << "local heat transfer: compliance " << local.compliance
                << ", gradient error " << std::abs(fd-analytic)/std::abs(fd)
                << ", hp compliance " << hp.compliance
                << ", hp DoFs " << hp.degrees_of_freedom
                << ", p compliance " << p.compliance
                << ", p DoFs " << p.degrees_of_freedom
                << ", local DoFs " << local.degrees_of_freedom
                << ", uniform compliance " << uniform.compliance
                << ", uniform DoFs " << uniform.degrees_of_freedom
                << ", hp residual " << hp.free_residual
                << ", hp gradient error " << std::abs(hp_fd-hp_analytic)/std::abs(hp_fd)
                << '\n';
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what() << '\n';
      return 1;
    }
}
