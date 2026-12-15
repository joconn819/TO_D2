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
