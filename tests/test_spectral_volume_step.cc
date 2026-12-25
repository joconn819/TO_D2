#include "../Optimizers/SpectralVolumeStep.hpp"
#include "../Optimizers/QuasiNewtonVolumeStep.hpp"

#include <cmath>
#include <iostream>
#include <vector>

int main()
{
  topd2::SpectralVolumeStep step;
  const std::vector<double> x{.4, .4, .4, .4}, g{-4., -2., -1., -.5}, v{1., 2., 1., 2.};
  auto check = [&](const std::vector<double> &base, const std::vector<double> &trial,
                   double slack, double move) {
    double volume = 0.;
    for (std::size_t i = 0; i < base.size(); ++i)
      {
        if (trial[i] < .001-1e-12 || trial[i] > 1.+1e-12 ||
            std::abs(trial[i]-base[i]) > move+1e-12) return false;
        volume += v[i]*(trial[i]-base[i]);
      }
    return volume <= slack+1e-12;
  };
  const auto first = step.propose(x, g, v, 0., .001, .1);
  const std::vector<double> next_gradient{-3.5, -2.2, -.9, -.6};
  const auto second = step.propose(first, next_gradient, v, 0., .001, .1);
  const auto relaxed = step.propose(second, g, v, .2, .001, .1);
  const bool passed = check(x, first, 0., .1) && check(first, second, 0., .1) &&
                      check(second, relaxed, .2, .1);
  topd2::SpectralVolumeStep density_step;
  const auto density_first = density_step.propose(x, g, v, 0., .001, .1, true);
  const auto density_second = density_step.propose(
    density_first, next_gradient, v, 0., .001, .1, true);
  if (!check(x, density_first, 0., .1) || !check(density_first, density_second, 0., .1))
    return 1;
  topd2::QuasiNewtonVolumeStep quasi;
  const auto quasi_first = quasi.propose(x, g, v, 0., .001, .1);
  const auto quasi_second = quasi.propose(quasi_first, next_gradient, v, 0., .001, .1);
  if (!check(x, quasi_first, 0., .1) || !check(quasi_first, quasi_second, 0., .1))
    return 1;
  if (!passed) std::cerr << "spectral projection violated a bound\n";
  return passed ? 0 : 1;
}
