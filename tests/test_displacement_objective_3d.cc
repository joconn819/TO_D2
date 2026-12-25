#include "../Models/DisplacementObjective3D.hpp"
#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  constexpr unsigned int nx = 6, ny = 3, nz = 3;
  constexpr unsigned int count = nx * ny * nz;
  constexpr double step = 1e-5;
  std::vector<double> density(count), direction(count), plus(count), minus(count);
  for (unsigned int i = 0; i < count; ++i)
    {
      density[i] = 0.4 + 0.05 * std::sin(0.7 * i);
      direction[i] = std::cos(0.37 * i);
      plus[i] = density[i] + step * direction[i];
      minus[i] = density[i] - step * direction[i];
    }
  bool passed = true;
  for (const auto representation : {topd2::LinearOperatorRepresentation::assembled,
                                     topd2::LinearOperatorRepresentation::matrix_free_portable})
    {
      topd2::StressConstraint3D stress;
      stress.ks_parameter = 3.;
      stress.region = {{.25, .75, .15, .85, .15, .85}};
      const auto evaluate = [&](const std::vector<double> &field) {
        return topd2::evaluate_elasticity_stress_3d(nx, ny, nz, field, stress, representation);
      };
      const auto center = evaluate(density);
      const double difference = (evaluate(plus).value - evaluate(minus).value)/(2*step);
      double derivative = 0.;
      for (unsigned int i = 0; i < count; ++i)
        derivative += center.physical_density_gradient[i]*direction[i];
      const double error = std::abs(derivative-difference)/std::max(1., std::abs(difference));
      std::cout << "stress operator=" << static_cast<int>(representation)
                << " derivative=" << derivative << " finite_difference=" << difference
                << " error=" << error << '\n';
      passed = passed && std::isfinite(error) && error < 2e-5;
    }
  for (const auto representation : {topd2::LinearOperatorRepresentation::assembled,
                                     topd2::LinearOperatorRepresentation::matrix_free_portable})
    for (const bool magnitude : {false, true})
      {
        topd2::DisplacementObjective3D objective;
        objective.point = {{0.81, 0.61, 0.41}};
        objective.direction = {{0.2, -1.0, 0.3}};
        objective.magnitude = magnitude;
        const auto evaluate = [&](const std::vector<double> &field) {
          return topd2::evaluate_elasticity_displacement_3d(
            nx, ny, nz, field, objective, representation);
        };
        const auto center = evaluate(density);
        const double difference = (evaluate(plus).value - evaluate(minus).value) / (2 * step);
        double derivative = 0.0;
        for (unsigned int i = 0; i < count; ++i)
          derivative += center.physical_density_gradient[i] * direction[i];
        const double error = std::abs(derivative - difference) /
                             std::max(1.0, std::abs(difference));
        std::cout << "magnitude=" << magnitude << " operator="
                  << static_cast<int>(representation) << " derivative=" << derivative
                  << " finite_difference=" << difference << " error=" << error << '\n';
        passed = passed && std::isfinite(error) && error < 2e-5;
        objective.point[0] = 0.0;
        const auto clamped = evaluate(density);
        passed = passed && std::abs(clamped.value) < 1e-12;
        for (const double value : clamped.physical_density_gradient)
          passed = passed && std::abs(value) < 1e-12;
      }
  Kokkos::finalize();
  return passed ? 0 : 1;
}
