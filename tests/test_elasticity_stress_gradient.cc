#include "../Models/Elasticity.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace
{
  struct Case
  {
    unsigned int nx;
    unsigned int ny;
    unsigned int degree;
    topd2::DomainGeometry2D domain;
    topd2::ElasticityLoadPatch2D patch;
    topd2::MaterialInterpolation material;
    double penalty;
    double ramp_parameter;
    double ks_parameter;
  };

  bool check_case(const Case &test_case, const std::string &label)
  {
    const std::size_t count =
      static_cast<std::size_t>(test_case.nx) * test_case.ny;
    std::vector<double> density(count), direction(count);
    for (std::size_t i = 0; i < count; ++i)
      {
        density[i] = 0.46 + 0.04 * std::sin(0.63 * (i + 1));
        direction[i] = 0.12 * std::cos(0.37 * (i + 2));
      }

    constexpr double epsilon = 1e-5;
    auto evaluate = [&](const std::vector<double> &physical_density) {
      return topd2::evaluate_elasticity_cantilever_ks_maximum_von_mises(
        test_case.nx, test_case.ny, 1.3, 0.27, -1.1,
        physical_density, test_case.ks_parameter,
        topd2::LinearSolverType::sparse_direct, {},
        topd2::LinearOperatorRepresentation::assembled,
        test_case.penalty, 5e-4, test_case.material,
        test_case.ramp_parameter, test_case.patch, test_case.degree,
        test_case.domain);
    };

    const auto center = evaluate(density);
    auto plus_density = density;
    auto minus_density = density;
    for (std::size_t i = 0; i < count; ++i)
      {
        plus_density[i] += epsilon * direction[i];
        minus_density[i] -= epsilon * direction[i];
      }
    const auto plus = evaluate(plus_density);
    const auto minus = evaluate(minus_density);
    const double finite_difference = (plus.value - minus.value) / (2.0 * epsilon);
    double analytic_directional = 0.0;
    for (std::size_t i = 0; i < count; ++i)
      analytic_directional +=
        center.physical_density_sensitivities[i] * direction[i];
    const double relative_error = std::abs(analytic_directional - finite_difference) /
      std::max({1e-12, std::abs(analytic_directional),
                std::abs(finite_difference)});
    const std::size_t expected_samples = count * (test_case.degree + 1) *
      (test_case.degree + 1);

    std::cout << label << ": KS=" << center.value
              << " adjoint residual=" << center.adjoint_solve.relative_residual
              << " directional gradient=" << analytic_directional
              << " FD=" << finite_difference
              << " relative error=" << relative_error << '\n';
    if (center.quadrature_sample_count != expected_samples ||
        !std::isfinite(center.adjoint_solve.relative_residual) ||
        relative_error > 2e-5)
      {
        std::cerr << label << " KS stress total-gradient check failed\n";
        return false;
      }
    return true;
  }
}

int main()
{
  const Case simp_q1{
    4, 3, 1, {-0.3, 0.2, 2.4, 1.3}, {0.41, 0.29},
    topd2::MaterialInterpolation::simp, 2.7, 3.0, 14.0};
  const Case ramp_q2{
    3, 2, 2, {1.2, -0.4, 3.1, 1.3}, {0.36, 0.43},
    topd2::MaterialInterpolation::ramp, 3.0, 2.8, 9.0};

  if (!check_case(simp_q1, "shifted Q1 SIMP") ||
      !check_case(ramp_q2, "shifted Q2 RAMP"))
    return 1;
  std::cout << "Elasticity NAND KS stress total-gradient checks passed\n";
  return 0;
}
