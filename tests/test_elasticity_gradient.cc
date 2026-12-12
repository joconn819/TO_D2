#include "../Models/Elasticity.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

int check_gradient(const std::string &backend)
{
  constexpr unsigned int nx = 8;
  constexpr unsigned int ny = 4;
  constexpr double step = 1e-5;
  std::vector<double> design(nx * ny);
  std::vector<double> direction(nx * ny);
  for (unsigned int i = 0; i < nx * ny; ++i)
    {
      design[i] = 0.36 + 0.05 * std::sin(0.7 * i);
      direction[i] = (i % 2 == 0 ? -0.15 : 0.15);
    }

  auto evaluate = [&](const std::vector<double> &density) {
    return topd2::evaluate_elasticity_cantilever_compliance(
      nx, ny, 1.0, 0.3, -1.0, density, 0.35, backend == "cuda");
  };
  const auto center = evaluate(design);
  std::vector<double> plus_design = design;
  std::vector<double> minus_design = design;
  for (unsigned int i = 0; i < nx * ny; ++i)
    {
      plus_design[i] += step * direction[i];
      minus_design[i] -= step * direction[i];
    }
  const double finite_difference =
    (evaluate(plus_design).compliance - evaluate(minus_design).compliance) /
    (2.0 * step);
  double analytic_directional = 0.0;
  for (unsigned int i = 0; i < nx * ny; ++i)
    analytic_directional += center.design_sensitivities[i] * direction[i];

  const double relative_error = std::abs(analytic_directional - finite_difference) /
                                std::max(1.0, std::abs(finite_difference));
  if (relative_error > 2e-5)
    {
      std::cerr << "elasticity gradient check failed on " << backend
                << ": analytic=" << analytic_directional
                << ", finite difference=" << finite_difference
                << ", relative error=" << relative_error << '\n';
      return EXIT_FAILURE;
    }

  topd2::ElasticityDisplacementProjectionConstraint2D displacement_constraint;
  displacement_constraint.point = {{0.8, 0.5}};
  displacement_constraint.direction = {{0.0, -1.0}};
  auto evaluate_displacement = [&](const std::vector<double> &density) {
    return topd2::evaluate_elasticity_cantilever_compliance(
      nx, ny, 1.0, 0.3, -1.0, density, 0.35, backend == "cuda", {}, {},
      displacement_constraint);
  };
  const auto displacement_center = evaluate_displacement(design);
  const double displacement_finite_difference =
    (evaluate_displacement(plus_design).displacement_projection -
     evaluate_displacement(minus_design).displacement_projection) /
    (2.0 * step);
  double displacement_analytic_directional = 0.0;
  for (unsigned int i = 0; i < nx * ny; ++i)
    displacement_analytic_directional +=
      displacement_center.displacement_projection_sensitivities[i] *
      direction[i];
  const double displacement_relative_error =
    std::abs(displacement_analytic_directional -
             displacement_finite_difference) /
    std::max(1.0, std::abs(displacement_finite_difference));
  if (displacement_relative_error > 5e-5)
    {
      std::cerr << "elasticity displacement adjoint gradient check failed on "
                << backend << ": analytic="
                << displacement_analytic_directional
                << ", finite difference=" << displacement_finite_difference
                << ", relative error=" << displacement_relative_error << '\n';
      return EXIT_FAILURE;
    }

  const std::vector<topd2::ElasticityLoadCase2D> load_cases{
    {"upper", 0.5, -1.0, {0.75, 0.2}},
    {"lower", 0.5, -1.0, {0.25, 0.2}}};
  const topd2::DomainGeometry2D domain{-1.5, 2.0, 2.5, 0.75};
  auto evaluate_multi = [&](const std::vector<double> &density) {
    return topd2::evaluate_elasticity_cantilever_compliance_multi(
      nx, ny, 1.0, 0.3, load_cases, density, 0.35, backend == "cuda", domain);
  };
  const auto multi_center = evaluate_multi(design);
  double explicit_weighted_response = 0.0;
  for (const auto &load_case : load_cases)
    explicit_weighted_response += load_case.weight *
      topd2::evaluate_elasticity_cantilever_compliance(
        nx, ny, 1.0, 0.3, load_case.vertical_traction, design, 0.35,
        backend == "cuda", load_case.patch, domain).compliance;
  if (std::abs(multi_center.compliance - explicit_weighted_response) > 1e-11)
    {
      std::cerr << "multi-load elasticity response ignored translated domain on "
                << backend << '\n';
      return EXIT_FAILURE;
    }
  const double multi_finite_difference =
    (evaluate_multi(plus_design).compliance -
     evaluate_multi(minus_design).compliance) / (2.0 * step);
  double multi_analytic_directional = 0.0;
  for (unsigned int i = 0; i < nx * ny; ++i)
    multi_analytic_directional +=
      multi_center.design_sensitivities[i] * direction[i];
  const double multi_relative_error =
    std::abs(multi_analytic_directional - multi_finite_difference) /
    std::max(1.0, std::abs(multi_finite_difference));
  if (multi_relative_error > 2e-5)
    {
      std::cerr << "two-load elasticity gradient check failed on " << backend
                << ": analytic=" << multi_analytic_directional
                << ", finite difference=" << multi_finite_difference
                << ", relative error=" << multi_relative_error << '\n';
      return EXIT_FAILURE;
    }
  return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: elasticity_gradient serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = check_gradient("serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = check_gradient("cuda");
#endif
    else
      std::cerr << "requested elasticity gradient backend is unavailable\n";
  }
  Kokkos::finalize();
  return result;
}
