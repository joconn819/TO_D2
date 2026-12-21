#include "../Models/LBracketStress3D.hpp"
#include <Kokkos_Core.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::ScopeGuard kokkos(argc, argv);
  try
    {
      const bool refined = argc > 1;
      const unsigned int n = refined ? 40 : 20;
      const unsigned int nz = refined ? 4 : 2;
      const unsigned int count = n*n*nz*16/25;
      std::vector<double> density(count, .4), direction(count), plus(count), minus(count);
      const auto uniform = topd2::evaluate_l_bracket_stress_3d(n, nz, density);
      const double shift = std::log(double(uniform.sample_count)) / 2;
      if (uniform.sample_count != (refined ? 28928 : 3616) ||
          (!refined && std::abs(uniform.ks_maximum_stress - (145.1995745762679 + shift)) > 1e-7) ||
          (!refined && std::abs(uniform.compliance - 8335.098798541756) > 1e-6) ||
          std::abs(uniform.load_resultant + 1) > 1e-12)
        throw std::runtime_error("3D independent uniform reference mismatch");
      constexpr double h = 1e-6;
      for (unsigned int i = 0; i < count; ++i)
        {
          density[i] = .4 + .04*std::sin(i*.73);
          direction[i] = std::cos(i*.37);
          plus[i] = density[i] + h*direction[i];
          minus[i] = density[i] - h*direction[i];
        }
      const auto base = topd2::evaluate_l_bracket_stress_3d(n, nz, density);
      if (!refined)
        {
          const auto portable = topd2::evaluate_l_bracket_stress_3d(
            n, nz, density, 2., true);
          const auto gap = [](double a, double b) {
            return std::abs(a-b)/std::max(1., std::abs(b));
          };
          double compliance_gradient_gap = 0., stress_gradient_gap = 0.;
          for (unsigned int i = 0; i < count; ++i)
            {
              compliance_gradient_gap = std::max(compliance_gradient_gap,
                gap(portable.compliance_density_gradient[i],
                    base.compliance_density_gradient[i]));
              stress_gradient_gap = std::max(stress_gradient_gap,
                gap(portable.stress_density_gradient[i],
                    base.stress_density_gradient[i]));
            }
          const double compliance_gap = gap(portable.compliance, base.compliance);
          const double stress_gap = gap(portable.ks_maximum_stress, base.ks_maximum_stress);
          if (compliance_gap > 1e-7 || stress_gap > 1e-7 ||
              compliance_gradient_gap > 1e-6 || stress_gradient_gap > 1e-6 ||
              portable.relative_residual > 1e-10)
            throw std::runtime_error("portable 3D stress reference mismatch");
          std::cout << std::setprecision(12) << "portable_compliance_gap=" << compliance_gap
                    << " portable_stress_gap=" << stress_gap
                    << " portable_compliance_gradient_gap=" << compliance_gradient_gap
                    << " portable_stress_gradient_gap=" << stress_gradient_gap
                    << " portable_residual=" << portable.relative_residual << '\n';
        }
      const auto p = topd2::evaluate_l_bracket_stress_3d(n, nz, plus);
      const auto m = topd2::evaluate_l_bracket_stress_3d(n, nz, minus);
      double stress = 0, compliance = 0;
      for (unsigned int i = 0; i < count; ++i)
        {
          stress += base.stress_density_gradient[i] * direction[i];
          compliance += base.compliance_density_gradient[i] * direction[i];
        }
      const double stress_fd = (p.ks_maximum_stress - m.ks_maximum_stress)/(2*h);
      const double compliance_fd = (p.compliance - m.compliance)/(2*h);
      const double stress_error = std::abs(stress-stress_fd)/std::abs(stress_fd);
      const double compliance_error = std::abs(compliance-compliance_fd)/std::abs(compliance_fd);
      if (std::abs(base.compliance - (refined ? 8661.276564700733 : 8399.211791315975)) > 1e-5 ||
          std::abs(base.ks_maximum_stress -
            ((refined ? 155.78082113653832 : 171.44951927000056) + shift)) > 1e-6 ||
          stress_error > 2e-5 || compliance_error > 2e-5 ||
          base.relative_residual > 1e-8)
        throw std::runtime_error("3D stress adjoint or reference mismatch");
      std::cout << std::setprecision(12) << "3D stress " << base.ks_maximum_stress
                << ", stress gradient error " << stress_error
                << ", compliance gradient error " << compliance_error
                << ", residual " << base.relative_residual << '\n';
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what() << '\n';
      return 1;
    }
}
