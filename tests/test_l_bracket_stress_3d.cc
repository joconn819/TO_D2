#include "../Models/LBracketStress3D.hpp"
#include "../Responses/PrincipalStress.hpp"
#include <Kokkos_Core.hpp>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::ScopeGuard kokkos(argc, argv);
  try
    {
      if (argc > 1 && std::string(argv[1]) == "--scoped")
        {
          constexpr unsigned int count = 512;
          constexpr double h = 1e-6;
          std::vector<double> x(count), plus(count), minus(count), direction(count);
          for (unsigned int i = 0; i < count; ++i)
            {
              x[i] = .4+.04*std::sin(i*.73);
              direction[i] = std::cos(i*.37);
              plus[i] = x[i]+h*direction[i];
              minus[i] = x[i]-h*direction[i];
            }
          topd2::LBracketDisplacement3D spec;
          topd2::LBracketStress3DEvaluator direct(20, 2, false), portable(20, 2, true);
          const auto measure = topd2::LBracketStressMeasure::von_mises;
          const auto base = direct.evaluate(x, 2., measure, &spec);
          const auto p = direct.evaluate(plus, 2., measure, &spec);
          const auto m = direct.evaluate(minus, 2., measure, &spec);
          const auto gpu = portable.evaluate(x, 2., measure, &spec);
          spec.resultant[0] = .5;
          const auto scaled = direct.evaluate(x, 2., measure, &spec);
          double derivative = 0., gradient_gap = 0.;
          for (unsigned int i = 0; i < count; ++i)
            {
              derivative += base.displacement_density_gradient[i]*direction[i];
              gradient_gap = std::max(gradient_gap, std::abs(base.displacement_density_gradient[i]-
                                                            gpu.displacement_density_gradient[i]));
            }
          const double fd = (p.displacement-m.displacement)/(2*h);
          if (std::abs(derivative-fd) > 2e-5*std::abs(fd) ||
              std::abs(base.displacement-gpu.displacement) > 1e-6*base.displacement ||
              gradient_gap > 1e-5*std::max(1., std::abs(derivative)) ||
              std::abs(base.ks_stress-scaled.ks_stress) > 1e-9 ||
              std::abs(scaled.displacement-.5*base.displacement) > 1e-8*base.displacement)
            throw std::runtime_error("3D scoped load or displacement adjoint mismatch");
          const std::array<double, 3> compression{{-1., 0., 0.}};
          const auto compressed = direct.evaluate(x, 2., measure, &spec, compression);
          const auto compressed_plus = direct.evaluate(plus, 2., measure, &spec, compression);
          const auto compressed_minus = direct.evaluate(minus, 2., measure, &spec, compression);
          const auto compressed_portable = portable.evaluate(x, 2., measure, &spec, compression);
          double stress_derivative = 0.;
          for (unsigned int i = 0; i < count; ++i)
            stress_derivative += compressed.stress_density_gradient[i]*direction[i];
          const double stress_fd = (compressed_plus.ks_stress-compressed_minus.ks_stress)/(2*h);
          if (std::abs(stress_derivative-stress_fd) > 2e-5*std::abs(stress_fd) ||
              std::abs(compressed.ks_stress-compressed_portable.ks_stress) > 1e-6 ||
              std::abs(compressed.displacement-scaled.displacement) > 1e-8*base.displacement ||
              std::abs(compressed.ks_stress-base.ks_stress) < 1e-3)
            throw std::runtime_error("3D compression stress or load isolation mismatch");
          std::cout << std::setprecision(12) << "displacement " << base.displacement
                    << " derivative " << derivative << " finite difference " << fd
                    << " gradient gap " << gradient_gap << '\n';
          return 0;
        }
      if (argc == 4 && std::string(argv[1]) == "--evaluate-maximum-field")
        {
          std::ifstream input(argv[2]);
          if (!input) throw std::runtime_error("cannot open density field");
          std::string line;
          std::getline(input, line);
          if (line != "x,y,z,design,density")
            throw std::runtime_error("unexpected density header");
          std::vector<double> density;
          std::vector<std::array<double, 3>> centers;
          while (std::getline(input, line))
            {
              for (char &c : line)
                if (c == ',') c = ' ';
              std::istringstream row(line);
              std::array<double, 3> center;
              double design, physical;
              if (!(row >> center[0] >> center[1] >> center[2] >> design >> physical))
                throw std::runtime_error("invalid density row");
              centers.push_back(center);
              density.push_back(physical);
            }
          const auto result = topd2::evaluate_l_bracket_stress_3d(
            20, 2, density, 2., true, topd2::LBracketStressMeasure::maximum_principal);
          for (std::size_t i = 0; i < centers.size(); ++i)
            for (unsigned int d = 0; d < 3; ++d)
              if (std::abs(centers[i][d]-result.centers[i][d]) > 1e-10)
                throw std::runtime_error("density field is not in native cell order");
          std::ofstream output(argv[3]);
          if (!output) throw std::runtime_error("cannot write gradient");
          output << std::setprecision(17) << "stress_gradient,compliance_gradient\n";
          for (std::size_t i = 0; i < density.size(); ++i)
            output << result.stress_density_gradient[i] << ','
                   << result.compliance_density_gradient[i] << '\n';
          output.close();
          if (!output) throw std::runtime_error("cannot write gradient");
          std::cout << std::setprecision(17)
                    << "{\"ks\":" << result.ks_stress
                    << ",\"compliance\":" << result.compliance
                    << ",\"sample_count\":" << result.sample_count
                    << ",\"residual\":" << result.relative_residual << "}\n";
          return 0;
        }
      if (argc > 1 && std::string(argv[1]) == "--principal")
        {
          using namespace topd2;
          const auto eigen = evaluate_principal_stress(
            {{2,2,-1,1,0,0}}, PrincipalStress::maximum);
          const auto repeated = evaluate_principal_stress(
            {{2,2,-1,0,0,0}}, PrincipalStress::maximum);
          if (std::abs(eigen.value-3) > 1e-12 ||
              std::abs(eigen.projector[3]-.5) > 1e-12 ||
              std::abs(repeated.projector[0]-.5) > 1e-12 ||
              std::abs(repeated.projector[1]-.5) > 1e-12)
            throw std::runtime_error("principal eigensystem mismatch");
          Kokkos::View<double **> device_results("principal device test", 4, 7);
          Kokkos::parallel_for("principal device evaluation", 4, KOKKOS_LAMBDA(const int i) {
            const std::array<double, 6> stress{{2.+i, 2., -1., i == 3 ? 0. : 1., 0., 0.}};
            const auto result = evaluate_principal_stress_unchecked(stress,
              i % 2 ? PrincipalStress::minimum : PrincipalStress::maximum);
            device_results(i, 0) = result.value;
            for (unsigned int j = 0; j < 6; ++j) device_results(i, j+1) = result.projector[j];
          });
          const auto host_results = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), device_results);
          for (unsigned int i = 0; i < 4; ++i)
            {
              const auto expected = evaluate_principal_stress(
                {{2.+i, 2., -1., i == 3 ? 0. : 1., 0., 0.}},
                i % 2 ? PrincipalStress::minimum : PrincipalStress::maximum);
              if (std::abs(host_results(i, 0)-expected.value) > 1e-12)
                throw std::runtime_error("device principal value mismatch");
              for (unsigned int j = 0; j < 6; ++j)
                if (std::abs(host_results(i,j+1)-expected.projector[j]) > 1e-12)
                  throw std::runtime_error("device principal projector mismatch");
            }
          constexpr unsigned int count = 512;
          constexpr double h = 1e-6;
          std::vector<double> density(count), direction(count), plus(count), minus(count);
          for (unsigned int i = 0; i < count; ++i)
            {
              density[i] = .4 + .04*std::sin(i*.73);
              direction[i] = std::cos(i*.37);
              plus[i] = density[i] + h*direction[i];
              minus[i] = density[i] - h*direction[i];
            }
          for (const auto measure : {LBracketStressMeasure::maximum_principal,
                                     LBracketStressMeasure::minimum_principal})
            {
              const bool maximum = measure == LBracketStressMeasure::maximum_principal;
              const auto evaluate = [&](const auto &d, bool portable = false) {
                return evaluate_l_bracket_stress_3d(20, 2, d, 2., portable, measure);
              };
              const auto base = evaluate(density);
              const auto p = evaluate(plus), m = evaluate(minus);
              const auto portable = evaluate(density, true);
              double derivative = 0, gap = 0;
              for (unsigned int i = 0; i < count; ++i)
                {
                  derivative += base.stress_density_gradient[i]*direction[i];
                  gap = std::max(gap, std::abs(base.stress_density_gradient[i] -
                                               portable.stress_density_gradient[i]));
                }
              const double fd = (p.ks_stress-m.ks_stress)/(2*h);
              const double normalized = base.ks_stress -
                (maximum ? 1. : -1.) * std::log(double(base.sample_count))/2;
              const double signed_peak = (maximum ? 1. : -1.) * base.sampled_extreme_stress;
              const double signed_ks = (maximum ? 1. : -1.) * base.ks_stress;
              if (signed_ks < signed_peak - 1e-10 ||
                  signed_ks - signed_peak > std::log(double(base.sample_count))/2 + 1e-10 ||
                  std::abs(portable.sampled_extreme_stress -
                           base.sampled_extreme_stress) > 1e-6)
                throw std::runtime_error("principal stress aggregate bounds mismatch");
              if (std::abs(normalized-(maximum ? 175.3409541328841 : -149.56826525455753)) > 1e-6 ||
                  std::abs(derivative-(maximum ? -103.67782943795973 : -84.09558380672695)) > 1e-5 ||
                  std::abs(derivative-fd) > 2e-5*std::abs(fd) ||
                  std::abs(base.ks_stress-portable.ks_stress) > 1e-6 ||
                  gap > 1e-5)
                throw std::runtime_error("principal stress response or adjoint mismatch");
              std::cout << std::setprecision(12) << "principal " << maximum
                        << " normalized " << normalized << " derivative " << derivative
                        << " finite difference " << fd << " backend gradient gap " << gap << '\n';
            }
          return 0;
        }
      const bool refined = argc > 1;
      const unsigned int n = refined ? 40 : 20;
      const unsigned int nz = refined ? 4 : 2;
      const unsigned int count = n*n*nz*16/25;
      std::vector<double> density(count, .4), direction(count), plus(count), minus(count);
      const auto uniform = topd2::evaluate_l_bracket_stress_3d(n, nz, density);
      const double shift = std::log(double(uniform.sample_count)) / 2;
      if (uniform.sample_count != (refined ? 28928 : 3616) ||
          (!refined && std::abs(uniform.ks_stress - (145.1995745762679 + shift)) > 1e-7) ||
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
          topd2::LBracketStress3DEvaluator evaluator(n, nz, true);
          const auto measure = topd2::LBracketStressMeasure::von_mises;
          const auto initial = evaluator.evaluate(std::vector<double>(count, .4), 2., measure);
          const auto portable = evaluator.evaluate(density, 2., measure);
          const auto replay = evaluator.evaluate(std::vector<double>(count, .4), 2., measure);
          if (std::abs(initial.compliance-uniform.compliance) > 1e-5 ||
              std::abs(replay.compliance-initial.compliance) > 1e-5 ||
              std::abs(replay.ks_stress-initial.ks_stress) > 1e-6)
            throw std::runtime_error("stale 3D bracket operator after density change");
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
          const double stress_gap = gap(portable.ks_stress, base.ks_stress);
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
      const double stress_fd = (p.ks_stress - m.ks_stress)/(2*h);
      const double compliance_fd = (p.compliance - m.compliance)/(2*h);
      const double stress_error = std::abs(stress-stress_fd)/std::abs(stress_fd);
      const double compliance_error = std::abs(compliance-compliance_fd)/std::abs(compliance_fd);
      if (std::abs(base.compliance - (refined ? 8661.276564700733 : 8399.211791315975)) > 1e-5 ||
          std::abs(base.ks_stress -
            ((refined ? 155.78082113653832 : 171.44951927000056) + shift)) > 1e-6 ||
          stress_error > 2e-5 || compliance_error > 2e-5 ||
          base.relative_residual > 1e-8)
        throw std::runtime_error("3D stress adjoint or reference mismatch");
      std::cout << std::setprecision(12) << "3D stress " << base.ks_stress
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
