#include "../Models/LBracketStress3DOptimization.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int status = 0;
  try
    {
      topd2::LBracketStress3DOptions options;
      options.stress_upper_bound = 178.3360513522775;
      options.stress_scale = 145.1995745762679;
      options.maximum_iterations = argc > 1 ? std::stoul(argv[1]) : 20;
      options.move_limit = argc > 2 ? std::stod(argv[2]) : .02;
      std::vector<topd2::LBracketStress3DIteration> progress;
      options.progress = [&](const auto &row) { progress.push_back(row); };
      const auto result = topd2::optimize_l_bracket_stress_3d(options);
      if (progress.size() != result.history.size() ||
          progress.back().iteration != result.history.back().iteration ||
          progress.back().compliance != result.history.back().compliance ||
          result.history.size() != options.maximum_iterations + 1 ||
          result.density.size() != 512 ||
          !(result.history.back().compliance < result.history.front().compliance) ||
          result.history.back().volume > .401 ||
          !std::isfinite(result.history.back().ks_stress) ||
          result.history.back().residual > 1e-8)
        throw std::runtime_error("3D L-bracket optimization smoke failed");
      options.progress = {};
      options.maximum_iterations = 2;
      options.portable_matrix_free = true;
      const auto portable = topd2::optimize_l_bracket_stress_3d(options);
      if (portable.history.size() != 3 ||
          (result.history.size() > 2 &&
           std::abs(portable.final.compliance-result.history[2].compliance) >
             1e-5 * result.history[2].compliance) ||
          portable.final.relative_residual > 1e-10)
        throw std::runtime_error("portable 3D bracket optimization mismatch");
      std::cout << std::setprecision(12) << "3D compliance "
                << result.history.front().compliance << " -> "
                << result.history.back().compliance << ", KS "
                << result.history.back().ks_stress << ", volume "
                << result.history.back().volume << ", stress residual "
                << (result.history.back().ks_stress-options.stress_upper_bound) /
                     options.stress_scale << '\n';
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what() << '\n';
      status = 1;
    }
  Kokkos::finalize();
  return status;
}
