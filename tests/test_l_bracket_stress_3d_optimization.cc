#include "../Models/LBracketStress3DOptimization.hpp"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

static void check_scoped()
{
  topd2::LBracketStress3DOptions options;
  options.stress_bound = 145.3;
  options.stress_scale = 145.1995745762679;
  options.volume_normalized_log_mean_exp = true;
  options.maximum_iterations = 1;
  options.move_limit = .02;
  options.secondary_displacement = topd2::LBracketDisplacement3D{};
  options.secondary_displacement->upper_bound = 2300.;
  options.secondary_displacement->scale = 2300.;
  const auto limited = topd2::optimize_l_bracket_stress_3d(options);
  options.secondary_displacement->upper_bound = 2200.;
  bool rejected = false;
  try { topd2::optimize_l_bracket_stress_3d(options); }
  catch (const std::invalid_argument &) { rejected = true; }
  if (!rejected) throw std::runtime_error("infeasible 3D displacement seed was accepted");
  options.secondary_displacement->upper_bound = 2300.;
  options.stress_bound = 1e6;
  const auto relaxed_stress = topd2::optimize_l_bracket_stress_3d(options);
  double stress_gap = 0.;
  for (std::size_t i = 0; i < limited.design.size(); ++i)
    {
      stress_gap = std::max(stress_gap, std::abs(limited.design[i]-relaxed_stress.design[i]));
    }
  if (stress_gap < 1e-6)
    throw std::runtime_error("3D stress constraint did not affect the update");
  for (const auto &row : limited.history)
    if (row.displacement > 2300.+.0023 || row.ks_stress > 145.3+.000146)
      throw std::runtime_error("3D scoped feasibility failed");
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  if (argc > 1 && std::string(argv[1]) == "--scoped")
    {
      int status = 0;
      try { check_scoped(); }
      catch (const std::exception &error) { std::cerr << error.what() << '\n'; status = 1; }
      Kokkos::finalize();
      return status;
    }
  int status = 0;
  try
    {
      topd2::LBracketStress3DOptions options;
      options.stress_bound = 178.3360513522775;
      options.stress_scale = 145.1995745762679;
      options.maximum_iterations = argc > 1 ? std::stoul(argv[1]) : 20;
      options.move_limit = argc > 2 ? std::stod(argv[2]) : .02;
      std::vector<topd2::LBracketStress3DIteration> progress;
      options.progress = [&](const auto &row) { progress.push_back(row); };
      const auto result = topd2::optimize_l_bracket_stress_3d(options);
      options.progress = {};
      options.maximum_iterations = 1;
      options.stationarity_tolerance = .99;
      const auto loose_kkt = topd2::optimize_l_bracket_stress_3d(options);
      if (!loose_kkt.kkt || !loose_kkt.kkt->converged ||
          loose_kkt.stop_reason != "stationarity_tolerance" || loose_kkt.history.size() != 1)
        throw std::runtime_error("initial KKT stop failed");
      options.stationarity_tolerance = 1e-12;
      options.maximum_iterations = 0;
      const auto strict_kkt = topd2::optimize_l_bracket_stress_3d(options);
      if (!strict_kkt.kkt || strict_kkt.kkt->converged ||
          strict_kkt.stop_reason != "iteration_limit")
        throw std::runtime_error("strict KKT diagnostic failed");
      options.maximum_iterations = 2;
      const auto corrected = topd2::optimize_l_bracket_stress_3d(options);
      if (corrected.history.size() != 3)
        throw std::runtime_error("KKT volume correction did not advance");
      for (const auto &row : corrected.history)
        if (row.volume > options.volume_fraction + 1e-12)
          throw std::runtime_error("KKT trial exceeded the volume bound");
      options.stationarity_tolerance = 0.;
      options.maximum_iterations = argc > 1 ? std::stoul(argv[1]) : 20;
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
      options.initial_design = result.design;
      options.maximum_iterations = 0;
      const auto restarted = topd2::optimize_l_bracket_stress_3d(options);
      if (restarted.history.size() != 1 ||
          std::abs(restarted.final.compliance-result.final.compliance) >
            1e-9 * result.final.compliance ||
          std::abs(restarted.final.ks_stress-result.final.ks_stress) > 1e-8)
        throw std::runtime_error("3D bracket initial design replay failed");
      options.initial_design.pop_back();
      bool rejected = false;
      try { topd2::optimize_l_bracket_stress_3d(options); }
      catch (const std::invalid_argument &) { rejected = true; }
      if (!rejected) throw std::runtime_error("invalid initial design accepted");
      options.initial_design.clear();
      const double original_bound = options.stress_bound;
      options.stress_bound = 1.;
      rejected = false;
      try { topd2::optimize_l_bracket_stress_3d(options); }
      catch (const std::invalid_argument &) { rejected = true; }
      if (!rejected) throw std::runtime_error("infeasible initial stress accepted");
      options.stress_bound = original_bound;
      options.maximum_iterations = 2;
      options.portable_matrix_free = true;
      const auto portable = topd2::optimize_l_bracket_stress_3d(options);
      if (portable.history.size() != 3 ||
          (result.history.size() > 2 &&
           std::abs(portable.final.compliance-result.history[2].compliance) >
             1e-5 * result.history[2].compliance) ||
          portable.final.relative_residual > 1e-10)
        throw std::runtime_error("portable 3D bracket optimization mismatch");
      options.portable_matrix_free = false;
      options.maximum_iterations = 2;
      options.volume_normalized_log_mean_exp = true;
      for (const auto measure : {topd2::LBracketStressMeasure::maximum_principal,
                                 topd2::LBracketStressMeasure::minimum_principal})
        {
          options.stress_measure = measure;
          const bool maximum = measure == topd2::LBracketStressMeasure::maximum_principal;
          options.stress_bound = maximum ? 175. : -150.;
          options.stress_scale = maximum ? 147. : 125.;
          const auto principal = topd2::optimize_l_bracket_stress_3d(options);
          if (principal.history.size() != 3 ||
              (maximum ? 1. : -1.) * (principal.history.back().ks_stress -
                options.stress_bound) > 1e-6*options.stress_scale ||
              principal.history.back().volume > options.volume_fraction + 1e-9 ||
              principal.history.back().compliance >= principal.history.front().compliance)
            throw std::runtime_error("principal stress optimization smoke failed");
        }
      options.stress_objective = true;
      for (const auto measure : {topd2::LBracketStressMeasure::von_mises,
                                 topd2::LBracketStressMeasure::maximum_principal,
                                 topd2::LBracketStressMeasure::minimum_principal})
        {
          options.stress_measure = measure;
          const auto objective = topd2::optimize_l_bracket_stress_3d(options);
          const double sign = measure == topd2::LBracketStressMeasure::minimum_principal ? -1. : 1.;
          if (objective.history.size() != 3 ||
              sign*(objective.history.back().ks_stress-objective.history.front().ks_stress) >= 0 ||
              objective.history.back().volume > options.volume_fraction + 1e-9)
            throw std::runtime_error("stress objective optimization smoke failed");
        }
      std::cout << std::setprecision(12) << "3D compliance "
                << result.history.front().compliance << " -> "
                << result.history.back().compliance << ", KS "
                << result.history.back().ks_stress << ", volume "
                << result.history.back().volume << ", stress residual "
                << (result.history.back().ks_stress-options.stress_bound) /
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
