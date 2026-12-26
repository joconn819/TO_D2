#include "LBracketStress3DOptimization.hpp"

#include "../Design/DensityFilterFromPoints.hpp"
#include "../Optimizers/ConstrainedMovingAsymptotes.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <stdexcept>

namespace topd2
{
  LBracketStress3DOptimizationResult optimize_l_bracket_stress_3d(
    const LBracketStress3DOptions &options)
  {
    if (!Kokkos::is_initialized() || options.subdivisions < 20 ||
        options.subdivisions > 60 || options.subdivisions % 20 ||
        options.maximum_iterations > 200 ||
        options.depth_subdivisions == 0 || options.depth_subdivisions > 6 ||
        static_cast<unsigned long long>(options.subdivisions) * options.subdivisions *
          options.depth_subdivisions > 21600 ||
        !(std::isfinite(options.volume_fraction) && options.volume_fraction > .001 &&
          options.volume_fraction < 1 && std::isfinite(options.filter_radius) &&
          options.filter_radius >= 0 && std::isfinite(options.move_limit) &&
          options.move_limit > 0 && options.move_limit <= 1 &&
          std::isfinite(options.stress_bound) &&
          (options.stress_objective || options.stress_measure != LBracketStressMeasure::von_mises ||
           options.stress_bound > 0) &&
          std::isfinite(options.stress_scale) && options.stress_scale > 0 &&
          std::isfinite(options.ks_parameter) && options.ks_parameter > 0 &&
          std::isfinite(options.solver_tolerance) && options.solver_tolerance > 0 &&
          options.solver_tolerance < 1 && options.solver_max_iterations > 0 &&
          std::isfinite(options.stationarity_tolerance) && options.stationarity_tolerance >= 0 &&
          options.stationarity_tolerance < 1))
      throw std::invalid_argument("invalid 3D L-bracket optimization options");
    if (options.secondary_displacement &&
        (options.stress_objective || !std::isfinite(options.secondary_displacement->upper_bound) ||
         options.secondary_displacement->upper_bound <= 0. ||
         !std::isfinite(options.secondary_displacement->scale) || options.secondary_displacement->scale <= 0.))
      throw std::invalid_argument("invalid 3D bracket displacement constraint");
    const auto *displacement_spec = options.secondary_displacement ? &*options.secondary_displacement : nullptr;
    const std::size_t count = static_cast<std::size_t>(options.subdivisions) *
      options.subdivisions * options.depth_subdivisions * 16 / 25;
    LBracketStress3DOptimizationResult result;
    result.design.assign(count, options.volume_fraction);
    if (!options.initial_design.empty())
      {
        if (options.initial_design.size() != count ||
            std::any_of(options.initial_design.begin(), options.initial_design.end(),
              [](double x) { return !std::isfinite(x) || x < .001 || x > 1.; }))
          throw std::invalid_argument("invalid 3D L-bracket initial design");
        result.design = options.initial_design;
      }
    result.density = result.design;
    LBracketStress3DEvaluator evaluator(options.subdivisions, options.depth_subdivisions,
                                        options.portable_matrix_free, options.solver_tolerance,
                                        options.solver_max_iterations);
    result.final = evaluator.evaluate(result.density, options.ks_parameter, options.stress_measure,
                                      displacement_spec, options.primary_resultant);
    const auto normalize_stress_response = [&](LBracketStress3DResult &evaluation) {
      if (options.volume_normalized_log_mean_exp)
        evaluation.ks_stress -=
          (options.stress_measure == LBracketStressMeasure::minimum_principal ? -1. : 1.) *
          std::log(static_cast<double>(evaluation.sample_count)) /
          options.ks_parameter;
    };
    const double bound_sign =
      options.stress_measure == LBracketStressMeasure::minimum_principal ? -1. : 1.;
    const auto stress_residual = [&](const LBracketStress3DResult &evaluation) {
      return bound_sign * (evaluation.ks_stress-options.stress_bound);
    };
    normalize_stress_response(result.final);
    std::vector<double> measures(count, .128 / count);
    using Filter = DensityFilterFromPoints<Kokkos::Serial, 3>;
    Filter filter(result.final.centers, measures, options.filter_radius);
    using View = Kokkos::View<double *, Kokkos::HostSpace>;
    using MMA = ConstrainedMovingAsymptotes<Kokkos::Serial>;
    View design("l_bracket_3d_design", count), density("l_bracket_3d_density", count),
         trial("l_bracket_3d_trial", count),
         physical("l_bracket_3d_physical_gradient", count),
         objective("l_bracket_3d_objective_gradient", count),
         temporary("l_bracket_3d_temporary", count),
         displacement_gradient("l_bracket_3d_displacement_gradient", count),
         volume("l_bracket_3d_volume_gradient", count),
         updated("l_bracket_3d_updated", count);
    typename MMA::ConstraintGradientView gradients(
      "l_bracket_3d_constraints", options.stress_objective ? 1 : (displacement_spec ? 3 : 2), count);
    for (std::size_t i = 0; i < count; ++i)
      {
        design(i) = result.design[i];
        physical(i) = 1. / count;
      }
    filter.apply_transpose(physical, volume);
    if (!options.initial_design.empty())
      {
        for (std::size_t i = 0; i < count; ++i) design(i) = result.design[i];
        filter.apply_density(design, density, .001, 1.);
        for (std::size_t i = 0; i < count; ++i) result.density[i] = density(i);
        result.final = evaluator.evaluate(result.density, options.ks_parameter, options.stress_measure,
                                          displacement_spec, options.primary_resultant);
        normalize_stress_response(result.final);
      }
    if (result.final.volume_fraction > options.volume_fraction + 1e-9 ||
        (!options.stress_objective && stress_residual(result.final) > 1e-6 * options.stress_scale) ||
        (displacement_spec && result.final.displacement > displacement_spec->upper_bound + 1e-6*displacement_spec->scale))
      throw std::invalid_argument("3D L-bracket initial design violates volume or stress bound");
    if (options.projected_stationarity_stop && options.stationarity_tolerance == 0.)
      throw std::invalid_argument("projected KKT stopping requires a stationarity tolerance");
    const double objective_scale = options.stress_objective ?
      std::max(std::abs(result.final.ks_stress), 1e-12) : result.final.compliance;
    MMA mma;
    // Optional diagnostic for comparing line-search decisions across backends.
    std::ofstream line_search_trace;
    if (const char *path = std::getenv("TOPD2_BRACKET_LINE_SEARCH_TRACE"))
      {
        line_search_trace.open(path);
        if (!line_search_trace)
          throw std::runtime_error("cannot open 3D bracket line-search trace");
        line_search_trace << std::setprecision(17)
          << "iteration,backtrack,step,change,compliance,volume,ks,stress_residual,accepted\n";
      }
    auto record = [&](unsigned int iteration, double change) {
      result.history.push_back({iteration, result.final.compliance,
        result.final.volume_fraction, result.final.ks_stress,
        result.final.relative_residual, change, result.final.displacement});
      if (options.progress)
        options.progress(result.history.back());
    };
    const auto check_stationarity = [&](bool projected_diagnostic = false) {
      if (options.stationarity_tolerance == 0.) return false;
      std::vector<double> objective_gradient(count), volume_gradient(count), stress_gradient(count);
      for (std::size_t i = 0; i < count; ++i)
        physical(i) = (options.stress_objective ?
          bound_sign * result.final.stress_density_gradient[i] :
          result.final.compliance_density_gradient[i]) / objective_scale;
      filter.apply_transpose(physical, objective);
      if (!options.stress_objective)
        {
          for (std::size_t i = 0; i < count; ++i)
            physical(i) = bound_sign * result.final.stress_density_gradient[i] / options.stress_scale;
          filter.apply_transpose(physical, temporary);
        }
      if (displacement_spec)
        {
          for (std::size_t i = 0; i < count; ++i)
            physical(i) = result.final.displacement_density_gradient[i]/displacement_spec->scale;
          filter.apply_transpose(physical, displacement_gradient);
        }
      for (std::size_t i = 0; i < count; ++i)
        {
          objective_gradient[i] = objective(i);
          volume_gradient[i] = volume(i);
          if (!options.stress_objective) stress_gradient[i] = temporary(i);
        }
      std::vector<OriginalInequalityKKTConstraint> constraints{
        {result.final.volume_fraction-options.volume_fraction, std::move(volume_gradient)}};
      if (!options.stress_objective)
        constraints.push_back({stress_residual(result.final)/options.stress_scale,
                               std::move(stress_gradient)});
      if (displacement_spec)
        {
          std::vector<double> gradient(count);
          for (std::size_t i = 0; i < count; ++i) gradient[i] = displacement_gradient(i);
          constraints.push_back({(result.final.displacement-displacement_spec->upper_bound)/
                                  displacement_spec->scale, std::move(gradient)});
        }
      result.kkt = estimate_original_inequality_kkt(objective_gradient, constraints,
        result.design, .001, 1., 1e-8, options.stationarity_tolerance);
      if (projected_diagnostic || options.projected_stationarity_stop)
        result.projected_kkt = fit_projected_kkt(objective_gradient, constraints,
                                                  result.design, .001, 1.);
      if (options.projected_stationarity_stop)
        return result.final.volume_fraction <= options.volume_fraction + 1e-9 &&
          (!displacement_spec || result.final.displacement <= displacement_spec->upper_bound + 1e-6*displacement_spec->scale) &&
          (options.stress_objective || stress_residual(result.final) <= 1e-6 * options.stress_scale) &&
          result.projected_kkt->stationarity <= options.stationarity_tolerance &&
          result.projected_kkt->complementarity <= options.stationarity_tolerance;
      return result.kkt->converged;
    };
    record(0, 0);
    if (check_stationarity())
      {
        result.stop_reason = options.projected_stationarity_stop ? "projected_stationarity_tolerance" : "stationarity_tolerance";
        check_stationarity(true);
        return result;
      }
    for (unsigned int iteration = 0; iteration < options.maximum_iterations; ++iteration)
      {
        for (std::size_t i = 0; i < count; ++i)
          physical(i) = (options.stress_objective ?
            bound_sign * result.final.stress_density_gradient[i] :
            result.final.compliance_density_gradient[i]) / objective_scale;
        filter.apply_transpose(physical, objective);
        if (!options.stress_objective)
          {
            for (std::size_t i = 0; i < count; ++i)
              physical(i) = bound_sign * result.final.stress_density_gradient[i] / options.stress_scale;
            filter.apply_transpose(physical, temporary);
          }
        if (displacement_spec)
          {
            for (std::size_t i = 0; i < count; ++i)
              physical(i) = result.final.displacement_density_gradient[i]/displacement_spec->scale;
            filter.apply_transpose(physical, displacement_gradient);
          }
        for (std::size_t i = 0; i < count; ++i)
          {
            gradients(0,i) = volume(i);
            if (!options.stress_objective) gradients(1,i) = temporary(i);
            if (displacement_spec) gradients(2,i) = displacement_gradient(i);
          }
        try
          {
            std::vector<double> constraints{result.final.volume_fraction - options.volume_fraction};
            if (!options.stress_objective)
              constraints.push_back(stress_residual(result.final) / options.stress_scale);
            if (displacement_spec)
              constraints.push_back((result.final.displacement-displacement_spec->upper_bound)/displacement_spec->scale);
            mma.update(design, objective, gradients, constraints,
              updated, options.move_limit, .001, 1.);
          }
        catch (const std::runtime_error &error)
          {
            throw std::runtime_error("3D L-bracket MMA update " +
              std::to_string(iteration+1) + ": " + error.what());
          }
        double step = 1., change = 0.;
        bool accepted = false;
        LBracketStress3DResult candidate;
        std::vector<double> candidate_density(count);
        for (unsigned int backtrack = 0; backtrack < 20; ++backtrack)
          {
            change = 0.;
            for (std::size_t i = 0; i < count; ++i)
              {
                trial(i) = design(i) + step * (updated(i)-design(i));
              }
            if (options.stationarity_tolerance > 0.)
              {
                // The filtered volume is linear in the raw design.
                double trial_volume = 0.;
                for (std::size_t i = 0; i < count; ++i)
                  trial_volume += volume(i) * trial(i);
                const double target = options.volume_fraction - 1e-13;
                if (trial_volume > target && target > .001)
                  {
                    const double fraction = (target-.001)/(trial_volume-.001);
                    for (std::size_t i = 0; i < count; ++i)
                      trial(i) = .001 + fraction * (trial(i)-.001);
                  }
              }
            for (std::size_t i = 0; i < count; ++i)
              {
                change = std::max(change, std::abs(trial(i)-design(i)));
              }
            filter.apply_density(trial, density, .001, 1.);
            for (std::size_t i = 0; i < count; ++i)
              candidate_density[i] = density(i);
            candidate = evaluator.evaluate(candidate_density, options.ks_parameter,
                                           options.stress_measure, displacement_spec, options.primary_resultant);
            normalize_stress_response(candidate);
            const bool stress_acceptable = options.stress_objective ?
              bound_sign * (candidate.ks_stress-result.final.ks_stress) <=
                1e-10 * objective_scale :
              stress_residual(candidate) <= 1e-6 * options.stress_scale;
            const bool candidate_accepted =
              candidate.volume_fraction <= options.volume_fraction + 1e-9 && stress_acceptable &&
              (!displacement_spec || candidate.displacement <= displacement_spec->upper_bound + 1e-6*displacement_spec->scale);
            if (line_search_trace.is_open())
              line_search_trace << iteration+1 << ',' << backtrack << ',' << step << ','
                << change << ',' << candidate.compliance << ',' << candidate.volume_fraction << ','
                << candidate.ks_stress << ',' << stress_residual(candidate)/options.stress_scale
                << ',' << candidate_accepted << '\n';
            if (candidate_accepted)
              {
                accepted = true;
                break;
              }
            step *= .5;
          }
        if (!accepted)
          {
            result.stop_reason = "feasible_step_not_found";
            break;
          }
        if (step < 1.)
          mma = MMA{};
        for (std::size_t i = 0; i < count; ++i)
          {
            design(i) = trial(i);
            result.design[i] = design(i);
          }
        result.density = std::move(candidate_density);
        result.final = std::move(candidate);
        record(iteration+1, change);
        if (check_stationarity())
          {
            result.stop_reason = options.projected_stationarity_stop ? "projected_stationarity_tolerance" : "stationarity_tolerance";
            break;
          }
      }
    check_stationarity(true);
    return result;
  }
}
