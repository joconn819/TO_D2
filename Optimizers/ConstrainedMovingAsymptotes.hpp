#pragma once

#include <Kokkos_Core.hpp>
#include <Kokkos_Array.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace topd2
{
  // Separable MMA with a small number of differentiable inequality
  // constraints. Constraint values and gradients must use the same scaling;
  // values are residuals g_j(x) <= 0 at the current design. Reciprocal
  // approximations interpolate those values and gradients at x. The coupled
  // dual is solved by cyclic coordinate maximization, with scalar bisection
  // for each multiplier and a strict primal feasibility/complementarity gate.
  // This is intended for small m (typically 2-8), not thousands of
  // constraints. Degenerate or infeasible subproblems fail explicitly.
  template <typename ExecutionSpace>
  class ConstrainedMovingAsymptotes
  {
  public:
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;
    using ConstraintGradientView =
      Kokkos::View<double **, Kokkos::LayoutRight, MemorySpace>;

    void update(const View &design,
                const View &objective_gradient,
                const ConstraintGradientView &constraint_gradients,
                const std::vector<double> &constraint_values,
                const View &updated,
                const double move_limit,
                const double lower_bound,
                const double upper_bound)
    {
      const std::size_t n = design.extent(0);
      const std::size_t m = constraint_values.size();
      if (n == 0 || m == 0 || m > maximum_constraints ||
          objective_gradient.extent(0) != n ||
          constraint_gradients.extent(0) != m ||
          constraint_gradients.extent(1) != n || updated.extent(0) != n ||
          design.data() == updated.data() ||
          !(std::isfinite(move_limit) && move_limit > 0.0) ||
          !(std::isfinite(lower_bound) && std::isfinite(upper_bound) &&
            lower_bound < upper_bound))
        throw std::invalid_argument(
          "invalid constrained MMA update inputs or constraint shape");

      for (const double value : constraint_values)
        if (!std::isfinite(value))
          throw std::invalid_argument(
            "constrained MMA requires finite constraint residuals");

      const auto x = design;
      const auto dfdx = objective_gradient;
      const auto dgdx = constraint_gradients;
      int invalid_entries = 0;
      Kokkos::parallel_reduce(
        "constrained_mma_validate_inputs",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, int &invalid) {
          if (!Kokkos::isfinite(x(i)) || !Kokkos::isfinite(dfdx(i)) ||
              x(i) < lower_bound || x(i) > upper_bound)
            ++invalid;
          for (std::size_t j = 0; j < m; ++j)
            if (!Kokkos::isfinite(dgdx(j, i)))
              ++invalid;
        },
        invalid_entries);
      if (invalid_entries != 0)
        throw std::invalid_argument(
          "constrained MMA requires finite gradients and bounded designs");

      double objective_gradient_scale = 0.0;
      Kokkos::parallel_reduce(
        "constrained_mma_objective_gradient_scale",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &maximum) {
          maximum = fmax(maximum, fabs(dfdx(i)));
        },
        Kokkos::Max<double>(objective_gradient_scale));
      objective_gradient_scale = std::max(1.0, objective_gradient_scale);

      if (!initialized_)
        {
          asymptote_lower_ = View("constrained_mma_asymptote_lower", n);
          asymptote_upper_ = View("constrained_mma_asymptote_upper", n);
          previous_design_ = View("constrained_mma_previous_design", n);
          older_design_ = View("constrained_mma_older_design", n);
          const auto lo = asymptote_lower_;
          const auto up = asymptote_upper_;
          const auto prev = previous_design_;
          const auto older = older_design_;
          const double span = upper_bound - lower_bound;
          Kokkos::parallel_for(
            "constrained_mma_initialize_asymptotes",
            Kokkos::RangePolicy<ExecutionSpace>(0, n),
            KOKKOS_LAMBDA(const std::size_t i) {
              lo(i) = x(i) - 0.5 * span;
              up(i) = x(i) + 0.5 * span;
              prev(i) = x(i);
              older(i) = x(i);
            });
          size_ = n;
          initialized_ = true;
        }
      else if (size_ != n)
        throw std::invalid_argument(
          "constrained MMA design size cannot change during optimization");

      const auto lo = asymptote_lower_;
      const auto up = asymptote_upper_;
      const auto prev = previous_design_;
      const auto older = older_design_;
      const double span = upper_bound - lower_bound;
      Kokkos::parallel_for(
        "constrained_mma_update_asymptotes",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          const double trend = (x(i) - prev(i)) * (prev(i) - older(i));
          const double factor = trend > 0.0 ? 1.2 : (trend < 0.0 ? 0.7 : 1.0);
          lo(i) = x(i) - factor * (prev(i) - lo(i));
          up(i) = x(i) + factor * (up(i) - prev(i));
          lo(i) = fmin(lo(i), x(i) - 0.01 * span);
          up(i) = fmax(up(i), x(i) + 0.01 * span);
        });

      View p0("constrained_mma_p0", n), q0("constrained_mma_q0", n);
      View variable_lower("constrained_mma_variable_lower", n);
      View variable_upper("constrained_mma_variable_upper", n);
      ConstraintGradientView p("constrained_mma_p", m, n);
      ConstraintGradientView q("constrained_mma_q", m, n);
      const double regularization = 1e-8 * span * span;
      const double objective_regularization =
        regularization / objective_gradient_scale;
      const double move = move_limit;
      Kokkos::parallel_for(
        "constrained_mma_build_approximations",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          const double distance_lower = fmax(x(i) - lo(i), 0.01 * span);
          const double distance_upper = fmax(up(i) - x(i), 0.01 * span);
          variable_lower(i) = fmax(lower_bound, x(i) - move);
          variable_upper(i) = fmin(upper_bound, x(i) + move);
          p0(i) = fmax(dfdx(i) / objective_gradient_scale, 0.0) *
              distance_upper * distance_upper + objective_regularization;
          q0(i) = fmax(-dfdx(i) / objective_gradient_scale, 0.0) *
              distance_lower * distance_lower + objective_regularization;
          for (std::size_t j = 0; j < m; ++j)
            {
              p(j, i) = fmax(dgdx(j, i), 0.0) *
                distance_upper * distance_upper + regularization;
              q(j, i) = fmax(-dgdx(j, i), 0.0) *
                distance_lower * distance_lower + regularization;
            }
        });

      std::vector<double> approximation_offsets(m, 0.0);
      for (std::size_t j = 0; j < m; ++j)
        {
          double reciprocal_sum = 0.0;
          Kokkos::parallel_reduce(
            "constrained_mma_interpolation_offset",
            Kokkos::RangePolicy<ExecutionSpace>(0, n),
            KOKKOS_LAMBDA(const std::size_t i, double &sum) {
              sum += p(j, i) / (up(i) - x(i)) +
                q(j, i) / (x(i) - lo(i));
            },
            reciprocal_sum);
          approximation_offsets[j] = reciprocal_sum - constraint_values[j];
        }
      ExecutionSpace().fence();

      std::vector<double> dual(m, 0.0);
      std::vector<double> residuals(m, 0.0);
      // A coordinate search needs only its own residual. All multipliers
      // still enter the candidate, and every inequality is tested again at
      // the same dual point before a sweep can pass the stopping gates.
      auto evaluate_residual = [&](const std::size_t j) {
        Kokkos::Array<double, maximum_constraints> device_multipliers{};
        for (std::size_t k = 0; k < m; ++k)
          device_multipliers[k] = dual[k];
        double residual = 0.0;
        Kokkos::parallel_reduce(
          "constrained_mma_evaluate_constraint",
          Kokkos::RangePolicy<ExecutionSpace>(0, n),
          KOKKOS_LAMBDA(const std::size_t i, double &sum) {
            double combined_p = p0(i);
            double combined_q = q0(i);
            for (std::size_t k = 0; k < m; ++k)
              {
                combined_p += device_multipliers[k] * p(k, i);
                combined_q += device_multipliers[k] * q(k, i);
              }
            const double root_p = sqrt(combined_p);
            const double root_q = sqrt(combined_q);
            const double candidate = fmin(
              variable_upper(i), fmax(variable_lower(i),
                (root_p * lo(i) + root_q * up(i)) /
                  (root_p + root_q)));
            sum += p(j, i) / (up(i) - candidate) +
              q(j, i) / (candidate - lo(i));
          },
          residual);
        return residual - approximation_offsets[j];
      };

      // Coordinate maximization is monotone in each multiplier for this
      // convex dual. A hard sweep limit prevents silent infeasible updates.
      constexpr unsigned int maximum_sweeps = 160;
      constexpr unsigned int multiplier_bisection_steps = 128;
      constexpr double feasibility_tolerance = 2e-8;
      constexpr double active_multiplier_tolerance = 1e-12;
      bool converged = false;
      double final_maximum_violation =
        std::numeric_limits<double>::infinity();
      double final_maximum_complementarity =
        std::numeric_limits<double>::infinity();
      // For two inequalities, maximize over the first multiplier at each
      // trial of the second. Independent coordinate sweeps can stall when
      // volume and a response constraint have nearly parallel gradients.
      if (m == 2)
        {
          auto optimize_first = [&]() {
            dual[0] = 0.0;
            if (evaluate_residual(0) <= 0.0)
              return;
            double upper = 1.0;
            dual[0] = upper;
            while (evaluate_residual(0) > 0.0 && upper < 1e30)
              {
                upper *= 10.0;
                dual[0] = upper;
              }
            if (evaluate_residual(0) > 0.0)
              throw std::runtime_error(
                "constrained MMA inequality is infeasible within move bounds");
            double lower = 0.0;
            for (unsigned int k = 0; k < multiplier_bisection_steps; ++k)
              {
                const double middle = 0.5 * (lower + upper);
                if (middle == lower || middle == upper)
                  break;
                dual[0] = middle;
                if (evaluate_residual(0) > 0.0)
                  lower = middle;
                else
                  upper = middle;
              }
            dual[0] = upper;
          };
          optimize_first();
          if (evaluate_residual(1) > feasibility_tolerance)
            {
              double upper = 1.0;
              dual[1] = upper;
              optimize_first();
              while (evaluate_residual(1) > 0.0 && upper < 1e30)
                {
                  upper *= 10.0;
                  dual[1] = upper;
                  optimize_first();
                }
              if (evaluate_residual(1) > 0.0)
                throw std::runtime_error(
                  "constrained MMA inequality is infeasible within move bounds");
              double lower = 0.0;
              for (unsigned int k = 0; k < multiplier_bisection_steps; ++k)
                {
                  const double middle = 0.5 * (lower + upper);
                  if (middle == lower || middle == upper)
                    break;
                  dual[1] = middle;
                  optimize_first();
                  if (evaluate_residual(1) > 0.0)
                    lower = middle;
                  else
                    upper = middle;
                }
              dual[1] = upper;
              optimize_first();
            }
          for (std::size_t j = 0; j < m; ++j)
            residuals[j] = evaluate_residual(j);
          final_maximum_violation = 0.0;
          final_maximum_complementarity = 0.0;
          for (std::size_t j = 0; j < m; ++j)
            {
              final_maximum_violation = std::max(final_maximum_violation, residuals[j]);
              final_maximum_complementarity = std::max(final_maximum_complementarity,
                std::abs(dual[j] * residuals[j]) / std::max(1.0, std::abs(dual[j])));
              if (dual[j] > active_multiplier_tolerance &&
                  std::abs(residuals[j]) > feasibility_tolerance)
                final_maximum_violation = std::numeric_limits<double>::infinity();
            }
          converged = final_maximum_violation <= feasibility_tolerance &&
            final_maximum_complementarity <= feasibility_tolerance;
        }
      for (unsigned int sweep = 0; !converged && sweep < maximum_sweeps; ++sweep)
        {
          for (std::size_t j = 0; j < m; ++j)
            {
              dual[j] = 0.0;
              if (evaluate_residual(j) <= feasibility_tolerance)
                continue;

              double upper_multiplier = 1.0;
              dual[j] = upper_multiplier;
              auto at_upper = evaluate_residual(j);
              for (unsigned int expansion = 0;
                   expansion < 80 && at_upper > 0.0; ++expansion)
                {
                  upper_multiplier *= 10.0;
                  if (!std::isfinite(upper_multiplier) ||
                      upper_multiplier > 1e30)
                    break;
                  dual[j] = upper_multiplier;
                  at_upper = evaluate_residual(j);
                }
              if (!(at_upper <= 0.0))
                throw std::runtime_error(
                  "constrained MMA inequality is infeasible within move bounds");

              double lower_multiplier = 0.0;
              for (unsigned int iteration = 0;
                   iteration < multiplier_bisection_steps; ++iteration)
                {
                  const double middle =
                    0.5 * (lower_multiplier + upper_multiplier);
                  if (middle == lower_multiplier || middle == upper_multiplier)
                    break; // No representable midpoint remains in the bracket.
                  dual[j] = middle;
                  if (evaluate_residual(j) > 0.0)
                    lower_multiplier = middle;
                  else
                    upper_multiplier = middle;
                }
              dual[j] = upper_multiplier;
            }

          for (std::size_t j = 0; j < m; ++j)
            residuals[j] = evaluate_residual(j);
          double maximum_violation = 0.0;
          double maximum_complementarity = 0.0;
          for (std::size_t j = 0; j < m; ++j)
            {
              maximum_violation =
                std::max(maximum_violation, residuals[j]);
              maximum_complementarity = std::max(
                maximum_complementarity,
                // The dual multiplier carries objective units; normalize its
                // product with the dimensionless constraint residual so
                // equivalent objective/constraint scalings do not make this
                // absolute gate impossible to satisfy.
                std::abs(dual[j] * residuals[j]) /
                  std::max(1.0, std::abs(dual[j])));
              if (dual[j] > active_multiplier_tolerance &&
                  std::abs(residuals[j]) > feasibility_tolerance)
                maximum_violation = std::numeric_limits<double>::infinity();
            }
          final_maximum_violation = maximum_violation;
          final_maximum_complementarity = maximum_complementarity;
          if (maximum_violation <= feasibility_tolerance &&
              maximum_complementarity <= feasibility_tolerance)
            {
              converged = true;
              break;
            }
        }
      if (!converged)
        throw std::runtime_error(
          "constrained MMA dual did not satisfy feasibility and complementarity gates (maximum violation=" +
          std::to_string(final_maximum_violation) +
          ", maximum complementarity=" +
          std::to_string(final_maximum_complementarity) +
          (dual.empty() ? std::string{} :
             ", first constraint residual=" +
               std::to_string(residuals.front()) +
               ", first multiplier=" + std::to_string(dual.front())) +
          ", objective gradient scale=" +
          std::to_string(objective_gradient_scale) + ")");

      Kokkos::Array<double, maximum_constraints> device_multipliers{};
      for (std::size_t j = 0; j < m; ++j)
        device_multipliers[j] = dual[j];
      const auto result = updated;
      Kokkos::parallel_for(
        "constrained_mma_write_candidate",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i) {
          double combined_p = p0(i);
          double combined_q = q0(i);
          for (std::size_t j = 0; j < m; ++j)
            {
              combined_p += device_multipliers[j] * p(j, i);
              combined_q += device_multipliers[j] * q(j, i);
            }
          const double root_p = sqrt(combined_p);
          const double root_q = sqrt(combined_q);
          const double candidate = (root_p * lo(i) + root_q * up(i)) /
            (root_p + root_q);
          result(i) = fmin(variable_upper(i),
                           fmax(variable_lower(i), candidate));
          older(i) = prev(i);
          prev(i) = x(i);
        });
      ExecutionSpace().fence();
    }

  private:
    static constexpr std::size_t maximum_constraints = 8;
    View asymptote_lower_;
    View asymptote_upper_;
    View previous_design_;
    View older_design_;
    std::size_t size_ = 0;
    bool initialized_ = false;
  };
} // namespace topd2
