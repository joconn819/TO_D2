#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace topd2
{
  // A first, globally conservative MMA variant for continuous bounded designs
  // with one linear volume inequality. Unlike MovingAsymptotes, this class
  // requires an objective evaluator: an approximate subproblem is not accepted
  // until the actual objective at its candidate is no greater than the
  // reciprocal approximation. If it is not conservative, objective curvature
  // is increased and the subproblem is solved again (the GCMMA inner loop).
  //
  // The volume constraint is kept exactly linear in the dual solve. This is
  // conservative by construction and avoids pretending a reciprocal fit to a
  // linear volume function is an upper bound. Inequality convention:
  //   sum_i volume_gradient[i] * x[i] <= maximum_volume.
  //
  // Limitations for this initial slice: the evaluator is host-side and must
  // return the true scalar objective for a candidate design. Only one linear
  // inequality with nonnegative coefficients is supported; equalities,
  // nonlinear constraints, passive variables, checkpoint serialization, and
  // SAND are deliberately outside this class. The caller remains responsible
  // for evaluating and accepting the actual PDE state associated with `design`.
  template <typename ExecutionSpace>
  class GCMMA
  {
  public:
    using MemorySpace = typename ExecutionSpace::memory_space;
    using View = Kokkos::View<double *, MemorySpace>;
    using ObjectiveEvaluator =
      std::function<double(const std::vector<double> &)>;

    struct Options
    {
      double initial_objective_curvature = 1e-5;
      double curvature_growth = 10.0;
      unsigned int maximum_conservativeness_retries = 20;
      double asymptote_increase = 1.2;
      double asymptote_decrease = 0.7;
    };

    struct State
    {
      bool initialized = false;
      double objective_curvature = 0.0;
      std::vector<double> asymptote_lower;
      std::vector<double> asymptote_upper;
      std::vector<double> previous_design;
      std::vector<double> older_design;
    };

    GCMMA()
      : GCMMA(Options{})
    {}

    explicit GCMMA(const Options &options)
      : options_(options)
    {
      if (!(std::isfinite(options_.initial_objective_curvature) &&
            options_.initial_objective_curvature > 0.0 &&
            std::isfinite(options_.curvature_growth) &&
            options_.curvature_growth > 1.0 &&
            options_.maximum_conservativeness_retries > 0 &&
            std::isfinite(options_.asymptote_increase) &&
            options_.asymptote_increase > 1.0 &&
            std::isfinite(options_.asymptote_decrease) &&
            options_.asymptote_decrease > 0.0 &&
            options_.asymptote_decrease < 1.0))
        throw std::invalid_argument("invalid GCMMA options");
    }

    // Returns the number of rejected inner approximations from the most recent
    // update; useful for diagnosing whether the conservativeness loop engaged.
    unsigned int last_conservativeness_retries() const noexcept
    {
      return last_retries_;
    }

    double last_approximate_objective() const noexcept
    {
      return last_approximate_objective_;
    }

    double last_candidate_objective() const noexcept
    {
      return last_candidate_objective_;
    }

    State export_state() const
    {
      State state;
      state.initialized = initialized_;
      state.objective_curvature = objective_curvature_;
      if (!initialized_)
        return state;
      copy_to_host(asymptote_lower_, state.asymptote_lower);
      copy_to_host(asymptote_upper_, state.asymptote_upper);
      copy_to_host(previous_design_, state.previous_design);
      copy_to_host(older_design_, state.older_design);
      return state;
    }

    void import_state(const State &state, const std::size_t expected_size)
    {
      if (!state.initialized)
        {
          if (!state.asymptote_lower.empty() ||
              !state.asymptote_upper.empty() ||
              !state.previous_design.empty() ||
              !state.older_design.empty() ||
              state.objective_curvature != 0.0)
            throw std::invalid_argument(
              "uninitialized GCMMA state must not contain optimizer data");
          initialized_ = false;
          size_ = 0;
          objective_curvature_ = 0.0;
          asymptote_lower_ = View();
          asymptote_upper_ = View();
          previous_design_ = View();
          older_design_ = View();
          return;
        }
      if (expected_size == 0 || state.asymptote_lower.size() != expected_size ||
          state.asymptote_upper.size() != expected_size ||
          state.previous_design.size() != expected_size ||
          state.older_design.size() != expected_size ||
          !(std::isfinite(state.objective_curvature) &&
            state.objective_curvature >= options_.initial_objective_curvature))
        throw std::invalid_argument("GCMMA state size or curvature is invalid");
      for (std::size_t i = 0; i < expected_size; ++i)
        if (!(std::isfinite(state.asymptote_lower[i]) &&
              std::isfinite(state.asymptote_upper[i]) &&
              std::isfinite(state.previous_design[i]) &&
              std::isfinite(state.older_design[i]) &&
              state.asymptote_lower[i] < state.asymptote_upper[i]))
          throw std::invalid_argument("GCMMA state contains invalid values");
      asymptote_lower_ = copy_from_host(state.asymptote_lower,
                                        "gcmma_asymptote_lower");
      asymptote_upper_ = copy_from_host(state.asymptote_upper,
                                        "gcmma_asymptote_upper");
      previous_design_ = copy_from_host(state.previous_design,
                                        "gcmma_previous_design");
      older_design_ = copy_from_host(state.older_design,
                                     "gcmma_older_design");
      objective_curvature_ = state.objective_curvature;
      size_ = expected_size;
      initialized_ = true;
    }

    void update(const View &design,
                const View &objective_gradient,
                const View &volume_gradient,
                const View &updated,
                const double current_objective,
                const double maximum_volume,
                const double move_limit,
                const double lower_bound,
                const double upper_bound,
                const ObjectiveEvaluator &evaluate_objective)
    {
      const std::size_t n = design.extent(0);
      if (n == 0 || objective_gradient.extent(0) != n ||
          volume_gradient.extent(0) != n || updated.extent(0) != n ||
          design.data() == updated.data() || !evaluate_objective ||
          !(std::isfinite(current_objective) &&
            std::isfinite(maximum_volume) && maximum_volume >= 0.0 &&
            std::isfinite(move_limit) && move_limit > 0.0 &&
            std::isfinite(lower_bound) && std::isfinite(upper_bound) &&
            lower_bound < upper_bound))
        throw std::invalid_argument("invalid GCMMA update inputs");

      int invalid = 0;
      double minimum_reachable_volume = 0.0;
      Kokkos::parallel_reduce(
        "gcmma_validate_inputs",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, int &count) {
          if (!Kokkos::isfinite(design(i)) ||
              !Kokkos::isfinite(objective_gradient(i)) ||
              !Kokkos::isfinite(volume_gradient(i)) ||
              design(i) < lower_bound || design(i) > upper_bound ||
              volume_gradient(i) < 0.0)
            ++count;
        },
        invalid);
      if (invalid != 0)
        throw std::invalid_argument(
          "GCMMA requires finite, bounded designs and nonnegative volume gradients");
      Kokkos::parallel_reduce(
        "gcmma_minimum_reachable_volume",
        Kokkos::RangePolicy<ExecutionSpace>(0, n),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          sum += volume_gradient(i) *
                 fmax(lower_bound, design(i) - move_limit);
        },
        minimum_reachable_volume);
      if (minimum_reachable_volume >
          maximum_volume + 1e-12 * fmax(1.0, maximum_volume))
        throw std::invalid_argument(
          "GCMMA volume target is infeasible within bounds and move limits");

      initialize_or_move_asymptotes(design, lower_bound, upper_bound);
      View p0("gcmma_p0", n), q0("gcmma_q0", n);
      View variable_lower("gcmma_variable_lower", n);
      View variable_upper("gcmma_variable_upper", n);
      View candidate("gcmma_candidate", n);
      const auto lo = asymptote_lower_;
      const auto up = asymptote_upper_;
      const double span = upper_bound - lower_bound;
      const double move = move_limit;

      last_retries_ = 0;
      // Let curvature relax between outer iterations. Every candidate is
      // still checked, and a failed check raises curvature again. This avoids
      // carrying a needlessly stiff approximation forever after one difficult
      // trial.
      objective_curvature_ = std::max(
        options_.initial_objective_curvature,
        objective_curvature_ / options_.curvature_growth);
      for (unsigned int attempt = 0;
           attempt <= options_.maximum_conservativeness_retries;
           ++attempt)
        {
          const double curvature = objective_curvature_;
          const auto x = design;
          const auto df = objective_gradient;
          const auto dv = volume_gradient;
          Kokkos::parallel_for(
            "gcmma_build_objective_approximation",
            Kokkos::RangePolicy<ExecutionSpace>(0, n),
            KOKKOS_LAMBDA(const std::size_t i) {
              const double dl = fmax(x(i) - lo(i), 0.01 * span);
              const double du = fmax(up(i) - x(i), 0.01 * span);
              // Positive reciprocal coefficients make the approximation
              // convex. Equal curvature contributions cancel in its first
              // derivative, preserving the supplied gradient at x.
              p0(i) = (fmax(df(i), 0.0) + curvature) * du * du;
              q0(i) = (fmax(-df(i), 0.0) + curvature) * dl * dl;
              variable_lower(i) =
                fmax(fmax(lower_bound, x(i) - move), lo(i) + 1e-8 * span);
              variable_upper(i) =
                fmin(fmin(upper_bound, x(i) + move), up(i) - 1e-8 * span);
            });
          ExecutionSpace().fence();

          solve_linear_volume_subproblem(p0, q0, volume_gradient,
                                         variable_lower, variable_upper,
                                         maximum_volume, candidate);
          const std::vector<double> candidate_host = to_host(candidate);
          last_candidate_objective_ = evaluate_objective(candidate_host);
          if (!std::isfinite(last_candidate_objective_))
            throw std::runtime_error(
              "GCMMA objective evaluator returned a non-finite value");
          last_approximate_objective_ =
            approximate_objective(current_objective,
                                  design,
                                  candidate,
                                  p0,
                                  q0,
                                  lo,
                                  up);
          const double conservativeness_tolerance =
            1e-10 * std::max(1.0, std::abs(last_candidate_objective_));
          if (last_approximate_objective_ + conservativeness_tolerance >=
              last_candidate_objective_)
            {
              Kokkos::deep_copy(updated, candidate);
              save_previous_design(design);
              ExecutionSpace().fence();
              return;
            }
          if (attempt == options_.maximum_conservativeness_retries)
            break;
          objective_curvature_ *= options_.curvature_growth;
          if (!std::isfinite(objective_curvature_))
            break;
          ++last_retries_;
        }
      throw std::runtime_error(
        "GCMMA could not construct a conservative objective approximation "
        "within its retry limit");
    }

  private:
    static void copy_to_host(const View &source, std::vector<double> &target)
    {
      const auto host = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), source);
      target.resize(source.extent(0));
      for (std::size_t i = 0; i < target.size(); ++i)
        target[i] = host(i);
    }

    static std::vector<double> to_host(const View &source)
    {
      std::vector<double> result;
      copy_to_host(source, result);
      return result;
    }

    static View copy_from_host(const std::vector<double> &source,
                               const std::string &label)
    {
      View result(label, source.size());
      auto host = Kokkos::create_mirror_view(result);
      for (std::size_t i = 0; i < source.size(); ++i)
        host(i) = source[i];
      Kokkos::deep_copy(result, host);
      ExecutionSpace().fence();
      return result;
    }

  public:
    // These helpers contain Kokkos extended device lambdas. NVCC requires an
    // extended lambda's enclosing member function to be public; keep the
    // optimizer's stored state private below.
    static double approximate_objective(const double base,
                                        const View &design,
                                        const View &candidate,
                                        const View &p,
                                        const View &q,
                                        const View &lo,
                                        const View &up)
    {
      double delta = 0.0;
      Kokkos::parallel_reduce(
        "gcmma_evaluate_approximation",
        Kokkos::RangePolicy<ExecutionSpace>(0, design.extent(0)),
        KOKKOS_LAMBDA(const std::size_t i, double &sum) {
          const double lower_at_x = design(i) - lo(i);
          const double upper_at_x = up(i) - design(i);
          const double lower_at_candidate = candidate(i) - lo(i);
          const double upper_at_candidate = up(i) - candidate(i);
          sum += p(i) * (1.0 / upper_at_candidate - 1.0 / upper_at_x) +
                 q(i) * (1.0 / lower_at_candidate - 1.0 / lower_at_x);
        },
        delta);
      return base + delta;
    }

    void initialize_or_move_asymptotes(const View &design,
                                       const double lower_bound,
                                       const double upper_bound)
    {
      const std::size_t n = design.extent(0);
      if (!initialized_)
        {
          asymptote_lower_ = View("gcmma_asymptote_lower", n);
          asymptote_upper_ = View("gcmma_asymptote_upper", n);
          previous_design_ = View("gcmma_previous_design", n);
          older_design_ = View("gcmma_older_design", n);
          const auto x = design;
          const auto lo = asymptote_lower_;
          const auto up = asymptote_upper_;
          const auto previous = previous_design_;
          const auto older = older_design_;
          const double half_span = 0.5 * (upper_bound - lower_bound);
          Kokkos::parallel_for(
            "gcmma_initialize_asymptotes",
            Kokkos::RangePolicy<ExecutionSpace>(0, n),
            KOKKOS_LAMBDA(const std::size_t i) {
              lo(i) = x(i) - half_span;
              up(i) = x(i) + half_span;
              previous(i) = x(i);
              older(i) = x(i);
            });
          ExecutionSpace().fence();
          size_ = n;
          initialized_ = true;
        }
      else
        {
          if (size_ != n)
            throw std::invalid_argument(
              "GCMMA design size cannot change during an optimization");
          const auto x = design;
          const auto lo = asymptote_lower_;
          const auto up = asymptote_upper_;
          const auto previous = previous_design_;
          const auto older = older_design_;
          const double span = upper_bound - lower_bound;
          const double increase = options_.asymptote_increase;
          const double decrease = options_.asymptote_decrease;
          Kokkos::parallel_for(
            "gcmma_move_asymptotes",
            Kokkos::RangePolicy<ExecutionSpace>(0, n),
            KOKKOS_LAMBDA(const std::size_t i) {
              const double trend = (x(i) - previous(i)) *
                                   (previous(i) - older(i));
              const double factor = trend > 0.0 ? increase :
                                    (trend < 0.0 ? decrease : 1.0);
              const double lower_distance = previous(i) - lo(i);
              const double upper_distance = up(i) - previous(i);
              lo(i) = x(i) - factor * lower_distance;
              up(i) = x(i) + factor * upper_distance;
              lo(i) = fmin(lo(i), x(i) - 0.01 * span);
              up(i) = fmax(up(i), x(i) + 0.01 * span);
              lo(i) = fmax(lo(i), x(i) - 10.0 * span);
              up(i) = fmin(up(i), x(i) + 10.0 * span);
            });
          ExecutionSpace().fence();
        }
    }

    void save_previous_design(const View &design)
    {
      const auto x = design;
      const auto previous = previous_design_;
      const auto older = older_design_;
      Kokkos::parallel_for(
        "gcmma_save_design_history",
        Kokkos::RangePolicy<ExecutionSpace>(0, design.extent(0)),
        KOKKOS_LAMBDA(const std::size_t i) {
          older(i) = previous(i);
          previous(i) = x(i);
        });
    }

    // Solve the convex separable reciprocal objective plus one exact linear
    // volume inequality. For a fixed nonnegative multiplier, each scalar
    // stationarity equation is monotone and is solved by bisection. The
    // outer multiplier bisection enforces volume without approximating it.
    void solve_linear_volume_subproblem(const View &p,
                                        const View &q,
                                        const View &volume_gradient,
                                        const View &variable_lower,
                                        const View &variable_upper,
                                        const double maximum_volume,
                                        const View &candidate) const
    {
      const auto lo = asymptote_lower_;
      const auto up = asymptote_upper_;
      auto at_multiplier = [&](const double multiplier, const View &out) {
        Kokkos::parallel_for(
          "gcmma_solve_separable_stationarity",
          Kokkos::RangePolicy<ExecutionSpace>(0, p.extent(0)),
          KOKKOS_LAMBDA(const std::size_t i) {
            const double left = variable_lower(i);
            const double right = variable_upper(i);
            const double v = volume_gradient(i);
            const double stationarity_left =
              p(i) / ((up(i) - left) * (up(i) - left)) -
              q(i) / ((left - lo(i)) * (left - lo(i))) + multiplier * v;
            const double stationarity_right =
              p(i) / ((up(i) - right) * (up(i) - right)) -
              q(i) / ((right - lo(i)) * (right - lo(i))) + multiplier * v;
            if (stationarity_left >= 0.0)
              out(i) = left;
            else if (stationarity_right <= 0.0)
              out(i) = right;
            else
              {
                double a = left;
                double b = right;
                for (unsigned int iteration = 0; iteration < 64; ++iteration)
                  {
                    const double middle = 0.5 * (a + b);
                    const double derivative =
                      p(i) / ((up(i) - middle) * (up(i) - middle)) -
                      q(i) / ((middle - lo(i)) * (middle - lo(i))) +
                      multiplier * v;
                    if (derivative > 0.0)
                      b = middle;
                    else
                      a = middle;
                  }
                out(i) = 0.5 * (a + b);
              }
          });
        ExecutionSpace().fence();
      };
      auto compute_volume = [&](const double multiplier) {
        at_multiplier(multiplier, candidate);
        double volume = 0.0;
        Kokkos::parallel_reduce(
          "gcmma_subproblem_volume",
          Kokkos::RangePolicy<ExecutionSpace>(0, p.extent(0)),
          KOKKOS_LAMBDA(const std::size_t i, double &sum) {
            sum += volume_gradient(i) * candidate(i);
          },
          volume);
        return volume;
      };

      if (compute_volume(0.0) <= maximum_volume +
            1e-12 * fmax(1.0, maximum_volume))
        return;
      double upper_multiplier = 1.0;
      for (unsigned int expansion = 0;
           expansion < 80 && compute_volume(upper_multiplier) > maximum_volume;
           ++expansion)
        upper_multiplier *= 10.0;
      if (!std::isfinite(upper_multiplier) ||
          compute_volume(upper_multiplier) > maximum_volume +
            1e-10 * fmax(1.0, maximum_volume))
        throw std::runtime_error(
          "GCMMA could not bracket its exact volume multiplier");
      double lower_multiplier = 0.0;
      for (unsigned int iteration = 0; iteration < 64; ++iteration)
        {
          const double middle = 0.5 * (lower_multiplier + upper_multiplier);
          if (compute_volume(middle) > maximum_volume)
            lower_multiplier = middle;
          else
            upper_multiplier = middle;
        }
      at_multiplier(upper_multiplier, candidate);
    }

  private:
    Options options_;
    View asymptote_lower_;
    View asymptote_upper_;
    View previous_design_;
    View older_design_;
    std::size_t size_ = 0;
    double objective_curvature_ = 0.0;
    unsigned int last_retries_ = 0;
    double last_approximate_objective_ = 0.0;
    double last_candidate_objective_ = 0.0;
    bool initialized_ = false;
  };
} // namespace topd2
