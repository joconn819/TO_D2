#pragma once

#include "../Design/DensityFilterOnTheFly.hpp"
#include "../Design/DensityProjection.hpp"
#include "../Design/DensityRegularization.hpp"
#include "../Optimizers/ConstrainedMovingAsymptotes.hpp"
#include <Kokkos_Core.hpp>
#include <array>
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

// Two-field density mapping on the same Cartesian cells as the Q1 operator.
template <int dim, typename ExecutionSpace>
class PortableDensityMap
{
  const unsigned int count;
  const std::array<unsigned int, dim> sizes;
  double beta;
  const double offset;
  const bool sensitivity_filter;
  static constexpr double threshold = .5;
  std::unique_ptr<topd2::DensityFilterOnTheFly<ExecutionSpace>> filter;
public:
  using Space = typename ExecutionSpace::memory_space;
  using Field = Kokkos::View<double *, Space>;
  using Filter = topd2::DensityFilterOnTheFly<ExecutionSpace>;

  Field design, physical, physical_gradient, design_gradient, volume_weight;
private:
  Field filtered, chain, trial, trial_filtered, regularization_gradient;
  Field dilated, nominal;
  Field mma_candidate;
  using MMA = topd2::ConstrainedMovingAsymptotes<ExecutionSpace>;
  typename MMA::ConstraintGradientView mma_volume_gradient;
  MMA mma;
public:

  PortableDensityMap(const std::array<unsigned int, dim> &sizes, const double radius,
                     const double projection_beta = 0., const double robust_offset = 0.,
                     const bool sensitivity = false)
    : count(cell_count(sizes))
    , sizes(sizes)
    , beta(projection_beta)
    , offset(robust_offset)
    , sensitivity_filter(sensitivity)
    , filter(make_filter(sizes, radius))
    , design("raw design", count)
    , physical("physical density", count)
    , physical_gradient("physical compliance gradient", count)
    , design_gradient("design compliance gradient", count)
    , volume_weight("volume transpose", count)
    , filtered("filtered density", count)
    , chain("projection chain", count)
    , trial("OC trial", count)
    , trial_filtered("OC filtered trial", count)
    , regularization_gradient("physical regularization gradient", count)
    , dilated("dilated volume density", count)
    , nominal("nominal output density", count)
  {
    Field ones("ones", count);
    Kokkos::deep_copy(ones, 1.);
    filter->apply_transpose(ones, volume_weight);
    if (sensitivity_filter) Kokkos::deep_copy(volume_weight, 1.);
    auto weights = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), volume_weight);
    auto raw = Kokkos::create_mirror_view(design);
    double mean = 0., weight_sum = 0.;
    for (unsigned int i = 0; i < count; ++i)
      {
        mean += weights(i)*std::cos(.37*i);
        weight_sum += weights(i);
      }
    mean /= weight_sum;
    double center = .4;
    if (beta > 0.)
      {
        double lo = 0., hi = 1.;
        for (unsigned int step = 0; step < 50; ++step)
          {
            const double mid = .5*(lo+hi);
            if (topd2::smooth_heaviside_projection(mid, beta, threshold-offset) < .4) lo = mid;
            else hi = mid;
          }
        center = .5*(lo+hi);
      }
    for (unsigned int i = 0; i < count; ++i)
      raw(i) = center + .05*(std::cos(.37*i)-mean);
    Kokkos::deep_copy(design, raw);
    apply();
    if (beta > 0.) normalize_initial();
  }

  void normalize_initial() const
  {
    if (beta > 0.)
      {
        // A constant shift commutes with the normalized filter.
        const auto f = filtered;
        double lo = -.1, hi = .1;
        const double b = beta;
        const double eta = threshold-offset;
        for (unsigned int step = 0; step < 50; ++step)
          {
            const double shift = .5*(lo+hi);
            double volume = 0.;
            Kokkos::parallel_reduce("initial projected volume", count,
              KOKKOS_LAMBDA(const int i, double &sum) {
                sum += topd2::smooth_heaviside_projection(f(i)+shift, b, eta);
              }, volume);
            if (volume > .4*count) hi = shift; else lo = shift;
          }
        const double shift = .5*(lo+hi);
        const auto x = design;
        Kokkos::parallel_for("initial volume shift", count,
          KOKKOS_LAMBDA(const int i) { x(i) += shift; });
        apply();
      }
  }

  void apply() const
  {
    if (sensitivity_filter) { Kokkos::deep_copy(physical, design); return; }
    if (beta == 0.) { filter->apply(design, physical); return; }
    filter->apply(design, filtered);
    topd2::apply_smooth_heaviside_projection<ExecutionSpace>(filtered, physical, beta, threshold+offset);
    if (offset > 0.)
      {
        topd2::apply_smooth_heaviside_projection<ExecutionSpace>(filtered, dilated, beta, threshold-offset);
        topd2::apply_smooth_heaviside_projection<ExecutionSpace>(filtered, nominal, beta, threshold);
      }
    const auto f = filtered, c = chain;
    const double b = beta, eta = threshold-offset;
    Kokkos::parallel_for("projected volume derivative", count,
      KOKKOS_LAMBDA(const int i) {
        c(i) = topd2::smooth_heaviside_projection_derivative(f(i), b, eta);
      });
    filter->apply_transpose(chain, volume_weight);
  }

  Field volume_field() const { return offset > 0. ? dilated : physical; }
  Field nominal_field() const { return offset > 0. ? nominal : Field(); }
  Field dilated_field() const { return offset > 0. ? dilated : Field(); }

  double regularize(const topd2::DensityRegularizationOptions &options) const
  {
    const unsigned int nz = dim == 3 ? sizes[dim-1] : 1;
    const double dz = dim == 3 ? 1./nz : 1.;
    return topd2::evaluate_density_regularization<ExecutionSpace>(
      physical, regularization_gradient, sizes[0], sizes[1], nz,
      1./sizes[0], 1./sizes[1], dz, 1./count, options);
  }

  // Independent host value for centered checks of the full objective.
  double reference_regularization(const std::vector<double> &rho,
                                  const topd2::DensityRegularizationOptions &options) const
  {
    using Type = topd2::DensityRegularizationType;
    if (options.type == Type::none) return 0.;
    const bool gradient = options.type == Type::gradient || options.type == Type::phase_field;
    const bool well = options.type == Type::double_well || options.type == Type::phase_field;
    const unsigned int nx = sizes[0], ny = sizes[1], nz = dim == 3 ? sizes[dim-1] : 1;
    double value = 0.;
    for (unsigned int i = 0; i < count; ++i)
      {
        const double r = rho[i];
        if (well) value += options.weight/options.length_scale*r*r*(1.-r)*(1.-r)/count;
        if (gradient)
          {
            const auto edge = [&](const unsigned int j, const double inverse_h) {
              const double delta = (rho[j]-r)*inverse_h;
              return .5*options.weight*options.length_scale*delta*delta/count;
            };
            if (i%nx+1 < nx) value += edge(i+1, nx);
            if ((i/nx)%ny+1 < ny) value += edge(i+nx, ny);
            if (i/(nx*ny)+1 < nz) value += edge(i+nx*ny, nz);
          }
      }
    return value;
  }

  void pullback(const bool regularized = false) const
  {
    if (sensitivity_filter)
      {
        const auto g = physical_gradient, r = regularization_gradient, out = design_gradient;
        Kokkos::parallel_for("raw sensitivity", count, KOKKOS_LAMBDA(const int i) {
          out(i) = g(i) + (regularized ? r(i) : 0.);
        });
        return;
      }
    if (beta == 0. && !regularized)
      { filter->apply_transpose(physical_gradient, design_gradient); return; }
    const auto f = filtered, c = chain, g = physical_gradient, reg = regularization_gradient;
    const double b = beta, eta = threshold+offset;
    Kokkos::parallel_for("projected gradient chain", count,
      KOKKOS_LAMBDA(const int i) {
        const double derivative = b > 0. ?
          topd2::smooth_heaviside_projection_derivative(f(i), b, eta) : 1.;
        c(i) = (g(i)+(regularized ? reg(i) : 0.))*derivative;
      });
    filter->apply_transpose(chain, design_gradient);
  }

  // The one-field filter modifies the update direction after the exact
  // derivative check; it is not the derivative of a density mapping.
  void filter_sensitivity() const
  {
    if (!sensitivity_filter) return;
    filter->apply_sensitivity(design, design_gradient, trial_filtered, .001);
    Kokkos::deep_copy(design_gradient, trial_filtered);
  }

  void update() const
  {
    if (beta > 0.) { update_projected(); return; }
    const auto x = design, g = design_gradient, w = volume_weight;
    const unsigned int n = count;
    double bound = 0.;
    Kokkos::parallel_reduce("filtered OC bound", n,
      KOKKOS_LAMBDA(const int i, double &v) {
        const double ratio = -g(i)/w(i);
        if (ratio > v) v = ratio;
      }, Kokkos::Max<double>(bound));
    double lower = 0., upper = fmax(bound, 1e-30);
    for (unsigned int step = 0; step < 60; ++step)
      {
        const double lambda = .5*(lower+upper);
        double volume = 0.;
        Kokkos::parallel_reduce("filtered OC volume", n,
          KOKKOS_LAMBDA(const int i, double &sum) {
            const double candidate = x(i)*sqrt(fmax(0., -g(i)/(lambda*w(i))));
            const double next = fmax(.001, fmax(x(i)-.1, fmin(1., fmin(x(i)+.1, candidate))));
            sum += w(i)*next;
          }, volume);
        if (volume > .4*n) lower = lambda; else upper = lambda;
      }
    Kokkos::parallel_for("filtered OC update", n, KOKKOS_LAMBDA(const int i) {
      const double candidate = x(i)*sqrt(fmax(0., -g(i)/(upper*w(i))));
      x(i) = fmax(.001, fmax(x(i)-.1, fmin(1., fmin(x(i)+.1, candidate))));
    });
    apply();
  }

  void update_projected() const
  {
    const auto x = design, g = design_gradient, w = volume_weight, t = trial, f = trial_filtered;
    const unsigned int n = count;
    const double b = beta, eta = threshold-offset;
    double bound = 0.;
    Kokkos::parallel_reduce("projected OC bound", n,
      KOKKOS_LAMBDA(const int i, double &v) {
        const double ratio = -g(i)/w(i);
        if (ratio > v) v = ratio;
      }, Kokkos::Max<double>(bound));
    double lower = 0., upper = fmax(bound, 1e-30);
    for (unsigned int step = 0; step < 60; ++step)
      {
        const double lambda = .5*(lower+upper);
        Kokkos::parallel_for("projected OC trial", n,
          KOKKOS_LAMBDA(const int i) {
            const double candidate = x(i)*sqrt(fmax(0., -g(i)/(lambda*w(i))));
            t(i) = fmax(.001, fmax(x(i)-.1, fmin(1., fmin(x(i)+.1, candidate))));
          });
        filter->apply(trial, trial_filtered);
        double volume = 0.;
        Kokkos::parallel_reduce("projected OC volume", n,
          KOKKOS_LAMBDA(const int i, double &sum) {
            sum += topd2::smooth_heaviside_projection(f(i), b, eta);
          }, volume);
        if (volume > .4*n) lower = lambda; else upper = lambda;
      }
    Kokkos::parallel_for("projected OC update", n,
      KOKKOS_LAMBDA(const int i) {
        const double candidate = x(i)*sqrt(fmax(0., -g(i)/(upper*w(i))));
        x(i) = fmax(.001, fmax(x(i)-.1, fmin(1., fmin(x(i)+.1, candidate))));
      });
    apply();
  }

  double trial_volume() const
  {
    filter->apply(trial, trial_filtered);
    const auto f = trial_filtered;
    const double b = beta, eta = threshold-offset;
    double volume = 0.;
    Kokkos::parallel_reduce("MMA physical volume", count,
      KOKKOS_LAMBDA(const int i, double &sum) {
        sum += b > 0. ? topd2::smooth_heaviside_projection(f(i), b, eta) : f(i);
      }, volume);
    return volume/count;
  }

  // Restore the physical volume at continuation boundaries. The bounded
  // shift is a continuation step and is separate from the optimizer move.
  void set_projection_beta(const double next)
  {
    if (next == beta) return;
    if (!(next >= 1. && next <= 8.))
      throw std::invalid_argument("invalid portable projection beta");
    beta = next;
    const auto x = design, t = trial;
    double lo = -1., hi = 1.;
    for (unsigned int step = 0; step < 50; ++step)
      {
        const double shift = .5*(lo+hi);
        Kokkos::parallel_for("continuation volume trial", count,
          KOKKOS_LAMBDA(const int i) { t(i) = fmax(.001, fmin(1., x(i)+shift)); });
        if (trial_volume() > .4) hi = shift; else lo = shift;
      }
    const double shift = .5*(lo+hi);
    Kokkos::parallel_for("continuation volume restore", count,
      KOKKOS_LAMBDA(const int i) { x(i) = fmax(.001, fmin(1., x(i)+shift)); });
    mma = MMA(); // Restart asymptotes after changing the objective mapping.
    apply();
  }

  // Correct nonlinear physical volume while respecting the raw move bounds.
  bool update_mma()
  {
    if (!mma_candidate.extent(0))
      {
        mma_candidate = Field("MMA candidate", count);
        mma_volume_gradient = typename MMA::ConstraintGradientView("MMA volume gradient", 1, count);
      }
    const auto w = volume_weight;
    const auto cg = mma_volume_gradient;
    const unsigned int n = count;
    Kokkos::parallel_for("MMA volume gradient", n,
      KOKKOS_LAMBDA(const int i) { cg(0,i) = w(i)/n; });
    const auto v = volume_field();
    double volume = 0.;
    Kokkos::parallel_reduce("MMA current volume", n,
      KOKKOS_LAMBDA(const int i, double &sum) { sum += v(i)/n; }, volume);
    mma.update(design, design_gradient, mma_volume_gradient, {volume-.4},
               mma_candidate, .1, .001, 1.);
    Kokkos::deep_copy(trial, mma_candidate);
    const bool corrected = trial_volume() > .4;
    if (corrected)
      {
        const auto x = design, candidate = mma_candidate, t = trial;
        double lo = 0., hi = .2;
        for (unsigned int step = 0; step < 48; ++step)
          {
            const double shift = .5*(lo+hi);
            Kokkos::parallel_for("MMA volume correction trial", n,
              KOKKOS_LAMBDA(const int i) {
                t(i) = fmax(.001, fmax(x(i)-.1, candidate(i)-shift));
              });
            if (trial_volume() > .4) lo = shift; else hi = shift;
          }
        const double shift = hi;
        Kokkos::parallel_for("MMA volume correction", n,
          KOKKOS_LAMBDA(const int i) {
            t(i) = fmax(.001, fmax(x(i)-.1, candidate(i)-shift));
          });
      }
    Kokkos::deep_copy(design, trial);
    apply();
    return corrected;
  }

  // Check the full filter chain against independent re-solves on a small mesh.
  template <typename Reference>
  double check_derivative(const Reference &reference) const
  {
    auto original = Kokkos::create_mirror(design);
    Kokkos::deep_copy(original, design);
    auto raw = Kokkos::create_mirror(design);
    const auto analytic = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_gradient);
    auto analytic_volume = Kokkos::create_mirror(volume_weight);
    Kokkos::deep_copy(analytic_volume, volume_weight);
    constexpr double eps = 1e-5;
    double worst = 0.;
    for (const unsigned int index : {0u, count/2})
      {
        Kokkos::deep_copy(raw, original);
        raw(index) += eps;
        Kokkos::deep_copy(design, raw);
        apply();
        const auto plus = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), physical);
        std::vector<double> density(count);
        double vp = 0., vm = 0.;
        for (unsigned int i = 0; i < count; ++i) density[i] = plus(i);
        const double jp = reference(density).first;
        const auto plus_volume = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), volume_field());
        for (unsigned int i = 0; i < count; ++i) vp += plus_volume(i);
        Kokkos::deep_copy(raw, original);
        raw(index) -= eps;
        Kokkos::deep_copy(design, raw);
        apply();
        const auto minus = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), physical);
        for (unsigned int i = 0; i < count; ++i) density[i] = minus(i);
        const double jm = reference(density).first;
        const auto minus_volume = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), volume_field());
        for (unsigned int i = 0; i < count; ++i) vm += minus_volume(i);
        const double fd = (jp-jm)/(2.*eps);
        worst = std::max(worst, std::abs(fd-analytic(index))/std::max(1e-10, std::abs(analytic(index))));
        const double volume_fd = (vp-vm)/(2.*eps);
        worst = std::max(worst, std::abs(volume_fd-analytic_volume(index))/
                                  std::max(1e-10, std::abs(analytic_volume(index))));
      }
    Kokkos::deep_copy(design, original);
    apply();
    return worst;
  }

private:
  static unsigned int cell_count(const std::array<unsigned int, dim> &sizes)
  {
    unsigned int n = 1;
    for (const auto s : sizes) n *= s;
    return n;
  }

  static std::unique_ptr<Filter> make_filter(const std::array<unsigned int, dim> &s,
                                             const double radius)
  {
    if constexpr (dim == 2)
      return std::make_unique<Filter>(s[0], s[1], 1./s[0], 1./s[1], radius);
    else
      return std::make_unique<Filter>(s[0], s[1], s[2], 1./s[0], 1./s[1], 1./s[2], radius);
  }

};
