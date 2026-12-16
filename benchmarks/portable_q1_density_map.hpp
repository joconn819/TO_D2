#pragma once

#include "../Design/DensityFilterOnTheFly.hpp"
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
  std::unique_ptr<topd2::DensityFilterOnTheFly<ExecutionSpace>> filter;
public:
  using Space = typename ExecutionSpace::memory_space;
  using Field = Kokkos::View<double *, Space>;
  using Filter = topd2::DensityFilterOnTheFly<ExecutionSpace>;

  Field design, physical, physical_gradient, design_gradient, volume_weight;

  PortableDensityMap(const std::array<unsigned int, dim> &sizes, const double radius)
    : count(cell_count(sizes))
    , filter(make_filter(sizes, radius))
    , design("raw design", count)
    , physical("physical density", count)
    , physical_gradient("physical compliance gradient", count)
    , design_gradient("design compliance gradient", count)
    , volume_weight("volume transpose", count)
  {
    Field ones("ones", count);
    Kokkos::deep_copy(ones, 1.);
    filter->apply_transpose(ones, volume_weight);
    auto weights = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), volume_weight);
    auto raw = Kokkos::create_mirror_view(design);
    double mean = 0., weight_sum = 0.;
    for (unsigned int i = 0; i < count; ++i)
      {
        mean += weights(i)*std::cos(.37*i);
        weight_sum += weights(i);
      }
    mean /= weight_sum;
    for (unsigned int i = 0; i < count; ++i)
      raw(i) = .4 + .05*(std::cos(.37*i)-mean);
    Kokkos::deep_copy(design, raw);
    apply();
  }

  void apply() const { filter->apply(design, physical); }
  void pullback() const { filter->apply_transpose(physical_gradient, design_gradient); }

  void update() const
  {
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

  // Check the full filter chain against independent re-solves on a small mesh.
  template <typename Reference>
  double check_derivative(const Reference &reference) const
  {
    auto original = Kokkos::create_mirror(design);
    Kokkos::deep_copy(original, design);
    auto raw = Kokkos::create_mirror(design);
    const auto analytic = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_gradient);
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
        for (unsigned int i = 0; i < count; ++i) density[i] = plus(i);
        const double jp = reference(density).first;
        Kokkos::deep_copy(raw, original);
        raw(index) -= eps;
        Kokkos::deep_copy(design, raw);
        apply();
        const auto minus = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), physical);
        for (unsigned int i = 0; i < count; ++i) density[i] = minus(i);
        const double jm = reference(density).first;
        const double fd = (jp-jm)/(2.*eps);
        worst = std::max(worst, std::abs(fd-analytic(index))/std::max(1e-10, std::abs(analytic(index))));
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
