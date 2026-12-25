#pragma once

#include "SpectralVolumeStep.hpp"
#include <algorithm>
#include <cmath>
#include <deque>
#include <numeric>
#include <vector>

namespace topd2
{
  // Limited-memory BFGS on the reduced gradient, followed by a box/volume
  // projection. Fall back to the spectral proposal if projection loses descent.
  class QuasiNewtonVolumeStep
  {
    using Vector = std::vector<double>;
    struct Pair { Vector s, y; double inverse_sy; };
    std::deque<Pair> memory;
    Vector previous_x, previous_reduced;
    SpectralVolumeStep fallback;

    static double dot(const Vector &a, const Vector &b)
    {
      return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
    }

  public:
    Vector propose(const Vector &x, const Vector &g, const Vector &v,
                   double slack, double lower, double move)
    {
      const std::size_t n = x.size();
      // Estimate the volume multiplier using variables away from their bounds.
      double gv = 0., vv = 0.;
      for (std::size_t i = 0; i < n; ++i)
        if (x[i] > lower+1e-8 && x[i] < 1.-1e-8)
          { gv += g[i]*v[i]; vv += v[i]*v[i]; }
      const double multiplier = slack <= 1e-8 && vv > 0. ? std::max(0., -gv/vv) : 0.;
      Vector reduced(n);
      for (std::size_t i = 0; i < n; ++i)
        reduced[i] = g[i]+multiplier*v[i];
      if (previous_x.size() == n)
        {
          Pair pair{Vector(n), Vector(n), 0.};
          for (std::size_t i = 0; i < n; ++i)
            {
              pair.s[i] = x[i]-previous_x[i];
              pair.y[i] = reduced[i]-previous_reduced[i];
            }
          const double sy = dot(pair.s, pair.y);
          if (sy > 1e-12*std::sqrt(dot(pair.s, pair.s)*dot(pair.y, pair.y)) && sy > 0.)
            {
              pair.inverse_sy = 1./sy;
              if (memory.size() == 5) memory.pop_front();
              memory.push_back(std::move(pair));
            }
        }
      previous_x = x;
      previous_reduced = reduced;
      Vector q = reduced;
      for (std::size_t i = 0; i < n; ++i)
        if ((x[i] <= lower+1e-10 && q[i] > 0.) || (x[i] >= 1.-1e-10 && q[i] < 0.))
          q[i] = 0.;
      Vector coefficients(memory.size());
      for (std::size_t k = memory.size(); k-- > 0;)
        {
          coefficients[k] = memory[k].inverse_sy*dot(memory[k].s, q);
          for (std::size_t i = 0; i < n; ++i) q[i] -= coefficients[k]*memory[k].y[i];
        }
      double scale = 1.;
      if (!memory.empty())
        {
          const auto &last = memory.back();
          scale = 1./(last.inverse_sy*dot(last.y, last.y));
        }
      else
        {
          double maximum = 0.;
          for (double value : q) maximum = std::max(maximum, std::abs(value));
          if (maximum > 0.) scale = move/maximum;
        }
      for (double &value : q) value *= scale;
      for (std::size_t k = 0; k < memory.size(); ++k)
        {
          const double beta = memory[k].inverse_sy*dot(memory[k].y, q);
          for (std::size_t i = 0; i < n; ++i)
            q[i] += memory[k].s[i]*(coefficients[k]-beta);
        }
      double vmax = *std::max_element(v.begin(), v.end());
      Vector result(n);
      auto project = [&](double lambda) {
        double change = 0.;
        for (std::size_t i = 0; i < n; ++i)
          {
            result[i] = std::clamp(x[i]-q[i]-lambda*v[i]/vmax,
                                   std::max(lower, x[i]-move), std::min(1., x[i]+move));
            change += v[i]*(result[i]-x[i]);
          }
        return change;
      };
      if (project(0.) > slack)
        {
          double lo = 0., hi = 1.;
          for (unsigned int k = 0; k < 100 && project(hi) > slack; ++k) hi *= 2.;
          for (unsigned int k = 0; k < 80; ++k)
            {
              const double mid = .5*(lo+hi);
              if (project(mid) > slack) lo = mid;
              else hi = mid;
            }
          project(hi);
        }
      double slope = 0.;
      for (std::size_t i = 0; i < n; ++i) slope += g[i]*(result[i]-x[i]);
      if (!(slope < 0.))
        {
          memory.clear();
          return fallback.propose(x, g, v, slack, lower, move);
        }
      return result;
    }
  };
}
