#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace topd2
{
  // Project a spectral gradient step onto box, move and linear volume bounds.
  // The caller performs the objective line search on this feasible proposal.
  class SpectralVolumeStep
  {
  public:
    std::vector<double> propose(const std::vector<double> &x,
                                const std::vector<double> &gradient,
                                const std::vector<double> &volume_gradient,
                                double volume_slack, double lower, double move,
                                bool density_metric = false)
    {
      const auto n = x.size();
      if (n == 0 || gradient.size() != n || volume_gradient.size() != n || move <= 0.)
        throw std::invalid_argument("invalid spectral volume step");
      double max_gradient = 0., max_volume = 0.;
      for (std::size_t i = 0; i < n; ++i)
        {
          max_gradient = std::max(max_gradient, std::abs(gradient[i]));
          max_volume = std::max(max_volume, volume_gradient[i]);
        }
      if (!(max_volume > 0.)) throw std::invalid_argument("invalid volume gradient");
      std::vector<double> metric(n, 1.);
      if (density_metric && max_gradient > 0.)
        for (std::size_t i = 0; i < n; ++i)
          metric[i] = std::max(x[i], lower) /
                      std::max(std::abs(gradient[i]), max_gradient*1e-8);
      double max_direction = 0., max_metric_volume = 0.;
      for (std::size_t i = 0; i < n; ++i)
        {
          max_direction = std::max(max_direction, std::abs(metric[i]*gradient[i]));
          max_metric_volume = std::max(max_metric_volume, metric[i]*volume_gradient[i]);
        }
      if (!(max_metric_volume > 0.)) throw std::invalid_argument("invalid metric volume");
      double alpha = max_direction > 0. ? move / max_direction : 1.;
      if (previous_x.size() == n)
        {
          double ss = 0., sy = 0.;
          for (std::size_t i = 0; i < n; ++i)
            {
              const double s = x[i] - previous_x[i];
              ss += s*s/metric[i];
              sy += s*(gradient[i] - previous_gradient[i]);
            }
          if (sy > 0. && ss > 0.)
            alpha = std::clamp(ss/sy, previous_alpha*.1, previous_alpha*10.);
        }
      previous_x = x;
      previous_gradient = gradient;
      previous_alpha = alpha;
      std::vector<double> result(n);
      auto project = [&](double multiplier) {
        double volume_change = 0.;
        for (std::size_t i = 0; i < n; ++i)
          {
            result[i] = std::clamp(x[i] - alpha*metric[i]*gradient[i] -
                                    multiplier*(metric[i]*volume_gradient[i]/max_metric_volume),
                                    std::max(lower, x[i]-move), std::min(1., x[i]+move));
            volume_change += volume_gradient[i]*(result[i]-x[i]);
          }
        return volume_change;
      };
      if (project(0.) > volume_slack)
        {
          double lo = 0., hi = 1.;
          for (unsigned int j = 0; j < 100 && project(hi) > volume_slack; ++j)
            hi *= 2.;
          for (unsigned int j = 0; j < 80; ++j)
            {
              const double mid = .5*(lo+hi);
              if (project(mid) > volume_slack) lo = mid;
              else hi = mid;
            }
          project(hi);
        }
      return result;
    }

  private:
    std::vector<double> previous_x, previous_gradient;
    double previous_alpha = 1.;
  };
}
