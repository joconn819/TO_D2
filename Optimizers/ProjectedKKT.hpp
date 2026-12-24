#pragma once

#include "OriginalInequalityKKT.hpp"

namespace topd2
{
  struct ProjectedKKTDiagnostics
  {
    std::vector<double> multipliers;
    double stationarity = 0.;
    double complementarity = 0.;
  };

  // Objective and constraints are supplied in the caller's dimensionless
  // scaling. Fit nonnegative multipliers to the unit-step projected gradient
  // and complementarity residuals. Coordinate minimization searches all
  // breakpoints of the piecewise quadratic residual along each coordinate.
  inline ProjectedKKTDiagnostics fit_projected_kkt(
    const std::vector<double> &objective,
    const std::vector<OriginalInequalityKKTConstraint> &constraints,
    const std::vector<double> &x, const double lower, const double upper)
  {
    const std::size_t n=x.size(), m=constraints.size();
    if (!n || objective.size()!=n || !m || m>4 || !(lower<upper))
      throw std::invalid_argument("invalid projected KKT inputs");
    for (std::size_t i=0;i<n;++i)
      if (!std::isfinite(x[i]) || !std::isfinite(objective[i]) ||
          x[i]<lower || x[i]>upper)
        throw std::invalid_argument("invalid projected KKT design");
    for (const auto &c : constraints)
      {
        if (c.gradient.size()!=n || !std::isfinite(c.residual))
          throw std::invalid_argument("invalid projected KKT constraint");
        for (double v : c.gradient)
          if (!std::isfinite(v)) throw std::invalid_argument("invalid projected KKT gradient");
      }
    ProjectedKKTDiagnostics result;
    auto &lambda=result.multipliers;
    lambda.assign(m,0.);
    const auto mapping = [&](double g, std::size_t i) {
      return std::clamp(g,x[i]-upper,x[i]-lower);
    };
    const auto merit = [&]() {
      double value=0.;
      for (std::size_t i=0;i<n;++i)
        {
          double g=objective[i];
          for (std::size_t r=0;r<m;++r) g+=lambda[r]*constraints[r].gradient[i];
          const double p=mapping(g,i);
          value+=p*p;
        }
      for (std::size_t r=0;r<m;++r)
        value+=std::pow(lambda[r]*constraints[r].residual,2);
      return value;
    };
    for (unsigned int sweep=0;sweep<12;++sweep)
      {
        double improvement=0.;
        for (std::size_t r=0;r<m;++r)
          {
            std::vector<double> a(objective);
            struct Event
            {
              double t, bound;
              std::size_t i;
              bool enter;
            };
            std::vector<Event> events;
            long double aa=std::pow(constraints[r].residual,2), ab=0., cc=0.;
            for (std::size_t i=0;i<n;++i)
              {
                for (std::size_t s=0;s<m;++s)
                  if (s!=r) a[i]+=lambda[s]*constraints[s].gradient[i];
                const double b=constraints[r].gradient[i];
                const double low=x[i]-upper, high=x[i]-lower;
                const bool interior=(a[i]>low && a[i]<high) ||
                  (a[i]==low && b>0.) || (a[i]==high && b<0.);
                if (interior)
                  {
                    aa+=static_cast<long double>(b)*b;
                    ab+=static_cast<long double>(a[i])*b;
                    cc+=static_cast<long double>(a[i])*a[i];
                  }
                else
                  {
                    const double p=std::clamp(a[i],low,high);
                    cc+=static_cast<long double>(p)*p;
                  }
                if (b!=0.)
                  for (double bound : {low,high})
                    {
                      const double t=(bound-a[i])/b;
                      if (t>0. && std::isfinite(t))
                        events.push_back({t,bound,i,(b>0. && bound==low) ||
                                                   (b<0. && bound==high)});
                    }
              }
            std::sort(events.begin(),events.end(),
              [](const Event &a,const Event &b) { return a.t<b.t; });
            const double old=lambda[r];
            double best=merit(), best_t=old, candidate_t=0.;
            long double best_polynomial=std::numeric_limits<long double>::infinity();
            double lo=0.;
            for (std::size_t k=0;k<=events.size();++k)
              {
                const double hi=k<events.size() ? events[k].t :
                  std::numeric_limits<double>::infinity();
                const double t=aa>0. ? std::clamp(static_cast<double>(-ab/aa),lo,hi) : lo;
                const long double value=(aa*t+2.*ab)*t+cc;
                if (value<best_polynomial) { best_polynomial=value; candidate_t=t; }
                if (k==events.size()) break;
                const auto &e=events[k];
                const long double av=a[e.i], bv=constraints[r].gradient[e.i];
                const long double sign=e.enter ? 1. : -1.;
                aa+=sign*bv*bv;
                ab+=sign*av*bv;
                cc+=sign*(av*av-static_cast<long double>(e.bound)*e.bound);
                lo=hi;
              }
            lambda[r]=candidate_t;
            const double value=merit();
            if (value<best) best_t=candidate_t;
            lambda[r]=best_t;
            const double delta=std::abs(old-best_t);
            improvement=std::max(improvement,delta/(1.+std::abs(old)));
          }
        if (improvement<1e-10) break;
      }
    for (std::size_t i=0;i<n;++i)
      {
        double g=objective[i];
        for (std::size_t r=0;r<m;++r) g+=lambda[r]*constraints[r].gradient[i];
        result.stationarity=std::max(result.stationarity,std::abs(mapping(g,i)));
      }
    for (std::size_t r=0;r<m;++r)
      result.complementarity=std::max(result.complementarity,
        std::abs(lambda[r]*constraints[r].residual));
    return result;
  }
}
