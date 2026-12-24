#include "../Optimizers/ProjectedKKT.hpp"
#include <cmath>
#include <stdexcept>
#include <random>

int main()
{
  using namespace topd2;
  const auto stationary=fit_projected_kkt({-1.,-1.},{{0.,{1.,1.}}},
                                         {.4,.4},0.,1.);
  if (stationary.stationarity>1e-12 || stationary.complementarity>1e-12 ||
      std::abs(stationary.multipliers[0]-1.)>1e-12) return 1;
  const auto bounds=fit_projected_kkt({2.,-3.,.1},{{-1.,{0.,0.,0.}}},
                                     {0.,1.,.01},0.,1.);
  if (std::abs(bounds.stationarity-.01)>1e-12 || bounds.complementarity>1e-12)
    return 1;
  const auto inactive=fit_projected_kkt({1.,-1.},{{-1.,{1.,1.}}},
                                       {.4,.6},0.,1.);
  if (inactive.multipliers[0]!=0. || std::abs(inactive.stationarity-.4)>1e-12)
    return 1;
  std::mt19937 random(73);
  std::uniform_real_distribution<double> unit(0.,1.);
  for (unsigned int trial=0;trial<40;++trial)
    {
      std::vector<double> x(12), g(12), direction(12);
      for (unsigned int i=0;i<12;++i)
        { x[i]=unit(random); g[i]=2*unit(random)-1; direction[i]=2*unit(random)-1; }
      const double residual=unit(random)-.5;
      const auto fitted=fit_projected_kkt(g,{{residual,direction}},x,0.,1.);
      const auto merit=[&](double t) {
        double value=t*t*residual*residual;
        for (unsigned int i=0;i<12;++i)
          {
            const double p=x[i]-std::clamp(x[i]-g[i]-t*direction[i],0.,1.);
            value+=p*p;
          }
        return value;
      };
      const double optimum=merit(fitted.multipliers[0]);
      for (unsigned int k=0;k<=1000;++k)
        if (optimum>merit(k*.01)+1e-10) return 1;
    }
  bool rejected=false;
  try { (void)fit_projected_kkt({1.},{{0.,{1.}}},{2.},0.,1.); }
  catch (const std::invalid_argument &) { rejected=true; }
  return rejected ? 0 : 1;
}
