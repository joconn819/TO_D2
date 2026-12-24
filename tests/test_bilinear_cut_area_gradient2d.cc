#include "../Geometry/BilinearCutAreaGradient2D.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace topd2::geometry;

int main()
{
  const auto close = [](double a, double b, double tolerance) {
    return std::abs(a-b) <= tolerance*std::max(1.,std::abs(b));
  };
  const auto analytic = bilinear_cut_area_2d({{-.4,-.4,1.6,.6}},2.,3.);
  if (!close(analytic.area,6*.4*std::log(2.),1e-12)) return 1;
  const auto vertical = bilinear_cut_area_2d({{-.3,.7,.7,-.3}},1.,1.);
  if (!close(vertical.area,.3,1e-12) || !close(vertical.gradient[0],-.35,1e-12) ||
      !close(vertical.gradient[1],-.15,1e-12)) return 1;
  double maximum_error = 0.;
  for (const auto phi : {std::array<double,4>{{-.4,-.4,1.6,.6}},
                         std::array<double,4>{{-.3,.7,.7,-.3}},
                         std::array<double,4>{{1.,-2.,1.,-.2}},
                         std::array<double,4>{{-.7,.2,1.4,-.1}},
                         std::array<double,4>{{-.4,.6,-.2,1.1}}})
    {
      const auto result = bilinear_cut_area_2d(phi,1.7,.8);
      double scale_direction = 0.;
      for (unsigned int k = 0; k < 4; ++k)
        {
          auto plus = phi, minus = phi;
          constexpr double h = 1e-6;
          plus[k] += h; minus[k] -= h;
          const double fd = (bilinear_cut_area_2d(plus,1.7,.8).area -
                             bilinear_cut_area_2d(minus,1.7,.8).area)/(2*h);
          maximum_error = std::max(maximum_error,std::abs(fd-result.gradient[k]));
          if (!close(fd,result.gradient[k],2e-8)) return 1;
          scale_direction += phi[k]*result.gradient[k];
        }
      if (std::abs(scale_direction) > 2e-12) return 1;
      const auto scaled = bilinear_cut_area_2d({{10*phi[0],10*phi[1],10*phi[2],10*phi[3]}},1.7,.8);
      if (!close(scaled.area,result.area,1e-12)) return 1;
      for (unsigned int k = 0; k < 4; ++k)
        if (!close(10*scaled.gradient[k],result.gradient[k],1e-12)) return 1;
    }
  bool rejected = false;
  try { bilinear_cut_area_2d({{1.,-1.,1.,-1.}},1.,1.); }
  catch (const std::invalid_argument &) { rejected = true; }
  if (!rejected) return 1;
  const std::vector<double> phi{-.7,-.4,1.3,-.2,.5,1.7};
  const auto grid = bilinear_grid_area_2d(SampledLevelSet2D(0,2,0,1,3,2,phi));
  for (unsigned int k = 0; k < phi.size(); ++k)
    {
      auto plus = phi, minus = phi;
      constexpr double h = 1e-6;
      plus[k] += h; minus[k] -= h;
      const double fd = (bilinear_grid_area_2d(SampledLevelSet2D(0,2,0,1,3,2,plus)).area -
                         bilinear_grid_area_2d(SampledLevelSet2D(0,2,0,1,3,2,minus)).area)/(2*h);
      if (!close(fd,grid.gradient[k],2e-8)) return 1;
    }
  std::cout << "bilinear area gradient maximum absolute error=" << maximum_error << '\n';
}
