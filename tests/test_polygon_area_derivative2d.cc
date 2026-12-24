#include "../Geometry/PolygonAreaDerivative2D.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

int main()
{
  try
    {
      using namespace topd2::geometry;
      constexpr std::size_t n = 49;
      std::vector<double> phi, direction;
      for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i)
          {
            const double x = -1.0+2.0*i/(n-1);
            const double y = -1.0+2.0*j/(n-1);
            const double outside = std::hypot(x-0.031,y-0.017)-0.61;
            const double hole = 0.137-std::hypot(x+0.13,y-0.04);
            phi.push_back(std::max(outside,hole));
            direction.push_back(0.3+0.2*x-0.1*y*y);
          }
      auto field = [&](const double step) {
        auto values = phi;
        for (std::size_t k = 0; k < values.size(); ++k)
          values[k] += step*direction[k];
        return SampledLevelSet2D(-1.,1.,-1.,1.,n,n,std::move(values));
      };
      const auto variation = polygon_area_variation_2d(field(0),direction);
      constexpr double step = 1e-6;
      const double plus = polygon_area_variation_2d(field(step),direction).area;
      const double minus = polygon_area_variation_2d(field(-step),direction).area;
      const double difference = (plus-minus)/(2*step);
      const double error = std::abs(difference-variation.directional_derivative);
      std::cout << "polygon_area=" << variation.area
                << " derivative=" << variation.directional_derivative
                << " finite_difference=" << difference << " error=" << error << '\n';
      if (!(variation.area > 0.0) || error > 1e-7)
        throw std::runtime_error("polygon area derivative mismatch");
      const auto gradient = cut_polygon_area_gradient_2d(field(0));
      const double assembled = std::inner_product(gradient.nodal_gradient.begin(),
        gradient.nodal_gradient.end(), direction.begin(), 0.);
      if (std::abs(gradient.area-variation.area) > 1e-11 ||
          std::abs(assembled-variation.directional_derivative) > 1e-11)
        throw std::runtime_error("assembled nodal area gradient mismatch");
      // Scaling phi leaves all crossings fixed.
      const auto scaling = polygon_area_variation_2d(field(0),phi);
      if (std::abs(scaling.directional_derivative) > 1e-12)
        throw std::runtime_error("polygon area changed under field scaling");
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
