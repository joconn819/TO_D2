#pragma once

#include "SampledLevelSet2D.hpp"

#include <array>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace topd2::geometry
{
  struct BilinearCutArea2D
  {
    double area = 0.;
    std::array<double,4> gradient{}; // bottom-left, bottom-right, top-right, top-left
  };

  namespace bilinear_area_detail
  {
    using Integral = std::array<double,5>;
    inline Integral add(const Integral &a, const Integral &b)
    {
      Integral result{};
      for (unsigned int k = 0; k < 5; ++k) result[k] = a[k]+b[k];
      return result;
    }

    // Interior Gauss points avoid evaluating a vertical asymptote at an endpoint.
    template <typename Function>
    Integral gauss(const Function &f, const double a, const double b)
    {
      constexpr double x[] = {.1834346424956498,.5255324099163290,
                               .7966664774136267,.9602898564975363};
      constexpr double w[] = {.3626837833783620,.3137066458778873,
                               .2223810344533745,.1012285362903763};
      Integral result{};
      const double mid = .5*(a+b), half = .5*(b-a);
      for (unsigned int k = 0; k < 4; ++k)
        {
          const auto p = f(mid+half*x[k]), m = f(mid-half*x[k]);
          for (unsigned int r = 0; r < 5; ++r) result[r] += half*w[k]*(p[r]+m[r]);
        }
      return result;
    }

    template <typename Function>
    Integral integrate(const Function &f, const double a, const double b,
                       const Integral &whole, const unsigned int depth)
    {
      const double mid = .5*(a+b);
      const auto left = gauss(f,a,mid), right = gauss(f,mid,b);
      const auto split = add(left,right);
      double error = 0., scale = 1.;
      for (unsigned int k = 0; k < 5; ++k)
        {
          error = std::max(error,std::abs(split[k]-whole[k]));
          scale = std::max(scale,std::abs(split[k]));
        }
      if (error <= 2e-13*scale) return split;
      if (depth == 0) throw std::runtime_error("bilinear cut integral did not converge");
      return add(integrate(f,a,mid,left,depth-1),integrate(f,mid,b,right,depth-1));
    }
  }

  // Differentiate the area of {phi < 0} for a bilinear Q1 level set.
  // The derivative is -integral(N_i / |grad phi| ds) on its zero contour.
  // Slicing in the better-conditioned coordinate gives the rational integral
  // N_i(x,y(x))/|partial_y phi|. No straight-segment approximation is used.
  template <typename Weight>
  BilinearCutArea2D bilinear_cut_area_impl_2d(
    const std::array<double,4> &values, const double hx, const double hy,
    const Weight &weight)
  {
    if (!(hx > 0.) || !(hy > 0.) || !std::isfinite(hx) || !std::isfinite(hy))
      throw std::invalid_argument("invalid bilinear cell dimensions");
    double scale = 0.;
    for (double v : values)
      {
        if (!std::isfinite(v) || v == 0.) throw std::invalid_argument("strict finite nodal signs required");
        scale = std::max(scale,std::abs(v));
      }
    std::array<double,4> p{};
    for (unsigned int k = 0; k < 4; ++k) p[k] = values[k]/scale;
    BilinearCutArea2D result;
    if (*std::max_element(p.begin(),p.end()) < 0.) { result.area = hx*hy; return result; }
    if (*std::min_element(p.begin(),p.end()) > 0.) return result;
    // Swap x and y when the x derivative has the larger range.
    const double x_strength = std::max(std::abs(p[1]-p[0]),std::abs(p[2]-p[3]));
    const double y_strength = std::max(std::abs(p[3]-p[0]),std::abs(p[2]-p[1]));
    const bool swap = x_strength > y_strength;
    if (swap) std::swap(p[1],p[3]);
    const double a = p[0], b = p[1]-p[0], c = p[3]-p[0];
    const double d = p[2]-p[1]-p[3]+p[0];
    if (std::abs(d) > 1e-15)
      {
        const double sx = -c/d, sy = -b/d;
        if (sx > 0. && sx < 1. && sy > 0. && sy < 1. &&
            std::abs(a*d-b*c) < 1e-14)
          throw std::invalid_argument("bilinear saddle on the zero contour");
      }
    std::vector<double> breaks{0.,1.};
    const auto split = [&](double intercept, double slope) {
      if (slope != 0.)
        {
          const double root = -intercept/slope;
          if (root > 0. && root < 1.) breaks.push_back(root);
        }
    };
    split(a,b); split(a+c,b+d); split(c,d);
    std::sort(breaks.begin(),breaks.end());
    for (std::size_t k = 1; k < breaks.size(); ++k)
      {
        const double lo = breaks[k-1], hi = breaks[k], mid = .5*(lo+hi);
        if (!(hi > lo)) continue;
        const double bottom = a+b*mid, top = a+c+(b+d)*mid;
        if (bottom < 0. && top < 0.) { result.area += (hi-lo)*hx*hy; continue; }
        if (bottom > 0. && top > 0.) continue;
        const auto integrand = [&](double x) {
          const double slope = c+d*x;
          const double y = std::clamp(-(a+b*x)/slope,0.,1.);
          const double thickness = slope > 0. ? y : 1.-y;
          std::array<double,4> n{{(1.-x)*(1.-y),x*(1.-y),x*y,(1.-x)*y}};
          if (swap) std::swap(n[1],n[3]);
          const double density = swap ? weight(y,x) : weight(x,y);
          if (!std::isfinite(density)) throw std::invalid_argument("nonfinite cut integrand");
          bilinear_area_detail::Integral out{{thickness,0.,0.,0.,0.}};
          for (unsigned int r = 0; r < 4; ++r)
            out[r+1] = -density*n[r]/(std::abs(slope)*scale);
          return out;
        };
        const auto whole = bilinear_area_detail::gauss(integrand,lo,hi);
        const auto integral = bilinear_area_detail::integrate(integrand,lo,hi,whole,20);
        result.area += hx*hy*integral[0];
        for (unsigned int r = 0; r < 4; ++r) result.gradient[r] += hx*hy*integral[r+1];
      }
    return result;
  }

  inline BilinearCutArea2D bilinear_cut_area_2d(
    const std::array<double,4> &values, const double hx, const double hy)
  {
    return bilinear_cut_area_impl_2d(values,hx,hy,[](double,double) { return 1.; });
  }

  // Gradient of the integral of a fixed physical integrand over {phi < 0}.
  // The callback uses unit-cell coordinates in the original x/y order.
  template <typename Weight>
  std::array<double,4> bilinear_cut_integral_gradient_2d(
    const std::array<double,4> &values, const double hx, const double hy,
    const Weight &weight)
  {
    return bilinear_cut_area_impl_2d(values,hx,hy,weight).gradient;
  }

  struct BilinearGridArea2D
  {
    double area = 0.;
    std::vector<double> gradient;
  };

  inline BilinearGridArea2D bilinear_grid_area_2d(const SampledLevelSet2D &field)
  {
    BilinearGridArea2D result;
    result.gradient.resize(field.nx()*field.ny(),0.);
    const double hx = (field.x_max()-field.x_min())/field.cells_x();
    const double hy = (field.y_max()-field.y_min())/field.cells_y();
    for (std::size_t j = 0; j < field.cells_y(); ++j)
      for (std::size_t i = 0; i < field.cells_x(); ++i)
        {
          const auto cell = bilinear_cut_area_2d({{field.sample(i,j),field.sample(i+1,j),
            field.sample(i+1,j+1),field.sample(i,j+1)}},hx,hy);
          const std::size_t a = j*field.nx()+i;
          const std::size_t ids[] = {a,a+1,a+1+field.nx(),a+field.nx()};
          result.area += cell.area;
          for (unsigned int k = 0; k < 4; ++k) result.gradient[ids[k]] += cell.gradient[k];
        }
    return result;
  }
}
