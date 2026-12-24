#pragma once

#include "BilinearCutAreaGradient2D.hpp"

namespace topd2::geometry
{
  namespace bilinear_boundary_detail
  {
    struct Jet
    {
      double value = 0.;
      std::array<double,4> derivative{};
      Jet() = default;
      Jet(double v) : value(v) {}
    };
    inline Jet operator+(const Jet &a, const Jet &b)
    {
      Jet r(a.value+b.value);
      for (unsigned int k=0;k<4;++k) r.derivative[k]=a.derivative[k]+b.derivative[k];
      return r;
    }
    inline Jet operator-(const Jet &a, const Jet &b)
    {
      Jet r(a.value-b.value);
      for (unsigned int k=0;k<4;++k) r.derivative[k]=a.derivative[k]-b.derivative[k];
      return r;
    }
    inline Jet operator*(const Jet &a, const Jet &b)
    {
      Jet r(a.value*b.value);
      for (unsigned int k=0;k<4;++k)
        r.derivative[k]=a.derivative[k]*b.value+a.value*b.derivative[k];
      return r;
    }
    inline Jet operator/(const Jet &a, const Jet &b)
    {
      Jet r(a.value/b.value);
      for (unsigned int k=0;k<4;++k)
        r.derivative[k]=(a.derivative[k]-r.value*b.derivative[k])/b.value;
      return r;
    }
    inline Jet root(const Jet &a)
    {
      Jet r(std::sqrt(a.value));
      for (unsigned int k=0;k<4;++k) r.derivative[k]=a.derivative[k]/(2.*r.value);
      return r;
    }

    template <typename Function>
    Jet gauss(const Function &f, const Jet &a, const Jet &b)
    {
      constexpr double x[] = {.1834346424956498,.5255324099163290,
                               .7966664774136267,.9602898564975363};
      constexpr double w[] = {.3626837833783620,.3137066458778873,
                               .2223810344533745,.1012285362903763};
      const Jet mid=(a+b)*.5, half=(b-a)*.5;
      Jet sum;
      for (unsigned int k=0;k<4;++k)
        sum=sum+Jet(w[k])*half*(f(mid+half*x[k])+f(mid-half*x[k]));
      return sum;
    }
    template <typename Function>
    Jet integrate(const Function &f, const Jet &a, const Jet &b,
                  const Jet &whole, unsigned int depth)
    {
      const Jet mid=(a+b)*.5, left=gauss(f,a,mid), right=gauss(f,mid,b), split=left+right;
      double error=std::abs(split.value-whole.value), scale=std::max(1.,std::abs(split.value));
      for (unsigned int k=0;k<4;++k)
        {
          error=std::max(error,std::abs(split.derivative[k]-whole.derivative[k]));
          scale=std::max(scale,std::abs(split.derivative[k]));
        }
      if (error <= 2e-12*scale) return split;
      if (!depth) throw std::runtime_error("bilinear boundary integral did not converge");
      return integrate(f,a,mid,left,depth-1)+integrate(f,mid,b,right,depth-1);
    }
  }

  // Differentiate an integral on the bilinear zero contour. The callback
  // receives unit-cell coordinates and the physical outward unit normal.
  // Moving edge intersections, contour length and normal are differentiated.
  template <typename Integrand>
  std::array<double,4> bilinear_cut_boundary_gradient_2d(
    const std::array<double,4> &phi, double hx, double hy, const Integrand &integrand)
  {
    using namespace bilinear_boundary_detail;
    // Validate signs, dimensions and a possible zero-contour saddle.
    bilinear_cut_area_2d(phi,hx,hy);
    const auto bounds=std::minmax_element(phi.begin(),phi.end());
    if (*bounds.first > 0. || *bounds.second < 0.) return {};
    double scale=0.;
    for (double p:phi) scale=std::max(scale,std::abs(p));
    std::array<Jet,4> p;
    for (unsigned int k=0;k<4;++k)
      { p[k]=Jet(phi[k]/scale); p[k].derivative[k]=1./scale; }
    const auto original=p;
    const double xs=std::max(std::abs(phi[1]-phi[0]),std::abs(phi[2]-phi[3]));
    const double ys=std::max(std::abs(phi[3]-phi[0]),std::abs(phi[2]-phi[1]));
    const bool swap=xs>ys;
    if (swap) std::swap(p[1],p[3]);
    const Jet a=p[0], b=p[1]-p[0], c=p[3]-p[0], d=p[2]-p[1]-p[3]+p[0];
    std::vector<Jet> breaks{Jet(0.),Jet(1.)};
    const auto split=[&](const Jet &intercept,const Jet &slope) {
      if (slope.value != 0.)
        {
          const Jet x=Jet(0.)-intercept/slope;
          if (x.value>0. && x.value<1.) breaks.push_back(x);
        }
    };
    split(a,b); split(a+c,b+d); split(c,d);
    std::sort(breaks.begin(),breaks.end(),[](const Jet &u,const Jet &v) { return u.value<v.value; });
    Jet total;
    for (std::size_t k=1;k<breaks.size();++k)
      {
        const Jet lo=breaks[k-1], hi=breaks[k];
        if (!(hi.value>lo.value)) continue;
        const double mid=.5*(lo.value+hi.value);
        const double bottom=a.value+b.value*mid;
        const double top=a.value+c.value+(b.value+d.value)*mid;
        if ((bottom<0. && top<0.) || (bottom>0. && top>0.)) continue;
        const auto f=[&](const Jet &x) {
          const Jet y=(Jet(0.)-a-b*x)/(c+d*x);
          const Jet yp=(Jet(0.)-b-d*y)/(c+d*x);
          const Jet ox=swap ? y : x, oy=swap ? x : y;
          const Jet gx=((Jet(1.)-oy)*(original[1]-original[0])+oy*(original[2]-original[3]))/hx;
          const Jet gy=((Jet(1.)-ox)*(original[3]-original[0])+ox*(original[2]-original[1]))/hy;
          const Jet norm=root(gx*gx+gy*gy);
          const Jet length=swap ? root(Jet(hy*hy)+Jet(hx*hx)*yp*yp) :
                                  root(Jet(hx*hx)+Jet(hy*hy)*yp*yp);
          return integrand(ox,oy,gx/norm,gy/norm)*length;
        };
        total=total+integrate(f,lo,hi,gauss(f,lo,hi),20);
      }
    return total.derivative;
  }

  inline std::array<double,4> bilinear_cut_heat_nitsche_gradient_2d(
    const std::array<double,4> &phi, double hx, double hy,
    const std::array<double,4> &state, double conductivity, double penalty)
  {
    using bilinear_boundary_detail::Jet;
    if (!(conductivity>0.) || !(penalty>0.) ||
        !std::isfinite(conductivity) || !std::isfinite(penalty))
      throw std::invalid_argument("invalid heat Nitsche coefficients");
    return bilinear_cut_boundary_gradient_2d(phi,hx,hy,
      [&](Jet x,Jet y,Jet nx,Jet ny) {
        const Jet u=(Jet(1.)-x)*(Jet(1.)-y)*state[0]+x*(Jet(1.)-y)*state[1]+
                    x*y*state[2]+(Jet(1.)-x)*y*state[3];
        const Jet gx=((Jet(1.)-y)*(state[1]-state[0])+y*(state[2]-state[3]))/hx;
        const Jet gy=((Jet(1.)-x)*(state[3]-state[0])+x*(state[2]-state[1]))/hy;
        return Jet(-2.*conductivity)*u*(gx*nx+gy*ny)+penalty*u*u;
      });
  }

  inline std::array<double,4> bilinear_cut_elastic_nitsche_gradient_2d(
    const std::array<double,4> &phi, double hx, double hy,
    const std::array<double,8> &state, double young, double poisson, double penalty)
  {
    using bilinear_boundary_detail::Jet;
    if (!(young>0.) || !(poisson>-1. && poisson<.5) || !(penalty>0.) ||
        !std::isfinite(young) || !std::isfinite(penalty))
      throw std::invalid_argument("invalid elastic Nitsche coefficients");
    return bilinear_cut_boundary_gradient_2d(phi,hx,hy,
      [&](Jet x,Jet y,Jet nx,Jet ny) {
        const auto u = [&](unsigned int c) {
          return (Jet(1.)-x)*(Jet(1.)-y)*state[c]+x*(Jet(1.)-y)*state[2+c]+
                 x*y*state[4+c]+(Jet(1.)-x)*y*state[6+c];
        };
        const auto dx = [&](unsigned int c) {
          return ((Jet(1.)-y)*(state[2+c]-state[c])+y*(state[4+c]-state[6+c]))/hx;
        };
        const auto dy = [&](unsigned int c) {
          return ((Jet(1.)-x)*(state[6+c]-state[c])+x*(state[4+c]-state[2+c]))/hy;
        };
        const Jet ex=dx(0), ey=dy(1), shear=dy(0)+dx(1);
        const double factor=young/(1.-poisson*poisson);
        const Jet xx=factor*(ex+poisson*ey), yy=factor*(ey+poisson*ex);
        const Jet xy=(.5*factor*(1.-poisson))*shear;
        const Jet tx=xx*nx+xy*ny, ty=xy*nx+yy*ny;
        return Jet(-2.)*(u(0)*tx+u(1)*ty)+penalty*(u(0)*u(0)+u(1)*u(1));
      });
  }
}
