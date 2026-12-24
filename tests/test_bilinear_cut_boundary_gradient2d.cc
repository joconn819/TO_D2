#include "../Geometry/BilinearCutQ1ComplianceGradient2D.hpp"

#include <array>
#include <cmath>
#include <iostream>

using namespace topd2::geometry;

int main()
{
  const std::array<double,4> heat{{.2,-.7,1.3,.4}};
  const std::array<double,8> elastic{{.2,.1,-.7,.4,1.3,-.3,.4,.8}};
  constexpr double hx=1.7,hy=.8,k=1.3,young=2.,nu=.25,penalty=7.;
  double maximum=0.;
  for (const auto phi : {std::array<double,4>{{-.4,-.4,1.6,.6}},
                         std::array<double,4>{{-.4,1.2,1.6,.6}}})
    {
      const auto dh=bilinear_cut_heat_nitsche_gradient_2d(phi,hx,hy,heat,k,penalty);
      const auto de=bilinear_cut_elastic_nitsche_gradient_2d(phi,hx,hy,elastic,young,nu,penalty);
      const auto area=bilinear_cut_area_2d(phi,hx,hy);
      const std::array<double,4> constant{{1.,1.,1.,1.}};
      const std::array<double,8> translation{{0.,1.,0.,1.,0.,1.,0.,1.}};
      const auto hb=bilinear_cut_heat_nitsche_gradient_2d(phi,hx,hy,constant,k,penalty);
      const auto eb=bilinear_cut_elastic_nitsche_gradient_2d(phi,hx,hy,translation,young,nu,penalty);
      const auto hc=bilinear_cut_heat_compliance_gradient_2d(phi,hx,hy,constant,3.,k,penalty);
      const auto ec=bilinear_cut_elastic_compliance_gradient_2d(
        phi,hx,hy,translation,{{0.,3.}},young,nu,penalty);
      for (unsigned int i=0;i<4;++i)
        if (std::abs(hc[i]-(6*area.gradient[i]-hb[i]))>1e-11 ||
            std::abs(ec[i]-(6*area.gradient[i]-eb[i]))>1e-11) return 1;
      // Independent integration along x. Both fixtures have a single graph
      // from the left edge to the right or bottom edge.
      const auto energy=[&](const std::array<double,4> &p,bool vector) {
        const double a=p[0],b=p[1]-p[0],c=p[3]-p[0],d=p[2]-p[1]-p[3]+p[0];
        const double end=b>0. ? std::min(1.,-a/b) : 1.;
        constexpr unsigned int count=2000;
        double sum=0.;
        for (unsigned int i=0;i<=count;++i)
          {
            const double x=end*i/count,y=-(a+b*x)/(c+d*x);
            const double yp=-(b+d*y)/(c+d*x);
            const double gx=(b+d*y)/hx,gy=(c+d*x)/hy,norm=std::hypot(gx,gy);
            const double nx=gx/norm,ny=gy/norm;
            const double length=std::hypot(hx,hy*yp);
            const auto u=[&](const auto &v,unsigned int stride,unsigned int component) {
              return (1-x)*(1-y)*v[component]+x*(1-y)*v[stride+component]+
                     x*y*v[2*stride+component]+(1-x)*y*v[3*stride+component];
            };
            const auto dx=[&](const auto &v,unsigned int stride,unsigned int component) {
              return ((1-y)*(v[stride+component]-v[component])+
                      y*(v[2*stride+component]-v[3*stride+component]))/hx;
            };
            const auto dy=[&](const auto &v,unsigned int stride,unsigned int component) {
              return ((1-x)*(v[3*stride+component]-v[component])+
                      x*(v[2*stride+component]-v[stride+component]))/hy;
            };
            double value;
            if (vector)
              {
                const double ex=dx(elastic,2,0),ey=dy(elastic,2,1);
                const double xx=young/(1-nu*nu)*(ex+nu*ey),yy=young/(1-nu*nu)*(ey+nu*ex);
                const double xy=young/(2*(1+nu))*(dy(elastic,2,0)+dx(elastic,2,1));
                const double ux=u(elastic,2,0),uy=u(elastic,2,1);
                value=-2*(ux*(xx*nx+xy*ny)+uy*(xy*nx+yy*ny))+penalty*(ux*ux+uy*uy);
              }
            else
              {
                const double v=u(heat,1,0);
                value=-2*k*v*(dx(heat,1,0)*nx+dy(heat,1,0)*ny)+penalty*v*v;
              }
            sum+=(i==0||i==count ? 1 : i%2 ? 4 : 2)*length*value;
          }
        return sum*end/(3.*count);
      };
      double sh=0.,se=0.;
      for (unsigned int i=0;i<4;++i)
        {
          auto p=phi,m=phi;
          constexpr double h=1e-6;
          p[i]+=h;m[i]-=h;
          const double fh=(energy(p,false)-energy(m,false))/(2*h);
          const double fe=(energy(p,true)-energy(m,true))/(2*h);
          maximum=std::max({maximum,std::abs(fh-dh[i]),std::abs(fe-de[i])});
          sh+=phi[i]*dh[i];se+=phi[i]*de[i];
        }
      if (std::abs(sh)>1e-10 || std::abs(se)>1e-10) return 1;
    }
  std::cout << "bilinear Nitsche energy gradient maximum error=" << maximum << '\n';
  return maximum<2e-7 ? 0 : 1;
}
