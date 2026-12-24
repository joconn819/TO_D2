#include "../Geometry/BilinearCutQ1VolumeGradient2D.hpp"

#include <array>
#include <cmath>
#include <iostream>

using namespace topd2::geometry;

int main()
{
  const std::array<double,4> phi{{-.4,-.4,1.6,.6}};
  const std::array<double,4> heat{{.2,-.7,1.3,.4}};
  const std::array<double,8> elastic{{.2,.1,-.7,.4,1.3,-.3,.4,.8}};
  constexpr double hx = 1.7, hy = .8, nu = .25, young = 2., conductivity = 1.3;
  const auto dh = bilinear_cut_heat_energy_gradient_2d(phi,hx,hy,heat,conductivity);
  const auto de = bilinear_cut_elastic_energy_gradient_2d(phi,hx,hy,elastic,young,nu);
  const auto ds = bilinear_cut_plane_strain_energy_gradient_2d(phi,hx,hy,elastic,young,nu);
  // Independent volume integration for contours crossing the left and right
  // edges in this fixture. Simpson integration in y is exact for Q1 energy.
  const auto energy = [&](const std::array<double,4> &p, unsigned int mode) {
    double sum = 0.;
    constexpr unsigned int intervals = 2000;
    for (unsigned int i = 0; i <= intervals; ++i)
      {
        const double x = double(i)/intervals;
        const double bottom = (1.-x)*p[0]+x*p[1], top = (1.-x)*p[3]+x*p[2];
        const double height = -bottom/(top-bottom);
        double inner = 0.;
        for (unsigned int j = 0; j <= 2; ++j)
          {
            const double y = height*.5*j;
            const auto dx = [&](const auto &u, unsigned int c, unsigned int stride) {
              return ((1-y)*(u[stride+c]-u[c])+y*(u[2*stride+c]-u[3*stride+c]))/hx;
            };
            const auto dy = [&](const auto &u, unsigned int c, unsigned int stride) {
              return ((1-x)*(u[3*stride+c]-u[c])+x*(u[2*stride+c]-u[stride+c]))/hy;
            };
            double value;
            if (mode != 0)
              {
                const double ex=dx(elastic,0,2), ey=dy(elastic,1,2);
                const double shear=dy(elastic,0,2)+dx(elastic,1,2);
                if (mode == 1)
                  value=young/(1-nu*nu)*(ex*ex+ey*ey+2*nu*ex*ey+.5*(1-nu)*shear*shear);
                else
                  {
                    const double mu=young/(2*(1+nu)),lambda=young*nu/((1+nu)*(1-2*nu));
                    value=lambda*(ex+ey)*(ex+ey)+2*mu*(ex*ex+ey*ey)+mu*shear*shear;
                  }
              }
            else
              {
                const double gx=dx(heat,0,1), gy=dy(heat,0,1);
                value=conductivity*(gx*gx+gy*gy);
              }
            inner += (j == 1 ? 4. : 1.)*value;
          }
        sum += (i == 0 || i == intervals ? 1. : i%2 ? 4. : 2.)*inner*height/6.;
      }
    return sum*hx*hy/(3.*intervals);
  };
  double maximum = 0.;
  for (unsigned int k = 0; k < 4; ++k)
    {
      auto plus=phi, minus=phi;
      constexpr double eps=1e-6;
      plus[k]+=eps; minus[k]-=eps;
      const double fh=(energy(plus,false)-energy(minus,false))/(2*eps);
      const double fe=(energy(plus,true)-energy(minus,true))/(2*eps);
      const double fs=(energy(plus,2)-energy(minus,2))/(2*eps);
      maximum=std::max({maximum,std::abs(fh-dh[k]),std::abs(fe-de[k]),std::abs(fs-ds[k])});
    }
  std::cout << "bilinear volume energy gradient maximum error=" << maximum << '\n';
  return maximum < 2e-8 ? 0 : 1;
}
