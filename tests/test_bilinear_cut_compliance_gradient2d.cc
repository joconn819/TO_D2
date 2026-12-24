#include "../Geometry/BilinearCutQ1ComplianceGradient2D.hpp"

#include <array>
#include <cmath>
#include <iostream>

using namespace topd2::geometry;

template <std::size_t N>
using Matrix = std::array<std::array<double,N>,N>;

template <std::size_t N>
std::array<double,N> solve(Matrix<N> a,std::array<double,N> b)
{
  for (std::size_t i=0;i<N;++i)
    {
      std::size_t pivot=i;
      for (std::size_t j=i+1;j<N;++j) if (std::abs(a[j][i])>std::abs(a[pivot][i])) pivot=j;
      if (std::abs(a[pivot][i])<1e-12) throw std::runtime_error("singular fixture");
      std::swap(a[i],a[pivot]); std::swap(b[i],b[pivot]);
      for (std::size_t j=i+1;j<N;++j)
        {
          const double f=a[j][i]/a[i][i];
          for (std::size_t k=i;k<N;++k) a[j][k]-=f*a[i][k];
          b[j]-=f*b[i];
        }
    }
  for (std::size_t ii=N;ii-->0;)
    {
      for (std::size_t j=ii+1;j<N;++j) b[ii]-=a[ii][j]*b[j];
      b[ii]/=a[ii][ii];
    }
  return b;
}

template <bool Elastic>
auto assemble_operator(const std::array<double,4> &p)
{
  constexpr std::size_t n=Elastic ? 8 : 4;
  constexpr double hx=1.7,hy=.8,k=1.3,young=2.,nu=.25,penalty=100.;
  Matrix<n> a{};
  std::array<double,n> b{};
  const double aa=p[0],bb=p[1]-p[0],cc=p[3]-p[0],dd=p[2]-p[1]-p[3]+p[0];
  constexpr unsigned int count=2000;
  for (unsigned int q=0;q<=count;++q)
    {
      const double x=double(q)/count,ymax=-(aa+bb*x)/(cc+dd*x);
      const double wx=(q==0||q==count ? 1. : q%2 ? 4. : 2.)/(3.*count);
      const double yp=-(bb+dd*ymax)/(cc+dd*x);
      const double gx=(bb+dd*ymax)/hx,gy=(cc+dd*x)/hy,norm=std::hypot(gx,gy);
      const double nx=gx/norm,ny=gy/norm;
      for (unsigned int mode=0;mode<4;++mode)
        {
          const bool boundary=mode==3;
          const double y=boundary ? ymax : ymax*.5*mode;
          const double weight=boundary ? wx*std::hypot(hx,hy*yp) :
            wx*hx*hy*ymax*(mode==1 ? 4. : 1.)/6.;
          const std::array<double,4> shape{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
          const std::array<double,4> dx{{-(1-y)/hx,(1-y)/hx,y/hx,-y/hx}};
          const std::array<double,4> dy{{-(1-x)/hy,-x/hy,x/hy,(1-x)/hy}};
          for (std::size_t i=0;i<n;++i)
            {
              if (!boundary && (!Elastic || i%2==1)) b[i]+=weight*shape[Elastic ? i/2 : i];
              for (std::size_t j=0;j<n;++j)
                {
                  double value=0.;
                  if constexpr (!Elastic)
                    value=boundary ? -k*((dx[i]*nx+dy[i]*ny)*shape[j]+
                      (dx[j]*nx+dy[j]*ny)*shape[i])+penalty*shape[i]*shape[j] :
                      k*(dx[i]*dx[j]+dy[i]*dy[j]);
                  else
                    {
                      const auto strain=[&](std::size_t m) {
                        return std::array<double,3>{{m%2==0 ? dx[m/2] : 0.,
                          m%2==1 ? dy[m/2] : 0.,m%2==0 ? dy[m/2] : dx[m/2]}};
                      };
                      const auto ei=strain(i),ej=strain(j);
                      const double factor=young/(1-nu*nu);
                      const auto traction=[&](const auto &e,std::size_t component) {
                        const double xx=factor*(e[0]+nu*e[1]),yy=factor*(e[1]+nu*e[0]);
                        const double xy=factor*.5*(1-nu)*e[2];
                        return component==0 ? xx*nx+xy*ny : xy*nx+yy*ny;
                      };
                      value=boundary ? -traction(ei,j%2)*shape[j/2]-
                        traction(ej,i%2)*shape[i/2]+(i%2==j%2 ? penalty*shape[i/2]*shape[j/2] : 0.) :
                        factor*(ei[0]*ej[0]+ei[1]*ej[1]+nu*(ei[0]*ej[1]+ei[1]*ej[0])+
                          .5*(1-nu)*ei[2]*ej[2]);
                    }
                  a[i][j]+=weight*value;
                }
            }
        }
    }
  return std::make_pair(a,b);
}

template <bool Elastic>
auto assemble(const std::array<double,4> &p)
{
  const auto system=assemble_operator<Elastic>(p);
  const auto u=solve(system.first,system.second);
  double objective=0.;
  for (std::size_t i=0;i<u.size();++i) objective+=u[i]*system.second[i];
  return std::make_pair(u,objective);
}

template <bool Elastic>
auto assemble_grid(const std::array<double,6> &phi)
{
  constexpr std::size_t n=Elastic ? 12 : 6;
  Matrix<n> a{};
  std::array<double,n> b{};
  for (std::size_t cell=0;cell<2;++cell)
    {
      const std::array<std::size_t,4> ids{{cell,cell+1,cell+4,cell+3}};
      std::array<double,4> local{};
      for (unsigned int k=0;k<4;++k) local[k]=phi[ids[k]];
      const auto system=assemble_operator<Elastic>(local);
      for (std::size_t i=0;i<system.second.size();++i)
        {
          const std::size_t gi=Elastic ? 2*ids[i/2]+i%2 : ids[i];
          b[gi]+=system.second[i];
          for (std::size_t j=0;j<system.second.size();++j)
            {
              const std::size_t gj=Elastic ? 2*ids[j/2]+j%2 : ids[j];
              a[gi][gj]+=system.first[i][j];
            }
        }
    }
  const auto u=solve(a,b);
  double objective=0.;
  for (std::size_t i=0;i<n;++i) objective+=u[i]*b[i];
  return std::make_pair(u,objective);
}

int main()
{
  const std::array<double,4> phi{{-.4,-.4,1.6,.6}};
  const auto heat=assemble<false>(phi);
  const auto elastic=assemble<true>(phi);
  const auto dh=bilinear_cut_heat_compliance_gradient_2d(phi,1.7,.8,heat.first,1.,1.3,100.);
  const auto de=bilinear_cut_elastic_compliance_gradient_2d(
    phi,1.7,.8,elastic.first,{{0.,1.}},2.,.25,100.);
  double maximum=0.;
  for (unsigned int k=0;k<4;++k)
    {
      auto p=phi,m=phi;
      constexpr double h=1e-6;
      p[k]+=h;m[k]-=h;
      const double fh=(assemble<false>(p).second-assemble<false>(m).second)/(2*h);
      const double fe=(assemble<true>(p).second-assemble<true>(m).second)/(2*h);
      maximum=std::max({maximum,std::abs(fh-dh[k]),std::abs(fe-de[k])});
    }
  const std::array<double,6> grid_phi{{-.4,-.4,-.4,.6,1.6,2.6}};
  const SampledLevelSet2D field(0,3.4,0,.8,3,2,std::vector<double>(grid_phi.begin(),grid_phi.end()));
  const auto gh=assemble_grid<false>(grid_phi);
  const auto ge=assemble_grid<true>(grid_phi);
  const auto ngh=bilinear_grid_heat_compliance_gradient_2d(
    field,std::vector<double>(gh.first.begin(),gh.first.end()),1.,1.3,100.);
  const auto nge=bilinear_grid_elastic_compliance_gradient_2d(
    field,std::vector<double>(ge.first.begin(),ge.first.end()),{{0.,1.}},2.,.25,100.);
  for (unsigned int k=0;k<6;++k)
    {
      auto p=grid_phi,m=grid_phi;
      constexpr double h=1e-6;
      p[k]+=h; m[k]-=h;
      const double fh=(assemble_grid<false>(p).second-assemble_grid<false>(m).second)/(2*h);
      const double fe=(assemble_grid<true>(p).second-assemble_grid<true>(m).second)/(2*h);
      maximum=std::max({maximum,std::abs(fh-ngh[k]),std::abs(fe-nge[k])});
    }
  std::cout << "bilinear solved compliance gradient maximum error=" << maximum << '\n';
  return maximum<2e-7 ? 0 : 1;
}
