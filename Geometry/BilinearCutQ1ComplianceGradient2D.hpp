#pragma once

#include "BilinearCutBoundaryGradient2D.hpp"
#include "BilinearCutQ1VolumeGradient2D.hpp"

namespace topd2::geometry
{
  // Local contribution to 2 u^T db - u^T dA u for a constant volume
  // source, homogeneous symmetric Nitsche data and fixed ghost faces.
  inline std::array<double,4> bilinear_cut_heat_compliance_gradient_2d(
    const std::array<double,4> &phi, double hx, double hy,
    const std::array<double,4> &state, double source, double conductivity, double penalty)
  {
    if (!std::isfinite(source)) throw std::invalid_argument("invalid heat source");
    const auto load=bilinear_cut_integral_gradient_2d(phi,hx,hy,[&](double x,double y) {
      return source*((1-x)*(1-y)*state[0]+x*(1-y)*state[1]+x*y*state[2]+(1-x)*y*state[3]);
    });
    const auto volume=bilinear_cut_heat_energy_gradient_2d(phi,hx,hy,state,conductivity);
    const auto boundary=bilinear_cut_heat_nitsche_gradient_2d(phi,hx,hy,state,conductivity,penalty);
    std::array<double,4> result{};
    for (unsigned int k=0;k<4;++k) result[k]=2*load[k]-volume[k]-boundary[k];
    return result;
  }

  inline std::array<double,4> bilinear_cut_elastic_compliance_gradient_2d(
    const std::array<double,4> &phi, double hx, double hy,
    const std::array<double,8> &state, const std::array<double,2> &body_force,
    double young, double poisson, double penalty)
  {
    if (!std::isfinite(body_force[0]) || !std::isfinite(body_force[1]))
      throw std::invalid_argument("invalid elastic body force");
    const auto load=bilinear_cut_integral_gradient_2d(phi,hx,hy,[&](double x,double y) {
      const double n[]={(1-x)*(1-y),x*(1-y),x*y,(1-x)*y};
      double value=0.;
      for (unsigned int k=0;k<4;++k)
        value+=n[k]*(state[2*k]*body_force[0]+state[2*k+1]*body_force[1]);
      return value;
    });
    const auto volume=bilinear_cut_elastic_energy_gradient_2d(phi,hx,hy,state,young,poisson);
    const auto boundary=bilinear_cut_elastic_nitsche_gradient_2d(phi,hx,hy,state,young,poisson,penalty);
    std::array<double,4> result{};
    for (unsigned int k=0;k<4;++k) result[k]=2*load[k]-volume[k]-boundary[k];
    return result;
  }

  // Assemble local contributions into the row-major level-set node order.
  // State nodes share this grid; displacement components are interleaved.
  inline std::vector<double> bilinear_grid_heat_compliance_gradient_2d(
    const SampledLevelSet2D &field, const std::vector<double> &state,
    double source, double conductivity, double penalty)
  {
    const std::size_t nodes=field.nx()*field.ny();
    if (state.size()!=nodes) throw std::invalid_argument("invalid scalar state size");
    std::vector<double> result(nodes,0.);
    const double hx=(field.x_max()-field.x_min())/field.cells_x();
    const double hy=(field.y_max()-field.y_min())/field.cells_y();
    for (std::size_t j=0;j<field.cells_y();++j)
      for (std::size_t i=0;i<field.cells_x();++i)
        {
          const std::size_t a=j*field.nx()+i;
          const std::array<std::size_t,4> ids{{a,a+1,a+1+field.nx(),a+field.nx()}};
          std::array<double,4> phi{},u{};
          for (unsigned int k=0;k<4;++k)
            { phi[k]=field.sample(ids[k]%field.nx(),ids[k]/field.nx()); u[k]=state[ids[k]]; }
          const auto local=bilinear_cut_heat_compliance_gradient_2d(phi,hx,hy,u,source,conductivity,penalty);
          for (unsigned int k=0;k<4;++k) result[ids[k]]+=local[k];
        }
    return result;
  }

  inline std::vector<double> bilinear_grid_elastic_compliance_gradient_2d(
    const SampledLevelSet2D &field, const std::vector<double> &state,
    const std::array<double,2> &body_force, double young, double poisson, double penalty)
  {
    const std::size_t nodes=field.nx()*field.ny();
    if (state.size()/2!=nodes || state.size()%2) throw std::invalid_argument("invalid elastic state size");
    std::vector<double> result(nodes,0.);
    const double hx=(field.x_max()-field.x_min())/field.cells_x();
    const double hy=(field.y_max()-field.y_min())/field.cells_y();
    for (std::size_t j=0;j<field.cells_y();++j)
      for (std::size_t i=0;i<field.cells_x();++i)
        {
          const std::size_t a=j*field.nx()+i;
          const std::array<std::size_t,4> ids{{a,a+1,a+1+field.nx(),a+field.nx()}};
          std::array<double,4> phi{};
          std::array<double,8> u{};
          for (unsigned int k=0;k<4;++k)
            {
              phi[k]=field.sample(ids[k]%field.nx(),ids[k]/field.nx());
              u[2*k]=state[2*ids[k]]; u[2*k+1]=state[2*ids[k]+1];
            }
          const auto local=bilinear_cut_elastic_compliance_gradient_2d(
            phi,hx,hy,u,body_force,young,poisson,penalty);
          for (unsigned int k=0;k<4;++k) result[ids[k]]+=local[k];
        }
    return result;
  }

  // Plane strain, free embedded interface, no volume force, fixed exterior loads and
  // supports. A fixed full-face ghost term has zero derivative.
  inline std::vector<double> bilinear_grid_elastic_free_compliance_gradient_2d(
    const SampledLevelSet2D &field, const std::vector<double> &state,
    double young, double poisson)
  {
    const std::size_t nodes=field.nx()*field.ny();
    if (state.size()/2!=nodes || state.size()%2) throw std::invalid_argument("invalid elastic state size");
    std::vector<double> result(nodes,0.);
    const double hx=(field.x_max()-field.x_min())/field.cells_x();
    const double hy=(field.y_max()-field.y_min())/field.cells_y();
    for (std::size_t j=0;j<field.cells_y();++j)
      for (std::size_t i=0;i<field.cells_x();++i)
        {
          const std::size_t a=j*field.nx()+i;
          const std::array<std::size_t,4> ids{{a,a+1,a+1+field.nx(),a+field.nx()}};
          std::array<double,4> phi{};
          std::array<double,8> u{};
          for (unsigned int k=0;k<4;++k)
            {
              phi[k]=field.sample(ids[k]%field.nx(),ids[k]/field.nx());
              u[2*k]=state[2*ids[k]]; u[2*k+1]=state[2*ids[k]+1];
            }
          const auto local=bilinear_cut_plane_strain_energy_gradient_2d(phi,hx,hy,u,young,poisson);
          for (unsigned int k=0;k<4;++k) result[ids[k]]-=local[k];
        }
    return result;
  }
}
