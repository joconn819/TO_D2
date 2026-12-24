#pragma once

#include "BilinearCutAreaGradient2D.hpp"

namespace topd2::geometry
{
  // Shape derivative of the fixed-state volume energy on a bilinear cut.
  // The state is in corner order BL, BR, TR, TL.
  inline std::array<double,4> bilinear_cut_heat_energy_gradient_2d(
    const std::array<double,4> &phi, const double hx, const double hy,
    const std::array<double,4> &state, const double conductivity)
  {
    if (!(conductivity > 0.) || !std::isfinite(conductivity))
      throw std::invalid_argument("invalid conductivity");
    return bilinear_cut_integral_gradient_2d(phi,hx,hy,[&](double x,double y) {
      const double gx = ((1.-y)*(state[1]-state[0])+y*(state[2]-state[3]))/hx;
      const double gy = ((1.-x)*(state[3]-state[0])+x*(state[2]-state[1]))/hy;
      return conductivity*(gx*gx+gy*gy);
    });
  }

  // Interleaved displacement components, plane stress, engineering shear.
  inline std::array<double,4> bilinear_cut_elastic_energy_gradient_2d(
    const std::array<double,4> &phi, const double hx, const double hy,
    const std::array<double,8> &state, const double young, const double poisson)
  {
    if (!(young > 0.) || !std::isfinite(young) || !(poisson > -1. && poisson < .5))
      throw std::invalid_argument("invalid plane-stress material");
    return bilinear_cut_integral_gradient_2d(phi,hx,hy,[&](double x,double y) {
      const auto dx = [&](unsigned int c) {
        return ((1.-y)*(state[2+c]-state[c])+y*(state[4+c]-state[6+c]))/hx;
      };
      const auto dy = [&](unsigned int c) {
        return ((1.-x)*(state[6+c]-state[c])+x*(state[4+c]-state[2+c]))/hy;
      };
      const double ex = dx(0), ey = dy(1), shear = dy(0)+dx(1);
      return young/(1.-poisson*poisson) *
        (ex*ex+ey*ey+2.*poisson*ex*ey+.5*(1.-poisson)*shear*shear);
    });
  }

  inline std::array<double,4> bilinear_cut_plane_strain_energy_gradient_2d(
    const std::array<double,4> &phi, double hx, double hy,
    const std::array<double,8> &state, double young, double poisson)
  {
    if (!(young>0.) || !std::isfinite(young) || !(poisson>-1. && poisson<.5))
      throw std::invalid_argument("invalid plane-strain material");
    const double mu=young/(2.*(1.+poisson));
    const double lambda=young*poisson/((1.+poisson)*(1.-2.*poisson));
    return bilinear_cut_integral_gradient_2d(phi,hx,hy,[&](double x,double y) {
      const auto dx=[&](unsigned int c) {
        return ((1.-y)*(state[2+c]-state[c])+y*(state[4+c]-state[6+c]))/hx;
      };
      const auto dy=[&](unsigned int c) {
        return ((1.-x)*(state[6+c]-state[c])+x*(state[4+c]-state[2+c]))/hy;
      };
      const double ex=dx(0), ey=dy(1), shear=dy(0)+dx(1);
      return lambda*(ex+ey)*(ex+ey)+2.*mu*(ex*ex+ey*ey)+mu*shear*shear;
    });
  }
}
