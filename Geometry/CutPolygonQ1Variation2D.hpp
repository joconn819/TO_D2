#pragma once

#include "CutCellVariation2D.hpp"

#include <array>
#include <cmath>
#include <stdexcept>

namespace topd2::geometry
{
  /** Derivative of the Q1 scalar stiffness on a straight cut polygon.
   * The background basis and coefficient are fixed in physical coordinates.
   * This covers the volume term only.
   */
  inline std::array<std::array<double,4>,4> cut_polygon_q1_stiffness_direction_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &direction, const double coefficient = 1.)
  {
    if (!std::isfinite(coefficient))
      throw std::invalid_argument("nonfinite Q1 coefficient");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x0 = field.x_min()+i*dx, y0 = field.y_min()+j*dy;
    const auto gradients = [&](const Point2D p) {
      const double x = (p.x-x0)/dx, y = (p.y-y0)/dy;
      return std::array<Point2D,4>{{{-(1.-y)/dx, -(1.-x)/dy},
        {(1.-y)/dx, -x/dy}, {y/dx, x/dy}, {-y/dx, (1.-x)/dy}}};
    };
    std::array<std::array<double,4>,4> result{};
    for (std::size_t a = 0; a < 4; ++a)
      for (std::size_t b = a; b < 4; ++b)
        {
          const double value = cut_polygon_integral_direction_2d(field, i, j, direction,
            [&](const Point2D p) {
              const auto g = gradients(p);
              return coefficient*(g[a].x*g[b].x+g[a].y*g[b].y);
            });
          result[a][b] = result[b][a] = value;
        }
    return result;
  }

  /** Volume stiffness direction for interleaved Q1 plane-stress displacement. */
  inline std::array<std::array<double,8>,8> cut_polygon_q1_elasticity_direction_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &direction, const double young, const double poisson)
  {
    if (!(young > 0.) || !std::isfinite(young) || !(poisson > -1. && poisson < .5))
      throw std::invalid_argument("invalid plane-stress material");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x0 = field.x_min()+i*dx, y0 = field.y_min()+j*dy;
    const double factor = young/(1.-poisson*poisson);
    const auto strains = [&](const Point2D p) {
      const double x = (p.x-x0)/dx, y = (p.y-y0)/dy;
      const std::array<Point2D,4> g{{{-(1.-y)/dx, -(1.-x)/dy},
        {(1.-y)/dx, -x/dy}, {y/dx, x/dy}, {-y/dx, (1.-x)/dy}}};
      std::array<std::array<double,3>,8> b{};
      for (std::size_t n = 0; n < 4; ++n)
        {
          b[2*n] = {g[n].x, 0., g[n].y};
          b[2*n+1] = {0., g[n].y, g[n].x};
        }
      return b;
    };
    std::array<std::array<double,8>,8> result{};
    for (std::size_t a = 0; a < 8; ++a)
      for (std::size_t b = a; b < 8; ++b)
        {
          const double value = cut_polygon_integral_direction_2d(field, i, j, direction,
            [&](const Point2D p) {
              const auto e = strains(p);
              return factor*(e[a][0]*e[b][0]+e[a][1]*e[b][1]+
                poisson*(e[a][0]*e[b][1]+e[a][1]*e[b][0])+
                .5*(1.-poisson)*e[a][2]*e[b][2]);
            });
          result[a][b] = result[b][a] = value;
        }
    return result;
  }

  /** Symmetric scalar Nitsche boundary direction on straight cut segments.
   * The penalty coefficient is fixed in physical units and includes 1/h.
   * The normal is the outward polygon normal.
   */
  inline std::array<std::array<double,4>,4> cut_polygon_q1_nitsche_direction_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &direction, const double conductivity,
    const double penalty)
  {
    if (!(conductivity > 0.) || !(penalty > 0.) || !std::isfinite(conductivity) ||
        !std::isfinite(penalty))
      throw std::invalid_argument("invalid Nitsche coefficients");
    const auto cut = cut_cell_geometry(field, i, j, 1);
    for (std::size_t k = 0; k < 4; ++k)
      if (cut.nodes_near_zero[k] || !std::isfinite(direction[k]))
        throw std::invalid_argument("Nitsche direction needs strict nonzero nodes");
    std::array<std::array<double,4>,4> result{};
    if (cut.location != CellLocation2D::cut) return result;
    if (cut.status != CutCellGeometryStatus2D::regular_interface)
      throw std::invalid_argument("Nitsche direction needs resolved topology");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x0 = field.x_min()+i*dx, y0 = field.y_min()+j*dy;
    const std::array<Point2D,4> corners{{{x0,y0},{x0+dx,y0},{x0+dx,y0+dy},{x0,y0+dy}}};
    const std::array<double,4> phi{{field.sample(i,j),field.sample(i+1,j),
                                   field.sample(i+1,j+1),field.sample(i,j+1)}};
    std::vector<CutEdgeVariation2D> crossings;
    for (std::size_t k = 0; k < 4; ++k)
      {
        const auto l = (k+1)%4;
        if ((phi[k] < 0) != (phi[l] < 0))
          crossings.push_back(cut_edge_variation_2d(corners[k], corners[l], phi[k], phi[l],
                                                   direction[k], direction[l]));
      }
    const auto velocity = [&](Point2D p) {
      for (const auto &v : crossings)
        if (std::hypot(p.x-v.crossing.x, p.y-v.crossing.y) <= 4*cut.coordinate_tolerance)
          return v.velocity;
      throw std::runtime_error("cannot match Nitsche endpoint");
    };
    const std::array<double,3> points{{.5*(1.-std::sqrt(3./5.)),.5,.5*(1.+std::sqrt(3./5.))}};
    const std::array<double,3> weights{{5./18.,4./9.,5./18.}};
    const std::array<double,4> mixed{{1./(dx*dy),-1./(dx*dy),1./(dx*dy),-1./(dx*dy)}};
    for (const auto &segment : cut.interface_segments)
      {
        const auto a = segment.start, b = segment.end, da = velocity(a), db = velocity(b);
        const auto variation = cut_segment_variation_2d(a,b,da,db);
        const double length = segment.length, dl = variation.length_derivative;
        const Point2D normal{(b.y-a.y)/length, -(b.x-a.x)/length};
        const Point2D dn{(db.y-da.y)/length-normal.x*dl/length,
                         -(db.x-da.x)/length-normal.y*dl/length};
        for (std::size_t q = 0; q < 3; ++q)
          {
            const double t = points[q];
            const Point2D p{a.x+t*(b.x-a.x), a.y+t*(b.y-a.y)};
            const Point2D v{da.x+t*(db.x-da.x), da.y+t*(db.y-da.y)};
            const double x = (p.x-x0)/dx, y = (p.y-y0)/dy;
            const std::array<double,4> n{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
            const std::array<Point2D,4> g{{{-(1-y)/dx,-(1-x)/dy},
              {(1-y)/dx,-x/dy},{y/dx,x/dy},{-y/dx,(1-x)/dy}}};
            std::array<double,4> dshape{}, flux{}, dflux{};
            for (std::size_t k = 0; k < 4; ++k)
              {
                dshape[k] = g[k].x*v.x+g[k].y*v.y;
                flux[k] = conductivity*(g[k].x*normal.x+g[k].y*normal.y);
                dflux[k] = conductivity*(mixed[k]*(v.y*normal.x+v.x*normal.y)+
                                          g[k].x*dn.x+g[k].y*dn.y);
              }
            for (std::size_t m = 0; m < 4; ++m)
              for (std::size_t k = 0; k < 4; ++k)
                {
                  const double value = -flux[m]*n[k]-flux[k]*n[m]+penalty*n[m]*n[k];
                  const double derivative = -dflux[m]*n[k]-flux[m]*dshape[k]-
                    dflux[k]*n[m]-flux[k]*dshape[m]+
                    penalty*(dshape[m]*n[k]+n[m]*dshape[k]);
                  result[m][k] += weights[q]*(dl*value+length*derivative);
                }
          }
      }
    return result;
  }

  /** Plane-stress elastic Nitsche boundary direction on straight cut segments.
   * The penalty coefficient is fixed in physical units and includes 1/h.
   * The normal is the outward polygon normal.
   */
  inline std::array<std::array<double,8>,8> cut_polygon_q1_elastic_nitsche_direction_2d(
    const SampledLevelSet2D &field, const std::size_t i, const std::size_t j,
    const std::array<double,4> &direction, const double young, const double poisson,
    const double penalty)
  {
    if (!(young > 0.) || !(poisson > -1. && poisson < .5) ||
        !(penalty > 0.) || !std::isfinite(young) ||
        !std::isfinite(penalty))
      throw std::invalid_argument("invalid elastic Nitsche coefficients");
    const auto cut = cut_cell_geometry(field, i, j, 1);
    for (std::size_t k = 0; k < 4; ++k)
      if (cut.nodes_near_zero[k] || !std::isfinite(direction[k]))
        throw std::invalid_argument("Nitsche direction needs strict nonzero nodes");
    std::array<std::array<double,8>,8> result{};
    if (cut.location != CellLocation2D::cut) return result;
    if (cut.status != CutCellGeometryStatus2D::regular_interface)
      throw std::invalid_argument("Nitsche direction needs resolved topology");
    const double dx = (field.x_max()-field.x_min()) / field.cells_x();
    const double dy = (field.y_max()-field.y_min()) / field.cells_y();
    const double x0 = field.x_min()+i*dx, y0 = field.y_min()+j*dy;
    const std::array<Point2D,4> corners{{{x0,y0},{x0+dx,y0},{x0+dx,y0+dy},{x0,y0+dy}}};
    const std::array<double,4> phi{{field.sample(i,j),field.sample(i+1,j),
                                   field.sample(i+1,j+1),field.sample(i,j+1)}};
    std::vector<CutEdgeVariation2D> crossings;
    for (std::size_t k = 0; k < 4; ++k)
      {
        const auto l = (k+1)%4;
        if ((phi[k] < 0) != (phi[l] < 0))
          crossings.push_back(cut_edge_variation_2d(corners[k], corners[l], phi[k], phi[l],
                                                   direction[k], direction[l]));
      }
    const auto velocity = [&](Point2D p) {
      for (const auto &v : crossings)
        if (std::hypot(p.x-v.crossing.x, p.y-v.crossing.y) <= 4*cut.coordinate_tolerance)
          return v.velocity;
      throw std::runtime_error("cannot match Nitsche endpoint");
    };
    const std::array<double,3> points{{.5*(1.-std::sqrt(3./5.)),.5,.5*(1.+std::sqrt(3./5.))}};
    const std::array<double,3> weights{{5./18.,4./9.,5./18.}};
    const std::array<double,4> mixed{{1./(dx*dy),-1./(dx*dy),1./(dx*dy),-1./(dx*dy)}};
    const double factor = young/(1.-poisson*poisson);
    for (const auto &segment : cut.interface_segments)
      {
        const auto a = segment.start, b = segment.end, da = velocity(a), db = velocity(b);
        const auto variation = cut_segment_variation_2d(a,b,da,db);
        const double length = segment.length, dl = variation.length_derivative;
        const Point2D normal{(b.y-a.y)/length, -(b.x-a.x)/length};
        const Point2D dn{(db.y-da.y)/length-normal.x*dl/length,
                         -(db.x-da.x)/length-normal.y*dl/length};
        for (std::size_t q = 0; q < 3; ++q)
          {
            const double t = points[q];
            const Point2D p{a.x+t*(b.x-a.x), a.y+t*(b.y-a.y)};
            const Point2D v{da.x+t*(db.x-da.x), da.y+t*(db.y-da.y)};
            const double x = (p.x-x0)/dx, y = (p.y-y0)/dy;
            const std::array<double,4> n{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
            const std::array<Point2D,4> g{{{-(1-y)/dx,-(1-x)/dy},
              {(1-y)/dx,-x/dy},{y/dx,x/dy},{-y/dx,(1-x)/dy}}};
            std::array<double,4> dnshape{};
            std::array<Point2D,8> traction{}, dtraction{};
            for (std::size_t node = 0; node < 4; ++node)
              {
                dnshape[node] = g[node].x*v.x+g[node].y*v.y;
                const double gx = g[node].x, gy = g[node].y;
                const double dgx = mixed[node]*v.y, dgy = mixed[node]*v.x;
                for (std::size_t component = 0; component < 2; ++component)
                  {
                    const double ex = component == 0 ? gx : 0.;
                    const double ey = component == 1 ? gy : 0.;
                    const double shear = component == 0 ? gy : gx;
                    const double dex = component == 0 ? dgx : 0.;
                    const double dey = component == 1 ? dgy : 0.;
                    const double dshear = component == 0 ? dgy : dgx;
                    const double sxx = factor*(ex+poisson*ey);
                    const double syy = factor*(ey+poisson*ex);
                    const double sxy = factor*.5*(1.-poisson)*shear;
                    const double dsxx = factor*(dex+poisson*dey);
                    const double dsyy = factor*(dey+poisson*dex);
                    const double dsxy = factor*.5*(1.-poisson)*dshear;
                    const auto k = 2*node+component;
                    traction[k] = {sxx*normal.x+sxy*normal.y, sxy*normal.x+syy*normal.y};
                    dtraction[k] = {dsxx*normal.x+dsxy*normal.y+sxx*dn.x+sxy*dn.y,
                                    dsxy*normal.x+dsyy*normal.y+sxy*dn.x+syy*dn.y};
                  }
              }
            for (std::size_t m = 0; m < 8; ++m)
              for (std::size_t k = 0; k < 8; ++k)
                {
                  const auto component_m = m%2, component_k = k%2;
                  const auto component = [](Point2D v, std::size_t c) { return c == 0 ? v.x : v.y; };
                  const double tm = component(traction[m],component_k);
                  const double tk = component(traction[k],component_m);
                  const double dtm = component(dtraction[m],component_k);
                  const double dtk = component(dtraction[k],component_m);
                  const double diagonal = component_m == component_k ? penalty : 0.;
                  const double value = -tm*n[k/2]-tk*n[m/2]+diagonal*n[m/2]*n[k/2];
                  const double derivative = -dtm*n[k/2]-tm*dnshape[k/2]-
                    dtk*n[m/2]-tk*dnshape[m/2]+diagonal*
                    (dnshape[m/2]*n[k/2]+n[m/2]*dnshape[k/2]);
                  result[m][k] += weights[q]*(dl*value+length*derivative);
                }
          }
      }
    return result;
  }
}
