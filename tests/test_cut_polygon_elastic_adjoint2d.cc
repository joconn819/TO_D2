#include "../Geometry/CutPolygonQ1ComplianceGradient2D.hpp"
#include "../Geometry/ConformalCutTriangulation2D.hpp"
#include "../Geometry/CutPolygonAreaDescent2D.hpp"

#include <array>
#include <cmath>
#include <iostream>

using namespace topd2::geometry;

int main()
{
  std::array<double,6> phi{{-.7,-.4,1.3,-.2,.5,1.7}};
  std::array<double,6> direction{{.4,-.2,.3,-.1,.2,-.3}};
  const std::array<std::array<unsigned int,4>,2> ids{{{{0,1,4,3}},{{1,2,5,4}}}};
  constexpr double young = 2., nu = .25, penalty = 100.;
  const double factor = young/(1.-nu*nu);
  auto solve = [&](double step, bool derivative) {
    std::array<std::array<double,12>,12> a{}, da{};
    std::array<double,12> rhs{}, drhs{};
    for (unsigned int cell = 0; cell < 2; ++cell)
      {
        const auto id = ids[cell];
        std::array<double,4> dphi{};
        for (unsigned int k = 0; k < 4; ++k) dphi[k] = direction[id[k]];
        const auto value = [&](unsigned int k) { return phi[id[k]]+step*dphi[k]; };
        const SampledLevelSet2D field(cell,cell+1.,0,1,2,2,
                                      {value(0),value(1),value(3),value(2)});
        const auto mesh = triangulate_cut_region_2d(field);
        auto add = [&](double x, double y, double weight, bool boundary, double nx, double ny) {
          x -= cell;
          const std::array<double,4> n{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
          const std::array<Point2D,4> g{{{y-1,x-1},{1-y,-x},{y,x},{-y,1-x}}};
          std::array<std::array<double,3>,8> strain{};
          std::array<Point2D,8> traction{};
          for (unsigned int m = 0; m < 8; ++m)
            {
              const auto grad = g[m/2];
              const double ex = m%2 == 0 ? grad.x : 0., ey = m%2 == 1 ? grad.y : 0.;
              const double shear = m%2 == 0 ? grad.y : grad.x;
              strain[m] = {ex,ey,shear};
              const double xx = factor*(ex+nu*ey), yy = factor*(ey+nu*ex);
              const double xy = factor*.5*(1.-nu)*shear;
              traction[m] = {xx*nx+xy*ny,xy*nx+yy*ny};
            }
          for (unsigned int m = 0; m < 8; ++m)
            {
              const auto im = 2*id[m/2]+m%2;
              if (!boundary && m%2 == 1) rhs[im] += weight*n[m/2];
              for (unsigned int k = 0; k < 8; ++k)
                {
                  const auto ik = 2*id[k/2]+k%2;
                  const auto e = strain[m], f = strain[k];
                  const double tm = k%2 == 0 ? traction[m].x : traction[m].y;
                  const double tk = m%2 == 0 ? traction[k].x : traction[k].y;
                  const double volume = factor*(e[0]*f[0]+e[1]*f[1]+
                    nu*(e[0]*f[1]+e[1]*f[0])+.5*(1.-nu)*e[2]*f[2]);
                  a[im][ik] += weight*(boundary ?
                    -tm*n[k/2]-tk*n[m/2]+(m%2 == k%2 ? penalty*n[m/2]*n[k/2] : 0.) : volume);
                }
            }
        };
        for (const auto &tri : mesh.triangles)
          {
            const auto p = mesh.vertices[tri[0]], q = mesh.vertices[tri[1]], r = mesh.vertices[tri[2]];
            const double area = .5*((q.x-p.x)*(r.y-p.y)-(q.y-p.y)*(r.x-p.x));
            for (unsigned int k = 0; k < 3; ++k)
              {
                const double u = k == 0 ? 2./3. : 1./6., v = k == 1 ? 2./3. : 1./6.;
                const double w = k == 2 ? 2./3. : 1./6.;
                add(u*p.x+v*q.x+w*r.x,u*p.y+v*q.y+w*r.y,area/3.,false,0,0);
              }
          }
        for (const auto &s : cut_cell_geometry(field,0,0,1).interface_segments)
          for (unsigned int k = 0; k < 3; ++k)
            {
              const double t = .5*(1.+(k == 0 ? -1. : k == 1 ? 0. : 1.)*std::sqrt(3./5.));
              add(s.start.x+t*(s.end.x-s.start.x),s.start.y+t*(s.end.y-s.start.y),
                  (k == 1 ? 4./9. : 5./18.)*s.length,true,
                  (s.end.y-s.start.y)/s.length,-(s.end.x-s.start.x)/s.length);
            }
        if (derivative)
          {
            const auto dv = cut_polygon_q1_elasticity_direction_2d(field,0,0,dphi,young,nu);
            const auto dn = cut_polygon_q1_elastic_nitsche_direction_2d(field,0,0,dphi,young,nu,penalty);
            for (unsigned int m = 0; m < 8; ++m)
              for (unsigned int k = 0; k < 8; ++k)
                da[2*id[m/2]+m%2][2*id[k/2]+k%2] += dv[m][k]+dn[m][k];
            for (unsigned int m = 0; m < 4; ++m)
              drhs[2*id[m]+1] += cut_polygon_integral_direction_2d(field,0,0,dphi,[m,cell](Point2D p) {
                const double x = p.x-cell, y = p.y;
                return std::array<double,4>{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}}[m];
              });
          }
      }
    // Componentwise full-face jump penalty with fixed face selection.
    for (double y : {.5-.5/std::sqrt(3.), .5+.5/std::sqrt(3.)})
      {
        const std::array<double,6> jump{{-(1-y),2*(1-y),-(1-y),-y,2*y,-y}};
        for (unsigned int i = 0; i < 6; ++i)
          for (unsigned int j = 0; j < 6; ++j)
            for (unsigned int c = 0; c < 2; ++c)
              a[2*i+c][2*j+c] += .05*young*jump[i]*jump[j];
      }
    auto u = rhs;
    for (unsigned int i = 0; i < 12; ++i)
      for (unsigned int j = i+1; j < 12; ++j)
        {
          const double f = a[j][i]/a[i][i];
          for (unsigned int k = i; k < 12; ++k) a[j][k] -= f*a[i][k];
          u[j] -= f*u[i];
        }
    for (int i = 11; i >= 0; --i)
      {
        for (unsigned int j = i+1; j < 12; ++j) u[i] -= a[i][j]*u[j];
        u[i] /= a[i][i];
      }
    double result = 0.;
    for (unsigned int i = 0; i < 12; ++i)
      if (derivative)
        {
          result += 2*u[i]*drhs[i];
          for (unsigned int j = 0; j < 12; ++j) result -= u[i]*da[i][j]*u[j];
        }
      else result += u[i]*rhs[i];

    if (derivative)
      {
        double contraction = 0.;
        for (unsigned int cell = 0; cell < 2; ++cell)
          {
            const auto value = [&](unsigned int k) { return phi[ids[cell][k]]; };
            const SampledLevelSet2D field(cell,cell+1.,0,1,2,2,
              {value(0),value(1),value(3),value(2)});
          std::array<double,8> local{};
          for (unsigned int k = 0; k < 8; ++k) local[k] = u[2*ids[cell][k/2]+k%2];
          const auto gradient = cut_polygon_q1_elastic_compliance_gradient_2d(
            field,0,0,local,{{0.,1.}},young,nu,penalty);
            for (unsigned int k = 0; k < 4; ++k) contraction += gradient[k]*direction[ids[cell][k]];
          }
        const SampledLevelSet2D grid(0,2,0,1,3,2,
          std::vector<double>(phi.begin(),phi.end()));
        const auto global = cut_polygon_q1_elastic_compliance_nodal_gradient_2d(
          grid,std::vector<double>(u.begin(),u.end()),{{0.,1.}},young,nu,penalty);
        double global_contraction = 0.;
        for (unsigned int k = 0; k < 6; ++k) global_contraction += global[k]*direction[k];
        if (std::abs(global_contraction-contraction) > 1e-10 * std::max(1.,std::abs(result)))
          throw std::runtime_error("global nodal gradient scatter mismatch");
        if (std::abs(contraction-result) > 1e-10 * std::max(1.,std::abs(result)))
          throw std::runtime_error("nodal compliance contraction mismatch");
      }
    return result;
  };
  constexpr double eps = 1e-6;
  const double adjoint = solve(0.,true), difference = (solve(eps,false)-solve(-eps,false))/(2*eps);
  for (unsigned int node = 0; node < 6; ++node)
    {
      direction.fill(0.);
      direction[node] = 1.;
      const double gradient = solve(0.,true);
      const double fd = (solve(eps,false)-solve(-eps,false))/(2*eps);
      if (!std::isfinite(gradient) || std::abs(gradient-fd) > 1e-7) return 1;
    }
  std::vector<double> objective_gradient(6);
  for (unsigned int node = 0; node < 6; ++node)
    {
      direction.fill(0.);
      direction[node] = 1.;
      objective_gradient[node] = solve(0.,true);
    }
  const double initial_objective = solve(0.,false);
  const SampledLevelSet2D grid(0,2,0,1,3,2,std::vector<double>(phi.begin(),phi.end()));
  std::vector<bool> movable(6,true);
  movable[2] = false;
  double scale = 1.;
  for (double value : objective_gradient) scale = std::max(scale,std::abs(value));
  const auto update = polygon_area_descent_step_2d(grid,objective_gradient,1e-4/scale,movable);
  if (std::abs(update.area_after-update.area_before) > 2e-13 ||
      !(update.objective_direction < 0.) || update.level_set.sample(2,0) != phi[2])
    return 1;
  for (unsigned int node = 0; node < 6; ++node)
    phi[node] = update.level_set.sample(node%3,node/3);
  const double final_objective = solve(0.,false);
  std::cout << "area-preserving objective " << initial_objective << " -> "
            << final_objective << " area error " << update.area_after-update.area_before << '\n';
  if (!(final_objective < initial_objective)) return 1;
  std::cout << "elastic polygon adjoint=" << adjoint << " finite difference=" << difference << '\n';
  return std::isfinite(adjoint) && std::abs(adjoint-difference) < 1e-7 ? 0 : 1;
}
