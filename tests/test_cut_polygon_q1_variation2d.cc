#include "../Geometry/CutPolygonQ1Variation2D.hpp"
#include "../Geometry/ConformalCutTriangulation2D.hpp"

#include <array>
#include <cmath>
#include <iostream>

int main()
{
  using namespace topd2::geometry;
  const std::array<double,4> phi{{-.7,1.3,1.7,-.2}}, dphi{{.4,-.2,.3,-.1}};
  auto field = [&](double step) {
    return SampledLevelSet2D(0,1,0,1,2,2,
      {phi[0]+step*dphi[0],phi[1]+step*dphi[1],
       phi[3]+step*dphi[3],phi[2]+step*dphi[2]});
  };
  auto stiffness = [&](double step) {
    const auto mesh = triangulate_cut_region_2d(field(step));
    std::array<std::array<double,4>,4> k{};
    for (const auto &tri : mesh.triangles)
      {
        const auto a = mesh.vertices[tri[0]], b = mesh.vertices[tri[1]], c = mesh.vertices[tri[2]];
        const double area = .5*((b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x));
        // Degree-two triangle quadrature integrates products of Q1 gradients.
        for (unsigned int q = 0; q < 3; ++q)
          {
            const double u = q == 0 ? 2./3. : 1./6.;
            const double v = q == 1 ? 2./3. : 1./6.;
            const double w = q == 2 ? 2./3. : 1./6.;
            const double x = u*a.x+v*b.x+w*c.x, y = u*a.y+v*b.y+w*c.y;
            const std::array<Point2D,4> g{{{y-1,x-1},{1-y,-x},{y,x},{-y,1-x}}};
            for (unsigned int m = 0; m < 4; ++m)
              for (unsigned int n = 0; n < 4; ++n)
                k[m][n] += area/3.*(g[m].x*g[n].x+g[m].y*g[n].y);
          }
      }
    return k;
  };
  constexpr double eps = 1e-6;
  const auto derivative = cut_polygon_q1_stiffness_direction_2d(field(0),0,0,dphi);
  const auto plus = stiffness(eps), minus = stiffness(-eps);
  double error = 0.;
  for (unsigned int i = 0; i < 4; ++i)
    {
      double row = 0.;
      for (unsigned int j = 0; j < 4; ++j)
        {
          error = std::max(error, std::abs(derivative[i][j]-(plus[i][j]-minus[i][j])/(2*eps)));
          row += derivative[i][j];
        }
      if (std::abs(row) > 1e-12) return 1;
    }
  auto elastic = [&](double step) {
    const auto mesh = triangulate_cut_region_2d(field(step));
    std::array<std::array<double,8>,8> k{};
    constexpr double nu = .25, young = 2.;
    for (const auto &tri : mesh.triangles)
      {
        const auto a = mesh.vertices[tri[0]], b = mesh.vertices[tri[1]], c = mesh.vertices[tri[2]];
        const double area = .5*((b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x));
        for (unsigned int q = 0; q < 3; ++q)
          {
            const double u = q == 0 ? 2./3. : 1./6., v = q == 1 ? 2./3. : 1./6.;
            const double w = q == 2 ? 2./3. : 1./6.;
            const double x = u*a.x+v*b.x+w*c.x, y = u*a.y+v*b.y+w*c.y;
            const std::array<Point2D,4> g{{{y-1,x-1},{1-y,-x},{y,x},{-y,1-x}}};
            for (unsigned int m = 0; m < 8; ++m)
              for (unsigned int n = 0; n < 8; ++n)
                {
                  const auto gm = g[m/2], gn = g[n/2];
                  const double value = (m%2 == 0 && n%2 == 0) ?
                    gm.x*gn.x+.5*(1-nu)*gm.y*gn.y :
                    (m%2 == 1 && n%2 == 1) ? gm.y*gn.y+.5*(1-nu)*gm.x*gn.x :
                    (m%2 == 0 ? nu*gm.x*gn.y+.5*(1-nu)*gm.y*gn.x :
                                 nu*gm.y*gn.x+.5*(1-nu)*gm.x*gn.y);
                  k[m][n] += area/3.*young/(1-nu*nu)*value;
                }
          }
      }
    return k;
  };
  const auto de = cut_polygon_q1_elasticity_direction_2d(field(0),0,0,dphi,2.,.25);
  const auto ep = elastic(eps), em = elastic(-eps);
  double elastic_error = 0.;
  for (unsigned int i = 0; i < 8; ++i)
    for (unsigned int j = 0; j < 8; ++j)
      elastic_error = std::max(elastic_error, std::abs(de[i][j]-(ep[i][j]-em[i][j])/(2*eps)));
  if (elastic_error >= 1e-8) return 3;
  auto nitsche = [&](double step) {
    const auto cell = cut_cell_geometry(field(step),0,0,1);
    std::array<std::array<double,4>,4> k{};
    for (const auto &s : cell.interface_segments)
      {
        const double nx = (s.end.y-s.start.y)/s.length;
        const double ny = -(s.end.x-s.start.x)/s.length;
        for (unsigned int q = 0; q < 3; ++q)
          {
            const double t = .5*(1.+(q == 0 ? -1. : q == 1 ? 0. : 1.)*std::sqrt(3./5.));
            const double weight = (q == 1 ? 4./9. : 5./18.)*s.length;
            const double x = s.start.x+t*(s.end.x-s.start.x);
            const double y = s.start.y+t*(s.end.y-s.start.y);
            const std::array<double,4> n{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
            const std::array<Point2D,4> g{{{y-1,x-1},{1-y,-x},{y,x},{-y,1-x}}};
            for (unsigned int m = 0; m < 4; ++m)
              for (unsigned int l = 0; l < 4; ++l)
                k[m][l] += weight*(-2.*(g[m].x*nx+g[m].y*ny)*n[l]-
                  2.*(g[l].x*nx+g[l].y*ny)*n[m]+7.*n[m]*n[l]);
          }
      }
    return k;
  };
  const auto dn = cut_polygon_q1_nitsche_direction_2d(field(0),0,0,dphi,2.,7.);
  const auto np = nitsche(eps), nm = nitsche(-eps);
  double nitsche_error = 0.;
  for (unsigned int i = 0; i < 4; ++i)
    for (unsigned int j = 0; j < 4; ++j)
      nitsche_error = std::max(nitsche_error, std::abs(dn[i][j]-(np[i][j]-nm[i][j])/(2*eps)));
  if (nitsche_error >= 1e-8) return 4;
  auto elastic_nitsche = [&](double step) {
    const auto cell = cut_cell_geometry(field(step),0,0,1);
    std::array<std::array<double,8>,8> k{};
    constexpr double nu = .25, young = 2.;
    for (const auto &s : cell.interface_segments)
      {
        const double nx = (s.end.y-s.start.y)/s.length, ny = -(s.end.x-s.start.x)/s.length;
        for (unsigned int q = 0; q < 3; ++q)
          {
            const double t = .5*(1.+(q == 0 ? -1. : q == 1 ? 0. : 1.)*std::sqrt(3./5.));
            const double weight = (q == 1 ? 4./9. : 5./18.)*s.length;
            const double x = s.start.x+t*(s.end.x-s.start.x), y = s.start.y+t*(s.end.y-s.start.y);
            const std::array<double,4> n{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
            const std::array<Point2D,4> g{{{y-1,x-1},{1-y,-x},{y,x},{-y,1-x}}};
            std::array<Point2D,8> traction{};
            for (unsigned int m = 0; m < 8; ++m)
              {
                const auto grad = g[m/2];
                const double ex = m%2 == 0 ? grad.x : 0., ey = m%2 == 1 ? grad.y : 0.;
                const double shear = m%2 == 0 ? grad.y : grad.x;
                const double xx = young/(1-nu*nu)*(ex+nu*ey);
                const double yy = young/(1-nu*nu)*(ey+nu*ex);
                const double xy = young/(2*(1+nu))*shear;
                traction[m] = {xx*nx+xy*ny,xy*nx+yy*ny};
              }
            for (unsigned int m = 0; m < 8; ++m)
              for (unsigned int l = 0; l < 8; ++l)
                {
                  const double tm = l%2 == 0 ? traction[m].x : traction[m].y;
                  const double tl = m%2 == 0 ? traction[l].x : traction[l].y;
                  k[m][l] += weight*(-tm*n[l/2]-tl*n[m/2]+(m%2 == l%2 ? 7.*n[m/2]*n[l/2] : 0.));
                }
          }
      }
    return k;
  };
  const auto den = cut_polygon_q1_elastic_nitsche_direction_2d(field(0),0,0,dphi,2.,.25,7.);
  const auto enp = elastic_nitsche(eps), enm = elastic_nitsche(-eps);
  double elastic_nitsche_error = 0.;
  for (unsigned int i = 0; i < 8; ++i)
    for (unsigned int j = 0; j < 8; ++j)
      elastic_nitsche_error = std::max(elastic_nitsche_error, std::abs(den[i][j]-(enp[i][j]-enm[i][j])/(2*eps)));
  if (elastic_nitsche_error >= 1e-8) return 5;
  // A complete scalar polygon solve checks the assembled adjoint identity.
  auto solve_compliance = [&](double step, bool derivative) {
    const auto f = field(step);
    const auto mesh = triangulate_cut_region_2d(f);
    std::array<std::array<double,4>,4> matrix{};
    std::array<double,4> rhs{}, drhs{};
    for (const auto &tri : mesh.triangles)
      {
        const auto a = mesh.vertices[tri[0]], b = mesh.vertices[tri[1]], c = mesh.vertices[tri[2]];
        const double area = .5*((b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x));
        for (unsigned int q = 0; q < 3; ++q)
          {
            const double u = q == 0 ? 2./3. : 1./6., v = q == 1 ? 2./3. : 1./6.;
            const double w = q == 2 ? 2./3. : 1./6.;
            const double x = u*a.x+v*b.x+w*c.x, y = u*a.y+v*b.y+w*c.y;
            const std::array<double,4> n{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
            const std::array<Point2D,4> g{{{y-1,x-1},{1-y,-x},{y,x},{-y,1-x}}};
            for (unsigned int m = 0; m < 4; ++m)
              {
                rhs[m] += area/3.*n[m];
                for (unsigned int l = 0; l < 4; ++l)
                  matrix[m][l] += area/3.*(g[m].x*g[l].x+g[m].y*g[l].y);
              }
          }
      }
    const auto cell = cut_cell_geometry(f,0,0,1);
    for (const auto &s : cell.interface_segments)
      {
        const double nx = (s.end.y-s.start.y)/s.length, ny = -(s.end.x-s.start.x)/s.length;
        for (unsigned int q = 0; q < 3; ++q)
          {
            const double t = .5*(1.+(q == 0 ? -1. : q == 1 ? 0. : 1.)*std::sqrt(3./5.));
            const double weight = (q == 1 ? 4./9. : 5./18.)*s.length;
            const double x = s.start.x+t*(s.end.x-s.start.x), y = s.start.y+t*(s.end.y-s.start.y);
            const std::array<double,4> n{{(1-x)*(1-y),x*(1-y),x*y,(1-x)*y}};
            const std::array<Point2D,4> g{{{y-1,x-1},{1-y,-x},{y,x},{-y,1-x}}};
            for (unsigned int m = 0; m < 4; ++m)
              for (unsigned int l = 0; l < 4; ++l)
                matrix[m][l] += weight*(-(g[m].x*nx+g[m].y*ny)*n[l]-
                  (g[l].x*nx+g[l].y*ny)*n[m]+100.*n[m]*n[l]);
          }
      }
    auto a = matrix;
    auto u = rhs;
    for (unsigned int i = 0; i < 4; ++i)
      {
        for (unsigned int j = i+1; j < 4; ++j)
          {
            const double factor = a[j][i]/a[i][i];
            for (unsigned int k = i; k < 4; ++k) a[j][k] -= factor*a[i][k];
            u[j] -= factor*u[i];
          }
      }
    for (int i = 3; i >= 0; --i)
      {
        for (unsigned int j = i+1; j < 4; ++j) u[i] -= a[i][j]*u[j];
        u[i] /= a[i][i];
      }
    if (!derivative)
      {
        double compliance = 0.;
        for (unsigned int i = 0; i < 4; ++i) compliance += rhs[i]*u[i];
        return compliance;
      }
    const auto volume = cut_polygon_q1_stiffness_direction_2d(f,0,0,dphi);
    const auto boundary = cut_polygon_q1_nitsche_direction_2d(f,0,0,dphi,1.,100.);
    for (unsigned int i = 0; i < 4; ++i)
      drhs[i] = cut_polygon_integral_direction_2d(f,0,0,dphi,[i](Point2D p) {
        return std::array<double,4>{{(1-p.x)*(1-p.y),p.x*(1-p.y),p.x*p.y,(1-p.x)*p.y}}[i];
      });
    double direction_value = 0.;
    for (unsigned int i = 0; i < 4; ++i)
      {
        direction_value += 2.*u[i]*drhs[i];
        for (unsigned int j = 0; j < 4; ++j)
          direction_value -= u[i]*(volume[i][j]+boundary[i][j])*u[j];
      }
    return direction_value;
  };
  const double adjoint = solve_compliance(0.,true);
  const double difference = (solve_compliance(eps,false)-solve_compliance(-eps,false))/(2*eps);
  if (std::abs(adjoint-difference) > 1e-7) return 6;
  std::cout << "Q1 cut volume stiffness direction error=" << error << '\n';
  return error < 1e-8 ? 0 : 2;
}
