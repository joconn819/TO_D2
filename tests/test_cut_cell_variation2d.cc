#include "../Geometry/CutCellVariation2D.hpp"
#include "../Geometry/ConformalCutTriangulation2D.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

int main()
{
  using namespace topd2::geometry;
  const Point2D a{.2, -.1}, b{1.4, .7};
  const double p = -.7, q = 1.3, dp = .4, dq = -.2, eps = 1e-6;
  const auto edge = cut_edge_variation_2d(a, b, p, q, dp, dq);
  const auto plus = cut_edge_variation_2d(a, b, p+eps*dp, q+eps*dq, 0, 0);
  const auto minus = cut_edge_variation_2d(a, b, p-eps*dp, q-eps*dq, 0, 0);
  auto close = [](double x, double y) { return std::abs(x-y) < 1e-9; };
  if (!close(edge.velocity.x, (plus.crossing.x-minus.crossing.x)/(2*eps)) ||
      !close(edge.velocity.y, (plus.crossing.y-minus.crossing.y)/(2*eps)))
    return 1;
  const Point2D c{-.2, .5}, dc{.1, -.3};
  const auto segment = cut_segment_variation_2d(edge.crossing, c, edge.velocity, dc);
  auto length = [&](double s) {
    return std::hypot(c.x+s*dc.x-(edge.crossing.x+s*edge.velocity.x),
                      c.y+s*dc.y-(edge.crossing.y+s*edge.velocity.y));
  };
  if (!close(segment.length_derivative, (length(eps)-length(-eps))/(2*eps)))
    return 2;
  for (std::size_t i = 0; i < 2; ++i)
    {
      const double t = .5*(1.+(i == 0 ? -1. : 1.)/std::sqrt(3.));
      const double vx = (1.-t)*edge.velocity.x+t*dc.x;
      const double vy = (1.-t)*edge.velocity.y+t*dc.y;
      if (!close(segment.quadrature_velocity[i].x, vx) ||
          !close(segment.quadrature_velocity[i].y, vy))
        return 3;
    }
  const auto scaled = cut_edge_variation_2d(a, b, p*1e100, q*1e100,
                                           dp*1e100, dq*1e100);
  if (!close(scaled.velocity.x, edge.velocity.x))
    return 4;
  try { (void)cut_edge_variation_2d(a, b, 0., 1., 1., 1.); return 5; }
  catch (const std::invalid_argument &) {}
  try { (void)cut_segment_variation_2d(a, a, dc, dc); return 6; }
  catch (const std::invalid_argument &) {}
  const std::array<double, 4> phi{{-.7, 1.3, 1.7, -.2}};
  const std::array<double, 4> dphi{{.4, -.2, .3, -.1}};
  const auto bottom = cut_edge_variation_2d({0,0}, {1,0}, phi[0], phi[1], dphi[0], dphi[1]);
  const auto top = cut_edge_variation_2d({0,1}, {1,1}, phi[3], phi[2], dphi[3], dphi[2]);
  const Point2D midpoint{.5*(bottom.crossing.x+top.crossing.x), .5};
  const Point2D velocity{.5*(bottom.velocity.x+top.velocity.x), 0};
  const auto normal = cut_normal_variation_2d(phi, dphi, {0,0}, {1,1}, midpoint, velocity);
  auto geometry = [&](double step) {
    return cut_cell_geometry(SampledLevelSet2D(0,1,0,1,2,2,
      {phi[0]+step*dphi[0], phi[1]+step*dphi[1],
       phi[3]+step*dphi[3], phi[2]+step*dphi[2]}), 0, 0, 1);
  };
  const auto gp = geometry(eps).interface_segments.at(0).outward_normal;
  const auto gm = geometry(-eps).interface_segments.at(0).outward_normal;
  if (!close(normal.derivative.x, (gp.x-gm.x)/(2*eps)) ||
      !close(normal.derivative.y, (gp.y-gm.y)/(2*eps)))
    return 7;
  const std::array<std::array<double,4>, 4> cases{{
    {{-.35,.65,.65,-.35}}, {{-.7,1.3,1.7,-.2}},
    {{-2.,1.,-2.,1.}}, {{-1.,2.,-1.,2.}}}};
  for (const auto &values : cases)
    {
      auto field = [&](double step) {
        return SampledLevelSet2D(0,1,0,1,2,2,
          {values[0]+step*dphi[0], values[1]+step*dphi[1],
           values[3]+step*dphi[3], values[2]+step*dphi[2]});
      };
      const auto area = cut_polygon_area_variation_2d(field(0), 0, 0, dphi);
      const auto ap = cut_polygon_area_variation_2d(field(eps), 0, 0, {});
      const auto am = cut_polygon_area_variation_2d(field(-eps), 0, 0, {});
      if (!close(area.derivative, (ap.area-am.area)/(2*eps))) return 8;
      const double constant_direction = cut_polygon_integral_direction_2d(
        field(0), 0, 0, dphi, [](Point2D) { return 1.; });
      if (!close(constant_direction, area.derivative)) return 10;
      auto integrand = [](Point2D p) { return 1.+.3*p.x-.2*p.y; };
      auto integral = [&](double step) {
        const auto m = triangulate_cut_region_2d(field(step));
        double value = 0.;
        for (const auto &tri : m.triangles)
          {
            const auto u = m.vertices[tri[0]], v = m.vertices[tri[1]], w = m.vertices[tri[2]];
            const double a = .5*((v.x-u.x)*(w.y-u.y)-(v.y-u.y)*(w.x-u.x));
            value += a*integrand({(u.x+v.x+w.x)/3., (u.y+v.y+w.y)/3.});
          }
        return value;
      };
      const double linear_direction = cut_polygon_integral_direction_2d(field(0), 0, 0, dphi, integrand);
      if (!close(linear_direction, (integral(eps)-integral(-eps))/(2*eps))) return 11;
      const auto mesh = triangulate_cut_region_2d(field(0));
      double triangulated_area = 0.;
      for (const auto &tri : mesh.triangles)
        {
          const auto u = mesh.vertices[tri[0]], v = mesh.vertices[tri[1]], w = mesh.vertices[tri[2]];
          triangulated_area += .5*((v.x-u.x)*(w.y-u.y)-(v.y-u.y)*(w.x-u.x));
        }
      if (!close(area.area, triangulated_area)) return 9;
    }
  std::cout << "cut edge and segment variations passed\n";
}
