#include "../Geometry/LevelSetHoleSeeding2D.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Geometry/BilinearCutAreaGradient2D.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

int main()
{
  using namespace topd2::geometry;
  constexpr double radius=.173, pi=3.14159265358979323846;
  double previous=1.;
  for (std::size_t n : {33,65,129})
    {
      std::vector<double> values;
      for (std::size_t j=0;j<n;++j)
        for (std::size_t i=0;i<n;++i)
          values.push_back(std::hypot(2.*i/(n-1)-1.,2.*j/(n-1)-1.)-.813);
      const SampledLevelSet2D field(-1,1,-1,1,n,n,values);
      const auto seeded=seed_circular_hole_2d(field,{.113,.071},radius);
      const auto original_domain=make_cut_cell_domain_2d(field,8);
      const auto seeded_domain=make_cut_cell_domain_2d(seeded,8);
      if (original_domain.closed_interface_component_count != 1 ||
          seeded_domain.closed_interface_component_count != 2) return 1;
      const double removed=bilinear_grid_area_2d(field).area-bilinear_grid_area_2d(seeded).area;
      const double error=std::abs(removed-pi*radius*radius);
      std::cout << "nodes=" << n << " removed=" << removed << " error=" << error << '\n';
      if (!(error < previous && error < .003)) return 1;
      previous=error;
      for (const Point2D center : {Point2D{.8,0},Point2D{1.,0}})
        {
          bool rejected=false;
          try { (void)seed_circular_hole_2d(field,center,radius); }
          catch (const std::invalid_argument &) { rejected=true; }
          if (!rejected) return 1;
        }
      bool rejected=false;
      try { (void)seed_circular_hole_2d(field,{.113,.071},.00001); }
      catch (const std::invalid_argument &) { rejected=true; }
      if (!rejected) return 1;
    }
}
