#pragma once

#include <array>
#include <string>
#include <vector>

namespace topd2
{
  enum class DomainRegionRole
  {
    design,
    nondesign_solid,
    nondesign_void
  };

  struct DomainRegion2D
  {
    std::string name;
    DomainRegionRole role = DomainRegionRole::design;
    // Physical axis-aligned bounds. Cell-face alignment is required.
    std::array<double, 2> lower{{0.0, 0.0}};
    std::array<double, 2> upper{{1.0, 1.0}};
    // Optional multiplier relative to the default material.
    double material_scale = 1.0;
    // Values below -1 select the default Poisson ratio.
    double poisson_ratio = -2.0;
  };

  using DomainRegions2D = std::vector<DomainRegion2D>;

  struct DomainRegion3D
  {
    std::string name;
    DomainRegionRole role = DomainRegionRole::design;
    // Physical axis-aligned bounds. Cell-face alignment is required.
    std::array<double, 3> lower{{0.0, 0.0, 0.0}};
    std::array<double, 3> upper{{1.0, 1.0, 1.0}};
    double material_scale = 1.0;
    double poisson_ratio = -2.0;
  };

  using DomainRegions3D = std::vector<DomainRegion3D>;
}
