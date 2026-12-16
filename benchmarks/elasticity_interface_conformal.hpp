#pragma once

#include "../Geometry/SampledLevelSet2D.hpp"

// Independent body fitted P1 elasticity solve for the plate pilot.
double conformal_plate_compliance(const topd2::geometry::SampledLevelSet2D &field,
                                  unsigned int angular_count,
                                  unsigned int radial_count);

double conformal_plate_cellwise_compliance(
  const topd2::geometry::SampledLevelSet2D &field, unsigned int level);
