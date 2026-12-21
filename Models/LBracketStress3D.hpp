#pragma once

#include <array>
#include <vector>

namespace topd2
{
  struct LBracketStress3DResult
  {
    double compliance = 0;
    double ks_maximum_stress = 0;
    double sampled_maximum_stress = 0;
    double relative_residual = 0;
    double volume_fraction = 0;
    double load_resultant = 0;
    unsigned int dofs = 0;
    unsigned int sample_count = 0;
    std::vector<std::array<double, 3>> centers;
    std::vector<double> stress_density_gradient;
    std::vector<double> compliance_density_gradient;
  };

  // Unit modulus and unit downward load on a true-notch 1×1×0.2 bracket.
  // Density is ordered x-fastest, then y, then z, over active cells only.
  LBracketStress3DResult evaluate_l_bracket_stress_3d(
    unsigned int n, unsigned int nz, const std::vector<double> &density,
    double ks_parameter = 2., bool portable_matrix_free = false);
}
