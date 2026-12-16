#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace topd2
{
  // Rank structured parents by jumps of the mean traction on interior faces.
  template <unsigned int dim>
  std::vector<unsigned int> select_traction_jump_parents(
    const std::array<unsigned int, dim> &shape,
    const std::array<double, dim> &spacing,
    const std::vector<std::array<std::array<double, dim>, dim>> &stress)
  {
    double h2 = 0.;
    for (const double dx : spacing)
      h2 += dx*dx;
    const double h = std::sqrt(h2);
    std::vector<double> indicator(stress.size(), 0.);
    unsigned int stride = 1;
    for (unsigned int axis = 0; axis < dim; ++axis)
      {
        double area = 1.;
        for (unsigned int d = 0; d < dim; ++d)
          if (d != axis)
            area *= spacing[d];
        for (unsigned int p = 0; p < stress.size(); ++p)
          if ((p/stride) % shape[axis] + 1 < shape[axis])
            {
              const unsigned int neighbor = p+stride;
              double jump2 = 0.;
              for (unsigned int d = 0; d < dim; ++d)
                {
                  const double jump = stress[p][d][axis]-stress[neighbor][d][axis];
                  jump2 += jump*jump;
                }
              const double term = .5*h*area*jump2;
              indicator[p] += term;
              indicator[neighbor] += term;
            }
        stride *= shape[axis];
      }
    std::vector<unsigned int> selected(stress.size());
    for (unsigned int p = 0; p < selected.size(); ++p)
      selected[p] = p;
    std::stable_sort(selected.begin(), selected.end(),
      [&](unsigned int a, unsigned int b) { return indicator[a] > indicator[b]; });
    const unsigned int children = 1u << dim;
    selected.resize(std::max<std::size_t>(1, (selected.size()+children-1)/children));
    return selected;
  }
}
