#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

// Numerical operator-adjoint reference for fixed nodal signs. The caller
// supplies a contraction that checks matching active cells and DoF ordering.
template <typename Contract>
std::vector<double> discrete_shape_nodal_gradient(
  const std::size_t nx, const std::size_t ny, const std::vector<double> &phi,
  const double requested_epsilon, const Contract &contract)
{
  if (nx < 2 || ny < 2 || nx*ny != phi.size() ||
      !(requested_epsilon > 0.) || !std::isfinite(requested_epsilon))
    throw std::invalid_argument("invalid nodal shape reference controls");
  std::vector<bool> affected(phi.size(), false);
  for (std::size_t j = 0; j+1 < ny; ++j)
    for (std::size_t i = 0; i+1 < nx; ++i)
      {
        const std::size_t a = j*nx+i;
        const std::size_t ids[] = {a,a+1,a+nx,a+nx+1};
        bool negative = false, positive = false;
        for (auto k : ids)
          {
            if (!std::isfinite(phi[k]) || phi[k] == 0.)
              throw std::invalid_argument("nodal shape reference requires strict signs");
            negative |= phi[k] < 0.;
            positive |= phi[k] > 0.;
          }
        if (negative && positive)
          for (auto k : ids) affected[k] = true;
      }
  std::vector<double> gradient(phi.size(), 0.);
  auto plus = phi, minus = phi;
  for (std::size_t k = 0; k < phi.size(); ++k)
    if (affected[k])
      {
        const double epsilon = std::min(requested_epsilon, std::abs(phi[k])/3.);
        plus[k] = phi[k]+epsilon;
        minus[k] = phi[k]-epsilon;
        gradient[k] = (contract(plus)-contract(minus))/(2.*epsilon);
        plus[k] = minus[k] = phi[k];
      }
  return gradient;
}
