#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

// Numerical operator-adjoint reference for fixed nodal signs. The caller
// supplies a contraction that checks matching active cells and DoF ordering.
template <typename Contract>
std::vector<std::array<double,2>> discrete_shape_nodal_derivatives(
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
  std::vector<std::array<double,2>> gradient(phi.size(), {{0.,0.}});
  auto plus = phi, minus = phi;
  for (std::size_t k = 0; k < phi.size(); ++k)
    if (affected[k])
      {
        const double epsilon = std::min(requested_epsilon, std::abs(phi[k])/3.);
        plus[k] = phi[k]+epsilon;
        minus[k] = phi[k]-epsilon;
        const auto p = contract(plus), m = contract(minus);
      for (std::size_t r = 0; r < 2; ++r) gradient[k][r] = (p[r]-m[r])/(2.*epsilon);
        plus[k] = minus[k] = phi[k];
      }
  return gradient;
}

template <typename Contract>
std::vector<double> discrete_shape_nodal_gradient(
  const std::size_t nx, const std::size_t ny, const std::vector<double> &phi,
  const double epsilon, const Contract &contract)
{
  const auto derivatives = discrete_shape_nodal_derivatives(nx,ny,phi,epsilon,
    [&](const auto &values) { return std::array<double,2>{{contract(values),0.}}; });
  std::vector<double> result(phi.size());
  for (std::size_t k = 0; k < phi.size(); ++k) result[k] = derivatives[k][0];
  return result;
}

// A small fixed-sign reference step in nodal level-set coordinates.
// The area callback evaluates the same discrete quadrature as the operator.
template <typename Area>
std::vector<double> discrete_shape_area_descent(
  const std::vector<double> &phi, const std::vector<std::array<double,2>> &derivatives,
  const double initial_area, const double maximum_change, const Area &area)
{
  if (phi.size() != derivatives.size() || !(maximum_change > 0.))
    throw std::invalid_argument("invalid discrete shape descent");
  double aa = 0., ga = 0.;
  for (std::size_t k = 0; k < phi.size(); ++k)
    {
      aa += derivatives[k][1]*derivatives[k][1];
      ga += derivatives[k][0]*derivatives[k][1];
    }
  if (!(aa > 0.)) throw std::runtime_error("zero discrete area gradient");
  std::vector<double> tangent(phi.size()), next(phi.size());
  double largest = 0.;
  for (std::size_t k = 0; k < phi.size(); ++k)
    {
      tangent[k] = -derivatives[k][0]+ga/aa*derivatives[k][1];
      largest = std::max(largest,std::abs(tangent[k]));
    }
  if (!(largest > 0.)) throw std::runtime_error("zero discrete descent direction");
  const double scale = maximum_change/largest;
  double correction = 0.;
  for (unsigned int iteration = 0; iteration < 12; ++iteration)
    {
      for (std::size_t k = 0; k < phi.size(); ++k)
        {
          next[k] = phi[k]+scale*tangent[k]+correction*derivatives[k][1];
          if (!std::isfinite(next[k]) || (next[k] < 0.) != (phi[k] < 0.) || next[k] == 0.)
            throw std::runtime_error("discrete descent crossed a nodal sign");
        }
      const double error = area(next)-initial_area;
      if (std::abs(error) < 1e-11*std::max(1.,std::abs(initial_area))) return next;
      correction -= error/aa;
    }
  throw std::runtime_error("discrete area correction did not converge");
}

// Redistancing may move the interpolated interface. Restore native area by
// shifting the level set uniformly. Grid-node crossings are permitted here.
template <typename Area>
std::vector<double> restore_discrete_area_by_shift(
  const std::vector<double> &phi, const double target, const Area &area)
{
  const auto shifted = [&](double shift) {
    auto result = phi;
    for (double &value : result) value += shift;
    return result;
  };
  double lower = -.01, upper = .01;
  double low_area = area(shifted(lower)), high_area = area(shifted(upper));
  for (unsigned int k = 0; k < 8 && (low_area < target || high_area > target); ++k)
    {
      lower *= 2.; upper *= 2.;
      low_area = area(shifted(lower)); high_area = area(shifted(upper));
    }
  if (low_area < target || high_area > target)
    throw std::runtime_error("cannot bracket reinitialized area");
  for (unsigned int k = 0; k < 60; ++k)
    {
      const double middle = .5*(lower+upper);
      auto candidate = shifted(middle);
      const double value = area(candidate);
      if (std::abs(value-target) < 1e-12*std::max(1.,std::abs(target))) return candidate;
      if (value > target) lower = middle;
      else upper = middle;
    }
  throw std::runtime_error("reinitialized area correction did not converge");
}

// Pair continuum compliance and area gradients for the common descent step.
inline std::vector<std::array<double,2>> shape_gradient_pairs(
  const std::vector<double> &objective, const std::vector<double> &area)
{
  if (objective.size() != area.size())
    throw std::invalid_argument("shape gradient size mismatch");
  std::vector<std::array<double,2>> result(area.size());
  for (std::size_t k = 0; k < area.size(); ++k)
    {
      if (!std::isfinite(objective[k]) || !std::isfinite(area[k]))
        throw std::runtime_error("nonfinite shape gradient");
      result[k] = {{objective[k], area[k]}};
    }
  return result;
}
