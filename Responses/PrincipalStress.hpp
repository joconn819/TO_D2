#pragma once

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace topd2
{
  enum class PrincipalStress { maximum, minimum };

  struct PrincipalStressEvaluation
  {
    double value = 0;
    // Tensor projector in xx, yy, zz, xy, yz, xz order. Contract with
    // the symmetric stress increment, counting shear components twice.
    std::array<double, 6> projector{};
  };

  // Inputs to the execution-space routine must be finite.
  KOKKOS_INLINE_FUNCTION PrincipalStressEvaluation evaluate_principal_stress_unchecked(
    const std::array<double, 6> &stress, const PrincipalStress selection)
  {
    double a[3][3] = {{stress[0],stress[3],stress[5]},
                      {stress[3],stress[1],stress[4]},
                      {stress[5],stress[4],stress[2]}};
    double v[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
    double scale = 0;
    for (const double x : stress) scale = std::max(scale, std::abs(x));
    if (scale == 0)
      return {0, {{1./3,1./3,1./3,0,0,0}}};
    // Jacobi rotations on a scaled matrix keep the eigenvectors stable
    // across stress magnitudes.
    for (auto &row : a)
      for (double &x : row) x /= scale;
    for (unsigned int sweep = 0; sweep < 32; ++sweep)
      {
        unsigned int p = 0, q = 1;
        for (unsigned int i = 0; i < 3; ++i)
          for (unsigned int j = i+1; j < 3; ++j)
            if (std::abs(a[i][j]) > std::abs(a[p][q])) { p=i; q=j; }
        if (std::abs(a[p][q]) <= 4*std::numeric_limits<double>::epsilon())
          break;
        const double angle = .5*std::atan2(2*a[p][q], a[q][q]-a[p][p]);
        const double c = std::cos(angle), s = std::sin(angle);
        const double app = a[p][p], aqq = a[q][q], apq = a[p][q];
        for (unsigned int k = 0; k < 3; ++k)
          if (k != p && k != q)
            {
              const double kp = a[k][p], kq = a[k][q];
              a[k][p] = a[p][k] = c*kp-s*kq;
              a[k][q] = a[q][k] = s*kp+c*kq;
            }
        a[p][p] = c*c*app-2*c*s*apq+s*s*aqq;
        a[q][q] = s*s*app+2*c*s*apq+c*c*aqq;
        a[p][q] = a[q][p] = 0;
        for (unsigned int k = 0; k < 3; ++k)
          {
            const double kp = v[k][p], kq = v[k][q];
            v[k][p] = c*kp-s*kq;
            v[k][q] = s*kp+c*kq;
          }
      }
    double target = a[0][0];
    for (unsigned int i = 1; i < 3; ++i)
      target = selection == PrincipalStress::maximum ?
        std::max(target,a[i][i]) : std::min(target,a[i][i]);
    PrincipalStressEvaluation result;
    result.value = target*scale;
    unsigned int multiplicity = 0;
    for (unsigned int i = 0; i < 3; ++i)
      if (std::abs(a[i][i]-target) <= 32*std::numeric_limits<double>::epsilon())
        {
          ++multiplicity;
          result.projector[0] += v[0][i]*v[0][i];
          result.projector[1] += v[1][i]*v[1][i];
          result.projector[2] += v[2][i]*v[2][i];
          result.projector[3] += v[0][i]*v[1][i];
          result.projector[4] += v[1][i]*v[2][i];
          result.projector[5] += v[0][i]*v[2][i];
        }
    for (double &x : result.projector) x /= multiplicity;
    return result;
  }
  inline PrincipalStressEvaluation evaluate_principal_stress(
    const std::array<double, 6> &stress, const PrincipalStress selection)
  {
    for (const double x : stress)
      if (!std::isfinite(x))
        throw std::invalid_argument("nonfinite principal stress input");
    return evaluate_principal_stress_unchecked(stress, selection);
  }

}
