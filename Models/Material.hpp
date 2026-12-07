#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <stdexcept>

namespace topd2
{
  inline double simp_continuation_penalty(const double initial_penalty,
                                          const double final_penalty,
                                          const unsigned int continuation_steps,
                                          const unsigned int completed_steps)
  {
    if (!(std::isfinite(initial_penalty) && initial_penalty > 0.0) ||
        !(std::isfinite(final_penalty) && final_penalty > 0.0))
      throw std::invalid_argument("SIMP penalties must be positive and finite");
    if (continuation_steps == 0)
      return initial_penalty;
    const double fraction =
      static_cast<double>(completed_steps < continuation_steps ?
                            completed_steps : continuation_steps) /
      static_cast<double>(continuation_steps);
    return initial_penalty + fraction * (final_penalty - initial_penalty);
  }

  KOKKOS_INLINE_FUNCTION double
  simp_stiffness(const double density,
                 const double solid_stiffness,
                 const double void_stiffness,
                 const double penalty)
  {
    return void_stiffness + (solid_stiffness - void_stiffness) *
                              Kokkos::pow(density, penalty);
  }

  KOKKOS_INLINE_FUNCTION double
  simp_stiffness_derivative(const double density,
                            const double solid_stiffness,
                            const double void_stiffness,
                            const double penalty)
  {
    return (solid_stiffness - void_stiffness) * penalty *
           Kokkos::pow(density, penalty - 1.0);
  }
}
