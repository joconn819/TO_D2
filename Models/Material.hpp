#pragma once

#include <Kokkos_Core.hpp>

namespace topd2
{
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
