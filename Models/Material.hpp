#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <stdexcept>

namespace topd2
{
  enum class MaterialInterpolation
  {
    simp,
    ramp
  };

  inline const char *material_interpolation_name(
    const MaterialInterpolation interpolation)
  {
    return interpolation == MaterialInterpolation::ramp ? "RAMP" : "SIMP";
  }

  inline double material_parameter_value(const MaterialInterpolation interpolation,
                                         const double penalty,
                                         const double ramp_parameter)
  {
    return interpolation == MaterialInterpolation::ramp ? ramp_parameter : penalty;
  }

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

  inline double ramp_continuation_parameter(
    const double initial_parameter,
    const double final_parameter,
    const unsigned int continuation_steps,
    const unsigned int completed_steps)
  {
    if (!(std::isfinite(initial_parameter) && initial_parameter >= 0.0) ||
        !(std::isfinite(final_parameter) && final_parameter >= 0.0))
      throw std::invalid_argument("RAMP parameters must be non-negative and finite");
    if (continuation_steps == 0)
      return initial_parameter;
    const double fraction =
      static_cast<double>(completed_steps < continuation_steps ?
                            completed_steps : continuation_steps) /
      static_cast<double>(continuation_steps);
    return initial_parameter + fraction * (final_parameter - initial_parameter);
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

  KOKKOS_INLINE_FUNCTION double
  ramp_stiffness(const double density,
                 const double solid_stiffness,
                 const double void_stiffness,
                 const double parameter)
  {
    const double denominator = 1.0 + parameter * (1.0 - density);
    return void_stiffness + (solid_stiffness - void_stiffness) *
                              density / denominator;
  }

  KOKKOS_INLINE_FUNCTION double
  ramp_stiffness_derivative(const double density,
                            const double solid_stiffness,
                            const double void_stiffness,
                            const double parameter)
  {
    const double denominator = 1.0 + parameter * (1.0 - density);
    return (solid_stiffness - void_stiffness) * (1.0 + parameter) /
           (denominator * denominator);
  }

  KOKKOS_INLINE_FUNCTION double
  material_stiffness(const double density,
                     const double solid_stiffness,
                     const double void_stiffness,
                     const double penalty,
                     const double ramp_parameter,
                     const MaterialInterpolation interpolation)
  {
    return interpolation == MaterialInterpolation::ramp ?
      ramp_stiffness(density, solid_stiffness, void_stiffness,
                     ramp_parameter) :
      simp_stiffness(density, solid_stiffness, void_stiffness, penalty);
  }

  KOKKOS_INLINE_FUNCTION double
  material_stiffness_derivative(const double density,
                                const double solid_stiffness,
                                const double void_stiffness,
                                const double penalty,
                                const double ramp_parameter,
                                const MaterialInterpolation interpolation)
  {
    return interpolation == MaterialInterpolation::ramp ?
      ramp_stiffness_derivative(density, solid_stiffness, void_stiffness,
                                ramp_parameter) :
      simp_stiffness_derivative(density, solid_stiffness, void_stiffness,
                                penalty);
  }
}
