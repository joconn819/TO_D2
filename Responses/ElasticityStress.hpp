#pragma once

#include <array>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace topd2
{
  struct VonMisesEvaluation
  {
    double value = 0.0;
    // Derivatives with respect to (epsilon_xx, epsilon_yy, epsilon_xy).
    // epsilon_xy is the tensor shear strain, not engineering shear strain.
    std::array<double, 3> strain_gradient{{0.0, 0.0, 0.0}};
    // Partial derivative with respect to effective Young's modulus at fixed
    // strain and Poisson ratio.
    double young_modulus_gradient = 0.0;
  };

  // The shear component is tensor strain, as in the plane-strain helper.
  inline VonMisesEvaluation evaluate_plane_stress_von_mises(
    const double xx, const double yy, const double xy,
    const double young, const double nu)
  {
    if (!(std::isfinite(xx) && std::isfinite(yy) && std::isfinite(xy) &&
          std::isfinite(young) && young > 0 && std::isfinite(nu) &&
          nu > -1 && nu < .5))
      throw std::invalid_argument("invalid plane-stress von Mises inputs");
    const double a = young / (1 - nu*nu);
    const double sx = a * (xx + nu*yy);
    const double sy = a * (yy + nu*xx);
    const double shear = young / (1 + nu) * xy;
    VonMisesEvaluation result;
    result.value = std::sqrt(std::max(0., sx*sx - sx*sy + sy*sy +
                                            3*shear*shear));
    if (result.value == 0)
      return result;
    const double dx = (sx - .5*sy) / result.value;
    const double dy = (sy - .5*sx) / result.value;
    result.strain_gradient = {{a*(dx + nu*dy), a*(dy + nu*dx),
                                young/(1+nu)*3*shear/result.value}};
    result.young_modulus_gradient = result.value / young;
    return result;
  }

  // Evaluate plane-strain von Mises stress and its local constitutive
  // derivatives. A zero-stress state uses the zero subgradient. This helper
  // does not include the elasticity state adjoint or design-field mapping.
  inline VonMisesEvaluation evaluate_plane_strain_von_mises(
    const double strain_xx,
    const double strain_yy,
    const double strain_xy,
    const double young_modulus,
    const double poisson_ratio)
  {
    if (!(std::isfinite(strain_xx) && std::isfinite(strain_yy) &&
          std::isfinite(strain_xy) && std::isfinite(young_modulus) &&
          young_modulus > 0.0 && std::isfinite(poisson_ratio) &&
          poisson_ratio > -1.0 && poisson_ratio < 0.5))
      throw std::invalid_argument(
        "invalid plane-strain von Mises response inputs");

    const double lambda = poisson_ratio /
      ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
    const double mu = 1.0 / (2.0 * (1.0 + poisson_ratio));
    const double strain_trace = strain_xx + strain_yy;
    const double sigma_xx = young_modulus *
      (2.0 * mu * strain_xx + lambda * strain_trace);
    const double sigma_yy = young_modulus *
      (2.0 * mu * strain_yy + lambda * strain_trace);
    const double sigma_zz = young_modulus * lambda * strain_trace;
    const double sigma_xy = young_modulus * 2.0 * mu * strain_xy;

    VonMisesEvaluation result;
    result.value = std::sqrt(
      0.5 * ((sigma_xx - sigma_yy) * (sigma_xx - sigma_yy) +
             (sigma_yy - sigma_zz) * (sigma_yy - sigma_zz) +
             (sigma_zz - sigma_xx) * (sigma_zz - sigma_xx)) +
      3.0 * sigma_xy * sigma_xy);
    if (result.value == 0.0)
      return result;

    const double d_stress_xx =
      (2.0 * sigma_xx - sigma_yy - sigma_zz) / (2.0 * result.value);
    const double d_stress_yy =
      (2.0 * sigma_yy - sigma_xx - sigma_zz) / (2.0 * result.value);
    const double d_stress_zz =
      (2.0 * sigma_zz - sigma_xx - sigma_yy) / (2.0 * result.value);
    const double d_shear = 3.0 * sigma_xy / result.value;
    result.strain_gradient[0] = young_modulus *
      ((2.0 * mu + lambda) * d_stress_xx +
       lambda * d_stress_yy + lambda * d_stress_zz);
    result.strain_gradient[1] = young_modulus *
      (lambda * d_stress_xx +
       (2.0 * mu + lambda) * d_stress_yy +
       lambda * d_stress_zz);
    result.strain_gradient[2] = young_modulus * 2.0 * mu * d_shear;
    result.young_modulus_gradient = result.value / young_modulus;
    return result;
  }

  struct KsMaximumStressEvaluation
  {
    double value = 0.0;
    // The unnormalized KS maximum has d(value)/d(sample_i) equal to this
    // normalized softmax weight. The two vectors are both returned so callers
    // can use the aggregation weights or consume the response partials
    // directly in an adjoint assembly.
    std::vector<double> normalized_sample_weights;
    std::vector<double> sample_partials;
  };

  // Conservative KS aggregation of sampled stresses:
  //   KS(s) = max(s) + log(sum_i exp(rho * (s_i - max(s)))) / rho.
  // It bounds the largest sample from above and does not divide the sum by the
  // number of samples. Shifted log-sum-exp avoids overflow for large stresses.
  inline KsMaximumStressEvaluation evaluate_ks_maximum_stress(
    const std::vector<double> &sampled_stresses,
    const double rho)
  {
    if (sampled_stresses.empty() || !(std::isfinite(rho) && rho > 0.0))
      throw std::invalid_argument(
        "KS maximum stress requires samples and a positive finite parameter");
    for (const double stress : sampled_stresses)
      if (!std::isfinite(stress))
        throw std::invalid_argument(
          "KS maximum stress samples must be finite");

    const double maximum = *std::max_element(sampled_stresses.begin(),
                                              sampled_stresses.end());
    std::vector<double> exponentials(sampled_stresses.size());
    double shifted_sum = 0.0;
    for (std::size_t i = 0; i < sampled_stresses.size(); ++i)
      {
        const double shifted_exponent =
          rho * (sampled_stresses[i] - maximum);
        exponentials[i] = std::exp(shifted_exponent);
        shifted_sum += exponentials[i];
      }
    if (!(std::isfinite(shifted_sum) && shifted_sum > 0.0))
      throw std::overflow_error("KS maximum stress normalization failed");

    KsMaximumStressEvaluation result;
    result.value = maximum + std::log(shifted_sum) / rho;
    if (!std::isfinite(result.value))
      throw std::overflow_error("KS maximum stress value is not finite");
    result.normalized_sample_weights.resize(sampled_stresses.size());
    result.sample_partials.resize(sampled_stresses.size());
    for (std::size_t i = 0; i < sampled_stresses.size(); ++i)
      {
        const double weight = exponentials[i] / shifted_sum;
        result.normalized_sample_weights[i] = weight;
        result.sample_partials[i] = weight;
      }
    return result;
  }
}
