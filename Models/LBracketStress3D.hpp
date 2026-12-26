#pragma once

#include <array>
#include <memory>
#include <vector>

namespace topd2
{
  enum class LBracketStressMeasure { von_mises, maximum_principal, minimum_principal };

  struct LBracketDisplacement3D
  {
    std::array<double, 3> resultant{{1., 0., 0.}};
    std::array<double, 3> point{{.8, .2, .1}};
    double upper_bound = 0.;
    double scale = 1.;
  };

  struct LBracketStress3DResult
  {
    double compliance = 0;
    // Signed minimum and lower KS estimate for minimum_principal.
    double ks_stress = 0;
    double sampled_extreme_stress = 0;
    double relative_residual = 0;
    double volume_fraction = 0;
    double load_resultant = 0;
    double displacement = 0;
    unsigned int dofs = 0;
    unsigned int sample_count = 0;
    std::vector<std::array<double, 3>> centers;
    std::vector<double> stress_density_gradient;
    std::vector<double> compliance_density_gradient;
    std::vector<double> displacement_density_gradient;
  };

  // One fixed mesh per optimization. Mutable solver buffers belong to this
  // instance and are released before the caller finalizes Kokkos.
  class LBracketStress3DEvaluator
  {
  public:
    LBracketStress3DEvaluator(unsigned int n, unsigned int nz, bool portable,
                              double tolerance = 1e-10, unsigned int max_iterations = 10000);
    ~LBracketStress3DEvaluator();
    LBracketStress3DResult evaluate(const std::vector<double> &density,
                                    double ks_parameter, LBracketStressMeasure measure,
                                    const LBracketDisplacement3D *displacement = nullptr,
                                    const std::array<double, 3> &primary_resultant = {{0., -1., 0.}});
  private:
    struct Impl;
    std::unique_ptr<Impl> impl;
  };

  // Unit modulus and unit downward load on a true-notch 1×1×0.2 bracket.
  // Density is ordered x-fastest, then y, then z, over active cells only.
  LBracketStress3DResult evaluate_l_bracket_stress_3d(
    unsigned int n, unsigned int nz, const std::vector<double> &density,
    double ks_parameter = 2., bool portable_matrix_free = false,
    LBracketStressMeasure measure = LBracketStressMeasure::von_mises);
}
