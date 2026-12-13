#pragma once

#include "ElasticitySAND.hpp"
#include "../Optimizers/DenseEqualitySQP.hpp"

#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

namespace topd2::internal
{
  // Row-normalized, distance-weighted density map on a structured rectangle.
  // The radius and cell spacings use physical domain units.
  class ElasticitySANDDensityFilter2D
  {
  public:
    explicit ElasticitySANDDensityFilter2D(std::size_t identity_size);
    ElasticitySANDDensityFilter2D(unsigned int nx,
                                  unsigned int ny,
                                  double width,
                                  double height,
                                  double radius);

    std::vector<double> apply(const std::vector<double> &design) const;
    std::vector<double> apply_transpose(
      const std::vector<double> &physical_gradient) const;
    void for_each_in_row(
      std::size_t physical_cell,
      const std::function<void(std::size_t, double)> &visitor) const;
    std::size_t size() const { return nx_ * ny_; }
    bool is_identity() const { return identity_; }

  private:
    unsigned int nx_ = 0;
    unsigned int ny_ = 0;
    bool identity_ = true;
    std::vector<std::size_t> row_offsets_;
    std::vector<std::size_t> columns_;
    std::vector<double> weights_;
  };

  // Build the objective and stacked PDE callbacks used by the dense
  // elasticity SAND optimizer. The model must outlive the returned callbacks.
  optimizers::DenseEqualitySQPCallbacks
  make_elasticity_sand_core_callbacks(
    const ElasticitySANDOperator2D &model,
    const optimizers::DenseVector &state_scales,
    const optimizers::DenseVector &objective_weights,
    double maximum_volume_fraction,
    const ElasticitySANDDensityFilter2D &density_filter);

  // Identity-map compatibility entry point retained for callback diagnostics.
  optimizers::DenseEqualitySQPCallbacks
  make_elasticity_sand_core_callbacks(
    const ElasticitySANDOperator2D &model,
    const optimizers::DenseVector &state_scales,
    const optimizers::DenseVector &objective_weights,
    double maximum_volume_fraction);
}
