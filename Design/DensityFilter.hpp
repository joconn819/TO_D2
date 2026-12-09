#pragma once

#include <Kokkos_Core.hpp>
#include "DensityFilterOnTheFly.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

namespace topd2
{
  template <typename ExecutionSpace>
  class DensityFilter
  {
  public:
    using memory_space = typename ExecutionSpace::memory_space;

    // Number of stored nonzero column entries. A radius-zero identity mapping
    // has no column entries and reports zero.
    std::size_t neighbor_count() const
    {
      if (on_the_fly_filter_)
        return on_the_fly_filter_->neighbor_count();
      return columns_.extent(0);
    }

    bool uses_on_the_fly_traversal() const
    {
      return on_the_fly_;
    }

    DensityFilter(const unsigned int nx,
                  const unsigned int ny,
                  const double dx,
                  const double dy,
                  const double radius,
                  const bool on_the_fly = false)
      : nx_(nx)
      , ny_(ny)
      , on_the_fly_(on_the_fly)
    {
      if (nx == 0 || ny == 0 || dx <= 0.0 || dy <= 0.0 ||
          !std::isfinite(radius) || radius < 0.0)
        throw std::invalid_argument("invalid density filter grid or radius");
      if (nx > static_cast<unsigned int>(std::numeric_limits<int>::max()) ||
          ny > static_cast<unsigned int>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("density filter grid is too large");
      if (static_cast<std::size_t>(nx) >
          std::numeric_limits<std::size_t>::max() / ny)
        throw std::invalid_argument("density filter grid is too large");
      const std::size_t cells = static_cast<std::size_t>(nx) * ny;
      if (cells > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("density filter grid is too large");
      if (radius == 0.0)
        {
          identity_ = true;
          return;
        }
      if (on_the_fly_)
        {
          on_the_fly_filter_.emplace(nx, ny, dx, dy, radius);
          return;
        }

      const auto bounded_offset = [radius](const unsigned int extent,
                                           const double spacing) {
        const double reach = radius / spacing;
        if (reach >= static_cast<double>(extent - 1))
          return static_cast<int>(extent - 1);
        return static_cast<int>(std::ceil(reach));
      };
      const int reach_x = bounded_offset(nx, dx);
      const int reach_y = bounded_offset(ny, dy);

      // Predict the exact number of nonzero entries before allocating host or
      // device storage. Row offsets and column indices use signed 32-bit ints.
      std::size_t predicted_entries = 0;
      for (int oy = -reach_y; oy <= reach_y; ++oy)
        for (int ox = -reach_x; ox <= reach_x; ++ox)
          if (std::hypot(ox * dx, oy * dy) < radius)
            predicted_entries += static_cast<std::size_t>(nx - std::abs(ox)) *
                                 (ny - std::abs(oy));
      if (predicted_entries >
          static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("density filter neighborhood is too large");

      row_offsets_ = Kokkos::View<int *, memory_space>("density_filter_offsets",
                                                       cells + 1);
      std::vector<int> row_offsets(cells + 1, 0);
      std::vector<int> columns;
      std::vector<double> weights;
      columns.reserve(predicted_entries);
      weights.reserve(predicted_entries);
      for (unsigned int row = 0; row < cells; ++row)
        {
          const int x = row % nx;
          const int y = row / nx;
          double weight_sum = 0.0;
          const unsigned int first = columns.size();
          const int first_y = y > reach_y ? y - reach_y : 0;
          const int last_y = reach_y > static_cast<int>(ny) - 1 - y ?
                               static_cast<int>(ny) - 1 : y + reach_y;
          const int first_x = x > reach_x ? x - reach_x : 0;
          const int last_x = reach_x > static_cast<int>(nx) - 1 - x ?
                               static_cast<int>(nx) - 1 : x + reach_x;
          for (int neighbor_y = first_y;
               neighbor_y <= last_y;
               ++neighbor_y)
            for (int neighbor_x = first_x;
                 neighbor_x <= last_x;
                 ++neighbor_x)
              {
                const double x_distance = (neighbor_x - x) * dx;
                const double y_distance = (neighbor_y - y) * dy;
                const double weight = radius -
                                      std::sqrt(x_distance * x_distance +
                                                y_distance * y_distance);
                if (weight > 0.0)
                  {
                    columns.push_back(neighbor_y * static_cast<int>(nx) + neighbor_x);
                    weights.push_back(weight);
                    weight_sum += weight;
                  }
              }
          if (weight_sum <= 0.0)
            throw std::invalid_argument("density filter has an empty neighborhood");
          for (unsigned int entry = first; entry < weights.size(); ++entry)
            weights[entry] /= weight_sum;
          row_offsets[row + 1] = static_cast<int>(columns.size());
        }

      Kokkos::View<int *, memory_space> host_offsets("density_filter_offsets",
                                                      row_offsets.size());
      Kokkos::View<int *, memory_space> host_columns("density_filter_columns",
                                                      columns.size());
      Kokkos::View<double *, memory_space> host_weights("density_filter_weights",
                                                         weights.size());
      auto offsets_mirror = Kokkos::create_mirror_view(host_offsets);
      auto columns_mirror = Kokkos::create_mirror_view(host_columns);
      auto weights_mirror = Kokkos::create_mirror_view(host_weights);
      for (std::size_t i = 0; i < row_offsets.size(); ++i)
        offsets_mirror(i) = row_offsets[i];
      for (std::size_t i = 0; i < columns.size(); ++i)
        {
          columns_mirror(i) = columns[i];
          weights_mirror(i) = weights[i];
        }
      Kokkos::deep_copy(row_offsets_, offsets_mirror);
      columns_ = Kokkos::View<int *, memory_space>("density_filter_columns",
                                                   columns.size());
      weights_ = Kokkos::View<double *, memory_space>("density_filter_weights",
                                                       weights.size());
      Kokkos::deep_copy(columns_, columns_mirror);
      Kokkos::deep_copy(weights_, weights_mirror);
    }

    template <typename MemorySpace>
    void apply(const Kokkos::View<double *, MemorySpace> &design,
               const Kokkos::View<double *, MemorySpace> &filtered) const
    {
      if (on_the_fly_filter_)
        {
          on_the_fly_filter_->apply(design, filtered);
          return;
        }
      if (design.extent(0) != nx_ * ny_ || filtered.extent(0) != nx_ * ny_)
        throw std::invalid_argument("density filter vector size mismatch");
      if (identity_)
        {
          Kokkos::deep_copy(filtered, design);
          return;
        }
      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      Kokkos::parallel_for(
        "density_filter_apply",
        Kokkos::RangePolicy<ExecutionSpace>(0, nx_ * ny_),
        KOKKOS_LAMBDA(const int row) {
          double value = 0.0;
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            value += weights(entry) * design(columns(entry));
          filtered(row) = value;
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_density(const Kokkos::View<double *, MemorySpace> &design,
                       const Kokkos::View<double *, MemorySpace> &filtered,
                       const double minimum_density = 0.0,
                       const double maximum_density = 1.0) const
    {
      if (on_the_fly_filter_)
        {
          on_the_fly_filter_->apply_density(design, filtered, minimum_density,
                                             maximum_density);
          return;
        }
      if (design.extent(0) != nx_ * ny_ || filtered.extent(0) != nx_ * ny_)
        throw std::invalid_argument("density filter vector size mismatch");
      if (!(std::isfinite(minimum_density) &&
            std::isfinite(maximum_density) && minimum_density >= 0.0 &&
            minimum_density <= maximum_density && maximum_density <= 1.0))
        throw std::invalid_argument("invalid physical density bounds");
      int invalid_entries = 0;
      Kokkos::parallel_reduce(
        "density_filter_validate_density",
        Kokkos::RangePolicy<ExecutionSpace>(0, nx_ * ny_),
        KOKKOS_LAMBDA(const int i, int &invalid) {
          const double value = design(i);
          if (!Kokkos::isfinite(value) || value < 0.0 || value > 1.0)
            ++invalid;
        },
        invalid_entries);
      if (invalid_entries != 0)
        throw std::invalid_argument(
          "density filter inputs must be finite and in [0, 1]");
      if (identity_)
        {
          Kokkos::deep_copy(filtered, design);
          return;
        }
      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      const double lower_bound = minimum_density;
      const double upper_bound = maximum_density;
      Kokkos::parallel_for(
        "density_filter_apply_density",
        Kokkos::RangePolicy<ExecutionSpace>(0, nx_ * ny_),
        KOKKOS_LAMBDA(const int row) {
          double value = 0.0;
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            value += weights(entry) * design(columns(entry));
          // The normalized positive weights make this a convex average. Keep
          // roundoff at the physical density bounds from escaping [0, 1].
          filtered(row) = fmin(upper_bound, fmax(lower_bound, value));
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_transpose(const Kokkos::View<double *, MemorySpace> &gradient,
                         const Kokkos::View<double *, MemorySpace> &filtered_gradient) const
    {
      if (on_the_fly_filter_)
        {
          on_the_fly_filter_->apply_transpose(gradient, filtered_gradient);
          return;
        }
      if (gradient.extent(0) != nx_ * ny_ ||
          filtered_gradient.extent(0) != nx_ * ny_)
        throw std::invalid_argument("density filter vector size mismatch");
      if (identity_)
        {
          Kokkos::deep_copy(filtered_gradient, gradient);
          return;
        }
      Kokkos::deep_copy(filtered_gradient, 0.0);
      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      Kokkos::parallel_for(
        "density_filter_transpose",
        Kokkos::RangePolicy<ExecutionSpace>(0, nx_ * ny_),
        KOKKOS_LAMBDA(const int row) {
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            Kokkos::atomic_add(&filtered_gradient(columns(entry)),
                               weights(entry) * gradient(row));
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_sensitivity(
      const Kokkos::View<double *, MemorySpace> &design,
      const Kokkos::View<double *, MemorySpace> &gradient,
      const Kokkos::View<double *, MemorySpace> &filtered_gradient,
      const double minimum_density) const
    {
      if (on_the_fly_filter_)
        {
          on_the_fly_filter_->apply_sensitivity(
            design, gradient, filtered_gradient, minimum_density);
          return;
        }
      // One-field sensitivity filter: (H (x * g))_i / max(x_i, x_min).
      if (design.extent(0) != nx_ * ny_ || gradient.extent(0) != nx_ * ny_ ||
          filtered_gradient.extent(0) != nx_ * ny_ ||
          !(std::isfinite(minimum_density) && minimum_density > 0.0))
        throw std::invalid_argument("invalid sensitivity filter inputs");
      const auto x = design;
      const auto g = gradient;
      int invalid_entries = 0;
      Kokkos::parallel_reduce(
        "density_filter_validate_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, nx_ * ny_),
        KOKKOS_LAMBDA(const int i, int &invalid) {
          if (!Kokkos::isfinite(x(i)) || x(i) < 0.0 ||
              !Kokkos::isfinite(g(i)))
            ++invalid;
        },
        invalid_entries);
      if (invalid_entries != 0)
        throw std::invalid_argument(
          "sensitivity filtering requires finite gradients and nonnegative densities");
      if (identity_)
        {
          const double minimum = minimum_density;
          Kokkos::parallel_for(
            "identity_filter_sensitivity",
            Kokkos::RangePolicy<ExecutionSpace>(0, nx_ * ny_),
            KOKKOS_LAMBDA(const int i) {
              filtered_gradient(i) = gradient(i) * design(i) /
                fmax(design(i), minimum);
            });
          ExecutionSpace().fence();
          return;
        }

      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      Kokkos::parallel_for(
        "density_filter_apply_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, nx_ * ny_),
        KOKKOS_LAMBDA(const int row) {
          double value = 0.0;
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            value += weights(entry) * x(columns(entry)) * g(columns(entry));
          filtered_gradient(row) = value / fmax(x(row), minimum_density);
        });
      ExecutionSpace().fence();
    }

  private:
    unsigned int nx_;
    unsigned int ny_;
    Kokkos::View<int *, memory_space> row_offsets_;
    Kokkos::View<int *, memory_space> columns_;
    Kokkos::View<double *, memory_space> weights_;
    bool identity_ = false;
    bool on_the_fly_ = false;
    std::optional<DensityFilterOnTheFly<ExecutionSpace>> on_the_fly_filter_;
  };
}
