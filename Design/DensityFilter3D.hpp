#pragma once

#include <Kokkos_Core.hpp>
#include "DensityFilterOnTheFly.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

namespace topd2
{
  template <typename ExecutionSpace>
  class DensityFilter3D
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

    DensityFilter3D(const unsigned int nx,
                    const unsigned int ny,
                    const unsigned int nz,
                    const double dx,
                    const double dy,
                    const double dz,
                    const double radius,
                    const bool on_the_fly = false)
      : nx_(nx)
      , ny_(ny)
      , nz_(nz)
      , cells_(checked_cell_count(nx, ny, nz))
      , on_the_fly_(on_the_fly)
    {
      if (nx == 0 || ny == 0 || nz == 0 ||
          !(std::isfinite(dx) && dx > 0.0 && std::isfinite(dy) && dy > 0.0 &&
            std::isfinite(dz) && dz > 0.0 && std::isfinite(radius) && radius >= 0.0))
        throw std::invalid_argument("invalid 3D density filter grid or radius");
      if (cells_ > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("3D density filter grid is too large");
      if (radius == 0.0)
        {
          identity_ = true;
          return;
        }
      if (on_the_fly_)
        {
          on_the_fly_filter_.emplace(nx, ny, nz, dx, dy, dz, radius);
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
      const int reach_z = bounded_offset(nz, dz);

      // Count the exact nonzero CSR entries before allocating. Both row
      // offsets and column indices are signed 32-bit integers.
      std::size_t predicted_entries = 0;
      for (int oz = -reach_z; oz <= reach_z; ++oz)
        for (int oy = -reach_y; oy <= reach_y; ++oy)
          for (int ox = -reach_x; ox <= reach_x; ++ox)
            if (std::sqrt((ox * dx) * (ox * dx) +
                          (oy * dy) * (oy * dy) +
                          (oz * dz) * (oz * dz)) < radius)
              predicted_entries +=
                static_cast<std::size_t>(nx - std::abs(ox)) *
                (ny - std::abs(oy)) * (nz - std::abs(oz));
      if (predicted_entries >
          static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("3D density filter neighborhood is too large");

      std::vector<int> row_offsets(cells_ + 1, 0);
      std::vector<int> columns;
      std::vector<double> weights;
      columns.reserve(predicted_entries);
      weights.reserve(predicted_entries);
      for (unsigned int z = 0; z < nz; ++z)
        for (unsigned int y = 0; y < ny; ++y)
          for (unsigned int x = 0; x < nx; ++x)
            {
              const std::size_t row = index(x, y, z);
              const int xi = static_cast<int>(x);
              const int yi = static_cast<int>(y);
              const int zi = static_cast<int>(z);
              const int x_min = xi > reach_x ? xi - reach_x : 0;
              const int x_max = reach_x > static_cast<int>(nx) - 1 - xi ?
                                  static_cast<int>(nx) - 1 : xi + reach_x;
              const int y_min = yi > reach_y ? yi - reach_y : 0;
              const int y_max = reach_y > static_cast<int>(ny) - 1 - yi ?
                                  static_cast<int>(ny) - 1 : yi + reach_y;
              const int z_min = zi > reach_z ? zi - reach_z : 0;
              const int z_max = reach_z > static_cast<int>(nz) - 1 - zi ?
                                  static_cast<int>(nz) - 1 : zi + reach_z;
              double weight_sum = 0.0;
              const std::size_t first = columns.size();
              for (int neighbor_z = z_min; neighbor_z <= z_max; ++neighbor_z)
                for (int neighbor_y = y_min; neighbor_y <= y_max; ++neighbor_y)
                  for (int neighbor_x = x_min; neighbor_x <= x_max; ++neighbor_x)
                    {
                      const double rx = (neighbor_x - static_cast<int>(x)) * dx;
                      const double ry = (neighbor_y - static_cast<int>(y)) * dy;
                      const double rz = (neighbor_z - static_cast<int>(z)) * dz;
                      const double weight = radius - std::sqrt(rx * rx + ry * ry + rz * rz);
                      if (weight > 0.0)
                        {
                          columns.push_back(static_cast<int>(index(neighbor_x,
                                                                   neighbor_y,
                                                                   neighbor_z)));
                          weights.push_back(weight);
                          weight_sum += weight;
                        }
                    }
              if (!(weight_sum > 0.0))
                throw std::invalid_argument("3D density filter has an empty neighborhood");
              for (std::size_t entry = first; entry < weights.size(); ++entry)
                weights[entry] /= weight_sum;
              row_offsets[row + 1] = static_cast<int>(columns.size());
            }

      row_offsets_ = Kokkos::View<int *, memory_space>("density_filter_3d_offsets",
                                                       row_offsets.size());
      columns_ = Kokkos::View<int *, memory_space>("density_filter_3d_columns",
                                                   columns.size());
      weights_ = Kokkos::View<double *, memory_space>("density_filter_3d_weights",
                                                       weights.size());
      auto offsets_host = Kokkos::create_mirror_view(row_offsets_);
      auto columns_host = Kokkos::create_mirror_view(columns_);
      auto weights_host = Kokkos::create_mirror_view(weights_);
      for (std::size_t i = 0; i < row_offsets.size(); ++i)
        offsets_host(i) = row_offsets[i];
      for (std::size_t i = 0; i < columns.size(); ++i)
        {
          columns_host(i) = columns[i];
          weights_host(i) = weights[i];
        }
      Kokkos::deep_copy(row_offsets_, offsets_host);
      Kokkos::deep_copy(columns_, columns_host);
      Kokkos::deep_copy(weights_, weights_host);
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
      check_sizes(design.extent(0), filtered.extent(0));
      if (identity_)
        {
          Kokkos::deep_copy(filtered, design);
          return;
        }
      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      Kokkos::parallel_for(
        "density_filter_3d_apply",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const std::size_t row) {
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
      check_sizes(design.extent(0), filtered.extent(0));
      if (!(std::isfinite(minimum_density) &&
            std::isfinite(maximum_density) && minimum_density >= 0.0 &&
            minimum_density <= maximum_density && maximum_density <= 1.0))
        throw std::invalid_argument("invalid physical density bounds");
      int invalid_entries = 0;
      Kokkos::parallel_reduce(
        "density_filter_3d_validate_density",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const std::size_t i, int &invalid) {
          const double value = design(i);
          if (!Kokkos::isfinite(value) || value < 0.0 || value > 1.0)
            ++invalid;
        },
        invalid_entries);
      if (invalid_entries != 0)
        throw std::invalid_argument(
          "3D density filter inputs must be finite and in [0, 1]");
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
        "density_filter_3d_apply_density",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const std::size_t row) {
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
      check_sizes(gradient.extent(0), filtered_gradient.extent(0));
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
        "density_filter_3d_transpose",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const std::size_t row) {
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
      check_sizes(design.extent(0), gradient.extent(0));
      check_sizes(design.extent(0), filtered_gradient.extent(0));
      if (!(std::isfinite(minimum_density) && minimum_density > 0.0))
        throw std::invalid_argument("invalid sensitivity filter minimum density");
      const auto x = design;
      const auto g = gradient;
      int invalid_entries = 0;
      Kokkos::parallel_reduce(
        "density_filter_3d_validate_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const std::size_t i, int &invalid) {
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
            "density_filter_3d_identity_sensitivity",
            Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
            KOKKOS_LAMBDA(const std::size_t i) {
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
        "density_filter_3d_apply_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const std::size_t row) {
          double value = 0.0;
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            value += weights(entry) * x(columns(entry)) * g(columns(entry));
          filtered_gradient(row) = value / fmax(x(row), minimum_density);
        });
      ExecutionSpace().fence();
    }

  private:
    static std::size_t checked_cell_count(const unsigned int nx,
                                          const unsigned int ny,
                                          const unsigned int nz)
    {
      if (nx == 0 || ny == 0 || nz == 0)
        throw std::invalid_argument("invalid 3D density filter grid");
      const auto limit = std::numeric_limits<std::size_t>::max();
      if (static_cast<std::size_t>(nx) > limit / ny ||
          static_cast<std::size_t>(nx) * ny > limit / nz)
        throw std::invalid_argument("3D density filter grid is too large");
      return static_cast<std::size_t>(nx) * ny * nz;
    }

    std::size_t index(const int x, const int y, const int z) const
    {
      return x + static_cast<std::size_t>(nx_) * (y + static_cast<std::size_t>(ny_) * z);
    }

    void check_sizes(const std::size_t input, const std::size_t output) const
    {
      if (input != cells_ || output != cells_)
        throw std::invalid_argument("3D density filter vector size mismatch");
    }

    unsigned int nx_;
    unsigned int ny_;
    unsigned int nz_;
    std::size_t cells_;
    Kokkos::View<int *, memory_space> row_offsets_;
    Kokkos::View<int *, memory_space> columns_;
    Kokkos::View<double *, memory_space> weights_;
    bool identity_ = false;
    bool on_the_fly_ = false;
    std::optional<DensityFilterOnTheFly<ExecutionSpace>> on_the_fly_filter_;
  };
}
