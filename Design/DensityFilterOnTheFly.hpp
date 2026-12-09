#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace topd2
{
  // Low-storage reference implementation of the same row-normalized radial
  // filter as DensityFilter and DensityFilter3D. It stores only one row sum
  // per cell and recomputes weights during each action.
  template <typename ExecutionSpace>
  class DensityFilterOnTheFly
  {
  public:
    using memory_space = typename ExecutionSpace::memory_space;

    DensityFilterOnTheFly(const unsigned int nx,
                          const unsigned int ny,
                          const double dx,
                          const double dy,
                          const double radius)
    {
      initialize(nx, ny, 1, dx, dy, 1.0, radius);
    }

    DensityFilterOnTheFly(const unsigned int nx,
                          const unsigned int ny,
                          const unsigned int nz,
                          const double dx,
                          const double dy,
                          const double dz,
                          const double radius)
    {
      initialize(nx, ny, nz, dx, dy, dz, radius);
    }

    template <typename MemorySpace>
    void apply(const Kokkos::View<double *, MemorySpace> &input,
               const Kokkos::View<double *, MemorySpace> &output) const
    {
      check_sizes(input.extent(0), output.extent(0));
      if (identity_)
        {
          Kokkos::deep_copy(output, input);
          return;
        }
      const auto sums = row_sums_;
      const int nx = static_cast<int>(nx_);
      const int ny = static_cast<int>(ny_);
      const int nz = static_cast<int>(nz_);
      const int rx = reach_x_;
      const int ry = reach_y_;
      const int rz = reach_z_;
      const double dx = dx_;
      const double dy = dy_;
      const double dz = dz_;
      const double radius = radius_;
      Kokkos::parallel_for(
        "density_filter_on_the_fly_apply",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const int row) {
          const int x = row % nx;
          const int y = (row / nx) % ny;
          const int z = row / (nx * ny);
          const int x0 = x > rx ? x - rx : 0;
          const int x1 = rx > nx - 1 - x ? nx - 1 : x + rx;
          const int y0 = y > ry ? y - ry : 0;
          const int y1 = ry > ny - 1 - y ? ny - 1 : y + ry;
          const int z0 = z > rz ? z - rz : 0;
          const int z1 = rz > nz - 1 - z ? nz - 1 : z + rz;
          double value = 0.0;
          for (int iz = z0; iz <= z1; ++iz)
            for (int iy = y0; iy <= y1; ++iy)
              for (int ix = x0; ix <= x1; ++ix)
                {
                  const double ax = (ix - x) * dx;
                  const double ay = (iy - y) * dy;
                  const double az = (iz - z) * dz;
                  const double weight = radius - sqrt(ax * ax + ay * ay + az * az);
                  if (weight > 0.0)
                    value += (weight / sums(row)) *
                             input(ix + nx * (iy + ny * iz));
                }
          output(row) = value;
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_density(const Kokkos::View<double *, MemorySpace> &input,
                       const Kokkos::View<double *, MemorySpace> &output,
                       const double minimum_density = 0.0,
                       const double maximum_density = 1.0) const
    {
      check_sizes(input.extent(0), output.extent(0));
      if (!(std::isfinite(minimum_density) && std::isfinite(maximum_density) &&
            minimum_density >= 0.0 && minimum_density <= maximum_density &&
            maximum_density <= 1.0))
        throw std::invalid_argument("invalid physical density bounds");
      int invalid = 0;
      Kokkos::parallel_reduce(
        "density_filter_on_the_fly_validate_density",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const int i, int &count) {
          if (!Kokkos::isfinite(input(i)) || input(i) < 0.0 || input(i) > 1.0)
            ++count;
        }, invalid);
      if (invalid != 0)
        throw std::invalid_argument("density filter inputs must be finite and in [0, 1]");
      apply(input, output);
      const double lower = minimum_density;
      const double upper = maximum_density;
      Kokkos::parallel_for(
        "density_filter_on_the_fly_bound_density",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const int i) {
          output(i) = fmin(upper, fmax(lower, output(i)));
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_transpose(const Kokkos::View<double *, MemorySpace> &gradient,
                         const Kokkos::View<double *, MemorySpace> &output) const
    {
      check_sizes(gradient.extent(0), output.extent(0));
      if (identity_)
        {
          Kokkos::deep_copy(output, gradient);
          return;
        }
      const auto sums = row_sums_;
      const int nx = static_cast<int>(nx_);
      const int ny = static_cast<int>(ny_);
      const int nz = static_cast<int>(nz_);
      const int rx = reach_x_;
      const int ry = reach_y_;
      const int rz = reach_z_;
      const double dx = dx_;
      const double dy = dy_;
      const double dz = dz_;
      const double radius = radius_;
      Kokkos::parallel_for(
        "density_filter_on_the_fly_transpose",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const int column) {
          const int x = column % nx;
          const int y = (column / nx) % ny;
          const int z = column / (nx * ny);
          const int x0 = x > rx ? x - rx : 0;
          const int x1 = rx > nx - 1 - x ? nx - 1 : x + rx;
          const int y0 = y > ry ? y - ry : 0;
          const int y1 = ry > ny - 1 - y ? ny - 1 : y + ry;
          const int z0 = z > rz ? z - rz : 0;
          const int z1 = rz > nz - 1 - z ? nz - 1 : z + rz;
          double value = 0.0;
          for (int iz = z0; iz <= z1; ++iz)
            for (int iy = y0; iy <= y1; ++iy)
              for (int ix = x0; ix <= x1; ++ix)
                {
                  const double ax = (ix - x) * dx;
                  const double ay = (iy - y) * dy;
                  const double az = (iz - z) * dz;
                  const double weight = radius - sqrt(ax * ax + ay * ay + az * az);
                  if (weight > 0.0)
                    {
                      const int source = ix + nx * (iy + ny * iz);
                      value += (weight / sums(source)) * gradient(source);
                    }
                }
          output(column) = value;
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_sensitivity(
      const Kokkos::View<double *, MemorySpace> &design,
      const Kokkos::View<double *, MemorySpace> &gradient,
      const Kokkos::View<double *, MemorySpace> &output,
      const double minimum_density) const
    {
      check_sizes(design.extent(0), gradient.extent(0));
      check_sizes(design.extent(0), output.extent(0));
      if (!(std::isfinite(minimum_density) && minimum_density > 0.0))
        throw std::invalid_argument("invalid sensitivity filter minimum density");
      int invalid = 0;
      Kokkos::parallel_reduce(
        "density_filter_on_the_fly_validate_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const int i, int &count) {
          if (!Kokkos::isfinite(design(i)) || design(i) < 0.0 ||
              !Kokkos::isfinite(gradient(i)))
            ++count;
        }, invalid);
      if (invalid != 0)
        throw std::invalid_argument(
          "sensitivity filtering requires finite gradients and nonnegative densities");
      if (identity_)
        {
          const double minimum = minimum_density;
          Kokkos::parallel_for(
            "density_filter_on_the_fly_identity_sensitivity",
            Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
            KOKKOS_LAMBDA(const int i) {
              output(i) = gradient(i) * design(i) /
                         fmax(design(i), minimum);
            });
          ExecutionSpace().fence();
          return;
        }
      const auto sums = row_sums_;
      const int nx = static_cast<int>(nx_);
      const int ny = static_cast<int>(ny_);
      const int nz = static_cast<int>(nz_);
      const int rx = reach_x_;
      const int ry = reach_y_;
      const int rz = reach_z_;
      const double dx = dx_;
      const double dy = dy_;
      const double dz = dz_;
      const double radius = radius_;
      const double minimum = minimum_density;
      Kokkos::parallel_for(
        "density_filter_on_the_fly_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, cells_),
        KOKKOS_LAMBDA(const int row) {
          const int x = row % nx;
          const int y = (row / nx) % ny;
          const int z = row / (nx * ny);
          const int x0 = x > rx ? x - rx : 0;
          const int x1 = rx > nx - 1 - x ? nx - 1 : x + rx;
          const int y0 = y > ry ? y - ry : 0;
          const int y1 = ry > ny - 1 - y ? ny - 1 : y + ry;
          const int z0 = z > rz ? z - rz : 0;
          const int z1 = rz > nz - 1 - z ? nz - 1 : z + rz;
          double value = 0.0;
          for (int iz = z0; iz <= z1; ++iz)
            for (int iy = y0; iy <= y1; ++iy)
              for (int ix = x0; ix <= x1; ++ix)
                {
                  const double ax = (ix - x) * dx;
                  const double ay = (iy - y) * dy;
                  const double az = (iz - z) * dz;
                  const double weight = radius - sqrt(ax * ax + ay * ay + az * az);
                  if (weight > 0.0)
                    {
                      const int cell = ix + nx * (iy + ny * iz);
                      value += (weight / sums(row)) * design(cell) * gradient(cell);
                    }
                }
          output(row) = value / fmax(design(row), minimum);
        });
      ExecutionSpace().fence();
    }

    std::size_t neighbor_count() const { return 0; }
    bool uses_on_the_fly_traversal() const { return true; }

  private:
    void initialize(const unsigned int nx,
                    const unsigned int ny,
                    const unsigned int nz,
                    const double dx,
                    const double dy,
                    const double dz,
                    const double radius)
    {
      if (nx == 0 || ny == 0 || nz == 0 ||
          !(std::isfinite(dx) && dx > 0.0 && std::isfinite(dy) && dy > 0.0 &&
            std::isfinite(dz) && dz > 0.0 && std::isfinite(radius) && radius >= 0.0))
        throw std::invalid_argument("invalid on-the-fly density filter grid or radius");
      const auto int_max = static_cast<std::size_t>(std::numeric_limits<int>::max());
      const auto size_max = std::numeric_limits<std::size_t>::max();
      if (nx > int_max || ny > int_max || nz > int_max ||
          static_cast<std::size_t>(nx) > size_max / ny ||
          static_cast<std::size_t>(nx) * ny > size_max / nz)
        throw std::invalid_argument("on-the-fly density filter grid is too large");
      nx_ = nx;
      ny_ = ny;
      nz_ = nz;
      cells_ = static_cast<std::size_t>(nx) * ny * nz;
      if (cells_ > int_max)
        throw std::invalid_argument("on-the-fly density filter grid is too large");
      dx_ = dx;
      dy_ = dy;
      dz_ = dz;
      radius_ = radius;
      if (radius == 0.0)
        {
          identity_ = true;
          return;
        }
      const auto reach = [radius](const unsigned int n, const double h) {
        const double ratio = radius / h;
        return ratio >= static_cast<double>(n - 1) ?
                 static_cast<int>(n - 1) : static_cast<int>(std::ceil(ratio));
      };
      reach_x_ = reach(nx, dx);
      reach_y_ = reach(ny, dy);
      reach_z_ = reach(nz, dz);
      std::vector<double> sums(cells_, 0.0);
      for (unsigned int z = 0; z < nz_; ++z)
        for (unsigned int y = 0; y < ny_; ++y)
          for (unsigned int x = 0; x < nx_; ++x)
            {
              const int xi = static_cast<int>(x);
              const int yi = static_cast<int>(y);
              const int zi = static_cast<int>(z);
              const int x0 = xi > reach_x_ ? xi - reach_x_ : 0;
              const int x1 = reach_x_ > static_cast<int>(nx_) - 1 - xi ?
                               static_cast<int>(nx_) - 1 : xi + reach_x_;
              const int y0 = yi > reach_y_ ? yi - reach_y_ : 0;
              const int y1 = reach_y_ > static_cast<int>(ny_) - 1 - yi ?
                               static_cast<int>(ny_) - 1 : yi + reach_y_;
              const int z0 = zi > reach_z_ ? zi - reach_z_ : 0;
              const int z1 = reach_z_ > static_cast<int>(nz_) - 1 - zi ?
                               static_cast<int>(nz_) - 1 : zi + reach_z_;
              double sum = 0.0;
              for (int iz = z0; iz <= z1; ++iz)
                for (int iy = y0; iy <= y1; ++iy)
                  for (int ix = x0; ix <= x1; ++ix)
                    {
                      const double ax = (ix - xi) * dx_;
                      const double ay = (iy - yi) * dy_;
                      const double az = (iz - zi) * dz_;
                      sum += std::max(0.0, radius_ -
                        std::sqrt(ax * ax + ay * ay + az * az));
                    }
              sums[x + nx_ * (y + ny_ * z)] = sum;
            }
      row_sums_ = Kokkos::View<double *, memory_space>(
        "density_filter_on_the_fly_row_sums", cells_);
      auto mirror = Kokkos::create_mirror_view(row_sums_);
      for (std::size_t i = 0; i < cells_; ++i)
        mirror(i) = sums[i];
      Kokkos::deep_copy(row_sums_, mirror);
    }

    void check_sizes(const std::size_t input, const std::size_t output) const
    {
      if (input != cells_ || output != cells_)
        throw std::invalid_argument("on-the-fly density filter vector size mismatch");
    }

    unsigned int nx_ = 0;
    unsigned int ny_ = 0;
    unsigned int nz_ = 0;
    std::size_t cells_ = 0;
    double dx_ = 0.0;
    double dy_ = 0.0;
    double dz_ = 0.0;
    double radius_ = 0.0;
    int reach_x_ = 0;
    int reach_y_ = 0;
    int reach_z_ = 0;
    bool identity_ = false;
    Kokkos::View<double *, memory_space> row_sums_;
  };
}
