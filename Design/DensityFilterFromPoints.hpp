#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace topd2
{
  // Row-normalized radial density filter for active cells on irregular domains.
  // Coordinates are physical cell centers; cell measures supply quadrature
  // weights so nonuniform meshes retain a volume-weighted local average.
  // Source and destination views must use disjoint storage.
  template <typename ExecutionSpace, std::size_t Dimension>
  class DensityFilterFromPoints
  {
    static_assert(Dimension >= 1 && Dimension <= 3,
                  "point density filters support one, two, or three dimensions");
  public:
    using memory_space = typename ExecutionSpace::memory_space;
    using Point = std::array<double, Dimension>;

    DensityFilterFromPoints(const std::vector<Point> &centers,
                            const std::vector<double> &cell_measures,
                            const double radius,
                            const std::size_t maximum_neighbor_count = 10000000)
      : cell_count_(centers.size())
    {
      if (centers.empty() || centers.size() != cell_measures.size() ||
          centers.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
          !std::isfinite(radius) || radius < 0.0 || maximum_neighbor_count == 0)
        throw std::invalid_argument("invalid point-filter geometry, radius, or capacity");
      for (std::size_t i = 0; i < centers.size(); ++i)
        {
          for (double coordinate : centers[i])
            if (!std::isfinite(coordinate))
              throw std::invalid_argument("point-filter coordinates must be finite");
          if (!std::isfinite(cell_measures[i]) || cell_measures[i] <= 0.0)
            throw std::invalid_argument("point-filter cell measures must be positive and finite");
        }

      std::vector<int> row_offsets(cell_count_ + 1, 0);
      std::vector<int> columns;
      std::vector<double> weights;
      if (radius == 0.0)
        {
          identity_ = true;
          return;
        }

      using Bin = std::array<std::int64_t, Dimension>;
      struct BinHash
      {
        std::size_t operator()(const Bin &bin) const noexcept
        {
          std::size_t value = 0xcbf29ce484222325ULL;
          for (const auto index : bin)
            {
              const auto item = std::hash<std::int64_t>{}(index);
              value ^= item + 0x9e3779b97f4a7c15ULL + (value << 6) + (value >> 2);
            }
          return value;
        }
      };
      const auto bin_for = [radius](const Point &point) {
        Bin bin{};
        for (std::size_t axis = 0; axis < Dimension; ++axis)
          {
            const double position = std::floor(point[axis] / radius);
            // Powers of two are exactly representable as double. Reserving
            // these strict limits leaves room for the +/-1 neighbor-bin keys
            // and avoids rounding INT64_MAX to 2^63 during the guard.
            const double two_to_63 = std::ldexp(1.0, 63);
            if (!std::isfinite(position) || position <= -two_to_63 ||
                position >= two_to_63)
              throw std::invalid_argument("point-filter coordinate/radius ratio is too large");
            bin[axis] = static_cast<std::int64_t>(position);
          }
        return bin;
      };
      std::unordered_map<Bin, std::vector<int>, BinHash> bins;
      bins.reserve(centers.size());
      std::vector<Bin> cell_bins;
      cell_bins.reserve(centers.size());
      for (std::size_t i = 0; i < centers.size(); ++i)
        {
          const Bin bin = bin_for(centers[i]);
          cell_bins.push_back(bin);
          bins[bin].push_back(static_cast<int>(i));
        }

      std::size_t entry_count = 0;
      Bin offset{};
      for (std::size_t row = 0; row < cell_count_; ++row)
        {
          std::vector<int> candidates;
          collect_candidates(0, cell_bins[row], offset, bins, candidates);
          std::sort(candidates.begin(), candidates.end());
          const std::size_t first = columns.size();
          double row_sum = 0.0;
          for (const int column : candidates)
            {
              double distance = 0.0;
              for (std::size_t axis = 0; axis < Dimension; ++axis)
                distance = std::hypot(distance,
                  centers[row][axis] - centers[static_cast<std::size_t>(column)][axis]);
              const double radial_weight = radius - distance;
              if (radial_weight <= 0.0)
                continue;
              if (entry_count == maximum_neighbor_count ||
                  entry_count >= static_cast<std::size_t>(std::numeric_limits<int>::max()))
                throw std::invalid_argument(
                  "point-filter neighbor count exceeds the configured capacity");
              const double weight = radial_weight *
                cell_measures[static_cast<std::size_t>(column)];
              if (!std::isfinite(weight) || weight <= 0.0)
                throw std::invalid_argument("point-filter weight is invalid");
              columns.push_back(column);
              weights.push_back(weight);
              row_sum += weight;
              ++entry_count;
            }
          if (!(std::isfinite(row_sum) && row_sum > 0.0))
            throw std::invalid_argument("point-filter row has an empty neighborhood");
          for (std::size_t entry = first; entry < weights.size(); ++entry)
            weights[entry] /= row_sum;
          row_offsets[row + 1] = static_cast<int>(columns.size());
        }

      row_offsets_ = Kokkos::View<int *, memory_space>("point_filter_offsets",
                                                       row_offsets.size());
      columns_ = Kokkos::View<int *, memory_space>("point_filter_columns",
                                                   columns.size());
      weights_ = Kokkos::View<double *, memory_space>("point_filter_weights",
                                                       weights.size());
      // Radial support is symmetric, even for unequal cell measures.
      // Incoming edges arrive in ascending source order, exactly matching
      // each sorted row. Preserve the original normalized weight by index.
      reverse_ = Kokkos::View<int *, memory_space>("point_filter_reverse", columns.size());
      auto reverse_host = Kokkos::create_mirror_view(reverse_);
      auto next = row_offsets;
      for (std::size_t row = 0; row < cell_count_; ++row)
        for (int entry = row_offsets[row]; entry < row_offsets[row+1]; ++entry)
          {
            const int column = columns[entry];
            const int slot = next[column]++;
            if (slot >= row_offsets[column+1] || columns[slot] != static_cast<int>(row))
              throw std::logic_error("asymmetric point-filter graph");
            reverse_host(slot) = entry;
          }
      Kokkos::deep_copy(reverse_, reverse_host);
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

    std::size_t neighbor_count() const { return columns_.extent(0); }

    template <typename MemorySpace>
    void apply(const Kokkos::View<double *, MemorySpace> &input,
               const Kokkos::View<double *, MemorySpace> &output) const
    {
      check_sizes(input.extent(0), output.extent(0));
      check_no_overlap(input, output);
      if (identity_)
        {
          Kokkos::deep_copy(output, input);
          return;
        }
      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      Kokkos::parallel_for("point_density_filter_apply",
        Kokkos::RangePolicy<ExecutionSpace>(0, cell_count_),
        KOKKOS_LAMBDA(const int row) {
          double value = 0.0;
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            value += weights(entry) * input(columns(entry));
          output(row) = value;
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_density(const Kokkos::View<double *, MemorySpace> &input,
                       const Kokkos::View<double *, MemorySpace> &output,
                       const double minimum = 0.0,
                       const double maximum = 1.0) const
    {
      if (!(std::isfinite(minimum) && std::isfinite(maximum) &&
            minimum >= 0.0 && minimum <= maximum && maximum <= 1.0))
        throw std::invalid_argument("invalid point-filter density bounds");
      int invalid = 0;
      check_sizes(input.extent(0), output.extent(0));
      check_no_overlap(input, output);
      Kokkos::parallel_reduce("point_density_filter_validate",
        Kokkos::RangePolicy<ExecutionSpace>(0, cell_count_),
        KOKKOS_LAMBDA(const int i, int &count) {
          if (!Kokkos::isfinite(input(i)) || input(i) < 0.0 || input(i) > 1.0)
            ++count;
        }, invalid);
      if (invalid)
        throw std::invalid_argument("point-filter density values must lie in [0, 1]");
      apply(input, output);
      const double lower = minimum, upper = maximum;
      Kokkos::parallel_for("point_density_filter_bound",
        Kokkos::RangePolicy<ExecutionSpace>(0, cell_count_),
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
      check_no_overlap(gradient, output);
      if (identity_)
        {
          Kokkos::deep_copy(output, gradient);
          return;
        }
      const auto reverse = reverse_;
      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      Kokkos::parallel_for("point_density_filter_transpose",
        Kokkos::RangePolicy<ExecutionSpace>(0, cell_count_),
        KOKKOS_LAMBDA(const int row) {
          double value = 0.;
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            value += weights(reverse(entry)) * gradient(columns(entry));
          output(row) = value;
        });
      ExecutionSpace().fence();
    }

    template <typename MemorySpace>
    void apply_sensitivity(const Kokkos::View<double *, MemorySpace> &design,
                           const Kokkos::View<double *, MemorySpace> &gradient,
                           const Kokkos::View<double *, MemorySpace> &output,
                           const double minimum_density) const
    {
      check_sizes(design.extent(0), gradient.extent(0));
      check_sizes(design.extent(0), output.extent(0));
      check_no_overlap(design, output);
      check_no_overlap(gradient, output);
      if (!std::isfinite(minimum_density) || minimum_density <= 0.0)
        throw std::invalid_argument("point-filter sensitivity minimum must be positive");
      int invalid = 0;
      Kokkos::parallel_reduce("point_density_filter_validate_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, cell_count_),
        KOKKOS_LAMBDA(const int i, int &count) {
          if (!Kokkos::isfinite(design(i)) || design(i) < 0.0 ||
              !Kokkos::isfinite(gradient(i)))
            ++count;
        }, invalid);
      if (invalid)
        throw std::invalid_argument("point-filter sensitivity inputs are invalid");
      if (identity_)
        {
          const double minimum = minimum_density;
          Kokkos::parallel_for("point_density_filter_identity_sensitivity",
            Kokkos::RangePolicy<ExecutionSpace>(0, cell_count_),
            KOKKOS_LAMBDA(const int i) {
              output(i) = gradient(i) * design(i) / fmax(design(i), minimum);
            });
          ExecutionSpace().fence();
          return;
        }
      const auto offsets = row_offsets_;
      const auto columns = columns_;
      const auto weights = weights_;
      const double minimum = minimum_density;
      Kokkos::parallel_for("point_density_filter_sensitivity",
        Kokkos::RangePolicy<ExecutionSpace>(0, cell_count_),
        KOKKOS_LAMBDA(const int row) {
          double value = 0.0;
          for (int entry = offsets(row); entry < offsets(row + 1); ++entry)
            {
              const int column = columns(entry);
              value += weights(entry) * design(column) * gradient(column);
            }
          output(row) = value / fmax(design(row), minimum);
        });
      ExecutionSpace().fence();
    }

  private:
    using Bin = std::array<std::int64_t, Dimension>;
    struct BinHash
    {
      std::size_t operator()(const Bin &bin) const noexcept
      {
        std::size_t value = 0xcbf29ce484222325ULL;
        for (const auto index : bin)
          value ^= std::hash<std::int64_t>{}(index) + 0x9e3779b97f4a7c15ULL +
                   (value << 6) + (value >> 2);
        return value;
      }
    };
    using BinMap = std::unordered_map<Bin, std::vector<int>, BinHash>;

    template <typename BinMapType>
    static void collect_candidates(const std::size_t axis,
                                   const Bin &base,
                                   Bin &offset,
                                   const BinMapType &bins,
                                   std::vector<int> &candidates)
    {
      if (axis == Dimension)
        {
          Bin key{};
          for (std::size_t i = 0; i < Dimension; ++i)
            key[i] = base[i] + offset[i];
          const auto found = bins.find(key);
          if (found != bins.end())
            candidates.insert(candidates.end(), found->second.begin(), found->second.end());
          return;
        }
      for (std::int64_t delta = -1; delta <= 1; ++delta)
        {
          offset[axis] = delta;
          collect_candidates(axis + 1, base, offset, bins, candidates);
        }
    }

    void check_sizes(const std::size_t input, const std::size_t output) const
    {
      if (input != cell_count_ || output != cell_count_)
        throw std::invalid_argument("point-filter vector size mismatch");
    }

    template <typename FirstMemorySpace, typename SecondMemorySpace>
    static void check_no_overlap(
      const Kokkos::View<double *, FirstMemorySpace> &input,
      const Kokkos::View<double *, SecondMemorySpace> &output)
    {
      const auto input_begin = reinterpret_cast<std::uintptr_t>(input.data());
      const auto output_begin = reinterpret_cast<std::uintptr_t>(output.data());
      const std::size_t input_bytes = input.extent(0) * sizeof(double);
      const std::size_t output_bytes = output.extent(0) * sizeof(double);
      const auto address_max = std::numeric_limits<std::uintptr_t>::max();
      if (input_begin > address_max - input_bytes ||
          output_begin > address_max - output_bytes)
        throw std::invalid_argument("point-filter view address range overflows");
      const auto input_end = input_begin + input_bytes;
      const auto output_end = output_begin + output_bytes;
      if (input_begin < output_end && output_begin < input_end)
        throw std::invalid_argument("point-filter input and output views overlap");
    }

    std::size_t cell_count_ = 0;
    bool identity_ = false;
    Kokkos::View<int *, memory_space> row_offsets_;
    Kokkos::View<int *, memory_space> columns_, reverse_;
    Kokkos::View<double *, memory_space> weights_;
  };
}
