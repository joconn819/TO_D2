#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace topd2
{
  inline bool beso_mask_has_checkerboard(
    const std::vector<unsigned char> &mask,
    const unsigned int nx,
    const unsigned int ny)
  {
    for (unsigned int y = 0; y + 1 < ny; ++y)
      for (unsigned int x = 0; x + 1 < nx; ++x)
        {
          const bool lower_left = mask[static_cast<std::size_t>(y) * nx + x];
          const bool lower_right = mask[static_cast<std::size_t>(y) * nx + x + 1];
          const bool upper_left = mask[static_cast<std::size_t>(y + 1) * nx + x];
          const bool upper_right = mask[static_cast<std::size_t>(y + 1) * nx + x + 1];
          if (lower_left == upper_right && lower_right == upper_left &&
              lower_left != lower_right)
            return true;
        }
    return false;
  }

  inline bool beso_cell_addition_creates_checkerboard(
    const std::vector<unsigned char> &mask,
    const unsigned int nx,
    const unsigned int ny,
    const std::size_t candidate)
  {
    const unsigned int x = static_cast<unsigned int>(candidate % nx);
    const unsigned int y = static_cast<unsigned int>(candidate / nx);
    const unsigned int y_start = y == 0 ? 0 : y - 1;
    const unsigned int x_start = x == 0 ? 0 : x - 1;
    for (unsigned int y0 = y_start; y0 <= y && y0 + 1 < ny; ++y0)
      for (unsigned int x0 = x_start; x0 <= x && x0 + 1 < nx; ++x0)
        {
          auto solid = [&](const unsigned int xx, const unsigned int yy) {
            const std::size_t index = static_cast<std::size_t>(yy) * nx + xx;
            return index == candidate || mask[index] != 0;
          };
          const bool lower_left = solid(x0, y0);
          const bool lower_right = solid(x0 + 1, y0);
          const bool upper_left = solid(x0, y0 + 1);
          const bool upper_right = solid(x0 + 1, y0 + 1);
          if (lower_left == upper_right && lower_right == upper_left &&
              lower_left != lower_right)
            return true;
        }
    return false;
  }

  inline std::vector<unsigned char> make_connected_random_beso_initial_design(
    const unsigned int nx,
    const unsigned int ny,
    const double target_volume_fraction,
    const double load_center_y,
    const double load_width_y,
    const std::uint32_t seed)
  {
    if (nx < 2 || ny < 2 ||
        !(std::isfinite(target_volume_fraction) &&
          target_volume_fraction > 0.0 && target_volume_fraction <= 1.0) ||
        !(std::isfinite(load_center_y) && load_center_y >= 0.0 &&
          load_center_y <= 1.0) ||
        !(std::isfinite(load_width_y) && load_width_y > 0.0 &&
          load_width_y <= 1.0) ||
        load_center_y - 0.5 * load_width_y < 0.0 ||
        load_center_y + 0.5 * load_width_y > 1.0)
      throw std::invalid_argument("invalid connected-random BESO initialization inputs");

    const std::size_t cell_count = static_cast<std::size_t>(nx) * ny;
    const auto target_count = std::min(
      cell_count, static_cast<std::size_t>(std::floor(
        target_volume_fraction * static_cast<double>(cell_count) + 1e-12)));
    std::vector<unsigned char> mask(cell_count, 0);
    std::vector<unsigned int> load_rows;
    double nearest_distance = std::numeric_limits<double>::infinity();
    for (unsigned int y = 0; y < ny; ++y)
      {
        const double center = (static_cast<double>(y) + 0.5) / ny;
        const double distance = std::abs(center - load_center_y);
        nearest_distance = std::min(nearest_distance, distance);
        if (distance <= 0.5 * load_width_y + 1e-12)
          load_rows.push_back(y);
      }
    if (load_rows.empty())
      for (unsigned int y = 0; y < ny; ++y)
        {
          const double center = (static_cast<double>(y) + 0.5) / ny;
          if (std::abs(std::abs(center - load_center_y) - nearest_distance) <= 1e-12)
            load_rows.push_back(y);
        }

    // Start with the mandatory clamp and load cells, then connect them with a
    // centerline. Random growth begins only after this support path is legal.
    for (unsigned int y = 0; y < ny; ++y)
      mask[static_cast<std::size_t>(y) * nx] = 1;
    const auto path_row_entry = std::min_element(
      load_rows.begin(), load_rows.end(), [&](const auto a, const auto b) {
        return std::abs((static_cast<double>(a) + 0.5) / ny - load_center_y) <
               std::abs((static_cast<double>(b) + 0.5) / ny - load_center_y);
      });
    const unsigned int path_row = *path_row_entry;
    for (unsigned int x = 1; x < nx; ++x)
      mask[static_cast<std::size_t>(path_row) * nx + x] = 1;
    for (const auto y : load_rows)
      mask[static_cast<std::size_t>(y) * nx + (nx - 1)] = 1;

    std::size_t solids = static_cast<std::size_t>(
      std::count(mask.begin(), mask.end(), static_cast<unsigned char>(1)));
    if (solids > target_count)
      throw std::invalid_argument(
        "BESO target volume is too small for the connected-random support path");
    if (beso_mask_has_checkerboard(mask, nx, ny))
      throw std::logic_error("connected-random BESO support path is not well-composed");

    std::mt19937_64 generator(seed);
    std::vector<unsigned char> is_frontier(cell_count, 0);
    std::vector<std::size_t> frontier;
    auto add_frontier = [&](const std::size_t index) {
      if (!mask[index] && !is_frontier[index])
        {
          is_frontier[index] = 1;
          frontier.push_back(index);
        }
    };
    auto extend_frontier = [&](const std::size_t index) {
      const unsigned int x = static_cast<unsigned int>(index % nx);
      const unsigned int y = static_cast<unsigned int>(index / nx);
      if (x > 0) add_frontier(index - 1);
      if (x + 1 < nx) add_frontier(index + 1);
      if (y > 0) add_frontier(index - nx);
      if (y + 1 < ny) add_frontier(index + nx);
    };
    for (std::size_t i = 0; i < cell_count; ++i)
      if (mask[i]) extend_frontier(i);

    while (solids < target_count)
      {
        std::vector<std::size_t> legal;
        legal.reserve(frontier.size());
        for (const auto candidate : frontier)
          if (!mask[candidate] &&
              !beso_cell_addition_creates_checkerboard(
                mask, nx, ny, candidate))
            legal.push_back(candidate);
        if (legal.empty())
          throw std::runtime_error(
            "connected-random BESO growth has no legal frontier cells");
        std::uniform_int_distribution<std::size_t> choose(0, legal.size() - 1);
        const auto selected = legal[choose(generator)];
        mask[selected] = 1;
        ++solids;
        extend_frontier(selected);
      }
    return mask;
  }
}
