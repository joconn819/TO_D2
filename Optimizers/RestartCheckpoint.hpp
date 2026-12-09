#pragma once

#include "MovingAsymptotes.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace topd2
{
  // Versioned host-side checkpoint payload for an outer optimization update.
  // PDE vectors and preconditioners are intentionally absent: they are
  // rebuilt and the response at the restored design is reevaluated.
  struct RestartCheckpointIteration
  {
    std::uint32_t iteration = 0;
    double compliance = 0.0;
    double volume_fraction = 0.0;
    double max_design_change = 0.0;
    std::string material_interpolation;
    double material_parameter = 0.0;
    double projection_beta = 0.0;
    double gray_fraction = 0.0;
  };

  struct RestartCheckpointSolve
  {
    std::uint32_t evaluation = 0;
    std::uint32_t optimization_iteration = 0;
    std::string phase;
    std::uint32_t iterations = 0;
    double relative_residual = 0.0;
    double preconditioner_setup_seconds = 0.0;
    double preconditioner_apply_seconds = 0.0;
  };

  struct RestartCheckpointLoadCase
  {
    std::string name;
    double weight = 0.0;
    double compliance = 0.0;
  };

  struct RestartCheckpointMMAState
  {
    bool initialized = false;
    std::vector<double> asymptote_lower;
    std::vector<double> asymptote_upper;
    std::vector<double> previous_design;
    std::vector<double> older_design;
  };

  struct RestartCheckpointData
  {
    std::string identity;
    std::uint32_t subdivisions_x = 0;
    std::uint32_t subdivisions_y = 0;
    std::uint32_t completed_updates = 0;
    double initial_objective = 0.0;
    std::vector<double> design;
    RestartCheckpointMMAState mma_state;
    std::vector<RestartCheckpointIteration> history;
    std::vector<RestartCheckpointSolve> linear_solves;
    std::vector<RestartCheckpointLoadCase> initial_load_cases;
  };

  namespace restart_checkpoint_detail
  {
    constexpr std::array<char, 8> magic{{'T', 'O', 'D', '2', 'C', 'P', '0', '1'}};
    constexpr std::uint32_t schema_version = 1;
    constexpr std::uint32_t endian_marker = 0x01020304;
    constexpr std::uint64_t maximum_vector_length = 100000000;
    constexpr std::uint32_t maximum_string_length = 1U << 20;

    template <typename T>
    void write_scalar(std::ostream &out, const T &value)
    {
      out.write(reinterpret_cast<const char *>(&value), sizeof(T));
      if (!out)
        throw std::runtime_error("failed writing restart checkpoint");
    }

    template <typename T>
    T read_scalar(std::istream &in)
    {
      T value{};
      in.read(reinterpret_cast<char *>(&value), sizeof(T));
      if (!in)
        throw std::runtime_error("truncated restart checkpoint");
      return value;
    }

    inline void write_string(std::ostream &out, const std::string &value)
    {
      if (value.size() > maximum_string_length)
        throw std::runtime_error("restart checkpoint string is too long");
      write_scalar(out, static_cast<std::uint32_t>(value.size()));
      out.write(value.data(), static_cast<std::streamsize>(value.size()));
      if (!out)
        throw std::runtime_error("failed writing restart checkpoint string");
    }

    inline std::string read_string(std::istream &in)
    {
      const auto size = read_scalar<std::uint32_t>(in);
      if (size > maximum_string_length)
        throw std::runtime_error("restart checkpoint string length is invalid");
      std::string value(size, '\0');
      in.read(value.data(), static_cast<std::streamsize>(size));
      if (!in)
        throw std::runtime_error("truncated restart checkpoint string");
      return value;
    }

    inline void write_vector(std::ostream &out,
                             const std::vector<double> &values)
    {
      if (values.size() > maximum_vector_length)
        throw std::runtime_error("restart checkpoint vector is too long");
      write_scalar(out, static_cast<std::uint64_t>(values.size()));
      for (const double value : values)
        write_scalar(out, value);
    }

    inline std::vector<double> read_vector(std::istream &in)
    {
      const auto size = read_scalar<std::uint64_t>(in);
      if (size > maximum_vector_length)
        throw std::runtime_error("restart checkpoint vector length is invalid");
      std::vector<double> values(static_cast<std::size_t>(size));
      for (double &value : values)
        value = read_scalar<double>(in);
      return values;
    }
  }

  inline void write_restart_checkpoint(const std::filesystem::path &path,
                                      const RestartCheckpointData &data)
  {
    if (path.empty() || data.identity.empty() || data.subdivisions_x == 0 ||
        data.subdivisions_y == 0 || data.completed_updates == 0 ||
        data.design.size() != static_cast<std::size_t>(data.subdivisions_x) *
                                data.subdivisions_y ||
        !data.mma_state.initialized ||
        data.mma_state.asymptote_lower.size() != data.design.size() ||
        data.mma_state.asymptote_upper.size() != data.design.size() ||
        data.mma_state.previous_design.size() != data.design.size() ||
        data.mma_state.older_design.size() != data.design.size() ||
        data.history.empty() ||
        data.history.back().iteration != data.completed_updates)
      throw std::invalid_argument("invalid restart checkpoint data");

    if (!path.parent_path().empty())
      std::filesystem::create_directories(path.parent_path());
    auto temporary = path;
    temporary += ".tmp";
    {
      std::ofstream out(temporary, std::ios::binary | std::ios::trunc);
      if (!out)
        throw std::runtime_error("cannot create restart checkpoint: " +
                                 temporary.string());
      out.write(restart_checkpoint_detail::magic.data(),
                restart_checkpoint_detail::magic.size());
      restart_checkpoint_detail::write_scalar(
        out, restart_checkpoint_detail::schema_version);
      restart_checkpoint_detail::write_scalar(
        out, restart_checkpoint_detail::endian_marker);
      restart_checkpoint_detail::write_string(out, data.identity);
      restart_checkpoint_detail::write_scalar(out, data.subdivisions_x);
      restart_checkpoint_detail::write_scalar(out, data.subdivisions_y);
      restart_checkpoint_detail::write_scalar(out, data.completed_updates);
      restart_checkpoint_detail::write_scalar(out, data.initial_objective);
      restart_checkpoint_detail::write_vector(out, data.design);
      restart_checkpoint_detail::write_vector(
        out, data.mma_state.asymptote_lower);
      restart_checkpoint_detail::write_vector(
        out, data.mma_state.asymptote_upper);
      restart_checkpoint_detail::write_vector(
        out, data.mma_state.previous_design);
      restart_checkpoint_detail::write_vector(
        out, data.mma_state.older_design);
      restart_checkpoint_detail::write_scalar(
        out, static_cast<std::uint64_t>(data.history.size()));
      for (const auto &item : data.history)
        {
          restart_checkpoint_detail::write_scalar(out, item.iteration);
          restart_checkpoint_detail::write_scalar(out, item.compliance);
          restart_checkpoint_detail::write_scalar(out, item.volume_fraction);
          restart_checkpoint_detail::write_scalar(out, item.max_design_change);
          restart_checkpoint_detail::write_string(
            out, item.material_interpolation);
          restart_checkpoint_detail::write_scalar(out, item.material_parameter);
          restart_checkpoint_detail::write_scalar(out, item.projection_beta);
          restart_checkpoint_detail::write_scalar(out, item.gray_fraction);
        }
      restart_checkpoint_detail::write_scalar(
        out, static_cast<std::uint64_t>(data.linear_solves.size()));
      for (const auto &item : data.linear_solves)
        {
          restart_checkpoint_detail::write_scalar(out, item.evaluation);
          restart_checkpoint_detail::write_scalar(out,
                                                   item.optimization_iteration);
          restart_checkpoint_detail::write_string(out, item.phase);
          restart_checkpoint_detail::write_scalar(out, item.iterations);
          restart_checkpoint_detail::write_scalar(out, item.relative_residual);
          restart_checkpoint_detail::write_scalar(
            out, item.preconditioner_setup_seconds);
          restart_checkpoint_detail::write_scalar(
            out, item.preconditioner_apply_seconds);
        }
      restart_checkpoint_detail::write_scalar(
        out, static_cast<std::uint64_t>(data.initial_load_cases.size()));
      for (const auto &item : data.initial_load_cases)
        {
          restart_checkpoint_detail::write_string(out, item.name);
          restart_checkpoint_detail::write_scalar(out, item.weight);
          restart_checkpoint_detail::write_scalar(out, item.compliance);
        }
      out.flush();
      if (!out)
        throw std::runtime_error("failed flushing restart checkpoint");
    }
    std::error_code error;
    std::filesystem::rename(temporary, path, error);
    if (error)
      {
        std::filesystem::remove(temporary);
        throw std::runtime_error("cannot atomically replace restart checkpoint: " +
                                 error.message());
      }
  }

  inline RestartCheckpointData read_restart_checkpoint(
    const std::filesystem::path &path,
    const std::string &expected_identity,
    const std::uint32_t expected_subdivisions_x,
    const std::uint32_t expected_subdivisions_y)
  {
    std::ifstream in(path, std::ios::binary);
    if (!in)
      throw std::runtime_error("cannot open restart checkpoint: " + path.string());
    std::array<char, 8> file_magic{};
    in.read(file_magic.data(), file_magic.size());
    if (!in || file_magic != restart_checkpoint_detail::magic)
      throw std::runtime_error("restart checkpoint magic is invalid");
    const auto version = restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
    if (version != restart_checkpoint_detail::schema_version)
      throw std::runtime_error("unsupported restart checkpoint schema version " +
                               std::to_string(version));
    const auto endian = restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
    if (endian != restart_checkpoint_detail::endian_marker)
      throw std::runtime_error("restart checkpoint byte order is unsupported");

    RestartCheckpointData data;
    data.identity = restart_checkpoint_detail::read_string(in);
    data.subdivisions_x =
      restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
    data.subdivisions_y =
      restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
    data.completed_updates =
      restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
    data.initial_objective =
      restart_checkpoint_detail::read_scalar<double>(in);
    if (data.identity != expected_identity)
      throw std::runtime_error("restart checkpoint case identity mismatch");
    if (data.subdivisions_x != expected_subdivisions_x ||
        data.subdivisions_y != expected_subdivisions_y)
      throw std::runtime_error("restart checkpoint mesh dimensions mismatch");
    data.design = restart_checkpoint_detail::read_vector(in);
    data.mma_state.initialized = true;
    data.mma_state.asymptote_lower = restart_checkpoint_detail::read_vector(in);
    data.mma_state.asymptote_upper = restart_checkpoint_detail::read_vector(in);
    data.mma_state.previous_design = restart_checkpoint_detail::read_vector(in);
    data.mma_state.older_design = restart_checkpoint_detail::read_vector(in);
    if (data.design.size() != static_cast<std::size_t>(data.subdivisions_x) *
                                data.subdivisions_y ||
        data.mma_state.asymptote_lower.size() != data.design.size() ||
        data.mma_state.asymptote_upper.size() != data.design.size() ||
        data.mma_state.previous_design.size() != data.design.size() ||
        data.mma_state.older_design.size() != data.design.size())
      throw std::runtime_error("restart checkpoint design/state sizes mismatch");
    for (std::size_t i = 0; i < data.design.size(); ++i)
      if (!(std::isfinite(data.design[i]) && data.design[i] >= 0.0 &&
            data.design[i] <= 1.0 &&
            std::isfinite(data.mma_state.asymptote_lower[i]) &&
            std::isfinite(data.mma_state.asymptote_upper[i]) &&
            std::isfinite(data.mma_state.previous_design[i]) &&
            std::isfinite(data.mma_state.older_design[i]) &&
            data.mma_state.asymptote_lower[i] <
              data.mma_state.asymptote_upper[i]))
        throw std::runtime_error("restart checkpoint contains invalid design/optimizer values");
    if (!std::isfinite(data.initial_objective))
      throw std::runtime_error("restart checkpoint initial objective is invalid");

    const auto history_size =
      restart_checkpoint_detail::read_scalar<std::uint64_t>(in);
    if (history_size > restart_checkpoint_detail::maximum_vector_length)
      throw std::runtime_error("restart checkpoint history length is invalid");
    data.history.resize(static_cast<std::size_t>(history_size));
    for (auto &item : data.history)
      {
        item.iteration = restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
        item.compliance = restart_checkpoint_detail::read_scalar<double>(in);
        item.volume_fraction = restart_checkpoint_detail::read_scalar<double>(in);
        item.max_design_change = restart_checkpoint_detail::read_scalar<double>(in);
        item.material_interpolation = restart_checkpoint_detail::read_string(in);
        item.material_parameter = restart_checkpoint_detail::read_scalar<double>(in);
        item.projection_beta = restart_checkpoint_detail::read_scalar<double>(in);
        item.gray_fraction = restart_checkpoint_detail::read_scalar<double>(in);
      }
    if (data.history.size() !=
        static_cast<std::size_t>(data.completed_updates) + 1)
      throw std::runtime_error("restart checkpoint history length is invalid");
    for (std::size_t i = 0; i < data.history.size(); ++i)
      {
        const auto &item = data.history[i];
        if (item.iteration != i || item.material_interpolation.empty() ||
            !(std::isfinite(item.compliance) &&
              std::isfinite(item.volume_fraction) &&
              std::isfinite(item.max_design_change) &&
              std::isfinite(item.material_parameter) &&
              std::isfinite(item.projection_beta) &&
              std::isfinite(item.gray_fraction)))
          throw std::runtime_error("restart checkpoint history record is invalid");
      }
    const auto solve_size =
      restart_checkpoint_detail::read_scalar<std::uint64_t>(in);
    if (solve_size > restart_checkpoint_detail::maximum_vector_length)
      throw std::runtime_error("restart checkpoint solve-trace length is invalid");
    data.linear_solves.resize(static_cast<std::size_t>(solve_size));
    for (auto &item : data.linear_solves)
      {
        item.evaluation = restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
        item.optimization_iteration =
          restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
        item.phase = restart_checkpoint_detail::read_string(in);
        item.iterations = restart_checkpoint_detail::read_scalar<std::uint32_t>(in);
        item.relative_residual = restart_checkpoint_detail::read_scalar<double>(in);
        item.preconditioner_setup_seconds =
          restart_checkpoint_detail::read_scalar<double>(in);
        item.preconditioner_apply_seconds =
          restart_checkpoint_detail::read_scalar<double>(in);
      }
    for (const auto &item : data.linear_solves)
      if (item.phase.empty() ||
          !(std::isfinite(item.relative_residual) &&
            std::isfinite(item.preconditioner_setup_seconds) &&
            std::isfinite(item.preconditioner_apply_seconds) &&
            item.relative_residual >= 0.0 &&
            item.preconditioner_setup_seconds >= 0.0 &&
            item.preconditioner_apply_seconds >= 0.0))
        throw std::runtime_error("restart checkpoint solver trace is invalid");
    const auto load_case_size =
      restart_checkpoint_detail::read_scalar<std::uint64_t>(in);
    if (load_case_size > 100000)
      throw std::runtime_error("restart checkpoint load-case count is invalid");
    data.initial_load_cases.resize(static_cast<std::size_t>(load_case_size));
    for (auto &item : data.initial_load_cases)
      {
        item.name = restart_checkpoint_detail::read_string(in);
        item.weight = restart_checkpoint_detail::read_scalar<double>(in);
        item.compliance = restart_checkpoint_detail::read_scalar<double>(in);
      }
    for (const auto &item : data.initial_load_cases)
      if (item.name.empty() ||
          !(std::isfinite(item.weight) && item.weight > 0.0 &&
            std::isfinite(item.compliance)))
        throw std::runtime_error("restart checkpoint initial response is invalid");
    if (in.peek() != std::char_traits<char>::eof())
      throw std::runtime_error("restart checkpoint has trailing data");
    if (data.completed_updates == 0 || data.history.empty() ||
        data.history.back().iteration != data.completed_updates)
      throw std::runtime_error("restart checkpoint continuation position is invalid");
    return data;
  }
}
