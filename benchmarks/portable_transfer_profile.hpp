#pragma once

#include <Kokkos_Core.hpp>
#include <impl/Kokkos_Profiling.hpp>
#include <atomic>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <map>
#include <mutex>
#include <string>
#include <vector>

// Kokkos reports explicit deep copies. Solver copies outside Kokkos and
// scalar reductions are outside this measurement.
class PortableTransferProfile
{
  struct Counts
  {
    std::atomic<std::uint64_t> h2d_bytes, d2h_bytes, h2d_calls, d2h_calls;
  };
  inline static Counts counts[4]{};
  inline static std::atomic<int> phase{0};
  inline static std::mutex mutex;
  inline static std::map<std::string, std::uint64_t> labels;
  bool enabled;

  static void copy(Kokkos_Profiling_SpaceHandle dst, const char *dst_label, const void *,
                   Kokkos_Profiling_SpaceHandle src, const char *label, const void *,
                   std::uint64_t bytes)
  {
    // Kokkos reports scalar fills as deep copies with a host source. They
    // launch a fill or memset and do not transfer a host field.
    if (std::strcmp(label, "Scalar") == 0 || std::strcmp(label, "(none)") == 0) return;
    auto &c = counts[phase.load()];
    const bool h2d = std::strcmp(src.name, "Host") == 0 && std::strcmp(dst.name, "Cuda") == 0;
    const bool d2h = std::strcmp(src.name, "Cuda") == 0 && std::strcmp(dst.name, "Host") == 0;
    if (h2d) { c.h2d_bytes += bytes; ++c.h2d_calls; }
    if (d2h) { c.d2h_bytes += bytes; ++c.d2h_calls; }
    if (h2d || d2h)
      {
        const std::string key = std::to_string(phase.load()) + (h2d ? " H2D " : " D2H ") +
          label + " -> " + dst_label;
        const std::lock_guard<std::mutex> lock(mutex);
        labels[key] += bytes;
      }
  }

public:
  explicit PortableTransferProfile(bool enabled) : enabled(enabled)
  {
    if (!enabled) return;
    for (auto &c : counts)
      { c.h2d_bytes = 0; c.d2h_bytes = 0; c.h2d_calls = 0; c.d2h_calls = 0; }
    phase = 0;
    labels.clear();
    Kokkos::Tools::Experimental::set_begin_deep_copy_callback(copy);
  }
  void set_phase(int value) { if (enabled) phase = value; }
  void report(int dim) const
  {
    if (!enabled) return;
    constexpr const char *names[] = {"setup", "iteration", "reference", "output"};
    for (int i = 0; i < 4; ++i)
      std::cout << "dim=" << dim << " transfer_phase=" << names[i]
                << " h2d_bytes=" << counts[i].h2d_bytes.load()
                << " d2h_bytes=" << counts[i].d2h_bytes.load()
                << " h2d_calls=" << counts[i].h2d_calls.load()
                << " d2h_calls=" << counts[i].d2h_calls.load() << '\n';
    std::vector<std::pair<std::string, std::uint64_t>> iteration;
    for (const auto &entry : labels)
      if (entry.first.compare(0, 2, "1 ") == 0) iteration.push_back(entry);
    std::sort(iteration.begin(), iteration.end(), [](const auto &a, const auto &b) {
      return a.second > b.second;
    });
    for (std::size_t i = 0; i < std::min<std::size_t>(5, iteration.size()); ++i)
      std::cout << "dim=" << dim << " iteration_copy_bytes=" << iteration[i].second
                << " label=" << iteration[i].first << '\n';
  }
  ~PortableTransferProfile()
  {
    if (enabled) Kokkos::Tools::Experimental::set_begin_deep_copy_callback(nullptr);
  }
};
