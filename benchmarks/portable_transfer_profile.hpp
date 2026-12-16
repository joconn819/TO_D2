#pragma once

#include <Kokkos_Core.hpp>
#include <impl/Kokkos_Profiling.hpp>
#include <atomic>
#include <cstdint>
#include <cstring>
#include <iostream>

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
  bool enabled;

  static void copy(Kokkos_Profiling_SpaceHandle dst, const char *, const void *,
                   Kokkos_Profiling_SpaceHandle src, const char *label, const void *,
                   std::uint64_t bytes)
  {
    if (std::strcmp(label, "Scalar") == 0) return;
    auto &c = counts[phase.load()];
    if (std::strcmp(src.name, "Host") == 0 && std::strcmp(dst.name, "Cuda") == 0)
      { c.h2d_bytes += bytes; ++c.h2d_calls; }
    if (std::strcmp(src.name, "Cuda") == 0 && std::strcmp(dst.name, "Host") == 0)
      { c.d2h_bytes += bytes; ++c.d2h_calls; }
  }

public:
  explicit PortableTransferProfile(bool enabled) : enabled(enabled)
  {
    if (!enabled) return;
    for (auto &c : counts)
      { c.h2d_bytes = 0; c.d2h_bytes = 0; c.h2d_calls = 0; c.d2h_calls = 0; }
    phase = 0;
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
  }
  ~PortableTransferProfile()
  {
    if (enabled) Kokkos::Tools::Experimental::set_begin_deep_copy_callback(nullptr);
  }
};
