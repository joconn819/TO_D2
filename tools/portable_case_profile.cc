// Kokkos tool for profiling the production portable operators.
#include <impl/Kokkos_Profiling_C_Interface.h>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <mutex>
#include <string>
#include <vector>

namespace
{
  using Clock = std::chrono::steady_clock;
  struct Stats
  {
    unsigned long long calls = 0, h2d_bytes = 0, d2h_bytes = 0;
    unsigned long long h2d_calls = 0, d2h_calls = 0;
    double seconds = 0.;
  };
  struct Frame
  {
    std::string name;
    Clock::time_point start;
  };
  std::map<std::string, Stats> stats;
  std::mutex mutex;
  thread_local std::vector<Frame> stack;
  std::string current_region()
  {
    for (auto i = stack.rbegin(); i != stack.rend(); ++i)
      if (i->name.compare(0, 6, "topd2.") == 0) return i->name;
    return "outside";
  }
}
extern "C" void kokkosp_init_library(const int, const uint64_t, const uint32_t,
  Kokkos_Profiling_KokkosPDeviceInfo *) {}
extern "C" void kokkosp_push_profile_region(const char *name)
{
  stack.push_back({name, Clock::now()});
}
extern "C" void kokkosp_pop_profile_region()
{
  if (stack.empty()) return;
  const Frame frame = stack.back();
  stack.pop_back();
  if (frame.name.compare(0, 6, "topd2.") != 0) return;
  const std::lock_guard<std::mutex> lock(mutex);
  auto &s = stats[frame.name];
  ++s.calls;
  s.seconds += std::chrono::duration<double>(Clock::now()-frame.start).count();
}
extern "C" void kokkosp_begin_deep_copy(
  Kokkos_Profiling_SpaceHandle dst, const char *dst_name, const void *,
  Kokkos_Profiling_SpaceHandle src, const char *src_name, const void *, uint64_t bytes)
{
  const std::string label(src_name ? src_name : "");
  if (label == "Scalar" || label == "(none)") return;
  const std::string from(src.name), to(dst.name);
  const bool h2d = from == "Host" && to == "Cuda";
  const bool d2h = from == "Cuda" && to == "Host";
  if (!h2d && !d2h) return;
  const std::string region = current_region();
  const std::lock_guard<std::mutex> lock(mutex);
  auto &s = stats[region];
  if (h2d) { s.h2d_bytes += bytes; ++s.h2d_calls; }
  if (d2h) { s.d2h_bytes += bytes; ++s.d2h_calls; }
  (void)dst_name;
}
extern "C" void kokkosp_finalize_library()
{
  const char *path = std::getenv("TO_D2_PORTABLE_PROFILE");
  if (!path) return;
  std::ofstream out(path);
  out << "{\n";
  bool first = true;
  for (const auto &entry : stats)
    {
      if (!first) out << ",\n";
      first = false;
      const auto &s = entry.second;
      out << "  " << std::quoted(entry.first) << ": {\"calls\": " << s.calls
          << ", \"host_region_seconds\": " << std::setprecision(10) << s.seconds
          << ", \"h2d_bytes\": " << s.h2d_bytes << ", \"d2h_bytes\": " << s.d2h_bytes
          << ", \"h2d_calls\": " << s.h2d_calls << ", \"d2h_calls\": " << s.d2h_calls << "}";
    }
  out << "\n}\n";
}
