// Minimal CUDA reproduction of the deal.II DeviceBlockVector initialization issue.
// Compile with nvcc_wrapper and Kokkos 5.3.1. Define REPRODUCE to exercise
// the failing aggregate initializer; the default uses the workaround.
#include <Kokkos_Core.hpp>

using View = Kokkos::View<double *, Kokkos::CudaSpace>;

struct Blocks
{
  Kokkos::Array<View, 5> blocks;
  explicit Blocks(const View &src)
#ifdef REPRODUCE
    : blocks{src}
  {}
#else
  { blocks[0] = src; }
#endif
};

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  {
    View src("source", 5);
    Blocks blocks(src);
  }
  Kokkos::finalize();
}
