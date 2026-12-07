#include <deal.II/base/config.h>

#include <Kokkos_Core.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

template <typename ExecutionSpace>
int run_backend(const std::string &name)
{
  constexpr int size = 1024;
  Kokkos::View<int *, ExecutionSpace> values("values", size);
  Kokkos::parallel_for(
    "fill_and_check", Kokkos::RangePolicy<ExecutionSpace>(0, size),
    KOKKOS_LAMBDA(const int index) { values(index) = index * 2; });
  ExecutionSpace().fence();

  auto host_values = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), values);
  for (int index = 0; index < size; ++index)
    if (host_values(index) != index * 2)
      {
        std::cerr << name << " backend produced an incorrect value at " << index
                  << '\n';
        return EXIT_FAILURE;
      }

  std::cout << name << " backend passed " << size << " values\n";
  return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  int result = EXIT_FAILURE;
  {
    if (argc != 2)
      std::cerr << "usage: backend_smoke serial|cuda\n";
    else if (std::string(argv[1]) == "serial")
      result = run_backend<Kokkos::Serial>("Serial");
#if defined(KOKKOS_ENABLE_CUDA)
    else if (std::string(argv[1]) == "cuda")
      result = run_backend<Kokkos::Cuda>("CUDA");
#endif
    else
      std::cerr << "backend must be serial or cuda\n";
  }
  Kokkos::finalize();
  return result;
}
