#include "../Optimizers/EvolutionaryStructuralOptimization.hpp"

#include <iostream>
#include <string>

template <typename Space>
void check_eso()
{
  using ESO = topd2::EvolutionaryStructuralOptimization<Space>;
  using View = typename ESO::View;
  ESO eso;
  View x("design", 8), g("gradient", 8), v("volume", 8), out("result", 8);
  Kokkos::deep_copy(x, 1.);
  Kokkos::deep_copy(v, .25);
  Kokkos::deep_copy(g, -1.);
  const std::vector<unsigned char> required{1,0,0,0,0,0,0,1};
  auto reject = [](auto call) {
    try { call(); }
    catch (const std::invalid_argument &) { return; }
    throw std::runtime_error("invalid ESO request accepted");
  };
  for (const auto &alias : {x, g, v})
    reject([&] { eso.update(x, g, v, alias, .8, .25); });
  for (double rate : {0., .01, 1.1, std::numeric_limits<double>::infinity()})
    reject([&] { eso.update(x, g, v, out, .8, rate); });
  reject([&] { eso.update(x, g, v, out, .25, .25, required); });
  reject([&] { eso.update(x, g, v, out, .8, .25, {1}); });
  reject([&] { eso.update(x, g, v, out, -.1, .25); });
  reject([&] { eso.update(x, g, v, out, NAN, .25); });
  for (const auto &field : {x, g, v})
    {
      auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field);
      const double saved = host(1);
      host(1) = field.data() == g.data() ? NAN : .5;
      Kokkos::deep_copy(field, host);
      reject([&] { eso.update(x, g, v, out, .8, .25); });
      host(1) = saved;
      Kokkos::deep_copy(field, host);
    }
  // Ties remove the lowest eligible index. Reversing the ranking after
  // removal cannot resurrect the now most valuable void cells.
  for (unsigned int step = 0; step < 4; ++step)
    {
      auto grad = Kokkos::create_mirror_view(g);
      for (unsigned int i = 0; i < 8; ++i)
        grad(i) = step == 0 ? -1. : -double(8-i);
      Kokkos::deep_copy(g, grad);
      const auto count = eso.update(x, g, v, out, .8, .25, required);
      const auto result = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), out);
      const std::string expected[] = {"10011111", "10011001", "10010001", "10010001"};
      if (count != static_cast<std::size_t>(std::count(expected[step].begin(), expected[step].end(), '1')))
        throw std::runtime_error("wrong ESO cell count");
      for (unsigned int i = 0; i < 8; ++i)
        if (result(i) != expected[step][i] - '0')
          throw std::runtime_error("wrong ESO mask");
      Kokkos::deep_copy(x, out);
    }
  reject([&] { eso.update(x, g, v, out, .8, .25, {0,1,0,0,0,0,0,0}); });
}

int main(int argc, char **argv)
{
  Kokkos::ScopeGuard guard(argc, argv);
  if (argc != 2) return 1;
  if (std::string(argv[1]) == "serial") check_eso<Kokkos::Serial>();
#if defined(KOKKOS_ENABLE_CUDA)
  else if (std::string(argv[1]) == "cuda") check_eso<Kokkos::Cuda>();
#endif
  else return 1;
}
