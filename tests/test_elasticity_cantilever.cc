#include "../Models/Elasticity.hpp"

#include <cmath>
#include <iostream>

int main()
{
  const auto coarse = topd2::solve_elasticity_cantilever(8, 4, 1.0, 0.3, -1.0);
  const auto fine = topd2::solve_elasticity_cantilever(16, 8, 1.0, 0.3, -1.0);
  if (coarse.dofs == 0 || fine.dofs <= coarse.dofs ||
      !std::isfinite(coarse.compliance) || !std::isfinite(fine.compliance) ||
      coarse.compliance <= 0.0 || fine.compliance <= coarse.compliance)
    {
      std::cerr << "invalid cantilever result, coarse compliance "
                << coarse.compliance << ", fine compliance " << fine.compliance
                << '\n';
      return 1;
    }
  return 0;
}
