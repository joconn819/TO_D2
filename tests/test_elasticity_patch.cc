#include "../Models/Elasticity.hpp"

#include <cmath>
#include <iostream>

int main()
{
  const auto result = topd2::solve_elasticity_affine_patch(4);
  if (result.dofs == 0 || !std::isfinite(result.l2_error) ||
      result.l2_error > 1e-10)
    {
      std::cerr << "affine elasticity patch error is " << result.l2_error
                << " over " << result.dofs << " degrees of freedom\n";
      return 1;
    }
  return 0;
}
