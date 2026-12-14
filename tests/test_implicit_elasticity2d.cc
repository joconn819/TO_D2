#include "../Models/ImplicitElasticity2D.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

int main()
{
  try
    {
      const auto r=topd2::models::solve_implicit_elasticity_patch_2d();
      std::cout << "cut elasticity DoFs=" << r.degrees_of_freedom
                << " L2=" << r.l2_displacement_error
                << " residual=" << r.relative_algebraic_residual
                << " traction=" << r.relative_traction_error
                << " force_balance=" << r.relative_force_imbalance << '\n';
      if (r.degrees_of_freedom==0 || !std::isfinite(r.l2_displacement_error) ||
          !std::isfinite(r.relative_algebraic_residual) ||
          !std::isfinite(r.relative_traction_error) ||
          !std::isfinite(r.relative_force_imbalance) ||
          r.l2_displacement_error>3e-8 ||
          r.relative_algebraic_residual>1e-10 ||
          r.relative_traction_error>2e-3 ||
          r.relative_force_imbalance>2e-5)
        throw std::runtime_error("cut elasticity manufactured patch failed");
      return 0;
    }
  catch(const std::exception &e)
    { std::cerr << e.what() << '\n'; return 1; }
}
