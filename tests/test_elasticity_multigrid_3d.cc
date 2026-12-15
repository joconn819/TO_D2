#include "../Solvers/ElasticityGeometricMultigrid3D.hpp"
#include "../Solvers/ElasticityMatrixFreeQ1.hpp"

#include <deal.II/base/function_lib.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/numerics/vector_tools.h>

#include <cmath>
#include <iostream>
#include <stdexcept>

int main()
{
  using namespace dealii;
  try
    {
      Triangulation<3> mesh;
      GridGenerator::subdivided_hyper_rectangle(mesh, {2, 1, 1},
        Point<3>(0, 0, 0), Point<3>(2, 1, 1));
      mesh.refine_global(2);
      for (const auto &cell : mesh.cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && std::abs(face->center()[0]) < 1e-12)
            face->set_boundary_id(1);
      FESystem<3> fe(FE_Q<3>(1), 3);
      DoFHandler<3> dofs(mesh);
      dofs.distribute_dofs(fe);
      dofs.distribute_mg_dofs();
      AffineConstraints<double> constraints;
      VectorTools::interpolate_boundary_values(
        dofs, 1, Functions::ZeroFunction<3>(3), constraints);
      constraints.close();
      std::vector<double> young(mesh.n_active_cells());
      for (const auto &cell : dofs.active_cell_iterators())
        young[cell->active_cell_index()] = .02 + std::pow(.5 + .25*std::sin(
          3*cell->center()[0] + 2*cell->center()[1] + cell->center()[2]), 3);
      QGauss<3> quadrature(2);
      topd2::ElasticityMatrixFreeQ1<3> op(dofs, constraints, quadrature, young, .3);
      topd2::mg3d::ElasticityGeometricMGPreconditioner3D mg(dofs, quadrature, .3, young);
      Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs()), residual(dofs.n_dofs());
      for (unsigned int i = 0; i < rhs.size(); ++i)
        if (!constraints.is_constrained(i))
          rhs[i] = std::sin(.17*i);
      SolverControl control(1000, 1e-9 * rhs.l2_norm());
      SolverCG<Vector<double>> solver(control);
      solver.solve(op, solution, rhs, mg);
      op.vmult(residual, solution);
      residual -= rhs;
      const double relative = residual.l2_norm()/rhs.l2_norm();
      if (!(relative < 1e-9) || control.last_step() > 100)
        throw std::runtime_error("3D multigrid solve failed its residual or iteration check");
      std::cout << "3D MG iterations " << control.last_step()
                << ", residual " << relative << ", setup " << mg.setup_seconds() << '\n';
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return 1;
    }
}
