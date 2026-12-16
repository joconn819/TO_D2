#include "../Geometry/ConformalCutTriangulation2D.hpp"
#include "../Geometry/LevelSetEvolution2D.hpp"

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/cell_data.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char **argv)
{
  using namespace dealii;
  try
    {
      const unsigned int n = argc > 1 ? std::stoul(argv[1]) : 65;
      if (n < 17 || n > 513) throw std::invalid_argument("nodes must be in [17,513]");
      constexpr double cx = .037, cy = -.023, outer = .72, inner = .21;
      constexpr double lambda = 1., mu = 1.;
      std::vector<double> phi;
      for (unsigned int j = 0; j < n; ++j)
        for (unsigned int i = 0; i < n; ++i)
          phi.push_back(std::hypot(-1.+2.*i/(n-1)-cx, -1.+2.*j/(n-1)-cy)-outer);
      const topd2::geometry::SampledLevelSet2D initial(-1,1,-1,1,n,n,std::move(phi));
      const auto field = topd2::geometry::seed_circular_void_2d(initial, {cx,cy}, inner);
      const auto mesh = topd2::geometry::triangulate_cut_region_2d(field);
      std::vector<Point<2>> vertices;
      for (const auto p : mesh.vertices) vertices.emplace_back(p.x,p.y);
      std::vector<CellData<2>> cells;
      for (const auto &t : mesh.triangles)
        {
          CellData<2> cell(3);
          for (unsigned int k = 0; k < 3; ++k)
            cell.vertices[k] = static_cast<unsigned int>(t[k]);
          cells.push_back(cell);
        }
      Triangulation<2> triangulation;
      triangulation.create_triangulation(vertices, cells, SubCellData());
      const FESystem<2> fe(FE_SimplexP<2>(1), 2);
      DoFHandler<2> dofs(triangulation);
      dofs.distribute_dofs(fe);
      AffineConstraints<double> constraints;
      DoFTools::make_zero_boundary_constraints(dofs, constraints);
      constraints.close();
      DynamicSparsityPattern dsp(dofs.n_dofs());
      DoFTools::make_sparsity_pattern(dofs, dsp, constraints, false);
      SparsityPattern sparsity;
      sparsity.copy_from(dsp);
      SparseMatrix<double> matrix(sparsity);
      Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs());
      const QGaussSimplex<2> quadrature(5);
      FEValues<2> values(fe, quadrature, update_values | update_gradients |
                        update_quadrature_points | update_JxW_values);
      const unsigned int nd = fe.n_dofs_per_cell();
      FullMatrix<double> local(nd,nd);
      Vector<double> load(nd);
      std::vector<types::global_dof_index> indices(nd);
      // u = (f,0), f=(R²-r²)(r²-r0²). The force is -div(sigma(u)).
      const auto exact = [](const double x, const double y) {
        const double s = x*x+y*y;
        return (outer*outer-s)*(s-inner*inner);
      };
      for (const auto &cell : dofs.active_cell_iterators())
        {
          values.reinit(cell); local = 0; load = 0;
          for (unsigned int q = 0; q < quadrature.size(); ++q)
            {
              const double x = values.quadrature_point(q)[0]-cx;
              const double y = values.quadrature_point(q)[1]-cy;
              const double s = x*x+y*y, a = outer*outer+inner*inner;
              const double fxx = 2*a-4*s-8*x*x, fxy = -8*x*y;
              const double lap = 4*a-16*s;
              const double force[2] = {-mu*lap-(lambda+mu)*fxx, -(lambda+mu)*fxy};
              const double w = values.JxW(q);
              for (unsigned int i = 0; i < nd; ++i)
                {
                  const unsigned int ci = fe.system_to_component_index(i).first;
                  const auto gi = values.shape_grad_component(i,q,ci);
                  load(i) += force[ci]*values.shape_value_component(i,q,ci)*w;
                  for (unsigned int j = 0; j < nd; ++j)
                    {
                      const unsigned int cj = fe.system_to_component_index(j).first;
                      const auto gj = values.shape_grad_component(j,q,cj);
                      local(i,j) += (lambda*gi[ci]*gj[cj] +
                        mu*gi[cj]*gj[ci] + (ci == cj ? mu*(gi*gj) : 0))*w;
                    }
                }
            }
          cell->get_dof_indices(indices);
          constraints.distribute_local_to_global(local, load, indices, matrix, rhs);
        }
      SparseDirectUMFPACK solver;
      solver.initialize(matrix);
      solver.vmult(solution, rhs);
      Vector<double> residual(rhs.size());
      matrix.vmult(residual, solution); residual -= rhs;
      const double relative_residual = residual.l2_norm()/rhs.l2_norm();
      double error = 0, norm = 0;
      for (const auto &cell : dofs.active_cell_iterators())
        {
          values.reinit(cell); cell->get_dof_indices(indices);
          for (unsigned int q = 0; q < quadrature.size(); ++q)
            {
              double u[2] = {0,0};
              for (unsigned int i = 0; i < nd; ++i)
                {
                  const auto c = fe.system_to_component_index(i).first;
                  u[c] += solution(indices[i])*values.shape_value_component(i,q,c);
                }
              const double f = exact(values.quadrature_point(q)[0]-cx,
                                     values.quadrature_point(q)[1]-cy);
              error += ((u[0]-f)*(u[0]-f)+u[1]*u[1])*values.JxW(q);
              norm += f*f*values.JxW(q);
            }
        }
      const double relative_error = std::sqrt(error/norm);
      std::cout << std::setprecision(12) << "nodes=" << n
                << " triangles=" << mesh.triangles.size() << " dofs=" << dofs.n_dofs()
                << " relative_l2_error=" << relative_error
                << " residual=" << relative_residual << '\n';
      if (relative_error > .10 || relative_residual > 1e-8)
        throw std::runtime_error("conformal elasticity reference gate failed");
      return EXIT_SUCCESS;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return EXIT_FAILURE;
    }
}
