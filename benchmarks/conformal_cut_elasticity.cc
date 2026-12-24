#include "conformal_cut_elasticity.hpp"
#include "../Geometry/ConformalCutTriangulation2D.hpp"

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/grid/cell_data.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

ConformalCutElasticityResult solve_conformal_cut_elasticity(
  const topd2::geometry::SampledLevelSet2D &field,
  const std::vector<std::size_t> &active_indices,
  const std::vector<double> &density, unsigned int refinement)
{
  using namespace dealii;
  if (field.x_min() != 0 || field.x_max() != 2 ||
      field.y_min() != 0 || field.y_max() != 1 || refinement > 3 ||
      active_indices.size() != density.size())
    throw std::invalid_argument("unsupported conformal cut elasticity settings");
  std::vector<double> material(field.cells_x()*field.cells_y(), -1.);
  for (std::size_t k = 0; k < density.size(); ++k)
    {
      if (active_indices[k] >= material.size() || material[active_indices[k]] >= 0 ||
          !(density[k] >= 0 && density[k] <= 1))
        throw std::invalid_argument("invalid conformal density");
      material[active_indices[k]] = 0.02+0.98*std::pow(density[k],3);
    }
  const auto mesh = topd2::geometry::triangulate_cut_region_2d(field);
  if (mesh.triangles.size() > (100000u >> (2*refinement)))
    throw std::invalid_argument("conformal elasticity mesh exceeds 100000 cells");
  std::vector<Point<2>> vertices;
  for (const auto &p : mesh.vertices) vertices.emplace_back(p.x,p.y);
  std::vector<CellData<2>> cells;
  for (const auto &triangle : mesh.triangles)
    {
      CellData<2> cell(3);
      for (unsigned int i = 0; i < 3; ++i) cell.vertices[i] = triangle[i];
      cells.push_back(cell);
    }
  Triangulation<2> triangulation;
  triangulation.create_triangulation(vertices,cells,SubCellData());
  for (const auto &cell : triangulation.active_cell_iterators())
    for (const auto face : cell->face_indices())
      if (cell->at_boundary(face))
        {
          const double x = cell->face(face)->center()[0];
          if (std::abs(x) < 1e-12) cell->face(face)->set_boundary_id(10);
          if (std::abs(x-2.) < 1e-12) cell->face(face)->set_boundary_id(11);
        }
  triangulation.refine_global(refinement);
  FESystem<2> fe(FE_SimplexP<2>(1),2);
  DoFHandler<2> dofs(triangulation);
  dofs.distribute_dofs(fe);
  AffineConstraints<double> constraints;
  DoFTools::make_zero_boundary_constraints(dofs,10,constraints);
  constraints.close();
  DynamicSparsityPattern dynamic(dofs.n_dofs());
  DoFTools::make_sparsity_pattern(dofs,dynamic,constraints,false);
  SparsityPattern sparsity;
  sparsity.copy_from(dynamic);
  SparseMatrix<double> matrix(sparsity);
  Vector<double> rhs(dofs.n_dofs()), state(dofs.n_dofs()), residual(dofs.n_dofs());
  const FEValuesExtractors::Vector displacement(0);
  FEValues<2> values(fe,QGaussSimplex<2>(1),update_gradients|update_JxW_values);
  FEFaceValues<2> faces(fe,QGaussSimplex<1>(2),update_values|update_JxW_values);
  const unsigned int n = fe.n_dofs_per_cell();
  FullMatrix<double> local(n,n);
  Vector<double> load(n);
  std::vector<types::global_dof_index> indices(n);
  constexpr double mu = 1./2.6, lambda = 0.3/(1.3*0.4);
  for (const auto &cell : dofs.active_cell_iterators())
    {
      local = 0.;
      load = 0.;
      values.reinit(cell);
      const auto center = cell->center();
      const auto i = std::min(field.cells_x()-1,static_cast<std::size_t>(center[0]*field.cells_x()/2));
      const auto j = std::min(field.cells_y()-1,static_cast<std::size_t>(center[1]*field.cells_y()));
      const double scale = material[j*field.cells_x()+i];
      if (!(scale > 0)) throw std::runtime_error("triangle outside active density map");
      for (unsigned int a = 0; a < n; ++a)
        for (unsigned int b = 0; b < n; ++b)
          {
            const auto ea = values[displacement].symmetric_gradient(a,0);
            const auto eb = values[displacement].symmetric_gradient(b,0);
            local(a,b) += scale*values.JxW(0)*(2*mu*(ea*eb)+lambda*trace(ea)*trace(eb));
          }
      for (const auto face : cell->face_indices())
        if (cell->at_boundary(face) && cell->face(face)->boundary_id() == 11)
          {
            faces.reinit(cell,face);
            for (const auto q : faces.quadrature_point_indices())
              for (unsigned int a = 0; a < n; ++a)
                load(a) -= faces[displacement].value(a,q)[1]*faces.JxW(q);
          }
      cell->get_dof_indices(indices);
      constraints.distribute_local_to_global(local,load,indices,matrix,rhs);
    }
  SparseDirectUMFPACK solver;
  solver.initialize(matrix);
  solver.vmult(state,rhs);
  constraints.distribute(state);
  // The condensed system has identity rows on the clamp.
  matrix.vmult(residual,state);
  residual -= rhs;
  const double relative = residual.l2_norm()/std::max(rhs.l2_norm(),1e-30);
  if (!std::isfinite(relative) || relative > 1e-8)
    throw std::runtime_error("conformal elasticity equilibrium failed");
  return {triangulation.n_active_cells(),dofs.n_dofs(),rhs*state,relative};
}
