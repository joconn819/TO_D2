#include "elasticity_interface_conformal.hpp"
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
#include <stdexcept>
#include <vector>

namespace
{
  double solve_plate_mesh(dealii::Triangulation<2> &mesh)
  {
    using namespace dealii;
  for (const auto &cell : mesh.active_cell_iterators())
    for (const auto face : cell->face_indices())
      if (cell->at_boundary(face))
        {
          const double x = cell->face(face)->center()[0];
          if (std::abs(x) < 1e-10) cell->face(face)->set_boundary_id(10);
          if (std::abs(x-2) < 1e-10) cell->face(face)->set_boundary_id(11);
        }
  FESystem<2> fe(FE_SimplexP<2>(1), 2);
  const FEValuesExtractors::Vector displacement(0);
  DoFHandler<2> dofs(mesh);
  dofs.distribute_dofs(fe);
  AffineConstraints<double> constraints;
  DoFTools::make_zero_boundary_constraints(dofs, 10, constraints);
  constraints.close();
  DynamicSparsityPattern dynamic(dofs.n_dofs());
  DoFTools::make_sparsity_pattern(dofs, dynamic, constraints, false);
  SparsityPattern pattern;
  pattern.copy_from(dynamic);
  SparseMatrix<double> matrix(pattern);
  Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs());
  FEValues<2> values(fe, QGaussSimplex<2>(1), update_gradients | update_JxW_values);
  FEFaceValues<2> faces(fe, QGauss<1>(2), update_values | update_JxW_values);
  const unsigned int n = fe.n_dofs_per_cell();
  FullMatrix<double> local(n,n);
  Vector<double> load(n);
  std::vector<types::global_dof_index> indices(n);
  constexpr double mu = 1.0/(2.0*1.3);
  constexpr double lambda = 0.3/(1.3*0.4);
  for (const auto &cell : dofs.active_cell_iterators())
    {
      local = 0;
      load = 0;
      values.reinit(cell);
      for (const auto q : values.quadrature_point_indices())
        for (unsigned int i = 0; i < n; ++i)
          for (unsigned int j = 0; j < n; ++j)
            {
              const auto a = values[displacement].symmetric_gradient(i,q);
              const auto b = values[displacement].symmetric_gradient(j,q);
              local(i,j) += (2*mu*(a*b)+lambda*trace(a)*trace(b))*values.JxW(q);
            }
      for (const auto face : cell->face_indices())
        if (cell->at_boundary(face) && cell->face(face)->boundary_id() == 11)
          {
            faces.reinit(cell, face);
            for (const auto q : faces.quadrature_point_indices())
              for (unsigned int i = 0; i < n; ++i)
                load(i) -= faces[displacement].value(i,q)[1]*faces.JxW(q);
          }
      cell->get_dof_indices(indices);
      constraints.distribute_local_to_global(local, load, indices, matrix, rhs);
    }
  SparseDirectUMFPACK solver;
  solver.initialize(matrix);
  solver.vmult(solution, rhs);
  constraints.distribute(solution);
  return rhs*solution;
  }
}

double conformal_plate_compliance(const topd2::geometry::SampledLevelSet2D &field,
                                  unsigned int angular_count,
                                  unsigned int radial_count)
{
  using namespace dealii;
  constexpr double pi = 3.14159265358979323846;
  if (field.x_min() != 0 || field.x_max() != 2 ||
      field.y_min() != 0 || field.y_max() != 1 ||
      angular_count < 8 || radial_count < 2 || angular_count > 512 || radial_count > 128)
    throw std::invalid_argument("invalid conformal plate settings");
  std::vector<double> angles;
  for (unsigned int k = 0; k < angular_count; ++k)
    angles.push_back(2*pi*k/angular_count);
  for (const double x : {-1.0, 1.0})
    for (const double y : {-0.5, 0.5})
      {
        double angle = std::atan2(y, x);
        if (angle < 0) angle += 2*pi;
        angles.push_back(angle);
      }
  std::sort(angles.begin(), angles.end());
  angles.erase(std::unique(angles.begin(), angles.end(), [](double a, double b) {
    return std::abs(a-b) < 1e-12;
  }), angles.end());
  const std::size_t count = angles.size();
  std::vector<Point<2>> vertices;
  vertices.resize((radial_count+1)*count);
  for (std::size_t k = 0; k < count; ++k)
    {
      const double cx = std::cos(angles[k]), cy = std::sin(angles[k]);
      const double outer = std::min(1.0/std::max(std::abs(cx), 1e-30),
                                    0.5/std::max(std::abs(cy), 1e-30));
      const auto point = [&](double r) {
        return topd2::geometry::Point2D{std::clamp(1+r*cx, 0.0, 2.0),
                                         std::clamp(0.5+r*cy, 0.0, 1.0)};
      };
      if (field.signed_distance(point(0)) <= 0 ||
          field.signed_distance(point(outer)) >= 0)
        throw std::invalid_argument("plate cutout must surround the center");
      double lower = 0, upper = outer;
      for (unsigned int iteration = 0; iteration < 60; ++iteration)
        {
          const double middle = 0.5*(lower+upper);
          if (field.signed_distance(point(middle)) > 0) lower = middle;
          else upper = middle;
        }
      const double inner = 0.5*(lower+upper);
      for (unsigned int r = 0; r <= radial_count; ++r)
        {
          const auto p = point(inner+(outer-inner)*r/radial_count);
          vertices[r*count+k] = Point<2>(p.x, p.y);
        }
    }
  std::vector<CellData<2>> cells;
  for (unsigned int r = 0; r < radial_count; ++r)
    for (std::size_t k = 0; k < count; ++k)
      {
        const auto a = static_cast<unsigned int>(r*count+k);
        const auto b = static_cast<unsigned int>((r+1)*count+k);
        const auto c = static_cast<unsigned int>((r+1)*count+(k+1)%count);
        const auto d = static_cast<unsigned int>(r*count+(k+1)%count);
        CellData<2> first(ReferenceCells::Triangle), second(ReferenceCells::Triangle);
        first.vertices = {a,b,c};
        second.vertices = {a,c,d};
        cells.push_back(first);
        cells.push_back(second);
      }
  Triangulation<2> mesh;
  mesh.create_triangulation(vertices, cells, SubCellData());
  return solve_plate_mesh(mesh);
}

double conformal_plate_cellwise_compliance(
  const topd2::geometry::SampledLevelSet2D &field, unsigned int level)
{
  using namespace dealii;
  if (field.x_min() != 0 || field.x_max() != 2 ||
      field.y_min() != 0 || field.y_max() != 1 || level > 2)
    throw std::invalid_argument("invalid cellwise plate settings");
  const auto cut = topd2::geometry::triangulate_cut_region_2d(field);
  if (cut.triangles.size() > 300000u / (1u << (2*level)))
    throw std::invalid_argument("cellwise plate exceeds 300,000-cell guard");
  std::vector<Point<2>> vertices;
  for (const auto &p : cut.vertices) vertices.emplace_back(p.x, p.y);
  std::vector<CellData<2>> cells;
  for (const auto &t : cut.triangles)
    {
      CellData<2> cell(3);
      for (unsigned int k = 0; k < 3; ++k)
        cell.vertices[k] = static_cast<unsigned int>(t[k]);
      cells.push_back(std::move(cell));
    }
  Triangulation<2> mesh;
  mesh.create_triangulation(vertices, cells, SubCellData());
  mesh.refine_global(level);
  return solve_plate_mesh(mesh);
}
