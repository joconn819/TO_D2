#include "ConformalEllipseHeat2D.hpp"

#include "../Geometry/CutCellDomain2D.hpp"

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/cell_data.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/vector_tools.h>

#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>

namespace topd2::models
{
  using namespace dealii;
  namespace
  {
    constexpr double cx = 0.12, cy = -0.08, a = 0.72, b = 0.43;
    constexpr double kappa = 0.02 + (1.0 - 0.02) * 0.65 * 0.65 * 0.65;
    constexpr double pi = 3.14159265358979323846;

    class Zero final : public Function<2>
    {
    public:
      double value(const Point<2> &, const unsigned int = 0) const override
      {
        return 0.0;
      }
    };
  }

  static ConformalEllipseHeatResult2D solve_conformal_ellipse_heat_impl(
    const unsigned int nr,
    const unsigned int nt,
    const std::vector<Point<2>> &points,
    const std::function<double(const Point<2> &)> &conductivity_at,
    const std::function<double(const Point<2> &)> &density_at,
    const unsigned int quadrature_order)
  {
    if (nr < 1 || nt < 3)
      throw std::invalid_argument("ellipse mesh needs nr>=1 and nt>=3");
    Triangulation<2> tria;
    std::vector<Point<2>> vertices;
    vertices.emplace_back(cx, cy);
    for (unsigned int r = 1; r <= nr; ++r)
      {
        const double s = static_cast<double>(r) / nr;
        for (unsigned int t = 0; t < nt; ++t)
          {
            const double theta = 2.0 * pi * t / nt;
            vertices.emplace_back(cx + a * s * std::cos(theta),
                                  cy + b * s * std::sin(theta));
          }
      }
    auto ring = [nt](unsigned int r, unsigned int t) {
      return 1 + (r - 1) * nt + (t % nt);
    };
    std::vector<CellData<2>> cells;
    for (unsigned int t = 0; t < nt; ++t)
      {
        CellData<2> c(ReferenceCells::Triangle);
        c.vertices = {0, ring(1, t), ring(1, t + 1)};
        cells.push_back(c);
      }
    for (unsigned int r = 2; r <= nr; ++r)
      for (unsigned int t = 0; t < nt; ++t)
        {
          const unsigned int i0 = ring(r - 1, t), i1 = ring(r - 1, t + 1);
          const unsigned int o0 = ring(r, t), o1 = ring(r, t + 1);
          CellData<2> c1(ReferenceCells::Triangle), c2(ReferenceCells::Triangle);
          c1.vertices = {i0, o0, o1};
          c2.vertices = {i0, o1, i1};
          cells.push_back(c1);
          cells.push_back(c2);
        }
    tria.create_triangulation(vertices, cells, SubCellData());
    FE_SimplexP<2> fe(1);
    DoFHandler<2> dofs(tria);
    dofs.distribute_dofs(fe);
    AffineConstraints<double> constraints;
    DoFTools::make_zero_boundary_constraints(dofs, constraints);
    constraints.close();
    DynamicSparsityPattern dsp(dofs.n_dofs());
    DoFTools::make_sparsity_pattern(dofs, dsp, constraints, false);
    SparsityPattern sparsity;
    sparsity.copy_from(dsp);
    SparseMatrix<double> matrix(sparsity);
    Vector<double> rhs(dofs.n_dofs()), state(dofs.n_dofs());
    QGaussSimplex<2> quad(quadrature_order);
    FEValues<2> fe_values(fe, quad,
      update_values | update_gradients | update_quadrature_points | update_JxW_values);
    std::vector<types::global_dof_index> indices(fe.n_dofs_per_cell());
    for (const auto &cell : dofs.active_cell_iterators())
      {
        fe_values.reinit(cell);
        FullMatrix<double> local(fe.n_dofs_per_cell(), fe.n_dofs_per_cell());
        Vector<double> local_rhs(fe.n_dofs_per_cell());
        for (unsigned int q = 0; q < quad.size(); ++q)
          for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
            {
              local_rhs[i] += 4.0 * fe_values.shape_value(i, q) * fe_values.JxW(q);
              for (unsigned int j = 0; j < fe.n_dofs_per_cell(); ++j)
                local(i,j) += conductivity_at(fe_values.quadrature_point(q)) *
                  (fe_values.shape_grad(i,q) * fe_values.shape_grad(j,q)) *
                  fe_values.JxW(q);
            }
        cell->get_dof_indices(indices);
        constraints.distribute_local_to_global(local, local_rhs, indices, matrix, rhs);
      }
    SparseDirectUMFPACK solver;
    solver.initialize(matrix);
    solver.vmult(state, rhs);
    constraints.distribute(state);

    ConformalEllipseHeatResult2D out;
    out.radial_cells = nr;
    out.angular_cells = nt;
    out.degrees_of_freedom = dofs.n_dofs();
    // Balance the boundary flux against the same polygonal domain used by
    // this mesh. The analytic ellipse area differs from the straight-sided
    // radial mesh area and would make this a geometry-error diagnostic rather
    // than a discrete heat-balance check.
    out.generated_heat = 0.0;
    double density_volume = 0.0;
    for (const auto &cell : dofs.active_cell_iterators())
      {
        fe_values.reinit(cell);
        for (unsigned int q = 0; q < quad.size(); ++q)
          {
            out.area += fe_values.JxW(q);
            out.generated_heat += 4.0 * fe_values.JxW(q);
            density_volume += density_at(fe_values.quadrature_point(q)) *
                              fe_values.JxW(q);
            cell->get_dof_indices(indices);
            out.compliance += 4.0 * fe_values.shape_value(0,q) * state[indices[0]] * fe_values.JxW(q);
            for (unsigned int i = 1; i < fe.n_dofs_per_cell(); ++i)
              out.compliance += 4.0 * fe_values.shape_value(i,q) * state[indices[i]] * fe_values.JxW(q);
          }
      }
    QGauss<1> face_quad(quadrature_order);
    FEFaceValues<2> face_values(fe, face_quad,
      update_gradients | update_quadrature_points | update_normal_vectors |
      update_JxW_values);
    for (const auto &cell : dofs.active_cell_iterators())
      for (unsigned int f = 0; f < cell->n_faces(); ++f)
        if (cell->face(f)->at_boundary())
          {
            face_values.reinit(cell, f);
            cell->get_dof_indices(indices);
            for (unsigned int q = 0; q < face_quad.size(); ++q)
              {
                out.perimeter += face_values.JxW(q);
                const double face_conductivity =
                  conductivity_at(face_values.quadrature_point(q));
                out.boundary_heat_rate += -face_conductivity *
                  (face_values.shape_grad(0,q) * face_values.normal_vector(q)) *
                  state[indices[0]] * face_values.JxW(q);
                for (unsigned int i = 1; i < fe.n_dofs_per_cell(); ++i)
                  out.boundary_heat_rate += -face_conductivity *
                    (face_values.shape_grad(i,q) * face_values.normal_vector(q)) *
                    state[indices[i]] * face_values.JxW(q);
              }
          }
    out.density_volume_fraction = density_volume / out.area;
    out.relative_heat_balance = std::abs(out.generated_heat - out.boundary_heat_rate) / out.generated_heat;
    Vector<double> residual(dofs.n_dofs());
    matrix.vmult(residual, state);
    residual -= rhs;
    out.relative_algebraic_residual = residual.linfty_norm() / std::max(1.0, rhs.linfty_norm());
    for (const auto &p : points)
      {
        double value = 0.0;
        bool found = false;
        for (const auto &cell : dofs.active_cell_iterators())
          {
              std::vector<Point<2>> v(3);
              for (unsigned int i = 0; i < 3; ++i) v[i] = cell->vertex(i);
              const double det = (v[1][0]-v[0][0])*(v[2][1]-v[0][1])-(v[2][0]-v[0][0])*(v[1][1]-v[0][1]);
              const double l1 = ((p[0]-v[0][0])*(v[2][1]-v[0][1])-(v[2][0]-v[0][0])*(p[1]-v[0][1]))/det;
              const double l2 = ((v[1][0]-v[0][0])*(p[1]-v[0][1])-(p[0]-v[0][0])*(v[1][1]-v[0][1]))/det;
              if (l1 < -1e-10 || l2 < -1e-10 || l1+l2 > 1.0+1e-10)
                continue;
              value = (1-l1-l2)*state[cell->vertex_dof_index(0,0)] + l1*state[cell->vertex_dof_index(1,0)] + l2*state[cell->vertex_dof_index(2,0)];
              found = true; break;
            }
        out.sampled_state.push_back(found ? value : std::numeric_limits<double>::quiet_NaN());
      }
    return out;
  }

  ConformalEllipseHeatResult2D solve_conformal_ellipse_heat_2d(
    const unsigned int nr,
    const unsigned int nt,
    const std::vector<Point<2>> &points)
  {
    return solve_conformal_ellipse_heat_impl(
      nr, nt, points,
      [](const Point<2> &) { return kappa; },
      [](const Point<2> &) { return 0.65; }, 2);
  }

  ConformalEllipseHeatResult2D solve_conformal_ellipse_heat_2d(
    const unsigned int nr,
    const unsigned int nt,
    const std::vector<Point<2>> &points,
    const geometry::SampledLevelSet2D &density_grid,
    const std::vector<double> &active_density,
    const double minimum_conductivity_ratio,
    const double simp_exponent,
    const double minimum_density,
    const ConformalDensityTransfer2D transfer)
  {
    if (active_density.empty() ||
        !(std::isfinite(minimum_conductivity_ratio) &&
          minimum_conductivity_ratio > 0.0 &&
          minimum_conductivity_ratio < 1.0 &&
          std::isfinite(simp_exponent) && simp_exponent > 0.0 &&
          std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density <= 1.0))
      throw std::invalid_argument("invalid conformal density reanalysis data");
    const auto descriptor = topd2::geometry::make_cut_cell_domain_2d(
      density_grid, 12);
    if (descriptor.active_background_cell_indices.size() !=
        active_density.size())
      throw std::invalid_argument(
        "conformal reanalysis density size does not match active cut cells");

    struct ActiveCell
    {
      Point<2> center;
      double density;
    };
    const double dx = (density_grid.x_max() - density_grid.x_min()) /
                      static_cast<double>(density_grid.cells_x());
    const double dy = (density_grid.y_max() - density_grid.y_min()) /
                      static_cast<double>(density_grid.cells_y());
    std::vector<ActiveCell> cells;
    cells.reserve(active_density.size());
    for (std::size_t active = 0; active < active_density.size(); ++active)
      {
        const double rho = active_density[active];
        if (!(std::isfinite(rho) && rho >= 0.0 && rho <= 1.0))
          throw std::invalid_argument(
            "conformal reanalysis density must lie in [0,1]");
        const std::size_t background =
          descriptor.active_background_cell_indices[active];
        const std::size_t i = background % density_grid.cells_x();
        const std::size_t j = background / density_grid.cells_x();
        cells.push_back({Point<2>{
                           density_grid.x_min() +
                             (static_cast<double>(i) + 0.5) * dx,
                           density_grid.y_min() +
                             (static_cast<double>(j) + 0.5) * dy},
                         rho});
      }
    const auto nearest_density = [cells](const Point<2> &point) {
      const ActiveCell *nearest = nullptr;
      double minimum_distance = std::numeric_limits<double>::infinity();
      for (const auto &cell : cells)
        {
          const double distance =
            std::hypot(point[0] - cell.center[0], point[1] - cell.center[1]);
          if (distance < minimum_distance)
            {
              minimum_distance = distance;
              nearest = &cell;
            }
        }
      return nearest->density;
    };
    const auto cellwise_density = [active_index =
                                     descriptor.active_index_by_background_cell,
                                   active_density,
                                   x_min = density_grid.x_min(),
                                   y_min = density_grid.y_min(), dx, dy,
                                   cells_x = density_grid.cells_x(),
                                   cells_y = density_grid.cells_y(),
                                   minimum_density](
                                    const Point<2> &point) {
      const double x_coordinate = (point[0] - x_min) / dx;
      const double y_coordinate = (point[1] - y_min) / dy;
      if (!(x_coordinate >= 0.0 && y_coordinate >= 0.0 &&
            x_coordinate < static_cast<double>(cells_x) &&
            y_coordinate < static_cast<double>(cells_y)))
        return minimum_density;
      const std::size_t i = static_cast<std::size_t>(x_coordinate);
      const std::size_t j = static_cast<std::size_t>(y_coordinate);
      const std::size_t active = active_index[j * cells_x + i];
      if (active == std::numeric_limits<std::size_t>::max())
        return minimum_density;
      return active_density[active];
    };
    const auto density_at = [nearest_density, cellwise_density, transfer](
                              const Point<2> &point) {
      return transfer ==
               ConformalDensityTransfer2D::containing_background_cell ?
               cellwise_density(point) : nearest_density(point);
    };
    const auto conductivity = [=](const Point<2> &point) {
      return minimum_conductivity_ratio +
             (1.0 - minimum_conductivity_ratio) *
               std::pow(density_at(point), simp_exponent);
    };
    return solve_conformal_ellipse_heat_impl(
      nr, nt, points, conductivity, density_at, 4);
  }
}
