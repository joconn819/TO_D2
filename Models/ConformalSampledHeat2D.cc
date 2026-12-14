#include "ConformalSampledHeat2D.hpp"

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

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace topd2::models
{
  using namespace dealii;

  namespace
  {
    std::vector<std::size_t> order_convex_contour(
      const geometry::CutCellDomain2D &domain,
      std::vector<Point<2>> &polygon)
    {
      if (domain.interface_component_count != 1 ||
          domain.closed_interface_component_count != 1 ||
          domain.nonmanifold_interface_vertex_count != 0 ||
          domain.interface_segments.size() < 3 ||
          domain.interface_vertices.size() != domain.interface_segments.size())
        throw std::invalid_argument(
          "conformal sampled heat requires one closed manifold contour");

      std::vector<std::vector<std::size_t>> incident(
        domain.interface_vertices.size());
      for (std::size_t segment = 0;
           segment < domain.interface_segments.size(); ++segment)
        for (const std::size_t vertex :
             domain.interface_segments[segment].vertex_indices)
          incident.at(vertex).push_back(segment);
      for (const auto &segments : incident)
        if (segments.size() != 2)
          throw std::invalid_argument(
            "conformal sampled heat contour is not degree two");

      const std::size_t start_vertex =
        domain.interface_segments.front().vertex_indices[0];
      std::size_t current_vertex = start_vertex;
      std::size_t previous_segment = domain.interface_segments.size();
      std::vector<std::size_t> ordered_vertices;
      std::vector<std::size_t> ordered_segments;
      ordered_vertices.reserve(domain.interface_segments.size());
      ordered_segments.reserve(domain.interface_segments.size());
      do
        {
          ordered_vertices.push_back(current_vertex);
          const auto &options = incident.at(current_vertex);
          const std::size_t segment = options[0] == previous_segment ?
                                        options[1] : options[0];
          if (segment == previous_segment ||
              ordered_segments.size() >= domain.interface_segments.size())
            throw std::invalid_argument(
              "conformal sampled heat contour traversal failed");
          ordered_segments.push_back(segment);
          const auto endpoints =
            domain.interface_segments[segment].vertex_indices;
          current_vertex = endpoints[0] == current_vertex ? endpoints[1] :
                                                           endpoints[0];
          previous_segment = segment;
        }
      while (current_vertex != start_vertex);

      if (ordered_segments.size() != domain.interface_segments.size())
        throw std::invalid_argument(
          "conformal sampled heat contour has disconnected components");

      polygon.clear();
      polygon.reserve(ordered_vertices.size());
      for (const std::size_t vertex : ordered_vertices)
        {
          const auto &point = domain.interface_vertices.at(vertex);
          polygon.emplace_back(point.x, point.y);
        }
      double twice_area = 0.0;
      for (std::size_t i = 0; i < polygon.size(); ++i)
        {
          const auto &a = polygon[i];
          const auto &b = polygon[(i + 1) % polygon.size()];
          twice_area += a[0] * b[1] - b[0] * a[1];
        }
      if (twice_area < 0.0)
        std::reverse(polygon.begin(), polygon.end());
      if (std::abs(twice_area) <= 1e-14)
        throw std::invalid_argument(
          "conformal sampled heat contour has zero polygon area");

      double scale = 1.0;
      for (const auto &point : polygon)
        scale = std::max(scale, std::hypot(point[0], point[1]));
      const double cross_tolerance =
        256.0 * std::numeric_limits<double>::epsilon() * scale * scale;
      for (std::size_t i = 0; i < polygon.size(); ++i)
        {
          const auto &a = polygon[i];
          const auto &b = polygon[(i + 1) % polygon.size()];
          const auto &c = polygon[(i + 2) % polygon.size()];
          const double cross = (b[0] - a[0]) * (c[1] - b[1]) -
                               (b[1] - a[1]) * (c[0] - b[0]);
          if (!(cross > cross_tolerance))
            throw std::invalid_argument(
              "conformal sampled heat currently requires a strictly convex contour");
        }
      return ordered_segments;
    }

    double interpolate_triangle(const Point<2> &p,
                                const std::array<Point<2>, 3> &v,
                                const std::array<double, 3> &u,
                                bool &found)
    {
      const double det = (v[1][0] - v[0][0]) * (v[2][1] - v[0][1]) -
                         (v[2][0] - v[0][0]) * (v[1][1] - v[0][1]);
      const double l1 = ((p[0] - v[0][0]) * (v[2][1] - v[0][1]) -
                         (v[2][0] - v[0][0]) * (p[1] - v[0][1])) / det;
      const double l2 = ((v[1][0] - v[0][0]) * (p[1] - v[0][1]) -
                         (p[0] - v[0][0]) * (v[1][1] - v[0][1])) / det;
      found = l1 >= -1e-11 && l2 >= -1e-11 && l1 + l2 <= 1.0 + 1e-11;
      return (1.0 - l1 - l2) * u[0] + l1 * u[1] + l2 * u[2];
    }
  }

  ConformalSampledHeatResult2D solve_conformal_sampled_heat_2d(
    const geometry::SampledLevelSet2D &level_set,
    const std::vector<double> &active_density,
    const double minimum_density,
    const double minimum_conductivity_ratio,
    const double simp_exponent,
    const unsigned int refinement_level,
    const std::vector<Point<2>> &sample_points,
    const double source)
  {
    if (active_density.empty() ||
        !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density <= 1.0 &&
          std::isfinite(minimum_conductivity_ratio) &&
          minimum_conductivity_ratio > 0.0 &&
          minimum_conductivity_ratio <= 1.0 &&
          std::isfinite(simp_exponent) && simp_exponent > 0.0 &&
          std::isfinite(source) && source > 0.0) ||
        refinement_level > 5)
      throw std::invalid_argument("invalid conformal sampled heat settings");
    const auto domain = geometry::make_cut_cell_domain_2d(level_set, 12);
    if (domain.active_background_cell_indices.size() != active_density.size())
      throw std::invalid_argument(
        "conformal sampled heat density does not match active cells");
    for (const double density : active_density)
      if (!(std::isfinite(density) && density >= 0.0 && density <= 1.0))
        throw std::invalid_argument(
          "conformal sampled heat densities must lie in [0,1]");

    std::vector<Point<2>> polygon;
    const auto ordered_segments = order_convex_contour(domain, polygon);
    const std::size_t refinement_factor =
      std::size_t{1} << (2 * refinement_level);
    constexpr std::size_t maximum_conformal_cells = 300000;
    if (ordered_segments.size() >
        maximum_conformal_cells / refinement_factor)
      throw std::invalid_argument(
        "conformal sampled heat refinement exceeds the 300,000-cell guard");
    Triangulation<2> triangulation;
    std::vector<Point<2>> vertices;
    Point<2> center;
    for (const auto &point : polygon)
      center += point;
    center /= static_cast<double>(polygon.size());
    vertices.push_back(center);
    vertices.insert(vertices.end(), polygon.begin(), polygon.end());
    std::vector<CellData<2>> cells;
    cells.reserve(polygon.size());
    for (std::size_t i = 0; i < polygon.size(); ++i)
      {
        CellData<2> cell(ReferenceCells::Triangle);
        cell.vertices = {0, static_cast<unsigned int>(1 + i),
                         static_cast<unsigned int>(1 + (i + 1) % polygon.size())};
        cells.push_back(std::move(cell));
      }
    triangulation.create_triangulation(vertices, cells, SubCellData());
    triangulation.refine_global(refinement_level);

    const double dx = (level_set.x_max() - level_set.x_min()) /
                      static_cast<double>(level_set.cells_x());
    const double dy = (level_set.y_max() - level_set.y_min()) /
                      static_cast<double>(level_set.cells_y());
    const auto conductivity_at = [&](const Point<2> &point) {
      const double x = (point[0] - level_set.x_min()) / dx;
      const double y = (point[1] - level_set.y_min()) / dy;
      double density = minimum_density;
      if (x >= 0.0 && y >= 0.0 &&
          x < static_cast<double>(level_set.cells_x()) &&
          y < static_cast<double>(level_set.cells_y()))
        {
          const std::size_t i = static_cast<std::size_t>(x);
          const std::size_t j = static_cast<std::size_t>(y);
          const std::size_t active = domain.active_index_by_background_cell[
            j * domain.cells_x + i];
          if (active != std::numeric_limits<std::size_t>::max())
            density = active_density[active];
        }
      return std::pair<double, double>{
        minimum_conductivity_ratio +
          (1.0 - minimum_conductivity_ratio) *
            std::pow(density, simp_exponent), density};
    };

    FE_SimplexP<2> fe(1);
    DoFHandler<2> dofs(triangulation);
    dofs.distribute_dofs(fe);
    AffineConstraints<double> constraints;
    DoFTools::make_zero_boundary_constraints(dofs, constraints);
    constraints.close();
    DynamicSparsityPattern dynamic_pattern(dofs.n_dofs());
    DoFTools::make_sparsity_pattern(dofs, dynamic_pattern, constraints, false);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_pattern);
    SparseMatrix<double> matrix(sparsity);
    Vector<double> rhs(dofs.n_dofs()), state(dofs.n_dofs());
    QGaussSimplex<2> quadrature(4);
    FEValues<2> values(fe, quadrature,
      update_values | update_gradients | update_quadrature_points |
      update_JxW_values);
    std::vector<types::global_dof_index> dof_indices(fe.n_dofs_per_cell());
    for (const auto &cell : dofs.active_cell_iterators())
      {
        values.reinit(cell);
        FullMatrix<double> local_matrix(fe.n_dofs_per_cell(), fe.n_dofs_per_cell());
        Vector<double> local_rhs(fe.n_dofs_per_cell());
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          {
            const double conductivity = conductivity_at(
              values.quadrature_point(q)).first;
            for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
              {
                local_rhs[i] += source * values.shape_value(i, q) *
                                values.JxW(q);
                for (unsigned int j = 0; j < fe.n_dofs_per_cell(); ++j)
                  local_matrix(i, j) += conductivity *
                    (values.shape_grad(i, q) * values.shape_grad(j, q)) *
                    values.JxW(q);
              }
          }
        cell->get_dof_indices(dof_indices);
        constraints.distribute_local_to_global(
          local_matrix, local_rhs, dof_indices, matrix, rhs);
      }
    SparseDirectUMFPACK solver;
    solver.initialize(matrix);
    solver.vmult(state, rhs);
    constraints.distribute(state);

    ConformalSampledHeatResult2D result;
    result.refinement_level = refinement_level;
    result.interface_segments = ordered_segments.size();
    result.active_cells = triangulation.n_active_cells();
    result.degrees_of_freedom = dofs.n_dofs();
    double twice_polygon_area = 0.0;
    for (std::size_t i = 0; i < polygon.size(); ++i)
      {
        const auto &a = polygon[i];
        const auto &b = polygon[(i + 1) % polygon.size()];
        twice_polygon_area += a[0] * b[1] - b[0] * a[1];
        result.perimeter += a.distance(b);
      }
    result.polygon_area = 0.5 * std::abs(twice_polygon_area);
    for (const auto &cell : dofs.active_cell_iterators())
      {
        values.reinit(cell);
        cell->get_dof_indices(dof_indices);
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          {
            const auto [conductivity, density] = conductivity_at(
              values.quadrature_point(q));
            double temperature = 0.0;
            for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
              temperature += values.shape_value(i, q) * state[dof_indices[i]];
            result.mesh_area += values.JxW(q);
            result.generated_heat += source * values.JxW(q);
            result.density_volume_fraction += density * values.JxW(q);
            result.compliance += source * temperature * values.JxW(q);
            (void)conductivity;
          }
      }
    QGauss<1> face_quadrature(4);
    FEFaceValues<2> face_values(fe, face_quadrature,
      update_gradients | update_quadrature_points | update_normal_vectors |
      update_JxW_values);
    for (const auto &cell : dofs.active_cell_iterators())
      for (unsigned int face = 0; face < cell->n_faces(); ++face)
        if (cell->face(face)->at_boundary())
          {
            face_values.reinit(cell, face);
            cell->get_dof_indices(dof_indices);
            for (unsigned int q = 0; q < face_quadrature.size(); ++q)
              {
                double normal_gradient = 0.0;
                const double conductivity = conductivity_at(
                  face_values.quadrature_point(q)).first;
                for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
                  normal_gradient += state[dof_indices[i]] *
                    (face_values.shape_grad(i, q) *
                     face_values.normal_vector(q));
                result.boundary_heat_rate += -conductivity * normal_gradient *
                                             face_values.JxW(q);
              }
          }
    if (!(result.mesh_area > 0.0 && result.generated_heat > 0.0))
      throw std::runtime_error("conformal sampled heat mesh is empty");
    result.density_volume_fraction /= result.mesh_area;
    result.relative_heat_balance = std::abs(
      result.generated_heat - result.boundary_heat_rate) / result.generated_heat;
    Vector<double> residual(dofs.n_dofs());
    matrix.vmult(residual, state);
    residual -= rhs;
    result.relative_algebraic_residual = residual.linfty_norm() /
      std::max(1.0, rhs.linfty_norm());

    for (const auto &point : sample_points)
      {
        double sample = std::numeric_limits<double>::quiet_NaN();
        bool found = false;
        for (const auto &cell : dofs.active_cell_iterators())
          {
            std::array<Point<2>, 3> triangle;
            std::array<double, 3> temperature;
            for (unsigned int i = 0; i < 3; ++i)
              {
                triangle[i] = cell->vertex(i);
                temperature[i] = state[cell->vertex_dof_index(i, 0)];
              }
            bool in_cell = false;
            const double value = interpolate_triangle(
              point, triangle, temperature, in_cell);
            if (in_cell)
              {
                sample = value;
                found = true;
                break;
              }
          }
        if (!found)
          throw std::invalid_argument(
            "sample point lies outside the conformal polygon mesh");
        result.sampled_state.push_back(sample);
      }
    return result;
  }
}
