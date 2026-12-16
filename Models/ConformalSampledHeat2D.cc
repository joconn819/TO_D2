#include "ConformalSampledHeat2D.hpp"
#include "../Geometry/ConformalCutTriangulation2D.hpp"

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
    std::vector<std::size_t> order_star_shaped_contour(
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
      Point<2> center;
      for (const auto &point : polygon)
        center += point;
      center /= static_cast<double>(polygon.size());
      for (std::size_t i = 0; i < polygon.size(); ++i)
        {
          const auto &a = polygon[i];
          const auto &b = polygon[(i + 1) % polygon.size()];
          const double cross = (b[0] - a[0]) * (center[1] - a[1]) -
                               (b[1] - a[1]) * (center[0] - a[0]);
          if (!(cross > cross_tolerance))
            throw std::invalid_argument(
              "conformal sampled heat requires a contour star shaped about its vertex mean");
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

    std::vector<Point<2>> clip_half_plane(
      const std::vector<Point<2>> &polygon, const unsigned int axis,
      const double bound, const bool keep_greater)
    {
      std::vector<Point<2>> clipped;
      if (polygon.empty())
        return clipped;
      const auto inside = [&](const Point<2> &point) {
        return keep_greater ? point[axis] >= bound : point[axis] <= bound;
      };
      Point<2> previous = polygon.back();
      bool previous_inside = inside(previous);
      for (const auto &current : polygon)
        {
          const bool current_inside = inside(current);
          if (current_inside != previous_inside)
            {
              const double fraction =
                (bound - previous[axis]) / (current[axis] - previous[axis]);
              Point<2> intersection = previous + fraction * (current - previous);
              intersection[axis] = bound;
              clipped.push_back(intersection);
            }
          if (current_inside)
            clipped.push_back(current);
          previous = current;
          previous_inside = current_inside;
        }
      return clipped;
    }

    std::vector<Point<2>> clip_to_rectangle(
      const std::array<Point<2>, 3> &triangle,
      const double x_min, const double x_max,
      const double y_min, const double y_max)
    {
      std::vector<Point<2>> polygon{triangle[0], triangle[1], triangle[2]};
      polygon = clip_half_plane(polygon, 0, x_min, true);
      polygon = clip_half_plane(polygon, 0, x_max, false);
      polygon = clip_half_plane(polygon, 1, y_min, true);
      polygon = clip_half_plane(polygon, 1, y_max, false);
      return polygon;
    }

    std::array<double, 3> shape_values_at(
      const Point<2> &point, const std::array<Point<2>, 3> &triangle)
    {
      std::array<double, 3> values{};
      for (unsigned int i = 0; i < 3; ++i)
        {
          std::array<double, 3> basis{};
          basis[i] = 1.0;
          bool inside = false;
          values[i] = interpolate_triangle(point, triangle, basis, inside);
          if (!inside)
            throw std::logic_error(
              "material-piece centroid lies outside its conformal element");
        }
      return values;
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
    const double source,
    const bool cellwise_mesh)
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
    std::size_t segment_count = domain.interface_segments.size();
    const std::size_t refinement_factor =
      std::size_t{1} << (2 * refinement_level);
    constexpr std::size_t maximum_conformal_cells = 300000;
    Triangulation<2> triangulation;
    std::vector<Point<2>> vertices;
    std::vector<CellData<2>> cells;
    if (cellwise_mesh)
      {
        for (std::size_t i = 0; i < level_set.nx(); ++i)
          if (level_set.sample(i, 0) <= 0 || level_set.sample(i, level_set.ny()-1) <= 0)
            throw std::invalid_argument("cellwise conformal heat requires interior contours");
        for (std::size_t j = 0; j < level_set.ny(); ++j)
          if (level_set.sample(0, j) <= 0 || level_set.sample(level_set.nx()-1, j) <= 0)
            throw std::invalid_argument("cellwise conformal heat requires interior contours");
        const auto mesh = geometry::triangulate_cut_region_2d(level_set);
        for (const auto &p : mesh.vertices) vertices.emplace_back(p.x, p.y);
        for (const auto &t : mesh.triangles)
          {
            CellData<2> cell(3);
            for (unsigned int k = 0; k < 3; ++k)
              cell.vertices[k] = static_cast<unsigned int>(t[k]);
            cells.push_back(std::move(cell));
          }
      }
    else
      {
        order_star_shaped_contour(domain, polygon);
        Point<2> center;
        for (const auto &point : polygon) center += point;
        center /= static_cast<double>(polygon.size());
        vertices.push_back(center);
        vertices.insert(vertices.end(), polygon.begin(), polygon.end());
        cells.reserve(polygon.size());
        for (std::size_t i = 0; i < polygon.size(); ++i)
          {
            CellData<2> cell(ReferenceCells::Triangle);
            cell.vertices = {0, static_cast<unsigned int>(1 + i),
                             static_cast<unsigned int>(1 + (i + 1) % polygon.size())};
            cells.push_back(std::move(cell));
          }
      }
    if (cells.size() > maximum_conformal_cells / refinement_factor)
      throw std::invalid_argument("conformal sampled heat refinement exceeds the 300,000-cell guard");
    triangulation.create_triangulation(vertices, cells, SubCellData());
    triangulation.refine_global(refinement_level);

    const double dx = (level_set.x_max() - level_set.x_min()) /
                      static_cast<double>(level_set.cells_x());
    const double dy = (level_set.y_max() - level_set.y_min()) /
                      static_cast<double>(level_set.cells_y());
    const auto density_at_background_cell = [&](const std::size_t i,
                                                 const std::size_t j) {
      const std::size_t active = domain.active_index_by_background_cell[
        j * domain.cells_x + i];
      return active == std::numeric_limits<std::size_t>::max() ?
        minimum_density : active_density[active];
    };
    const auto conductivity_from_density = [&](const double density) {
      return minimum_conductivity_ratio +
        (1.0 - minimum_conductivity_ratio) * std::pow(density, simp_exponent);
    };
    const auto for_each_material_piece = [&](
      const std::array<Point<2>, 3> &triangle, const auto &visitor) {
      const double x_low = std::min({triangle[0][0], triangle[1][0],
                                     triangle[2][0]});
      const double x_high = std::max({triangle[0][0], triangle[1][0],
                                      triangle[2][0]});
      const double y_low = std::min({triangle[0][1], triangle[1][1],
                                     triangle[2][1]});
      const double y_high = std::max({triangle[0][1], triangle[1][1],
                                      triangle[2][1]});
      const auto cell_index = [](const double coordinate, const double minimum,
                                 const double spacing,
                                 const std::size_t count) {
        const double scaled = (coordinate - minimum) / spacing;
        const long long raw = static_cast<long long>(std::floor(scaled));
        return static_cast<std::size_t>(std::clamp<long long>(
          raw, 0, static_cast<long long>(count) - 1));
      };
      const std::size_t i_min = cell_index(
        x_low, level_set.x_min(), dx, level_set.cells_x());
      const std::size_t i_max = cell_index(
        x_high, level_set.x_min(), dx, level_set.cells_x());
      const std::size_t j_min = cell_index(
        y_low, level_set.y_min(), dy, level_set.cells_y());
      const std::size_t j_max = cell_index(
        y_high, level_set.y_min(), dy, level_set.cells_y());
      for (std::size_t j = j_min; j <= j_max; ++j)
        for (std::size_t i = i_min; i <= i_max; ++i)
          {
            const auto clipped = clip_to_rectangle(
              triangle, level_set.x_min() + static_cast<double>(i) * dx,
              level_set.x_min() + static_cast<double>(i + 1) * dx,
              level_set.y_min() + static_cast<double>(j) * dy,
              level_set.y_min() + static_cast<double>(j + 1) * dy);
            if (clipped.size() < 3)
              continue;
            const double density = density_at_background_cell(i, j);
            const double conductivity = conductivity_from_density(density);
            for (std::size_t vertex = 1; vertex + 1 < clipped.size(); ++vertex)
              {
                const Point<2> &a = clipped[0];
                const Point<2> &b = clipped[vertex];
                const Point<2> &c = clipped[vertex + 1];
                const double twice_area =
                  (b[0] - a[0]) * (c[1] - a[1]) -
                  (b[1] - a[1]) * (c[0] - a[0]);
                const double area = 0.5 * std::abs(twice_area);
                if (area <= 128.0 * std::numeric_limits<double>::epsilon() *
                              dx * dy)
                  continue;
                const Point<2> centroid = (a + b + c) / 3.0;
                visitor(area, centroid, density, conductivity);
              }
          }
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
    QGaussSimplex<2> gradient_quadrature(1);
    FEValues<2> values(fe, gradient_quadrature, update_gradients);
    std::vector<types::global_dof_index> dof_indices(fe.n_dofs_per_cell());
    for (const auto &cell : dofs.active_cell_iterators())
      {
        values.reinit(cell);
        FullMatrix<double> local_matrix(fe.n_dofs_per_cell(), fe.n_dofs_per_cell());
        Vector<double> local_rhs(fe.n_dofs_per_cell());
        std::array<Point<2>, 3> triangle;
        for (unsigned int i = 0; i < 3; ++i)
          triangle[i] = cell->vertex(i);
        for_each_material_piece(triangle,
          [&](const double area, const Point<2> &centroid,
              const double, const double conductivity) {
            const auto shape = shape_values_at(centroid, triangle);
            for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
              {
                local_rhs[i] += source * shape[i] * area;
                for (unsigned int j = 0; j < fe.n_dofs_per_cell(); ++j)
                  local_matrix(i, j) += conductivity * area *
                    (values.shape_grad(i, 0) * values.shape_grad(j, 0));
              }
          });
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
    result.interface_segments = segment_count;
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
    if (cellwise_mesh)
      {
        for (const auto &segment : domain.interface_segments)
          {
            const auto &a = segment.geometry.start, &b = segment.geometry.end;
            result.polygon_area += 0.5 * (a.x*b.y-b.x*a.y);
            result.perimeter += segment.geometry.length;
          }
        result.polygon_area = std::abs(result.polygon_area);
      }
    for (const auto &cell : dofs.active_cell_iterators())
      {
        values.reinit(cell);
        cell->get_dof_indices(dof_indices);
        std::array<Point<2>, 3> triangle;
        for (unsigned int i = 0; i < 3; ++i)
          triangle[i] = cell->vertex(i);
        for_each_material_piece(triangle,
          [&](const double area, const Point<2> &centroid,
              const double density, const double) {
            const auto shape = shape_values_at(centroid, triangle);
            double temperature = 0.0;
            for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
              temperature += shape[i] * state[dof_indices[i]];
            result.mesh_area += area;
            result.generated_heat += source * area;
            result.density_volume_fraction += density * area;
            result.compliance += source * temperature * area;
          });
      }
    QGauss<1> face_quadrature(1);
    FEFaceValues<2> face_values(fe, face_quadrature,
      update_gradients | update_normal_vectors);
    for (const auto &cell : dofs.active_cell_iterators())
      for (unsigned int face = 0; face < cell->n_faces(); ++face)
        if (cell->face(face)->at_boundary())
          {
            face_values.reinit(cell, face);
            cell->get_dof_indices(dof_indices);
            const Point<2> endpoint0 = cell->face(face)->vertex(0);
            const Point<2> endpoint1 = cell->face(face)->vertex(1);
            const double face_length = endpoint0.distance(endpoint1);
            double normal_gradient = 0.0;
            for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
              normal_gradient += state[dof_indices[i]] *
                (face_values.shape_grad(i, 0) * face_values.normal_vector(0));
            std::vector<double> breakpoints{0.0, 1.0};
            const auto add_grid_intersections = [&](
              const unsigned int axis, const double minimum,
              const double spacing, const std::size_t count) {
              const double delta = endpoint1[axis] - endpoint0[axis];
              if (std::abs(delta) <= 32.0 *
                  std::numeric_limits<double>::epsilon())
                return;
              const double low = std::min(endpoint0[axis], endpoint1[axis]);
              const double high = std::max(endpoint0[axis], endpoint1[axis]);
              const long long first = static_cast<long long>(std::ceil(
                (low - minimum) / spacing));
              const long long last = static_cast<long long>(std::floor(
                (high - minimum) / spacing));
              for (long long line = std::max(1LL, first);
                   line <= std::min(static_cast<long long>(count) - 1, last);
                   ++line)
                {
                  const double coordinate = minimum +
                    static_cast<double>(line) * spacing;
                  const double fraction =
                    (coordinate - endpoint0[axis]) / delta;
                  if (fraction > 1e-12 && fraction < 1.0 - 1e-12)
                    breakpoints.push_back(fraction);
                }
            };
            add_grid_intersections(0, level_set.x_min(), dx,
                                   level_set.cells_x());
            add_grid_intersections(1, level_set.y_min(), dy,
                                   level_set.cells_y());
            std::sort(breakpoints.begin(), breakpoints.end());
            breakpoints.erase(std::unique(breakpoints.begin(), breakpoints.end(),
              [](const double a, const double b) {
                return std::abs(a - b) <= 1e-12;
              }), breakpoints.end());
            for (std::size_t interval = 0;
                 interval + 1 < breakpoints.size(); ++interval)
              {
                const double begin = breakpoints[interval];
                const double end = breakpoints[interval + 1];
                const double midpoint = 0.5 * (begin + end);
                const Point<2> point = endpoint0 +
                  midpoint * (endpoint1 - endpoint0);
                const auto cell_index = [](const double coordinate,
                                           const double minimum,
                                           const double spacing,
                                           const std::size_t count) {
                  const long long raw = static_cast<long long>(
                    std::floor((coordinate - minimum) / spacing));
                  return static_cast<std::size_t>(std::clamp<long long>(
                    raw, 0, static_cast<long long>(count) - 1));
                };
                const std::size_t i = cell_index(
                  point[0], level_set.x_min(), dx, level_set.cells_x());
                const std::size_t j = cell_index(
                  point[1], level_set.y_min(), dy, level_set.cells_y());
                const double density = density_at_background_cell(i, j);
                result.boundary_heat_rate +=
                  -conductivity_from_density(density) * normal_gradient *
                  face_length * (end - begin);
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
