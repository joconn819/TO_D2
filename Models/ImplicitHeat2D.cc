#include "ImplicitHeat2D.hpp"

#include "../Geometry/CutCellDomain2D.hpp"

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/table.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_interface_values.h>
#include <deal.II/fe/fe_nothing.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/fe/fe_update_flags.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/filtered_iterator.h>
#include <deal.II/grid/tria.h>
#include <deal.II/hp/fe_collection.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/non_matching/fe_immersed_values.h>
#include <deal.II/non_matching/fe_values.h>
#include <deal.II/non_matching/mesh_classifier.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace topd2::models
{
  namespace
  {
    using namespace dealii;

    class SampledLevelSetFunction final : public Function<2>
    {
    public:
      explicit SampledLevelSetFunction(
        const geometry::SampledLevelSet2D &level_set)
        : level_set(level_set)
      {}

      double value(const Point<2> &point,
                   const unsigned int component = 0) const override
      {
        AssertIndexRange(component, 1);
        return level_set.signed_distance({point[0], point[1]});
      }

    private:
      const geometry::SampledLevelSet2D &level_set;
    };

    constexpr unsigned int q1_index = 0;
    constexpr unsigned int nothing_index = 1;
  }

  namespace
  {
    ImplicitHeatCircleResult2D solve_implicit_heat_field_2d(
      const geometry::SampledLevelSet2D &sampled_level_set,
      const double nitsche_penalty,
      const double ghost_penalty,
      const geometry::Point2D exact_center,
      const double exact_constant,
      const unsigned int dirichlet_boundary_tag,
      const double solution_offset,
      const double source_value,
      const std::vector<double> &source_nodal_values,
      const std::vector<unsigned int> &dirichlet_box_boundary_tags,
      const std::vector<std::pair<unsigned int, double>> &
        dirichlet_box_boundary_values,
      const std::vector<std::pair<unsigned int, std::vector<double>>> &
        dirichlet_box_boundary_nodal_values,
      const std::vector<double> *active_density = nullptr,
      const double minimum_density = 0.0,
      const double minimum_conductivity_ratio = 0.0,
      const double simp_exponent = 0.0,
      const bool homogeneous_dirichlet = false,
      const bool solve_state = true,
      const ImplicitHeatPreconditioner2D preconditioner_kind =
        ImplicitHeatPreconditioner2D::ssor,
      const double ssor_omega = 1.4,
      const unsigned int chebyshev_degree = 3,
      const unsigned int cut_quadrature_order = 2)
    {
      using namespace dealii;
      if (cut_quadrature_order < 2 || cut_quadrature_order > 8 ||
          !(std::isfinite(nitsche_penalty) && nitsche_penalty > 0.0) ||
          !(std::isfinite(ghost_penalty) && ghost_penalty >= 0.0) ||
          !std::isfinite(exact_center.x) || !std::isfinite(exact_center.y) ||
          !std::isfinite(exact_constant) || !std::isfinite(solution_offset) ||
          !(std::isfinite(source_value) && source_value > 0.0) ||
          dirichlet_boundary_tag !=
            geometry::implicit_interface_boundary_tag_2d)
        throw std::invalid_argument("invalid sampled implicit heat options");
      const std::set<unsigned int> known_box_tags{
        implicit_heat_box_x_min_tag_2d,
        implicit_heat_box_x_max_tag_2d,
        implicit_heat_box_y_min_tag_2d,
        implicit_heat_box_y_max_tag_2d};
      const std::set<unsigned int> selected_box_tags(
        dirichlet_box_boundary_tags.begin(),
        dirichlet_box_boundary_tags.end());
      if (selected_box_tags.size() != dirichlet_box_boundary_tags.size())
        throw std::invalid_argument(
          "duplicate exterior Dirichlet boundary tag");
      for (const unsigned int tag : selected_box_tags)
        if (known_box_tags.count(tag) == 0)
          throw std::invalid_argument(
            "unknown exterior box boundary tag");
      const auto interpolate_nodal_field = [&](const std::vector<double> &field,
                                               const Point<2> &point) {
        const double gx = (point[0] - sampled_level_set.x_min()) *
          sampled_level_set.cells_x() /
          (sampled_level_set.x_max() - sampled_level_set.x_min());
        const double gy = (point[1] - sampled_level_set.y_min()) *
          sampled_level_set.cells_y() /
          (sampled_level_set.y_max() - sampled_level_set.y_min());
        const std::size_t i = std::min<std::size_t>(
          static_cast<std::size_t>(std::max(0.0, std::floor(gx))),
          sampled_level_set.cells_x() - 1);
        const std::size_t j = std::min<std::size_t>(
          static_cast<std::size_t>(std::max(0.0, std::floor(gy))),
          sampled_level_set.cells_y() - 1);
        const double tx = std::clamp(gx - static_cast<double>(i), 0.0, 1.0);
        const double ty = std::clamp(gy - static_cast<double>(j), 0.0, 1.0);
        const std::size_t nx = sampled_level_set.nx();
        const double lower = (1.0 - tx) * field[j * nx + i] +
                             tx * field[j * nx + i + 1];
        const double upper = (1.0 - tx) * field[(j + 1) * nx + i] +
                             tx * field[(j + 1) * nx + i + 1];
        return (1.0 - ty) * lower + ty * upper;
      };
      std::map<unsigned int, double> box_boundary_values;
      for (const auto &[tag, value] : dirichlet_box_boundary_values)
        if (selected_box_tags.count(tag) == 0 || !std::isfinite(value) ||
            !box_boundary_values.emplace(tag, value).second)
          throw std::invalid_argument(
            "exterior Dirichlet values must be finite, unique, and selected");
      std::map<unsigned int, const std::vector<double> *>
        box_boundary_nodal_values;
      for (const auto &[tag, values] : dirichlet_box_boundary_nodal_values)
        {
          if (selected_box_tags.count(tag) == 0 ||
              box_boundary_values.count(tag) != 0 ||
              values.size() != sampled_level_set.nx() * sampled_level_set.ny() ||
              !box_boundary_nodal_values.emplace(tag, &values).second)
            throw std::invalid_argument(
              "exterior temperature maps must be unique, selected, and match the level-set grid");
          for (const double value : values)
            if (!std::isfinite(value))
              throw std::invalid_argument(
                "exterior temperature map values must be finite");
        }
      if (!source_nodal_values.empty())
        {
          if (source_nodal_values.size() !=
              sampled_level_set.nx() * sampled_level_set.ny())
            throw std::invalid_argument(
              "sampled heat source map dimensions do not match the level-set grid");
          for (const double value : source_nodal_values)
            if (!(std::isfinite(value) && value >= 0.0))
              throw std::invalid_argument(
                "sampled heat source values must be finite and nonnegative");
        }
      const auto source_at = [&](const Point<2> &point) {
        if (source_nodal_values.empty())
          return source_value;
        return interpolate_nodal_field(source_nodal_values, point);
      };
      const auto exterior_boundary_value = [&](const unsigned int tag,
                                               const Point<2> &point) {
        const auto specified = box_boundary_values.find(tag);
        if (specified != box_boundary_values.end())
          return specified->second;
        const auto sampled = box_boundary_nodal_values.find(tag);
        if (sampled != box_boundary_nodal_values.end())
          return interpolate_nodal_field(*sampled->second, point);
        return homogeneous_dirichlet ? 0.0 :
          exact_constant + solution_offset -
          (point[0] - exact_center.x) * (point[0] - exact_center.x) -
          (point[1] - exact_center.y) * (point[1] - exact_center.y);
      };
      if (sampled_level_set.cells_x() >
            std::numeric_limits<unsigned int>::max() ||
          sampled_level_set.cells_y() >
            std::numeric_limits<unsigned int>::max())
        throw std::invalid_argument("sampled implicit heat grid is too large");

      Triangulation<2> triangulation;
      GridGenerator::subdivided_hyper_rectangle(
        triangulation,
        {static_cast<unsigned int>(sampled_level_set.cells_x()),
         static_cast<unsigned int>(sampled_level_set.cells_y())},
        Point<2>(sampled_level_set.x_min(), sampled_level_set.y_min()),
        Point<2>(sampled_level_set.x_max(), sampled_level_set.y_max()));

      const double boundary_tolerance =
        64.0 * std::numeric_limits<double>::epsilon() *
        std::max({1.0,
                  std::abs(sampled_level_set.x_min()),
                  std::abs(sampled_level_set.x_max()),
                  std::abs(sampled_level_set.y_min()),
                  std::abs(sampled_level_set.y_max())});
      for (const auto &cell : triangulation.active_cell_iterators())
        for (const unsigned int face : cell->face_indices())
          if (cell->at_boundary(face))
            {
              const Point<2> center = cell->face(face)->center();
              if (std::abs(center[0] - sampled_level_set.x_min()) <=
                  boundary_tolerance)
                cell->face(face)->set_boundary_id(
                  implicit_heat_box_x_min_tag_2d);
              else if (std::abs(center[0] - sampled_level_set.x_max()) <=
                       boundary_tolerance)
                cell->face(face)->set_boundary_id(
                  implicit_heat_box_x_max_tag_2d);
              else if (std::abs(center[1] - sampled_level_set.y_min()) <=
                       boundary_tolerance)
                cell->face(face)->set_boundary_id(
                  implicit_heat_box_y_min_tag_2d);
              else if (std::abs(center[1] - sampled_level_set.y_max()) <=
                       boundary_tolerance)
                cell->face(face)->set_boundary_id(
                  implicit_heat_box_y_max_tag_2d);
              else
                throw std::runtime_error(
                  "could not assign an exterior box boundary tag");
            }

      FE_Q<2> level_set_element(1);
      DoFHandler<2> level_set_dof_handler(triangulation);
      level_set_dof_handler.distribute_dofs(level_set_element);
      Vector<double> level_set(level_set_dof_handler.n_dofs());
      const SampledLevelSetFunction signed_distance(sampled_level_set);
      VectorTools::interpolate(level_set_dof_handler,
                               signed_distance,
                               level_set);
      NonMatching::MeshClassifier<2> mesh_classifier(
        level_set_dof_handler, level_set);
      mesh_classifier.reclassify();

      hp::FECollection<2> finite_elements;
      finite_elements.push_back(FE_Q<2>(1));
      finite_elements.push_back(FE_Nothing<2>());
      DoFHandler<2> dof_handler(triangulation);

      ImplicitHeatCircleResult2D result;
      result.background_cells = triangulation.n_active_cells();
      result.implicit_boundary_tag =
        geometry::implicit_interface_boundary_tag_2d;
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          const auto location =
            mesh_classifier.location_to_level_set(cell);
          if (location == NonMatching::LocationToLevelSet::outside)
            cell->set_active_fe_index(nothing_index);
          else
            {
              cell->set_active_fe_index(q1_index);
              ++result.active_cells;
              if (location == NonMatching::LocationToLevelSet::intersected)
                ++result.intersected_cells;
            }
        }

      // The geometry preview and deal.II classifier must agree cell by cell.
      const auto domain_preview =
        geometry::make_cut_cell_domain_2d(sampled_level_set, 12);
      if (domain_preview.active_background_cell_indices.size() !=
          result.active_cells)
        throw std::runtime_error(
          "cut-cell preview and deal.II active-cell classifications disagree");
      bool selected_tag_found = false;
      for (const auto &segment : domain_preview.interface_segments)
        selected_tag_found = selected_tag_found ||
                             segment.boundary_tag == dirichlet_boundary_tag;
      if (!selected_tag_found)
        throw std::invalid_argument(
          "selected Dirichlet tag is absent from the sampled interface");
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          const auto index = cell->active_cell_index();
          const std::size_t i = index % sampled_level_set.cells_x();
          const std::size_t j = index / sampled_level_set.cells_x();
          const auto preview_location = sampled_level_set.classify_cell(i, j);
          const auto fe_location = mesh_classifier.location_to_level_set(cell);
          const bool preview_outside =
            preview_location == geometry::CellLocation2D::outside;
          const bool fe_outside =
            fe_location == NonMatching::LocationToLevelSet::outside;
          if (preview_outside != fe_outside)
            throw std::runtime_error(
              "sampled geometry and deal.II cell classifications disagree");
        }
      result.interface_components = domain_preview.interface_component_count;
      result.closed_interface_components =
        domain_preview.closed_interface_component_count;
      result.nonmanifold_interface_vertices =
        domain_preview.nonmanifold_interface_vertex_count;

      result.active_background_cell_indices =
        domain_preview.active_background_cell_indices;
      const std::size_t active_cell_count =
        result.active_background_cell_indices.size();
      result.cell_inside_areas.assign(active_cell_count, 0.0);
      result.cell_volume_gradient.assign(active_cell_count, 0.0);
      std::vector<double> cell_conductivity(active_cell_count, 1.0);
      std::vector<double> conductivity_derivative(active_cell_count, 0.0);
      if (active_density != nullptr)
        result.cell_stiffness_derivatives.resize(active_cell_count);
      if (active_density != nullptr)
        {
          if (active_density->size() != active_cell_count ||
              !(std::isfinite(minimum_density) &&
                minimum_density >= 0.0 && minimum_density < 1.0) ||
              !(std::isfinite(minimum_conductivity_ratio) &&
                minimum_conductivity_ratio > 0.0 &&
                minimum_conductivity_ratio < 1.0) ||
              !(std::isfinite(simp_exponent) && simp_exponent > 0.0))
            throw std::invalid_argument(
              "invalid cut-domain density or SIMP options");
          result.compliance_density_gradient.assign(active_cell_count, 0.0);
          for (std::size_t active = 0; active < active_cell_count; ++active)
            {
              const double rho = (*active_density)[active];
              if (!std::isfinite(rho) || rho < minimum_density || rho > 1.0)
                throw std::invalid_argument(
                  "cut-domain active densities must lie in [minimum_density, 1]");
              cell_conductivity[active] = minimum_conductivity_ratio +
                (1.0 - minimum_conductivity_ratio) *
                  std::pow(rho, simp_exponent);
              conductivity_derivative[active] =
                (1.0 - minimum_conductivity_ratio) * simp_exponent *
                std::pow(rho, simp_exponent - 1.0);
            }
        }

      dof_handler.distribute_dofs(finite_elements);
      result.degrees_of_freedom = dof_handler.n_dofs();
      if (result.degrees_of_freedom == 0)
        throw std::runtime_error("implicit heat mesh has no active DoFs");

      const auto face_has_ghost_penalty =
        [&](const Triangulation<2>::active_cell_iterator &cell,
            const unsigned int face_index) {
          if (cell->at_boundary(face_index))
            return false;
          const auto cell_location =
            mesh_classifier.location_to_level_set(cell);
          const auto neighbor_location = mesh_classifier.location_to_level_set(
            cell->neighbor(face_index));
          return (cell_location == NonMatching::LocationToLevelSet::intersected &&
                  neighbor_location != NonMatching::LocationToLevelSet::outside) ||
                 (neighbor_location ==
                    NonMatching::LocationToLevelSet::intersected &&
                  cell_location != NonMatching::LocationToLevelSet::outside);
        };

      DynamicSparsityPattern dynamic_pattern(result.degrees_of_freedom,
                                             result.degrees_of_freedom);
      Table<2, DoFTools::Coupling> cell_coupling(
        finite_elements.n_components(), finite_elements.n_components());
      Table<2, DoFTools::Coupling> face_coupling(
        finite_elements.n_components(), finite_elements.n_components());
      cell_coupling[0][0] = DoFTools::always;
      face_coupling[0][0] = DoFTools::always;
      const AffineConstraints<double> constraints;
      DoFTools::make_flux_sparsity_pattern(dof_handler,
                                           dynamic_pattern,
                                           constraints,
                                           true,
                                           cell_coupling,
                                           face_coupling,
                                           numbers::invalid_subdomain_id,
                                           face_has_ghost_penalty);
      SparsityPattern sparsity_pattern;
      sparsity_pattern.copy_from(dynamic_pattern);
      SparseMatrix<double> system_matrix(sparsity_pattern);
      Vector<double> rhs(result.degrees_of_freedom);
      Vector<double> objective_rhs(result.degrees_of_freedom);
      Vector<double> solution(result.degrees_of_freedom);

      constexpr unsigned int degree = 1;
      const QGauss<1> immersed_quadrature(cut_quadrature_order);
      NonMatching::RegionUpdateFlags region_flags;
      region_flags.inside = update_values | update_gradients |
                            update_JxW_values | update_quadrature_points;
      region_flags.surface = update_values | update_gradients |
                             update_JxW_values | update_quadrature_points |
                             update_normal_vectors;
      NonMatching::FEValues<2> nonmatching_values(finite_elements,
                                                   immersed_quadrature,
                                                   region_flags,
                                                   mesh_classifier,
                                                   level_set_dof_handler,
                                                   level_set);

      const QGauss<1> face_quadrature(cut_quadrature_order);
      FEInterfaceValues<2> interface_values(
        finite_elements[q1_index],
        face_quadrature,
        update_gradients | update_JxW_values | update_normal_vectors);
      NonMatching::RegionUpdateFlags boundary_region_flags;
      boundary_region_flags.inside =
        update_values | update_gradients | update_JxW_values |
        update_quadrature_points | update_normal_vectors;
      NonMatching::FEInterfaceValues<2> exterior_boundary_values(
        finite_elements,
        face_quadrature,
        boundary_region_flags,
        mesh_classifier,
        level_set_dof_handler,
        level_set);
      const unsigned int dofs_per_cell = finite_elements[q1_index].dofs_per_cell;
      FullMatrix<double> local_matrix(dofs_per_cell, dofs_per_cell);
      Vector<double> local_rhs(dofs_per_cell);
      Vector<double> local_objective_rhs(dofs_per_cell);
      std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
      const double ghost_penalty_value = ghost_penalty;
      const double nitsche_penalty_value = nitsche_penalty;
      const auto active_index =
        [&](const Triangulation<2>::active_cell_iterator &cell) {
          return domain_preview.active_index_by_background_cell[
            cell->active_cell_index()];
        };

      for (const auto &cell : dof_handler.active_cell_iterators())
        if (cell->active_fe_index() == q1_index)
          {
            local_matrix = 0.0;
            local_rhs = 0.0;
            local_objective_rhs = 0.0;
            const double h = cell->minimum_vertex_distance();
            const std::size_t design_index = active_index(cell);
            if (design_index >= active_cell_count)
              throw std::logic_error(
                "active finite-element cell has no cut-domain design index");
            const double local_conductivity =
              cell_conductivity[design_index];
            nonmatching_values.reinit(cell);
            const auto &inside_values =
              nonmatching_values.get_inside_fe_values();
            if (inside_values)
              for (const unsigned int q : inside_values->quadrature_point_indices())
                {
                  result.cell_inside_areas[design_index] +=
                    inside_values->JxW(q);
                  result.inside_area += inside_values->JxW(q);
                }
            if (inside_values)
              for (const unsigned int q : inside_values->quadrature_point_indices())
                for (const unsigned int i : inside_values->dof_indices())
                  {
                    for (const unsigned int j : inside_values->dof_indices())
                      local_matrix(i, j) += local_conductivity *
                        inside_values->shape_grad(i, q) *
                        inside_values->shape_grad(j, q) *
                        inside_values->JxW(q);
                    const double local_source = source_at(
                      inside_values->quadrature_point(q));
                    local_rhs(i) += local_source *
                                    inside_values->shape_value(i, q) *
                                    inside_values->JxW(q);
                    local_objective_rhs(i) += local_source *
                      inside_values->shape_value(i, q) *
                      inside_values->JxW(q);
                  }

            const auto &surface_values =
              nonmatching_values.get_surface_fe_values();
            if (surface_values)
              for (const unsigned int q :
                   surface_values->quadrature_point_indices())
                {
                  const Tensor<1, 2> normal =
                    surface_values->normal_vector(q);
                  const auto &point = surface_values->quadrature_point(q);
                  const double boundary_value = homogeneous_dirichlet ? 0.0 :
                    exact_constant + solution_offset -
                    (point[0] - exact_center.x) *
                      (point[0] - exact_center.x) -
                    (point[1] - exact_center.y) *
                      (point[1] - exact_center.y);
                  for (const unsigned int i : surface_values->dof_indices())
                    {
                      local_rhs(i) +=
                        local_conductivity *
                        (-normal * surface_values->shape_grad(i, q) +
                         nitsche_penalty_value / h *
                           surface_values->shape_value(i, q)) *
                        boundary_value * surface_values->JxW(q);
                      for (const unsigned int j :
                           surface_values->dof_indices())
                        local_matrix(i, j) +=
                          local_conductivity *
                          (-normal * surface_values->shape_grad(j, q) *
                             surface_values->shape_value(i, q) -
                           normal * surface_values->shape_grad(i, q) *
                             surface_values->shape_value(j, q) +
                           nitsche_penalty_value / h *
                             surface_values->shape_value(i, q) *
                             surface_values->shape_value(j, q)) *
                          surface_values->JxW(q);
                    }
                }

            // Deal.II clips a boundary-face rule to phi < 0, so only the
            // physical portion of a box face receives its selected condition.
            for (const unsigned int face : cell->face_indices())
              if (cell->at_boundary(face) &&
                  selected_box_tags.count(
                    cell->face(face)->boundary_id()) != 0)
                {
                  exterior_boundary_values.reinit(cell, face);
                  const auto &inside_face_values =
                    exterior_boundary_values.get_inside_fe_values();
                  if (inside_face_values)
                    {
                      const auto &face_values =
                        inside_face_values->get_fe_face_values(0);
                      for (const unsigned int q :
                           face_values.quadrature_point_indices())
                        {
                        const Tensor<1, 2> normal =
                          face_values.normal_vector(q);
                        const auto &point =
                          face_values.quadrature_point(q);
                        const double boundary_value = exterior_boundary_value(
                          cell->face(face)->boundary_id(), point);
                        for (unsigned int i = 0; i < dofs_per_cell; ++i)
                          {
                            local_rhs(i) +=
                              local_conductivity *
                              (-normal *
                                 face_values.shape_grad(i, q) +
                               nitsche_penalty_value / h *
                                 face_values.shape_value(i, q)) *
                              boundary_value *
                              face_values.JxW(q);
                            for (unsigned int j = 0; j < dofs_per_cell; ++j)
                              local_matrix(i, j) +=
                                local_conductivity *
                                (-normal *
                                   face_values.shape_grad(j, q) *
                                   face_values.shape_value(i, q) -
                                 normal *
                                   face_values.shape_grad(i, q) *
                                   face_values.shape_value(j, q) +
                                 nitsche_penalty_value / h *
                                   face_values.shape_value(i, q) *
                                   face_values.shape_value(j, q)) *
                                face_values.JxW(q);
                          }
                        }
                      }
                }

            cell->get_dof_indices(local_dof_indices);
            if (active_density != nullptr)
              {
                auto &derivative =
                  result.cell_stiffness_derivatives[design_index];
                derivative.dof_indices.assign(local_dof_indices.begin(),
                                               local_dof_indices.end());
                derivative.entries.resize(
                  static_cast<std::size_t>(dofs_per_cell) * dofs_per_cell);
                const double scale =
                  conductivity_derivative[design_index] /
                  local_conductivity;
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    derivative.entries[static_cast<std::size_t>(i) *
                                       dofs_per_cell + j] =
                      scale * local_matrix(i, j);
              }
            system_matrix.add(local_dof_indices, local_matrix);
            rhs.add(local_dof_indices, local_rhs);
            objective_rhs.add(local_dof_indices, local_objective_rhs);

            for (const unsigned int face : cell->face_indices())
              if (ghost_penalty_value > 0.0 &&
                  face_has_ghost_penalty(cell, face))
                {
                  const unsigned int invalid_subface =
                    numbers::invalid_unsigned_int;
                  interface_values.reinit(cell,
                                          face,
                                          invalid_subface,
                                          cell->neighbor(face),
                                          cell->neighbor_of_neighbor(face),
                                          invalid_subface);
                  const unsigned int interface_dofs =
                    interface_values.n_current_interface_dofs();
                  FullMatrix<double> local_stabilization(interface_dofs,
                                                         interface_dofs);
                  for (unsigned int q = 0;
                       q < interface_values.n_quadrature_points;
                       ++q)
                    {
                      const Tensor<1, 2> normal =
                        interface_values.normal_vector(q);
                      for (unsigned int i = 0; i < interface_dofs; ++i)
                        for (unsigned int j = 0; j < interface_dofs; ++j)
                          local_stabilization(i, j) +=
                            0.5 * ghost_penalty_value * h *
                            (normal *
                             interface_values.jump_in_shape_gradients(i, q)) *
                            (normal *
                             interface_values.jump_in_shape_gradients(j, q)) *
                            interface_values.JxW(q);
                    }
                  system_matrix.add(
                    interface_values.get_interface_dof_indices(),
                    local_stabilization);
                }
          }

      if (active_density != nullptr)
        {
          result.state_jacobian_rows.resize(result.degrees_of_freedom);
          for (types::global_dof_index row = 0;
               row < result.degrees_of_freedom; ++row)
            for (auto entry = system_matrix.begin(row);
                 entry != system_matrix.end(row); ++entry)
              if (entry->value() != 0.0)
                result.state_jacobian_rows[row].emplace_back(
                  entry->column(), entry->value());
          result.load_vector.resize(result.degrees_of_freedom);
          for (types::global_dof_index i = 0;
               i < result.degrees_of_freedom; ++i)
            result.load_vector[i] = rhs[i];
          for (std::size_t active = 0; active < active_cell_count; ++active)
            {
              const double weight =
                result.cell_inside_areas[active] / result.inside_area;
              result.cell_volume_gradient[active] = weight;
              result.design_volume_fraction +=
                weight * (*active_density)[active];
            }
        }
      if (!solve_state)
        return result;

      SolverControl solver_control(
        std::max<unsigned int>(200, 10 * result.degrees_of_freedom),
        1e-12 * rhs.l2_norm());
      SolverCG<Vector<double>> solver(solver_control);
      Vector<double> adjoint = solution;
      const bool has_nonzero_exterior_data = std::any_of(
        box_boundary_values.begin(), box_boundary_values.end(),
        [](const auto &entry) { return entry.second != 0.0; }) ||
        std::any_of(
          dirichlet_box_boundary_nodal_values.begin(),
          dirichlet_box_boundary_nodal_values.end(),
          [](const auto &entry) {
            return std::any_of(entry.second.begin(), entry.second.end(),
                               [](const double value) {
                                 return value != 0.0;
                               });
          });
      const auto solve_with_preconditioner = [&](auto &preconditioner,
                                                 const auto &initialize) {
        const auto setup_begin = std::chrono::steady_clock::now();
        initialize(preconditioner);
        result.preconditioner_setup_seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                        setup_begin).count();
        const auto solve_begin = std::chrono::steady_clock::now();
        solver.solve(system_matrix, solution, rhs, preconditioner);
        result.cg_iterations = solver_control.last_step();
        adjoint = solution;
        if (active_density != nullptr && has_nonzero_exterior_data)
          {
            SolverControl adjoint_control(
              std::max<unsigned int>(200, 10 * result.degrees_of_freedom),
              1e-12 * objective_rhs.l2_norm());
            SolverCG<Vector<double>> adjoint_solver(adjoint_control);
            adjoint_solver.solve(system_matrix, adjoint, objective_rhs,
                                 preconditioner);
          }
        result.linear_solve_seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                        solve_begin).count();
      };
      if (preconditioner_kind == ImplicitHeatPreconditioner2D::ssor)
        {
          PreconditionSSOR<SparseMatrix<double>> preconditioner;
          solve_with_preconditioner(
            preconditioner,
            [&](auto &value) { value.initialize(system_matrix, ssor_omega); });
        }
      else if (preconditioner_kind == ImplicitHeatPreconditioner2D::jacobi)
        {
          PreconditionJacobi<SparseMatrix<double>> preconditioner;
          solve_with_preconditioner(
            preconditioner,
            [&](auto &value) {
              value.initialize(
                system_matrix,
                PreconditionJacobi<SparseMatrix<double>>::AdditionalData(1.0));
            });
        }
      else if (preconditioner_kind == ImplicitHeatPreconditioner2D::chebyshev)
        {
          if (chebyshev_degree == 0 || chebyshev_degree > 12)
            throw std::invalid_argument(
              "Chebyshev degree must be between 1 and 12");
          PreconditionChebyshev<SparseMatrix<double>, Vector<double>>
            preconditioner;
          solve_with_preconditioner(
            preconditioner,
            [&](auto &value) {
              using Chebyshev =
                PreconditionChebyshev<SparseMatrix<double>, Vector<double>>;
              typename Chebyshev::AdditionalData data;
              data.degree = chebyshev_degree;
              data.smoothing_range = 15.0;
              data.eig_cg_n_iterations = 8;
              value.initialize(system_matrix, data);
            });
        }
      else
        throw std::invalid_argument("unknown sampled heat preconditioner");
      result.state_solution.resize(result.degrees_of_freedom);
      for (types::global_dof_index i = 0; i < result.degrees_of_freedom; ++i)
        result.state_solution[i] = solution[i];

      Vector<double> residual(result.degrees_of_freedom);
      system_matrix.vmult(residual, solution);
      residual -= rhs;
      result.relative_algebraic_residual =
        residual.linfty_norm() / std::max(1.0, rhs.linfty_norm());

      double l2_error_squared = 0.0;
      const double penalty_h = nitsche_penalty_value;
      for (const auto &cell : dof_handler.active_cell_iterators())
        if (cell->active_fe_index() == q1_index)
          {
            const double h = cell->minimum_vertex_distance();
            const std::size_t design_index = active_index(cell);
            const double local_conductivity =
              cell_conductivity[design_index];
            const double local_conductivity_derivative =
              conductivity_derivative[design_index];
            double cell_inside_area = 0.0;
            nonmatching_values.reinit(cell);
            const auto &inside_values =
              nonmatching_values.get_inside_fe_values();
            if (inside_values)
              {
                std::vector<double> values(inside_values->n_quadrature_points);
                std::vector<Tensor<1, 2>> gradients(
                  inside_values->n_quadrature_points);
                std::vector<Tensor<1, 2>> adjoint_gradients(
                  inside_values->n_quadrature_points);
                inside_values->get_function_values(solution, values);
                inside_values->get_function_gradients(solution, gradients);
                if (active_density != nullptr)
                  inside_values->get_function_gradients(adjoint,
                                                        adjoint_gradients);
                for (const unsigned int q : inside_values->quadrature_point_indices())
                  {
                    const auto &point = inside_values->quadrature_point(q);
                    const double exact = homogeneous_dirichlet ? 0.0 :
                      exact_constant + solution_offset -
                      (point[0] - exact_center.x) *
                        (point[0] - exact_center.x) -
                      (point[1] - exact_center.y) *
                        (point[1] - exact_center.y);
                    if (!homogeneous_dirichlet)
                      l2_error_squared +=
                        std::pow(values[q] - exact, 2) * inside_values->JxW(q);
                    cell_inside_area += inside_values->JxW(q);
                    const double local_source = source_at(
                      inside_values->quadrature_point(q));
                    result.thermal_compliance +=
                      local_source * values[q] * inside_values->JxW(q);
                    result.generated_heat +=
                      local_source * inside_values->JxW(q);
                    if (active_density != nullptr)
                      result.compliance_density_gradient[design_index] -=
                        local_conductivity_derivative *
                        (adjoint_gradients[q] * gradients[q]) *
                        inside_values->JxW(q);
                  }
              }

            if (mesh_classifier.location_to_level_set(cell) ==
                NonMatching::LocationToLevelSet::intersected)
              {
                if (cell_inside_area > 0.0)
                  result.minimum_intersected_volume_fraction = std::min(
                    result.minimum_intersected_volume_fraction,
                    cell_inside_area / (h * h));
                else
                  ++result.empty_intersected_cell_count;
              }

            const auto &surface_values =
              nonmatching_values.get_surface_fe_values();
            if (surface_values)
              {
                std::vector<double> values(surface_values->n_quadrature_points);
                std::vector<Tensor<1, 2>> gradients(
                  surface_values->n_quadrature_points);
                std::vector<double> adjoint_values(
                  surface_values->n_quadrature_points, 0.0);
                std::vector<Tensor<1, 2>> adjoint_gradients(
                  surface_values->n_quadrature_points);
                surface_values->get_function_values(solution, values);
                surface_values->get_function_gradients(solution, gradients);
                if (active_density != nullptr)
                  {
                    surface_values->get_function_values(adjoint,
                                                        adjoint_values);
                    surface_values->get_function_gradients(adjoint,
                                                           adjoint_gradients);
                  }
                for (const unsigned int q :
                     surface_values->quadrature_point_indices())
                  {
                    const auto &point = surface_values->quadrature_point(q);
                    const double boundary_value = homogeneous_dirichlet ? 0.0 :
                      exact_constant + solution_offset -
                      (point[0] - exact_center.x) *
                        (point[0] - exact_center.x) -
                      (point[1] - exact_center.y) *
                        (point[1] - exact_center.y);
                    result.nitsche_boundary_heat_rate +=
                      local_conductivity *
                      (-gradients[q] * surface_values->normal_vector(q) +
                       penalty_h / h * (values[q] - boundary_value)) *
                      surface_values->JxW(q);
                    if (active_density != nullptr)
                      {
                        const double normal_gradient =
                          gradients[q] * surface_values->normal_vector(q);
                        if (homogeneous_dirichlet)
                          {
                            const double nitsche_normal_gradient =
                              normal_gradient - penalty_h / h *
                                (values[q] - boundary_value);
                            const double nitsche_contribution =
                              local_conductivity * nitsche_normal_gradient *
                              nitsche_normal_gradient *
                              surface_values->JxW(q);
                            result.compliance_nitsche_flux_hadamard_estimate +=
                              nitsche_contribution;
                            const double contribution = local_conductivity *
                              normal_gradient * normal_gradient *
                              surface_values->JxW(q);
                            result.compliance_raw_flux_hadamard_estimate +=
                              contribution;
                            const std::size_t cells_x =
                              sampled_level_set.cells_x();
                            const std::size_t background_index = cell->index();
                            const std::size_t i = background_index % cells_x;
                            const std::size_t j = background_index / cells_x;
                            const double dx =
                              (sampled_level_set.x_max() -
                               sampled_level_set.x_min()) /
                              static_cast<double>(sampled_level_set.cells_x());
                            const double dy =
                              (sampled_level_set.y_max() -
                               sampled_level_set.y_min()) /
                              static_cast<double>(sampled_level_set.cells_y());
                            const double tx = std::clamp(
                              (point[0] -
                               (sampled_level_set.x_min() + i * dx)) / dx,
                              0.0, 1.0);
                            const double ty = std::clamp(
                              (point[1] -
                               (sampled_level_set.y_min() + j * dy)) / dy,
                              0.0, 1.0);
                            const std::array<std::size_t, 4> nodes{{
                              j * sampled_level_set.nx() + i,
                              j * sampled_level_set.nx() + i + 1,
                              (j + 1) * sampled_level_set.nx() + i + 1,
                              (j + 1) * sampled_level_set.nx() + i}};
                            const std::array<double, 4> basis{{
                              (1.0 - tx) * (1.0 - ty),
                              tx * (1.0 - ty),
                              tx * ty,
                              (1.0 - tx) * ty}};
                            if (result.compliance_raw_flux_hadamard_nodal_weights.empty())
                              {
                                const std::size_t node_count =
                                  sampled_level_set.nx() *
                                  sampled_level_set.ny();
                                result.compliance_raw_flux_hadamard_nodal_weights.assign(
                                  node_count, 0.0);
                                result.compliance_nitsche_flux_hadamard_nodal_weights.assign(
                                  node_count, 0.0);
                              }
                            for (unsigned int corner = 0; corner < 4; ++corner)
                              {
                                result.compliance_raw_flux_hadamard_nodal_weights[
                                  nodes[corner]] += contribution * basis[corner];
                                result.compliance_nitsche_flux_hadamard_nodal_weights[
                                  nodes[corner]] +=
                                    nitsche_contribution * basis[corner];
                              }
                          }
                        const double adjoint_normal_gradient =
                          adjoint_gradients[q] *
                          surface_values->normal_vector(q);
                        result.compliance_density_gradient[design_index] +=
                          local_conductivity_derivative *
                          (normal_gradient * adjoint_values[q] +
                           adjoint_normal_gradient * values[q] -
                           penalty_h / h * adjoint_values[q] * values[q] -
                           adjoint_normal_gradient * boundary_value +
                           penalty_h / h * adjoint_values[q] *
                             boundary_value) *
                          surface_values->JxW(q);
                      }
                  }
              }
          }

      for (const auto &boundary_cell : dof_handler.active_cell_iterators())
        if (boundary_cell->active_fe_index() == q1_index)
          {
            const double h = boundary_cell->minimum_vertex_distance();
            const std::size_t design_index = active_index(boundary_cell);
            const double local_conductivity =
              cell_conductivity[design_index];
            const double local_conductivity_derivative =
              conductivity_derivative[design_index];
            for (const unsigned int face : boundary_cell->face_indices())
              if (boundary_cell->at_boundary(face) &&
                  selected_box_tags.count(
                    boundary_cell->face(face)->boundary_id()) != 0)
                {
                  exterior_boundary_values.reinit(boundary_cell, face);
                  const auto &inside_face_values =
                    exterior_boundary_values.get_inside_fe_values();
                  if (inside_face_values)
                    {
                      const auto &face_values =
                        inside_face_values->get_fe_face_values(0);
                      std::vector<double> values(
                        face_values.n_quadrature_points);
                      std::vector<Tensor<1, 2>> gradients(
                        face_values.n_quadrature_points);
                      std::vector<double> adjoint_values(
                        face_values.n_quadrature_points, 0.0);
                      std::vector<Tensor<1, 2>> adjoint_gradients(
                        face_values.n_quadrature_points);
                      face_values.get_function_values(solution, values);
                      face_values.get_function_gradients(solution, gradients);
                      if (active_density != nullptr)
                        {
                          face_values.get_function_values(adjoint,
                                                          adjoint_values);
                          face_values.get_function_gradients(adjoint,
                                                             adjoint_gradients);
                        }
                      for (const unsigned int q :
                           face_values.quadrature_point_indices())
                        {
                          const auto &point =
                            face_values.quadrature_point(q);
                          const double boundary_value = exterior_boundary_value(
                            boundary_cell->face(face)->boundary_id(), point);
                          result.nitsche_boundary_heat_rate +=
                            local_conductivity *
                            (-gradients[q] *
                               face_values.normal_vector(q) +
                             penalty_h / h * (values[q] - boundary_value)) *
                            face_values.JxW(q);
                          if (active_density != nullptr)
                            {
                              const double normal_gradient =
                                gradients[q] * face_values.normal_vector(q);
                              const double adjoint_normal_gradient =
                                adjoint_gradients[q] *
                                face_values.normal_vector(q);
                              result.compliance_density_gradient[design_index] +=
                                local_conductivity_derivative *
                                (normal_gradient * adjoint_values[q] +
                                 adjoint_normal_gradient * values[q] -
                                 penalty_h / h * adjoint_values[q] * values[q] -
                                 adjoint_normal_gradient * boundary_value +
                                 penalty_h / h * adjoint_values[q] *
                                   boundary_value) *
                                face_values.JxW(q);
                            }
                          result.exterior_dirichlet_measure +=
                            face_values.JxW(q);
                        }
                    }
                }
          }
      result.relative_heat_balance =
        std::abs(result.generated_heat - result.nitsche_boundary_heat_rate) /
        std::max(1.0, std::abs(result.generated_heat));
      result.l2_error = std::sqrt(l2_error_squared);
      return result;
    }
  }

  ImplicitHeatCircleResult2D solve_implicit_heat_circle_2d(
    const ImplicitHeatCircleOptions2D &options)
  {
    if (options.subdivisions < 4 ||
        !(std::isfinite(options.background_half_width) &&
          options.background_half_width > 0.0) ||
        !(std::isfinite(options.center.x) &&
          std::isfinite(options.center.y)) ||
        !(std::isfinite(options.radius) && options.radius > 0.0) ||
        !(std::isfinite(options.nitsche_penalty) &&
          options.nitsche_penalty > 0.0) ||
        !(std::isfinite(options.ghost_penalty) &&
          options.ghost_penalty >= 0.0) ||
        std::abs(options.center.x) + options.radius >=
          options.background_half_width ||
        std::abs(options.center.y) + options.radius >=
          options.background_half_width)
      throw std::invalid_argument(
        "invalid implicit heat circle options or circle exceeds background mesh");

    std::vector<double> samples;
    const std::size_t nodes = options.subdivisions + 1;
    samples.reserve(nodes * nodes);
    for (unsigned int j = 0; j <= options.subdivisions; ++j)
      for (unsigned int i = 0; i <= options.subdivisions; ++i)
        {
          const double x = -options.background_half_width +
            2.0 * options.background_half_width * i / options.subdivisions;
          const double y = -options.background_half_width +
            2.0 * options.background_half_width * j / options.subdivisions;
          samples.push_back(
            std::hypot(x - options.center.x, y - options.center.y) -
            options.radius);
        }
    const geometry::SampledLevelSet2D field(
      -options.background_half_width, options.background_half_width,
      -options.background_half_width, options.background_half_width,
      nodes, nodes, std::move(samples));
    return solve_implicit_heat_field_2d(
      field, options.nitsche_penalty, options.ghost_penalty,
      options.center, options.radius * options.radius,
      geometry::implicit_interface_boundary_tag_2d, 0.0, 4.0, {}, {}, {}, {});
  }

  ImplicitHeatCircleResult2D solve_implicit_heat_sampled_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatSampledOptions2D &options)
  {
    return solve_implicit_heat_field_2d(
      level_set, options.nitsche_penalty, options.ghost_penalty,
      {0.0, 0.0}, 1.0, options.dirichlet_boundary_tag,
      options.solution_offset, 4.0, {},
      options.dirichlet_box_boundary_tags, {}, {});
  }

  ImplicitHeatCircleResult2D solve_implicit_heat_density_2d(
    const geometry::SampledLevelSet2D &level_set,
    const std::vector<double> &active_density,
    const ImplicitHeatDensityOptions2D &options)
  {
    if (!(std::isfinite(options.minimum_density) &&
          options.minimum_density >= 0.0 && options.minimum_density < 1.0) ||
        !(std::isfinite(options.minimum_conductivity_ratio) &&
          options.minimum_conductivity_ratio > 0.0 &&
          options.minimum_conductivity_ratio < 1.0) ||
        !(std::isfinite(options.simp_exponent) &&
          options.simp_exponent > 0.0) ||
        !(std::isfinite(options.ssor_omega) &&
          options.ssor_omega > 0.0 && options.ssor_omega < 2.0))
      throw std::invalid_argument("invalid cut-domain SIMP options");
    return solve_implicit_heat_field_2d(
      level_set,
      options.nitsche_penalty,
      options.ghost_penalty,
      {0.0, 0.0},
      0.0,
      options.dirichlet_boundary_tag,
      0.0,
      options.source,
      options.source_nodal_values,
      options.dirichlet_box_boundary_tags,
      options.dirichlet_box_boundary_values,
      options.dirichlet_box_boundary_nodal_values,
      &active_density,
      options.minimum_density,
      options.minimum_conductivity_ratio,
      options.simp_exponent,
      true,
      true,
      options.preconditioner,
      options.ssor_omega,
      options.chebyshev_degree,
      options.cut_quadrature_order);
  }

  std::vector<double> sample_implicit_heat_density_state_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatCircleResult2D &state,
    const std::vector<dealii::Point<2>> &points)
  {
    using namespace dealii;
    if (state.state_solution.size() != state.degrees_of_freedom)
      throw std::invalid_argument("cut heat state vector is unavailable");
    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation,
      {static_cast<unsigned int>(level_set.cells_x()),
       static_cast<unsigned int>(level_set.cells_y())},
      Point<2>(level_set.x_min(), level_set.y_min()),
      Point<2>(level_set.x_max(), level_set.y_max()));
    hp::FECollection<2> elements(FE_Q<2>(1), FE_Nothing<2>());
    DoFHandler<2> dofs(triangulation);
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const std::size_t i = cell->index() % level_set.cells_x();
        const std::size_t j = cell->index() / level_set.cells_x();
        cell->set_active_fe_index(
          level_set.classify_cell(i,j) == geometry::CellLocation2D::outside ?
            1 : 0);
      }
    dofs.distribute_dofs(elements);
    if (dofs.n_dofs() != state.degrees_of_freedom)
      throw std::runtime_error("cut heat sampling mesh does not match state");
    MappingQ1<2> mapping;
    std::vector<double> values;
    values.reserve(points.size());
    for (const auto &point : points)
      {
        bool found = false;
        double value = 0.0;
        for (const auto &cell : dofs.active_cell_iterators())
          if (cell->active_fe_index() == 0 && cell->point_inside(point))
            {
              const Point<2> unit = mapping.transform_real_to_unit_cell(cell, point);
              const Quadrature<2> q(unit);
              FEValues<2> fe_values(elements[0], q, update_values);
              fe_values.reinit(cell);
              std::vector<types::global_dof_index> indices(elements[0].n_dofs_per_cell());
              cell->get_dof_indices(indices);
              for (unsigned int i = 0; i < indices.size(); ++i)
                value += fe_values.shape_value(i,0)*state.state_solution[indices[i]];
              found = true;
              break;
            }
        values.push_back(found ? value : std::numeric_limits<double>::quiet_NaN());
      }
    return values;
  }

  ImplicitHeatCircleResult2D assemble_implicit_heat_density_system_2d(
    const geometry::SampledLevelSet2D &level_set,
    const std::vector<double> &active_density,
    const ImplicitHeatDensityOptions2D &options)
  {
    if (!(std::isfinite(options.minimum_density) &&
          options.minimum_density >= 0.0 && options.minimum_density < 1.0) ||
        !(std::isfinite(options.minimum_conductivity_ratio) &&
          options.minimum_conductivity_ratio > 0.0 &&
          options.minimum_conductivity_ratio < 1.0) ||
        !(std::isfinite(options.simp_exponent) &&
          options.simp_exponent > 0.0))
      throw std::invalid_argument("invalid cut-domain SIMP options");
    return solve_implicit_heat_field_2d(
      level_set,
      options.nitsche_penalty,
      options.ghost_penalty,
      {0.0, 0.0},
      0.0,
      options.dirichlet_boundary_tag,
      0.0,
      options.source,
      options.source_nodal_values,
      options.dirichlet_box_boundary_tags,
      options.dirichlet_box_boundary_values,
      options.dirichlet_box_boundary_nodal_values,
      &active_density,
      options.minimum_density,
      options.minimum_conductivity_ratio,
      options.simp_exponent,
      true,
      false,
      options.preconditioner,
      options.ssor_omega,
      options.chebyshev_degree,
      options.cut_quadrature_order);
  }
}
