#include "ImplicitElasticity2D.hpp"
#include "ImplicitElasticityOperator2D.hpp"

#include "../Geometry/CutCellDomain2D.hpp"
#include "ImplicitHeat2D.hpp"

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/table.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_nothing.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/hp/fe_collection.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/vector.h>
#include <deal.II/non_matching/fe_values.h>
#include <deal.II/non_matching/mesh_classifier.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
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
    const FEValuesExtractors::Vector displacement(0);

    class SampledLevelSetFunction final : public Function<2>
    {
    public:
      explicit SampledLevelSetFunction(
        const geometry::SampledLevelSet2D &field)
        : field_(field)
      {}

      double value(const Point<2> &point,
                   const unsigned int component = 0) const override
      {
        AssertIndexRange(component, 1);
        const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() *
          std::max({1.0, std::abs(field_.x_min()), std::abs(field_.x_max()),
                    std::abs(field_.y_min()), std::abs(field_.y_max())});
        const auto clamp_to_bounds = [tolerance](const double value,
                                                  const double lower,
                                                  const double upper) {
          if (value < lower - tolerance || value > upper + tolerance)
            throw std::out_of_range(
              "deal.II queried the sampled elasticity field outside its bounds");
          return std::clamp(value, lower, upper);
        };
        return field_.signed_distance({
          clamp_to_bounds(point[0], field_.x_min(), field_.x_max()),
          clamp_to_bounds(point[1], field_.y_min(), field_.y_max())});
      }

    private:
      const geometry::SampledLevelSet2D &field_;
    };

    Tensor<2, 2> exact_gradient(
      const ImplicitElasticityReferenceOptions2D &options)
    {
      Tensor<2, 2> gradient;
      gradient[0][0] = options.displacement_gradient[0];
      gradient[0][1] = options.displacement_gradient[1];
      gradient[1][0] = options.displacement_gradient[2];
      gradient[1][1] = options.displacement_gradient[3];
      return gradient;
    }

    Tensor<1, 2> exact_value(
      const Point<2> &point,
      const ImplicitElasticityReferenceOptions2D &options)
    {
      const auto &reference = options.reference_point;
      const auto &offset = options.displacement_offset;
      const auto &gradient = options.displacement_gradient;
      Tensor<1, 2> value;
      value[0] = offset[0] + gradient[0] * (point[0] - reference[0]) +
                 gradient[1] * (point[1] - reference[1]);
      value[1] = offset[1] + gradient[2] * (point[0] - reference[0]) +
                 gradient[3] * (point[1] - reference[1]);
      return value;
    }

    SymmetricTensor<2, 2> stress(
      const SymmetricTensor<2, 2> &strain,
      const ImplicitElasticityReferenceOptions2D &options)
    {
      const double mu = options.young_modulus /
        (2.0 * (1.0 + options.poisson_ratio));
      const double lambda = options.young_modulus * options.poisson_ratio /
        ((1.0 + options.poisson_ratio) *
         (1.0 - 2.0 * options.poisson_ratio));
      return 2.0 * mu * strain +
             lambda * trace(strain) * unit_symmetric_tensor<2>();
    }

    void validate_options(const geometry::SampledLevelSet2D &level_set,
                          const ImplicitElasticityReferenceOptions2D &options)
    {
      if (level_set.nx() < 2 || level_set.ny() < 2 ||
          !(std::isfinite(options.young_modulus) &&
            options.young_modulus > 0.0) ||
          !(std::isfinite(options.poisson_ratio) &&
            options.poisson_ratio > -1.0 && options.poisson_ratio < 0.5) ||
          !(std::isfinite(options.nitsche_penalty) &&
            options.nitsche_penalty > 0.0) ||
          !(std::isfinite(options.ghost_penalty) &&
            options.ghost_penalty >= 0.0) ||
          options.cut_quadrature_order < 2 || options.cut_quadrature_order > 8 ||
          !(std::isfinite(options.ssor_omega) &&
            options.ssor_omega > 0.0 && options.ssor_omega < 2.0) ||
          options.maximum_iterations == 0 ||
          !(std::isfinite(options.relative_tolerance) &&
            options.relative_tolerance > 0.0 &&
            options.relative_tolerance < 1.0))
        throw std::invalid_argument("invalid sampled cut-elasticity options");
      if (options.linear_solver != "SparseDirectUMFPACK" &&
          options.linear_solver != "CG" &&
          options.linear_solver != "CGJacobi" &&
          options.linear_solver != "CGSSOR" &&
          options.linear_solver != "CGChebyshev")
        throw std::invalid_argument(
          "sampled elasticity linear_solver must be SparseDirectUMFPACK, CG, CGJacobi, CGSSOR, or CGChebyshev");
      if (options.chebyshev_degree == 0 || options.chebyshev_degree > 12)
        throw std::invalid_argument(
          "sampled elasticity Chebyshev degree must be between 1 and 12");
      for (const double value : options.reference_point)
        if (!std::isfinite(value))
          throw std::invalid_argument(
            "affine displacement reference point must be finite");
      for (const double value : options.displacement_offset)
        if (!std::isfinite(value))
          throw std::invalid_argument(
            "affine displacement offset must be finite");
      for (const double value : options.displacement_gradient)
        if (!std::isfinite(value))
          throw std::invalid_argument(
            "affine displacement gradient must be finite");
      const std::set<unsigned int> known_box_tags{10, 11, 12, 13};
      const std::set<unsigned int> selected_tags(
        options.dirichlet_box_boundary_tags.begin(),
        options.dirichlet_box_boundary_tags.end());
      if (selected_tags.size() != options.dirichlet_box_boundary_tags.size() ||
          std::any_of(selected_tags.begin(), selected_tags.end(),
                      [&](const unsigned int tag) {
                        return known_box_tags.count(tag) == 0;
                      }))
        throw std::invalid_argument(
          "elasticity box boundary tags must be unique values from 10 through 13");
    }
  }

  static ImplicitElasticityPatchResult2D solve_implicit_elasticity_impl(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticityReferenceOptions2D &options,
    ImplicitElasticityOperator2D *operator_data,
    const bool solve_state)
  {
    using namespace dealii;
    validate_options(level_set, options);
    const auto preview = geometry::make_cut_cell_domain_2d(level_set, 12);
    if (preview.active_background_cell_indices.empty() ||
        preview.interface_segments.empty())
      throw std::invalid_argument(
        "sampled cut-elasticity domain must contain an interior and interface");
    const bool density_mode = !options.active_density.empty();
    if (density_mode &&
        (!options.free_interface_compliance ||
         options.active_density.size() != preview.active_background_cell_indices.size() ||
         !std::isfinite(options.minimum_stiffness_ratio) ||
         options.minimum_stiffness_ratio <= 0 || options.minimum_stiffness_ratio > 1 ||
         !std::isfinite(options.simp_exponent) || options.simp_exponent < 1 ||
         std::any_of(options.active_density.begin(), options.active_density.end(),
           [](double rho) { return !std::isfinite(rho) || rho < 0 || rho > 1; })))
      throw std::invalid_argument("invalid cut-elasticity density settings");

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation,
      {static_cast<unsigned int>(level_set.cells_x()),
       static_cast<unsigned int>(level_set.cells_y())},
      Point<2>(level_set.x_min(), level_set.y_min()),
      Point<2>(level_set.x_max(), level_set.y_max()));
    const double boundary_tolerance = 64.0 * std::numeric_limits<double>::epsilon() *
      std::max({1.0, std::abs(level_set.x_min()), std::abs(level_set.x_max()),
                std::abs(level_set.y_min()), std::abs(level_set.y_max())});
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const unsigned int face : cell->face_indices())
        if (cell->at_boundary(face))
          {
            const Point<2> center = cell->face(face)->center();
            if (std::abs(center[0] - level_set.x_min()) <= boundary_tolerance)
              cell->face(face)->set_boundary_id(10);
            else if (std::abs(center[0] - level_set.x_max()) <= boundary_tolerance)
              cell->face(face)->set_boundary_id(11);
            else if (std::abs(center[1] - level_set.y_min()) <= boundary_tolerance)
              cell->face(face)->set_boundary_id(12);
            else if (std::abs(center[1] - level_set.y_max()) <= boundary_tolerance)
              cell->face(face)->set_boundary_id(13);
            else
              throw std::runtime_error("could not assign an exterior elasticity box boundary tag");
          }
    FE_Q<2> level_fe(1);
    DoFHandler<2> level_dofs(triangulation);
    level_dofs.distribute_dofs(level_fe);
    Vector<double> level_values(level_dofs.n_dofs());
    VectorTools::interpolate(
      level_dofs, SampledLevelSetFunction(level_set), level_values);
    NonMatching::MeshClassifier<2> classifier(level_dofs, level_values);
    classifier.reclassify();

    hp::FECollection<2> elements(FESystem<2>(FE_Q<2>(1), 2),
                                 FESystem<2>(FE_Nothing<2>(), 2));
    DoFHandler<2> dofs(triangulation);
    ImplicitElasticityPatchResult2D result;
    result.background_cells = static_cast<unsigned int>(
      triangulation.n_active_cells());
    double minimum_cut_fraction = 1.0;
    for (const auto &cell : preview.cells)
      if (cell.location == geometry::CellLocation2D::cut &&
          cell.status == geometry::CutCellGeometryStatus2D::regular_interface)
        {
          ++result.intersected_cells;
          minimum_cut_fraction = std::min(
            minimum_cut_fraction, cell.estimated_inside_area_fraction);
        }
    result.minimum_estimated_intersected_volume_fraction = result.intersected_cells > 0 ?
      minimum_cut_fraction : 0.0;

    unsigned int dealii_intersected_cells = 0;
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const auto location = classifier.location_to_level_set(cell);
        if (location == NonMatching::LocationToLevelSet::outside)
          cell->set_active_fe_index(1);
        else
          {
            cell->set_active_fe_index(0);
            ++result.active_cells;
          }
        if (location == NonMatching::LocationToLevelSet::intersected &&
            cell->active_fe_index() != 0)
          throw std::runtime_error(
            "intersected elasticity cell was not assigned displacement elements");
        if (location == NonMatching::LocationToLevelSet::intersected)
          ++dealii_intersected_cells;
      }
    if (result.active_cells != preview.active_background_cell_indices.size() ||
        dealii_intersected_cells != result.intersected_cells)
      throw std::runtime_error(
        "cut-cell preview and deal.II classifications disagree");

    dofs.distribute_dofs(elements);
    result.degrees_of_freedom = static_cast<unsigned int>(dofs.n_dofs());
    if (result.degrees_of_freedom == 0 || result.degrees_of_freedom > 12000)
      throw std::invalid_argument(
        "sampled cut-elasticity reference is limited to 12000 displacement DoFs");
    DynamicSparsityPattern dynamic_pattern(dofs.n_dofs());
    const auto face_has_ghost_penalty =
      [&](const Triangulation<2>::active_cell_iterator &cell,
          const unsigned int face) {
        if (cell->at_boundary(face))
          return false;
        const auto here = classifier.location_to_level_set(cell);
        const auto there = classifier.location_to_level_set(cell->neighbor(face));
        return (here == NonMatching::LocationToLevelSet::intersected &&
                there != NonMatching::LocationToLevelSet::outside) ||
               (there == NonMatching::LocationToLevelSet::intersected &&
                here != NonMatching::LocationToLevelSet::outside);
      };
    Table<2, DoFTools::Coupling> coupling(2, 2);
    for (unsigned int c = 0; c < 2; ++c)
      for (unsigned int d = 0; d < 2; ++d)
        coupling[c][d] = DoFTools::always;
    Table<2, DoFTools::Coupling> face_coupling(2, 2);
    for (unsigned int c = 0; c < 2; ++c)
      for (unsigned int d = 0; d < 2; ++d)
        face_coupling[c][d] = DoFTools::always;
    DoFTools::make_flux_sparsity_pattern(
      dofs, dynamic_pattern, coupling, face_coupling);
    SparsityPattern sparsity_pattern;
    sparsity_pattern.copy_from(dynamic_pattern);
    SparseMatrix<double> matrix(sparsity_pattern);
    Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs());
    const QGauss<1> quadrature(options.cut_quadrature_order);
    NonMatching::RegionUpdateFlags flags;
    flags.inside = update_values | update_gradients | update_JxW_values |
                   update_quadrature_points;
    flags.surface = update_values | update_gradients | update_JxW_values |
                    update_quadrature_points | update_normal_vectors;
    NonMatching::FEValues<2> values(
      elements, quadrature, flags, classifier, level_dofs, level_values);
    result.minimum_intersected_quadrature_fraction = 1.0;
    NonMatching::RegionUpdateFlags boundary_flags;
    boundary_flags.inside = update_values | update_gradients | update_JxW_values |
                            update_quadrature_points | update_normal_vectors;
    NonMatching::FEInterfaceValues<2> exterior_values(
      elements, quadrature, boundary_flags, classifier, level_dofs, level_values);
    FEInterfaceValues<2> ghost_values(
      elements[0], quadrature,
      update_gradients | update_JxW_values | update_normal_vectors);
    const std::set<unsigned int> selected_box_tags = options.free_interface_compliance ?
      std::set<unsigned int>{10} : std::set<unsigned int>(
        options.dirichlet_box_boundary_tags.begin(),
        options.dirichlet_box_boundary_tags.end());
    std::map<unsigned int, double> selected_box_measure_by_tag;
    std::map<unsigned int, double> physical_box_measure_by_tag;
    const unsigned int local_dofs = elements[0].n_dofs_per_cell();
    std::vector<std::vector<double>> unscaled_matrices;
    if (density_mode)
      {
        const std::size_t count = options.active_density.size();
        unscaled_matrices.resize(count, std::vector<double>(local_dofs*local_dofs));
        result.cell_inside_areas.resize(count);
        result.cell_volume_gradient.resize(count);
        result.compliance_density_gradient.resize(count);
      }
    if (operator_data && density_mode)
      operator_data->cell_stiffness_derivatives.resize(options.active_density.size());
    FullMatrix<double> local_matrix(local_dofs, local_dofs);
    Vector<double> local_rhs(local_dofs);
    std::vector<types::global_dof_index> indices(local_dofs);
    for (const auto &cell : dofs.active_cell_iterators())
      if (cell->active_fe_index() == 0)
        {
          local_matrix = 0.0;
          local_rhs = 0.0;
          values.reinit(cell);
          const auto &inside = values.get_inside_fe_values();
          double inside_measure_for_cell = 0.0;
          if (inside)
            for (const unsigned int q : inside->quadrature_point_indices())
              inside_measure_for_cell += inside->JxW(q);
          if (operator_data)
            operator_data->inside_area += inside_measure_for_cell;
          if (classifier.location_to_level_set(cell) ==
              NonMatching::LocationToLevelSet::intersected)
            result.minimum_intersected_quadrature_fraction = std::min(
              result.minimum_intersected_quadrature_fraction,
              inside_measure_for_cell / cell->measure());
          if (inside)
            for (const unsigned int q : inside->quadrature_point_indices())
              for (const unsigned int i : inside->dof_indices())
                for (const unsigned int j : inside->dof_indices())
                  {
                    const auto strain_i =
                      inside->operator[](displacement).symmetric_gradient(i, q);
                    const auto strain_j =
                      inside->operator[](displacement).symmetric_gradient(j, q);
                    local_matrix(i, j) += scalar_product(
                      stress(strain_i, options), strain_j) * inside->JxW(q);
                  }
          const auto &surface = values.get_surface_fe_values();
          const bool intersected =
            classifier.location_to_level_set(cell) ==
            NonMatching::LocationToLevelSet::intersected;
          if (intersected &&
              (!surface || surface->n_quadrature_points == 0))
            ++result.empty_intersected_cells;
          if (surface && !options.free_interface_compliance)
            for (const unsigned int q : surface->quadrature_point_indices())
              {
                const auto normal = surface->normal_vector(q);
                const auto exact = exact_value(
                  surface->quadrature_point(q), options);
                for (const unsigned int i : surface->dof_indices())
                  {
                    const auto strain_i = surface->operator[](displacement)
                                            .symmetric_gradient(i, q);
                    const Tensor<1, 2> traction_i =
                      stress(strain_i, options) * normal;
                    local_rhs(i) +=
                      (-traction_i * exact +
                       options.nitsche_penalty / cell->diameter() *
                         (surface->operator[](displacement).value(i, q) * exact)) *
                      surface->JxW(q);
                    for (const unsigned int j : surface->dof_indices())
                      {
                        const auto strain_j = surface->operator[](displacement)
                                                .symmetric_gradient(j, q);
                        const Tensor<1, 2> traction_j =
                          stress(strain_j, options) * normal;
                        local_matrix(i, j) +=
                          (-traction_j * surface->operator[](displacement)
                                             .value(i, q) -
                           traction_i * surface->operator[](displacement)
                                             .value(j, q) +
                           options.nitsche_penalty / cell->diameter() *
                             (surface->operator[](displacement).value(i, q) *
                              surface->operator[](displacement).value(j, q))) *
                          surface->JxW(q);
                      }
                  }
              }
          for (const unsigned int face : cell->face_indices())
            if (cell->at_boundary(face))
              {
                exterior_values.reinit(cell, face);
                const auto &inside_face = exterior_values.get_inside_fe_values();
                if (!inside_face)
                  continue;
                const auto &face_values = inside_face->get_fe_face_values(0);
                const unsigned int tag = cell->face(face)->boundary_id();
                double physical_measure = 0.0;
                for (const unsigned int q : face_values.quadrature_point_indices())
                  physical_measure += face_values.JxW(q);
                physical_box_measure_by_tag[tag] += physical_measure;
                if (options.free_interface_compliance && tag == 11)
                  for (const unsigned int q : face_values.quadrature_point_indices())
                    for (unsigned int i = 0; i < local_dofs; ++i)
                      local_rhs(i) -= face_values[displacement].value(i, q)[1] *
                                      face_values.JxW(q);
                if (selected_box_tags.count(tag) == 0)
                  continue;
                for (const unsigned int q : face_values.quadrature_point_indices())
                  {
                    const Tensor<1, 2> normal = face_values.normal_vector(q);
                    const auto exact = options.free_interface_compliance ? Tensor<1, 2>() :
                      exact_value(face_values.quadrature_point(q), options);
                    result.selected_box_boundary_measure += face_values.JxW(q);
                    selected_box_measure_by_tag[tag] += face_values.JxW(q);
                    for (unsigned int i = 0; i < local_dofs; ++i)
                      {
                        const auto strain_i = face_values[displacement].symmetric_gradient(i, q);
                        const Tensor<1, 2> traction_i = stress(strain_i, options) * normal;
                        local_rhs(i) += (-traction_i * exact +
                          options.nitsche_penalty / cell->diameter() *
                            (face_values[displacement].value(i, q) * exact)) *
                          face_values.JxW(q);
                        for (unsigned int j = 0; j < local_dofs; ++j)
                          {
                            const auto strain_j = face_values[displacement].symmetric_gradient(j, q);
                            const Tensor<1, 2> traction_j = stress(strain_j, options) * normal;
                            local_matrix(i, j) += (-traction_j * face_values[displacement].value(i, q) -
                              traction_i * face_values[displacement].value(j, q) +
                              options.nitsche_penalty / cell->diameter() *
                                (face_values[displacement].value(i, q) *
                                 face_values[displacement].value(j, q))) *
                              face_values.JxW(q);
                          }
                      }
                  }
              }
          if (density_mode)
            {
              const std::size_t active = preview.active_index_by_background_cell.at(cell->index());
              const double rho = options.active_density.at(active);
              const double scale = options.minimum_stiffness_ratio +
                (1-options.minimum_stiffness_ratio)*std::pow(rho, options.simp_exponent);
              result.cell_inside_areas[active] = inside_measure_for_cell;
              for (unsigned int i = 0; i < local_dofs; ++i)
                for (unsigned int j = 0; j < local_dofs; ++j)
                  {
                    unscaled_matrices[active][i*local_dofs+j] = local_matrix(i,j);
                    local_matrix(i,j) *= scale;
                  }
            }
          cell->get_dof_indices(indices);
          if (operator_data && density_mode)
            {
              const std::size_t active = preview.active_index_by_background_cell.at(cell->index());
              auto &block = operator_data->cell_stiffness_derivatives.at(active);
              block.dof_indices.assign(indices.begin(), indices.end());
              const double factor = (1-options.minimum_stiffness_ratio) * options.simp_exponent *
                std::pow(options.active_density[active], options.simp_exponent-1);
              block.entries = unscaled_matrices[active];
              for (double &entry : block.entries) entry *= factor;
            }
          matrix.add(indices, local_matrix);
          rhs.add(indices, local_rhs);
          if (options.ghost_penalty > 0.0)
            for (const unsigned int face : cell->face_indices())
              if (face_has_ghost_penalty(cell, face))
                {
                  ghost_values.reinit(
                    cell, face, numbers::invalid_unsigned_int,
                    cell->neighbor(face), cell->neighbor_of_neighbor(face),
                    numbers::invalid_unsigned_int);
                  const unsigned int interface_dofs =
                    ghost_values.n_current_interface_dofs();
                  FullMatrix<double> stabilization(interface_dofs,
                                                    interface_dofs);
                  const double h = cell->minimum_vertex_distance();
                  const double elastic_scale =
                    2.0 * options.young_modulus /
                    (2.0 * (1.0 + options.poisson_ratio)) +
                    options.young_modulus * options.poisson_ratio /
                      ((1.0 + options.poisson_ratio) *
                       (1.0 - 2.0 * options.poisson_ratio));
                  for (unsigned int q = 0;
                       q < ghost_values.n_quadrature_points; ++q)
                    {
                      const Tensor<1, 2> normal =
                        ghost_values.normal_vector(q);
                      for (unsigned int i = 0; i < interface_dofs; ++i)
                        for (unsigned int j = 0; j < interface_dofs; ++j)
                          {
                            double normal_derivative_product = 0.0;
                            for (unsigned int component = 0; component < 2;
                                 ++component)
                              normal_derivative_product +=
                                (ghost_values.jump_in_shape_gradients(
                                   i, q, component) * normal) *
                                (ghost_values.jump_in_shape_gradients(
                                   j, q, component) * normal);
                            stabilization(i, j) +=
                              0.5 * options.ghost_penalty * elastic_scale * h *
                              normal_derivative_product *
                              ghost_values.JxW(q);
                          }
                    }
                  matrix.add(ghost_values.get_interface_dof_indices(),
                             stabilization);
                }
        }
    if (result.empty_intersected_cells != 0)
      throw std::runtime_error(
        "sampled cut-elasticity operator has intersected cells with empty surface quadrature");
    if (result.intersected_cells == 0)
      result.minimum_intersected_quadrature_fraction = 0.0;
    for (const unsigned int tag : selected_box_tags)
      if (selected_box_measure_by_tag[tag] <= 0.0)
        throw std::invalid_argument(
          "selected elasticity box boundary tag has no physical level-set portion: " +
          std::to_string(tag));
    for (const auto &[tag, measure] : physical_box_measure_by_tag)
      if (measure > 0.0 && selected_box_tags.count(tag) == 0)
        result.manufactured_boundary_complete = false;
    result.linear_solver = options.linear_solver;
    if (operator_data)
      {
        if (!options.free_interface_compliance)
          throw std::invalid_argument("operator export requires free-interface compliance");
        operator_data->active_background_cell_indices =
          preview.active_background_cell_indices;
        if (density_mode)
          {
            operator_data->cell_inside_areas = result.cell_inside_areas;
            double area = 0.;
            for (const double value : result.cell_inside_areas) area += value;
            if (!(area > 0.)) throw std::runtime_error("zero cut-elasticity area");
            operator_data->cell_volume_gradient.resize(result.cell_inside_areas.size());
            for (std::size_t i = 0; i < result.cell_inside_areas.size(); ++i)
              {
                operator_data->cell_volume_gradient[i] = result.cell_inside_areas[i]/area;
                operator_data->design_volume_fraction += operator_data->cell_volume_gradient[i] *
                  options.active_density[i];
              }
          }
        operator_data->rows.resize(dofs.n_dofs());
        operator_data->load.resize(dofs.n_dofs());
        for (std::size_t i = 0; i < dofs.n_dofs(); ++i)
          {
            operator_data->load[i] = rhs[i];
            for (auto entry = matrix.begin(i); entry != matrix.end(i); ++entry)
              if (entry->value() != 0.)
                operator_data->rows[i].emplace_back(entry->column(), entry->value());
          }
        if (!solve_state)
          return result;
      }
    if (options.linear_solver == "SparseDirectUMFPACK")
      {
        SparseDirectUMFPACK solver;
        auto begin = std::chrono::steady_clock::now();
        solver.initialize(matrix);
        result.preconditioner_setup_seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                        begin).count();
        begin = std::chrono::steady_clock::now();
        solver.vmult(solution, rhs);
        result.linear_solve_seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                        begin).count();
        result.preconditioner = "direct_factorization";
      }
    else
      {
        SolverControl control(
          options.maximum_iterations,
          options.relative_tolerance * std::max(rhs.l2_norm(), 1e-30));
        SolverCG<Vector<double>> solver(control);
        if (options.linear_solver == "CGJacobi")
          {
            PreconditionJacobi<SparseMatrix<double>> preconditioner;
            const auto setup_begin = std::chrono::steady_clock::now();
            preconditioner.initialize(
              matrix, PreconditionJacobi<SparseMatrix<double>>::AdditionalData(1.0));
            result.preconditioner_setup_seconds =
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            setup_begin).count();
            const auto solve_begin = std::chrono::steady_clock::now();
            solver.solve(matrix, solution, rhs, preconditioner);
            result.linear_solve_seconds =
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            solve_begin).count();
            result.preconditioner = "Jacobi";
          }
        else if (options.linear_solver == "CGSSOR")
          {
            PreconditionSSOR<SparseMatrix<double>> preconditioner;
            const auto setup_begin = std::chrono::steady_clock::now();
            preconditioner.initialize(matrix, options.ssor_omega);
            result.preconditioner_setup_seconds =
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            setup_begin).count();
            const auto solve_begin = std::chrono::steady_clock::now();
            solver.solve(matrix, solution, rhs, preconditioner);
            result.linear_solve_seconds =
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            solve_begin).count();
            result.preconditioner = "SSOR";
          }
        else if (options.linear_solver == "CGChebyshev")
          {
            using Chebyshev =
              PreconditionChebyshev<SparseMatrix<double>, Vector<double>>;
            Chebyshev preconditioner;
            typename Chebyshev::AdditionalData data;
            data.degree = options.chebyshev_degree;
            data.smoothing_range = 15.0;
            data.eig_cg_n_iterations = 8;
            const auto setup_begin = std::chrono::steady_clock::now();
            preconditioner.initialize(matrix, data);
            result.preconditioner_setup_seconds =
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            setup_begin).count();
            const auto solve_begin = std::chrono::steady_clock::now();
            solver.solve(matrix, solution, rhs, preconditioner);
            result.linear_solve_seconds =
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            solve_begin).count();
            result.preconditioner = "Chebyshev";
          }
        else
          {
            result.preconditioner = "none";
            PreconditionIdentity preconditioner;
            const auto solve_begin = std::chrono::steady_clock::now();
            solver.solve(matrix, solution, rhs, preconditioner);
            result.linear_solve_seconds =
              std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            solve_begin).count();
          }
        result.linear_iterations = control.last_step();
      }

    Vector<double> residual(dofs.n_dofs());
    if (operator_data)
      {
        operator_data->state.resize(dofs.n_dofs());
        for (std::size_t i = 0; i < dofs.n_dofs(); ++i)
          operator_data->state[i] = solution[i];
        const std::size_t nx = level_set.nx(), ny = level_set.ny();
        const double hx = (level_set.x_max()-level_set.x_min())/(nx-1);
        const double hy = (level_set.y_max()-level_set.y_min())/(ny-1);
        operator_data->nodal_state.assign(2*nx*ny,0.);
        for (const auto &cell : dofs.active_cell_iterators())
          if (cell->active_fe_index() == 0)
            for (unsigned int v = 0; v < 4; ++v)
              {
                const auto point = cell->vertex(v);
                const auto i = static_cast<std::size_t>(std::llround((point[0]-level_set.x_min())/hx));
                const auto j = static_cast<std::size_t>(std::llround((point[1]-level_set.y_min())/hy));
                for (unsigned int c = 0; c < 2; ++c)
                  operator_data->nodal_state[2*(j*nx+i)+c] = solution[cell->vertex_dof_index(v,c)];
              }
        for (const auto &cell : dofs.active_cell_iterators())
          if (cell->active_fe_index() == 0)
            {
              cell->get_dof_indices(indices);
              const auto &points = elements[0].get_unit_support_points();
              for (std::size_t k = 0; k < indices.size(); ++k)
                {
                  const auto point = cell->vertex((points[k][0] > .5 ? 1 : 0) +
                                                  (points[k][1] > .5 ? 2 : 0));
                  const auto i = static_cast<std::size_t>(std::llround((point[0]-level_set.x_min())/hx));
                  const auto j = static_cast<std::size_t>(std::llround((point[1]-level_set.y_min())/hy));
                  const auto c = elements[0].system_to_component_index(k).first;
                  if (std::abs(operator_data->nodal_state[2*(j*nx+i)+c]-solution[indices[k]]) > 1e-12)
                    throw std::runtime_error("elasticity nodal state mapping mismatch");
                }
            }
      }
    matrix.vmult(residual, solution);
    residual -= rhs;
    result.relative_algebraic_residual =
      residual.linfty_norm() / std::max(1.0, rhs.linfty_norm());
    if (options.free_interface_compliance)
      {
        if (physical_box_measure_by_tag[11] <= 0.0)
          throw std::invalid_argument("elasticity load face has no physical measure");
        result.compliance = rhs * solution;
        if (density_mode)
          {
            double area = 0;
            for (const double value : result.cell_inside_areas) area += value;
            if (!(area > 0)) throw std::runtime_error("zero cut-elasticity area");
            for (const auto &cell : dofs.active_cell_iterators())
              if (cell->active_fe_index() == 0)
                {
                  const std::size_t active = preview.active_index_by_background_cell.at(cell->index());
                  const double rho = options.active_density[active];
                  result.design_volume_fraction += result.cell_inside_areas[active]*rho/area;
                  result.cell_volume_gradient[active] = result.cell_inside_areas[active]/area;
                  cell->get_dof_indices(indices);
                  double energy = 0;
                  for (unsigned int i = 0; i < local_dofs; ++i)
                    for (unsigned int j = 0; j < local_dofs; ++j)
                      energy += solution[indices[i]] * unscaled_matrices[active][i*local_dofs+j] *
                                solution[indices[j]];
                  result.compliance_density_gradient[active] =
                    -(1-options.minimum_stiffness_ratio)*options.simp_exponent*
                    std::pow(rho, options.simp_exponent-1)*energy;
                }
            return result;
          }
        result.compliance_shape_nodal_weights.assign(level_set.nx()*level_set.ny(), 0.0);
        const double dx = (level_set.x_max()-level_set.x_min()) / level_set.cells_x();
        const double dy = (level_set.y_max()-level_set.y_min()) / level_set.cells_y();
        for (const auto &cell : dofs.active_cell_iterators())
          if (cell->active_fe_index() == 0)
            {
              values.reinit(cell);
              const auto &surface = values.get_surface_fe_values();
              if (!surface) continue;
              cell->get_dof_indices(indices);
              const std::size_t i = cell->index() % level_set.cells_x();
              const std::size_t j = cell->index() / level_set.cells_x();
              const std::array<std::size_t, 4> nodes{{j*level_set.nx()+i,
                j*level_set.nx()+i+1, (j+1)*level_set.nx()+i+1,
                (j+1)*level_set.nx()+i}};
              for (const unsigned int q : surface->quadrature_point_indices())
                {
                  Tensor<2, 2> gradient;
                  for (const unsigned int k : surface->dof_indices())
                    gradient += solution[indices[k]] * surface->operator[](displacement).gradient(k, q);
                  const auto strain = symmetrize(gradient);
                  const double energy = scalar_product(stress(strain, options), strain);
                  const auto &point = surface->quadrature_point(q);
                  const double x = std::clamp((point[0]-level_set.x_min()-i*dx)/dx, 0.0, 1.0);
                  const double y = std::clamp((point[1]-level_set.y_min()-j*dy)/dy, 0.0, 1.0);
                  const std::array<double, 4> basis{{(1-x)*(1-y), x*(1-y), x*y, (1-x)*y}};
                  for (unsigned int k = 0; k < 4; ++k)
                    result.compliance_shape_nodal_weights[nodes[k]] -=
                      energy * basis[k] * surface->JxW(q);
                }
            }
        return result;
      }
    NonMatching::RegionUpdateFlags error_flags;
    error_flags.inside = update_values | update_JxW_values |
                         update_quadrature_points;
    NonMatching::FEValues<2> error_values(
      elements, quadrature, error_flags, classifier, level_dofs, level_values);
    double error_squared = 0.0;
    for (const auto &cell : dofs.active_cell_iterators())
      if (cell->active_fe_index() == 0)
        {
          error_values.reinit(cell);
          const auto &inside = error_values.get_inside_fe_values();
          if (inside)
            for (const unsigned int q : inside->quadrature_point_indices())
              {
                Tensor<1, 2> numerical;
                cell->get_dof_indices(indices);
                for (const unsigned int i : inside->dof_indices())
                  numerical += solution[indices[i]] *
                    inside->operator[](displacement).value(i, q);
                const auto difference = numerical - exact_value(
                  inside->quadrature_point(q), options);
                error_squared += difference * difference * inside->JxW(q);
              }
        }
    result.l2_displacement_error = std::sqrt(error_squared);

    double traction_difference_squared = 0.0;
    double exact_traction_squared = 0.0;
    Tensor<1, 2> resultant;
    const auto reference_stress = stress(
      symmetrize(exact_gradient(options)), options);
    for (const auto &cell : dofs.active_cell_iterators())
      if (cell->active_fe_index() == 0)
        {
          values.reinit(cell);
          const auto &surface = values.get_surface_fe_values();
          cell->get_dof_indices(indices);
          if (surface)
            for (const unsigned int q : surface->quadrature_point_indices())
              {
                Tensor<2, 2> gradient;
                for (const unsigned int i : surface->dof_indices())
                  gradient += solution[indices[i]] *
                    surface->operator[](displacement).gradient(i, q);
                const auto numerical_stress = stress(symmetrize(gradient), options);
                const auto normal = surface->normal_vector(q);
                const auto traction = numerical_stress * normal;
                const auto exact_traction = reference_stress * normal;
                const auto difference = traction - exact_traction;
                traction_difference_squared +=
                  difference * difference * surface->JxW(q);
                exact_traction_squared +=
                  exact_traction * exact_traction * surface->JxW(q);
                resultant += traction * surface->JxW(q);
              }
          for (const unsigned int face : cell->face_indices())
            if (cell->at_boundary(face))
              {
                exterior_values.reinit(cell, face);
                const auto &inside_face = exterior_values.get_inside_fe_values();
                if (!inside_face)
                  continue;
                const auto &face_values = inside_face->get_fe_face_values(0);
                const bool selected = selected_box_tags.count(
                  cell->face(face)->boundary_id()) != 0;
                for (const unsigned int q : face_values.quadrature_point_indices())
                  {
                    Tensor<2, 2> gradient;
                    for (unsigned int i = 0; i < local_dofs; ++i)
                      gradient += solution[indices[i]] *
                        face_values[displacement].gradient(i, q);
                    const auto traction = stress(symmetrize(gradient), options) *
                      face_values.normal_vector(q);
                    resultant += traction * face_values.JxW(q);
                    const auto reference_traction = selected ?
                      reference_stress * face_values.normal_vector(q) :
                      Tensor<1, 2>();
                    const auto difference = traction - reference_traction;
                    traction_difference_squared +=
                      difference * difference * face_values.JxW(q);
                    if (selected)
                      exact_traction_squared += reference_traction *
                        reference_traction * face_values.JxW(q);
                  }
              }
        }
    result.relative_traction_error = std::sqrt(
      traction_difference_squared / std::max(exact_traction_squared, 1e-30));
    result.relative_force_imbalance =
      resultant.norm() / std::sqrt(std::max(exact_traction_squared, 1e-30));
    return result;
  }

  ImplicitElasticityPatchResult2D solve_implicit_elasticity_sampled_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticityReferenceOptions2D &options)
  {
    return solve_implicit_elasticity_impl(level_set, options, nullptr, true);
  }

  ImplicitElasticityOperator2D assemble_implicit_elasticity_operator_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticityReferenceOptions2D &options,
    const bool solve_state)
  {
    ImplicitElasticityOperator2D data;
    solve_implicit_elasticity_impl(level_set, options, &data, solve_state);
    return data;
  }

  ImplicitElasticityPatchResult2D solve_implicit_elasticity_patch_2d()
  {
    constexpr std::size_t nx = 33;
    constexpr std::size_t ny = 29;
    constexpr double x_min = -1.2;
    constexpr double x_max = 1.2;
    constexpr double y_min = -1.1;
    constexpr double y_max = 1.1;
    constexpr double center_x = 0.08;
    constexpr double center_y = -0.06;
    constexpr double radius_x = 0.72;
    constexpr double radius_y = 0.48;
    std::vector<double> samples;
    samples.reserve(nx * ny);
    for (std::size_t j = 0; j < ny; ++j)
      for (std::size_t i = 0; i < nx; ++i)
        {
          const double x = x_min + (x_max - x_min) * i / (nx - 1);
          const double y = y_min + (y_max - y_min) * j / (ny - 1);
          samples.push_back(
            std::hypot((x - center_x) / radius_x,
                       (y - center_y) / radius_y) - 1.0);
        }
    const geometry::SampledLevelSet2D level_set(
      x_min, x_max, y_min, y_max, nx, ny, std::move(samples));
    return solve_implicit_elasticity_sampled_2d(level_set);
  }
}
