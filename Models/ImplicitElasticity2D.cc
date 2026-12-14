#include "ImplicitElasticity2D.hpp"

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
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/non_matching/fe_values.h>
#include <deal.II/non_matching/mesh_classifier.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <cmath>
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
        return field_.signed_distance({point[0], point[1]});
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
            options.nitsche_penalty > 0.0))
        throw std::invalid_argument("invalid sampled cut-elasticity options");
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
      for (std::size_t i = 0; i < level_set.nx(); ++i)
        if (level_set.sample(i, 0) <= 0.0 ||
            level_set.sample(i, level_set.ny() - 1) <= 0.0)
          throw std::invalid_argument(
            "sampled cut-elasticity domain must lie strictly inside the background box");
      for (std::size_t j = 0; j < level_set.ny(); ++j)
        if (level_set.sample(0, j) <= 0.0 ||
            level_set.sample(level_set.nx() - 1, j) <= 0.0)
          throw std::invalid_argument(
            "sampled cut-elasticity domain must lie strictly inside the background box");
    }
  }

  ImplicitElasticityPatchResult2D solve_implicit_elasticity_sampled_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitElasticityReferenceOptions2D &options)
  {
    using namespace dealii;
    validate_options(level_set, options);
    const auto preview = geometry::make_cut_cell_domain_2d(level_set, 12);
    if (preview.active_background_cell_indices.empty() ||
        preview.interface_segments.empty())
      throw std::invalid_argument(
        "sampled cut-elasticity domain must contain an interior and interface");

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation,
      {static_cast<unsigned int>(level_set.cells_x()),
       static_cast<unsigned int>(level_set.cells_y())},
      Point<2>(level_set.x_min(), level_set.y_min()),
      Point<2>(level_set.x_max(), level_set.y_max()));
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
    const QGauss<1> quadrature(2);
    NonMatching::RegionUpdateFlags flags;
    flags.inside = update_values | update_gradients | update_JxW_values |
                   update_quadrature_points;
    flags.surface = update_values | update_gradients | update_JxW_values |
                    update_quadrature_points | update_normal_vectors;
    NonMatching::FEValues<2> values(
      elements, quadrature, flags, classifier, level_dofs, level_values);
    const unsigned int local_dofs = elements[0].n_dofs_per_cell();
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
          if (surface)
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
          cell->get_dof_indices(indices);
          matrix.add(indices, local_matrix);
          rhs.add(indices, local_rhs);
        }
    if (result.empty_intersected_cells != 0)
      throw std::runtime_error(
        "sampled cut-elasticity operator has intersected cells with empty surface quadrature");
    SparseDirectUMFPACK solver;
    solver.initialize(matrix);
    solver.vmult(solution, rhs);

    Vector<double> residual(dofs.n_dofs());
    matrix.vmult(residual, solution);
    residual -= rhs;
    result.relative_algebraic_residual =
      residual.linfty_norm() / std::max(1.0, rhs.linfty_norm());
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
          if (!surface)
            continue;
          cell->get_dof_indices(indices);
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
        }
    result.relative_traction_error = std::sqrt(
      traction_difference_squared / std::max(exact_traction_squared, 1e-30));
    result.relative_force_imbalance =
      resultant.norm() / std::sqrt(std::max(exact_traction_squared, 1e-30));
    return result;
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
