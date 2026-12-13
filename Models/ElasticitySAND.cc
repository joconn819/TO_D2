#include "ElasticitySAND.hpp"
#include "../Responses/ElasticityStress.hpp"

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace topd2
{
  using namespace dealii;

  namespace
  {
    double simp_modulus(const double density,
                        const ElasticitySANDOptions2D &options)
    {
      const double void_modulus =
        options.minimum_stiffness_ratio * options.young_modulus;
      return void_modulus +
        (options.young_modulus - void_modulus) *
          std::pow(density, options.simp_penalty);
    }

    double simp_modulus_derivative(const double density,
                                   const ElasticitySANDOptions2D &options)
    {
      const double void_modulus =
        options.minimum_stiffness_ratio * options.young_modulus;
      return (options.young_modulus - void_modulus) *
        options.simp_penalty * std::pow(density, options.simp_penalty - 1.0);
    }
  }

  struct ElasticitySANDOperator2D::Implementation
  {
    explicit Implementation(const ElasticitySANDOptions2D &input)
      : options(input)
      , finite_element(FE_Q<2>(1), 2)
      , dof_handler(triangulation)
    {
      validate_options();
      const std::size_t cell_count =
        static_cast<std::size_t>(options.subdivisions_x) *
        options.subdivisions_y;
      // Bound mesh storage before asking deal.II to allocate the triangulation.
      // The first SAND optimizer will be much smaller because its KKT system
      // is dense; this operator cap keeps standalone experiments bounded too.
      if (cell_count > 100000 ||
          cell_count > std::numeric_limits<unsigned int>::max())
        throw std::invalid_argument(
          "elasticity SAND operator supports at most 100000 cells");
      cells = static_cast<unsigned int>(cell_count);

      GridGenerator::subdivided_hyper_rectangle(
        triangulation,
        {options.subdivisions_x, options.subdivisions_y},
        Point<2>(options.domain.origin_x, options.domain.origin_y),
        Point<2>(options.domain.x_max(), options.domain.y_max()));
      const double tolerance = options.domain.coordinate_tolerance();
      for (const auto &cell : triangulation.cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              if (std::abs(face->center()[0] - options.domain.origin_x) <=
                  tolerance)
                face->set_boundary_id(1);
              else if (std::abs(face->center()[0] - options.domain.x_max()) <=
                       tolerance)
                face->set_boundary_id(2);
            }

      dof_handler.distribute_dofs(finite_element);
      if (dof_handler.n_dofs() > std::numeric_limits<unsigned int>::max())
        throw std::invalid_argument("elasticity SAND DoF count is too large");
      dofs = static_cast<unsigned int>(dof_handler.n_dofs());

      DoFTools::make_hanging_node_constraints(dof_handler, constraints);
      VectorTools::interpolate_boundary_values(
        dof_handler, 1, Functions::ZeroFunction<2>(2), constraints);
      constraints.close();
      constrained.resize(dofs, 0);
      for (unsigned int i = 0; i < dofs; ++i)
        constrained[i] = constraints.is_constrained(i);

      assemble_unit_cell_matrix();
      load_cases = options.load_cases;
      if (load_cases.empty())
        load_cases.push_back({"default", 1.0, options.vertical_resultant,
                              options.load_patch_center_y,
                              options.load_patch_width_y});
      double total_weight = 0.0;
      for (const auto &load_case : load_cases)
        {
          if (load_case.name.empty() || !(std::isfinite(load_case.weight) &&
              load_case.weight > 0.0) ||
              !std::isfinite(load_case.vertical_resultant) ||
              !std::isfinite(load_case.patch_center_y) ||
              !(std::isfinite(load_case.patch_width_y) &&
                load_case.patch_width_y > 0.0 &&
                load_case.patch_width_y <= 1.0 &&
                load_case.patch_center_y - 0.5 * load_case.patch_width_y >= 0.0 &&
                load_case.patch_center_y + 0.5 * load_case.patch_width_y <= 1.0))
            throw std::invalid_argument("invalid elasticity SAND load case");
          total_weight += load_case.weight;
        }
      if (!std::isfinite(total_weight) || std::abs(total_weight - 1.0) > 1e-10)
        throw std::invalid_argument(
          "elasticity SAND load case weights must sum to one");
      rhs_cases.resize(load_cases.size());
      for (unsigned int i = 0; i < load_cases.size(); ++i)
        assemble_load_vector(load_cases[i], rhs_cases[i]);
    }

    void validate_options() const
    {
      if (options.subdivisions_x == 0 || options.subdivisions_y == 0 ||
          !options.domain.is_valid() ||
          !(std::isfinite(options.young_modulus) &&
            options.young_modulus > 0.0) ||
          !(std::isfinite(options.poisson_ratio) &&
            options.poisson_ratio > -1.0 && options.poisson_ratio < 0.5) ||
          !(std::isfinite(options.simp_penalty) &&
            options.simp_penalty > 0.0) ||
          !(std::isfinite(options.minimum_density) &&
            options.minimum_density > 0.0 &&
            options.minimum_density <= 1.0) ||
          !(std::isfinite(options.minimum_stiffness_ratio) &&
            options.minimum_stiffness_ratio > 0.0 &&
            options.minimum_stiffness_ratio < 1.0) ||
          (!options.load_cases.size() && !std::isfinite(options.vertical_resultant)) ||
          !(std::isfinite(options.load_patch_center_y) &&
            std::isfinite(options.load_patch_width_y) &&
            options.load_patch_width_y > 0.0 &&
            options.load_patch_width_y <= 1.0 &&
            options.load_patch_center_y -
                0.5 * options.load_patch_width_y >= 0.0 &&
            options.load_patch_center_y +
                0.5 * options.load_patch_width_y <= 1.0))
        throw std::invalid_argument("invalid 2D elasticity SAND options");
    }

    unsigned int structured_cell_index(const Point<2> &center) const
    {
      const double x = std::clamp(
        (center[0] - options.domain.origin_x) / options.domain.width,
        0.0, 1.0 - 1e-14);
      const double y = std::clamp(
        (center[1] - options.domain.origin_y) / options.domain.height,
        0.0, 1.0 - 1e-14);
      const unsigned int ix = std::min(
        options.subdivisions_x - 1,
        static_cast<unsigned int>(std::floor(
          x * options.subdivisions_x)));
      const unsigned int iy = std::min(
        options.subdivisions_y - 1,
        static_cast<unsigned int>(std::floor(
          y * options.subdivisions_y)));
      return ix + options.subdivisions_x * iy;
    }

    void assemble_unit_cell_matrix()
    {
      const QGauss<2> quadrature(2);
      FEValues<2> fe_values(
        finite_element, quadrature,
        update_gradients | update_JxW_values);
      const FEValuesExtractors::Vector displacement(0);
      const unsigned int local_dofs = finite_element.n_dofs_per_cell();
      unit_cell_matrix.reinit(local_dofs, local_dofs);
      const double lambda_unit = options.poisson_ratio /
        ((1.0 + options.poisson_ratio) *
         (1.0 - 2.0 * options.poisson_ratio));
      const double mu_unit = 1.0 / (2.0 * (1.0 + options.poisson_ratio));
      const auto cell = dof_handler.begin_active();
      fe_values.reinit(cell);
      for (unsigned int i = 0; i < local_dofs; ++i)
        for (unsigned int j = 0; j < local_dofs; ++j)
          for (unsigned int q = 0; q < quadrature.size(); ++q)
            {
              const auto strain_i =
                fe_values[displacement].symmetric_gradient(i, q);
              const auto strain_j =
                fe_values[displacement].symmetric_gradient(j, q);
              unit_cell_matrix(i, j) += options.young_modulus *
                (2.0 * mu_unit * scalar_product(strain_i, strain_j) +
                 lambda_unit * trace(strain_i) * trace(strain_j)) *
                fe_values.JxW(q);
            }
    }

    void assemble_load_vector(const ElasticitySANDLoadCase2D &load_case,
                              std::vector<double> &load_rhs) const
    {
      load_rhs.assign(dofs, 0.0);
      const double lower = options.domain.y(
        load_case.patch_center_y - 0.5 * load_case.patch_width_y);
      const double upper = options.domain.y(
        load_case.patch_center_y + 0.5 * load_case.patch_width_y);
      const double traction = load_case.vertical_resultant / (upper - lower);
      const QGauss<1> quadrature(2);
      const MappingQ1<2> mapping;
      const FEValuesExtractors::Vector displacement(0);
      const unsigned int local_dofs = finite_element.n_dofs_per_cell();
      std::vector<types::global_dof_index> indices(local_dofs);
      Vector<double> local_rhs(local_dofs);

      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          cell->get_dof_indices(indices);
          local_rhs = 0.0;
          for (const auto &face : cell->face_iterators())
            if (face->at_boundary() && face->boundary_id() == 2)
              {
                double face_lower = std::numeric_limits<double>::infinity();
                double face_upper = -std::numeric_limits<double>::infinity();
                for (unsigned int vertex = 0;
                     vertex < GeometryInfo<2>::vertices_per_face; ++vertex)
                  {
                    face_lower = std::min(
                      face_lower, face->vertex(vertex)[1]);
                    face_upper = std::max(
                      face_upper, face->vertex(vertex)[1]);
                  }
                const double clipped_lower = std::max(face_lower, lower);
                const double clipped_upper = std::min(face_upper, upper);
                if (clipped_upper <= clipped_lower)
                  continue;
                const double length = clipped_upper - clipped_lower;
                for (unsigned int q = 0; q < quadrature.size(); ++q)
                  {
                    const Point<2> point(
                      face->center()[0],
                      clipped_lower + quadrature.point(q)[0] * length);
                    const Point<2> unit_point =
                      mapping.transform_real_to_unit_cell(cell, point);
                    const double weight = quadrature.weight(q) * length;
                    for (unsigned int i = 0; i < local_dofs; ++i)
                      local_rhs[i] += traction *
                        finite_element.shape_value_component(
                          i, unit_point, 1) * weight;
                  }
              }
          for (unsigned int i = 0; i < local_dofs; ++i)
            if (!constrained[indices[i]])
              load_rhs[indices[i]] += local_rhs[i];
        }
    }

    void validate_state(const std::vector<double> &state) const
    {
      if (state.size() != dofs)
        throw std::invalid_argument(
          "elasticity SAND state vector size mismatch");
      if (!std::all_of(state.begin(), state.end(),
                       [](const double value) { return std::isfinite(value); }))
        throw std::invalid_argument(
          "elasticity SAND state must contain only finite values");
    }

    void validate_density(const std::vector<double> &density) const
    {
      if (density.size() != cells)
        throw std::invalid_argument(
          "elasticity SAND density vector size mismatch");
      for (const double value : density)
        if (!(std::isfinite(value) && value >= options.minimum_density &&
              value <= 1.0))
          throw std::invalid_argument(
            "elasticity SAND densities must be finite and within configured bounds");
    }

    void local_vector(const std::vector<double> &global,
                      const std::vector<types::global_dof_index> &indices,
                      Vector<double> &local) const
    {
      for (unsigned int i = 0; i < indices.size(); ++i)
        local[i] = constrained[indices[i]] ? 0.0 : global[indices[i]];
    }

    std::vector<double> apply_state(const std::vector<double> &direction,
                                    const std::vector<double> &density) const
    {
      validate_state(direction);
      validate_density(density);
      std::vector<double> result(dofs, 0.0);
      const unsigned int local_dofs = finite_element.n_dofs_per_cell();
      Vector<double> local_direction(local_dofs);
      Vector<double> local_result(local_dofs);
      std::vector<types::global_dof_index> indices(local_dofs);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          cell->get_dof_indices(indices);
          local_vector(direction, indices, local_direction);
          const double scale =
            simp_modulus(density[structured_cell_index(cell->center())],
                         options) / options.young_modulus;
          local_result = 0.0;
          unit_cell_matrix.vmult(local_result, local_direction);
          for (unsigned int i = 0; i < local_dofs; ++i)
            if (!constrained[indices[i]])
              result[indices[i]] += scale * local_result[i];
        }
      for (unsigned int i = 0; i < dofs; ++i)
        if (constrained[i])
          result[i] = direction[i];
      return result;
    }

    ElasticitySANDOptions2D options;
    Triangulation<2> triangulation;
    FESystem<2> finite_element;
    DoFHandler<2> dof_handler;
    AffineConstraints<double> constraints;
    std::vector<unsigned char> constrained;
    std::vector<ElasticitySANDLoadCase2D> load_cases;
    std::vector<std::vector<double>> rhs_cases;
    FullMatrix<double> unit_cell_matrix;
    unsigned int cells = 0;
    unsigned int dofs = 0;
  };

  ElasticitySANDOperator2D::ElasticitySANDOperator2D(
    const ElasticitySANDOptions2D &options)
    : implementation_(std::make_unique<Implementation>(options))
  {}

  ElasticitySANDOperator2D::~ElasticitySANDOperator2D() = default;
  ElasticitySANDOperator2D::ElasticitySANDOperator2D(
    ElasticitySANDOperator2D &&) noexcept = default;
  ElasticitySANDOperator2D &ElasticitySANDOperator2D::operator=(
    ElasticitySANDOperator2D &&) noexcept = default;

  unsigned int ElasticitySANDOperator2D::n_dofs() const
  {
    return implementation_->dofs;
  }

  unsigned int ElasticitySANDOperator2D::n_cells() const
  {
    return implementation_->cells;
  }

  unsigned int ElasticitySANDOperator2D::n_load_cases() const
  {
    return static_cast<unsigned int>(implementation_->load_cases.size());
  }

  std::vector<double> ElasticitySANDOperator2D::residual(
    const std::vector<double> &displacement,
    const std::vector<double> &density,
    const unsigned int load_case) const
  {
    if (load_case >= implementation_->rhs_cases.size())
      throw std::out_of_range("elasticity SAND load case index out of range");
    auto result = implementation_->apply_state(displacement, density);
    for (unsigned int i = 0; i < result.size(); ++i)
      if (!implementation_->constrained[i])
        result[i] -= implementation_->rhs_cases[load_case][i];
    return result;
  }

  ElasticitySANDJacobianRows2D
  ElasticitySANDOperator2D::assemble_residual_jacobian_rows(
    const std::vector<double> &displacement,
    const std::vector<double> &density) const
  {
    auto &impl = *implementation_;
    impl.validate_state(displacement);
    impl.validate_density(density);

    // Ordered maps make the output deterministic and combine shared global
    // state columns contributed by neighboring cells.
    std::vector<std::map<unsigned int, double>> assembled(impl.dofs);
    const unsigned int local_dofs = impl.finite_element.n_dofs_per_cell();
    Vector<double> local_state(local_dofs);
    Vector<double> local_stiffness_state(local_dofs);
    std::vector<types::global_dof_index> indices(local_dofs);
    for (const auto &cell : impl.dof_handler.active_cell_iterators())
      {
        cell->get_dof_indices(indices);
        impl.local_vector(displacement, indices, local_state);
        const unsigned int cell_index =
          impl.structured_cell_index(cell->center());
        impl.unit_cell_matrix.vmult(local_stiffness_state, local_state);
        const double stiffness_scale =
          simp_modulus(density[cell_index], impl.options) /
          impl.options.young_modulus;
        const double density_scale =
          simp_modulus_derivative(density[cell_index], impl.options) /
          impl.options.young_modulus;

        for (unsigned int i = 0; i < local_dofs; ++i)
          {
            const unsigned int row = indices[i];
            if (impl.constrained[row])
              continue;
            assembled[row][cell_index] +=
              density_scale * local_stiffness_state[i];
            for (unsigned int j = 0; j < local_dofs; ++j)
              if (!impl.constrained[indices[j]])
                assembled[row][impl.cells + indices[j]] +=
                  stiffness_scale * impl.unit_cell_matrix(i, j);
          }
      }

    ElasticitySANDJacobianRows2D rows(impl.dofs);
    for (unsigned int row = 0; row < impl.dofs; ++row)
      {
        if (impl.constrained[row])
          rows[row].emplace_back(impl.cells + row, 1.0);
        else
          for (const auto &[column, value] : assembled[row])
            if (value != 0.0)
              rows[row].emplace_back(column, value);
      }
    return rows;
  }

  std::vector<double> ElasticitySANDOperator2D::apply_state_jacobian(
    const std::vector<double> &direction,
    const std::vector<double> &density) const
  {
    return implementation_->apply_state(direction, density);
  }

  std::vector<double>
  ElasticitySANDOperator2D::apply_state_jacobian_transpose(
    const std::vector<double> &direction,
    const std::vector<double> &density) const
  {
    return implementation_->apply_state(direction, density);
  }

  std::vector<double> ElasticitySANDOperator2D::apply_design_jacobian(
    const std::vector<double> &displacement,
    const std::vector<double> &density,
    const std::vector<double> &direction) const
  {
    auto &impl = *implementation_;
    impl.validate_state(displacement);
    impl.validate_density(density);
    if (direction.size() != impl.cells)
      throw std::invalid_argument(
        "elasticity SAND design direction size mismatch");
    if (!std::all_of(direction.begin(), direction.end(),
                     [](const double value) { return std::isfinite(value); }))
      throw std::invalid_argument(
        "elasticity SAND design direction must be finite");

    std::vector<double> result(impl.dofs, 0.0);
    const unsigned int local_dofs = impl.finite_element.n_dofs_per_cell();
    Vector<double> local_state(local_dofs);
    Vector<double> local_result(local_dofs);
    std::vector<types::global_dof_index> indices(local_dofs);
    for (const auto &cell : impl.dof_handler.active_cell_iterators())
      {
        cell->get_dof_indices(indices);
        impl.local_vector(displacement, indices, local_state);
        const unsigned int cell_index =
          impl.structured_cell_index(cell->center());
        impl.unit_cell_matrix.vmult(local_result, local_state);
        const double scale = simp_modulus_derivative(
          density[cell_index], impl.options) / impl.options.young_modulus *
          direction[cell_index];
        for (unsigned int i = 0; i < local_dofs; ++i)
          if (!impl.constrained[indices[i]])
            result[indices[i]] += scale * local_result[i];
      }
    return result;
  }

  std::vector<double>
  ElasticitySANDOperator2D::apply_design_jacobian_transpose(
    const std::vector<double> &displacement,
    const std::vector<double> &density,
    const std::vector<double> &direction) const
  {
    auto &impl = *implementation_;
    impl.validate_state(displacement);
    impl.validate_density(density);
    if (direction.size() != impl.dofs)
      throw std::invalid_argument(
        "elasticity SAND residual direction size mismatch");
    if (!std::all_of(direction.begin(), direction.end(),
                     [](const double value) { return std::isfinite(value); }))
      throw std::invalid_argument(
        "elasticity SAND residual direction must be finite");

    std::vector<double> result(impl.cells, 0.0);
    const unsigned int local_dofs = impl.finite_element.n_dofs_per_cell();
    Vector<double> local_state(local_dofs);
    Vector<double> local_direction(local_dofs);
    Vector<double> local_stiffness_state(local_dofs);
    std::vector<types::global_dof_index> indices(local_dofs);
    for (const auto &cell : impl.dof_handler.active_cell_iterators())
      {
        cell->get_dof_indices(indices);
        impl.local_vector(displacement, indices, local_state);
        impl.local_vector(direction, indices, local_direction);
        const unsigned int cell_index =
          impl.structured_cell_index(cell->center());
        impl.unit_cell_matrix.vmult(local_stiffness_state, local_state);
        double contraction = 0.0;
        for (unsigned int i = 0; i < local_dofs; ++i)
          contraction += local_direction[i] * local_stiffness_state[i];
        result[cell_index] +=
          simp_modulus_derivative(density[cell_index], impl.options) /
          impl.options.young_modulus * contraction;
      }
    return result;
  }

  ElasticitySANDResponseEvaluation2D
  ElasticitySANDOperator2D::evaluate_compliance_and_volume(
    const std::vector<double> &displacement,
    const std::vector<double> &density,
    const double maximum_volume_fraction,
    const unsigned int load_case) const
  {
    auto &impl = *implementation_;
    impl.validate_state(displacement);
    impl.validate_density(density);
    if (!(std::isfinite(maximum_volume_fraction) &&
          maximum_volume_fraction >= 0.0 && maximum_volume_fraction <= 1.0))
      throw std::invalid_argument(
        "elasticity SAND maximum volume fraction must lie in [0, 1]");
    if (load_case >= impl.rhs_cases.size())
      throw std::out_of_range("elasticity SAND load case index out of range");

    ElasticitySANDResponseEvaluation2D evaluation;
    evaluation.compliance = std::inner_product(
      impl.rhs_cases[load_case].begin(), impl.rhs_cases[load_case].end(),
      displacement.begin(), 0.0);
    evaluation.volume_fraction = std::accumulate(
      density.begin(), density.end(), 0.0) /
      static_cast<double>(impl.cells);
    evaluation.volume_constraint_residual =
      evaluation.volume_fraction - maximum_volume_fraction;
    evaluation.compliance_displacement_gradient = impl.rhs_cases[load_case];
    evaluation.compliance_density_gradient.assign(impl.cells, 0.0);
    evaluation.volume_displacement_gradient.assign(impl.dofs, 0.0);
    evaluation.volume_density_gradient.assign(
      impl.cells, 1.0 / static_cast<double>(impl.cells));
    if (!(std::isfinite(evaluation.compliance) &&
          std::isfinite(evaluation.volume_fraction)))
      throw std::runtime_error(
        "elasticity SAND response evaluation is non-finite");
    return evaluation;
  }

  ElasticitySANDStressEvaluation2D
  ElasticitySANDOperator2D::evaluate_ks_maximum_von_mises(
    const std::vector<double> &displacement,
    const std::vector<double> &density,
    const double ks_parameter) const
  {
    auto &impl = *implementation_;
    impl.validate_state(displacement);
    impl.validate_density(density);
    if (!(std::isfinite(ks_parameter) && ks_parameter > 0.0))
      throw std::invalid_argument(
        "elasticity SAND KS stress parameter must be positive and finite");

    const QGauss<2> quadrature(2);
    FEValues<2> fe_values(
      impl.finite_element, quadrature, update_gradients);
    const FEValuesExtractors::Vector displacement_component(0);
    const unsigned int local_dofs = impl.finite_element.n_dofs_per_cell();
    Vector<double> local_state(local_dofs);
    std::vector<types::global_dof_index> indices(local_dofs);
    std::vector<double> stresses;
    stresses.reserve(static_cast<std::size_t>(impl.cells) * quadrature.size());

    for (const auto &cell : impl.dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell->get_dof_indices(indices);
        impl.local_vector(displacement, indices, local_state);
        const unsigned int cell_index =
          impl.structured_cell_index(cell->center());
        const double modulus = simp_modulus(density[cell_index], impl.options);
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          {
            SymmetricTensor<2, 2> strain;
            for (unsigned int i = 0; i < local_dofs; ++i)
              strain += local_state[i] *
                fe_values[displacement_component].symmetric_gradient(i, q);
            stresses.push_back(evaluate_plane_strain_von_mises(
              strain[0][0], strain[1][1], strain[0][1], modulus,
              impl.options.poisson_ratio).value);
          }
      }

    const auto ks = evaluate_ks_maximum_stress(stresses, ks_parameter);
    ElasticitySANDStressEvaluation2D result;
    result.value = ks.value;
    result.quadrature_sample_count =
      static_cast<unsigned int>(stresses.size());
    result.displacement_gradient.assign(impl.dofs, 0.0);
    result.density_gradient.assign(impl.cells, 0.0);

    std::size_t sample_index = 0;
    for (const auto &cell : impl.dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell->get_dof_indices(indices);
        impl.local_vector(displacement, indices, local_state);
        const unsigned int cell_index =
          impl.structured_cell_index(cell->center());
        const double rho = density[cell_index];
        const double modulus = simp_modulus(rho, impl.options);
        const double modulus_derivative =
          simp_modulus_derivative(rho, impl.options);
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          {
            SymmetricTensor<2, 2> strain;
            for (unsigned int i = 0; i < local_dofs; ++i)
              strain += local_state[i] *
                fe_values[displacement_component].symmetric_gradient(i, q);
            const auto stress = evaluate_plane_strain_von_mises(
              strain[0][0], strain[1][1], strain[0][1], modulus,
              impl.options.poisson_ratio);
            const double sample_weight = ks.sample_partials[sample_index++];
            result.density_gradient[cell_index] += sample_weight *
              stress.young_modulus_gradient * modulus_derivative;
            for (unsigned int i = 0; i < local_dofs; ++i)
              if (!impl.constrained[indices[i]])
                {
                  const auto strain_i =
                    fe_values[displacement_component].symmetric_gradient(i, q);
                  result.displacement_gradient[indices[i]] += sample_weight *
                    (stress.strain_gradient[0] * strain_i[0][0] +
                     stress.strain_gradient[1] * strain_i[1][1] +
                     stress.strain_gradient[2] * strain_i[0][1]);
                }
          }
      }

    if (!(std::isfinite(result.value) &&
          std::all_of(result.displacement_gradient.begin(),
                      result.displacement_gradient.end(),
                      [](const double value) { return std::isfinite(value); }) &&
          std::all_of(result.density_gradient.begin(),
                      result.density_gradient.end(),
                      [](const double value) { return std::isfinite(value); })))
      throw std::runtime_error(
        "elasticity SAND KS stress evaluation is non-finite");
    return result;
  }
}
