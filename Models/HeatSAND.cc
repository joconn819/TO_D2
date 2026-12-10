#include "HeatSAND.hpp"

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/lac/vector.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/numerics/vector_tools.h>

#include <array>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace topd2
{
  namespace
  {
    unsigned int checked_degree(const unsigned int degree)
    {
      if (degree < 1 || degree > 2)
        throw std::invalid_argument(
          "SAND heat polynomial degree must be 1 or 2");
      return degree;
    }

    class ScalarCallback : public dealii::Function<2>
    {
    public:
      explicit ScalarCallback(const HeatScalarField &callback)
        : dealii::Function<2>(1)
        , callback_(callback)
      {}

      double value(const dealii::Point<2> &point,
                   const unsigned int component = 0) const override
      {
        (void)component;
        return callback_(point);
      }

    private:
      const HeatScalarField &callback_;
    };

    unsigned int geometric_boundary_id(const dealii::Point<2> &point,
                                       const DomainGeometry2D &domain)
    {
      const double tolerance = domain.coordinate_tolerance();
      if (std::abs(point[0] - domain.origin_x) <= tolerance)
        return 0;
      if (std::abs(point[0] - domain.x_max()) <= tolerance)
        return 1;
      if (std::abs(point[1] - domain.origin_y) <= tolerance)
        return 2;
      if (std::abs(point[1] - domain.y_max()) <= tolerance)
        return 3;
      throw std::runtime_error("heat boundary face is not on the rectangle");
    }

    std::vector<double> to_std_vector(const dealii::Vector<double> &source)
    {
      std::vector<double> result(source.size());
      for (unsigned int i = 0; i < source.size(); ++i)
        result[i] = source[i];
      return result;
    }

    void validate_finite_vector(const std::vector<double> &values,
                                const char *description)
    {
      for (const double value : values)
        if (!std::isfinite(value))
          throw std::invalid_argument(std::string(description) +
                                      " must contain only finite values");
    }
  }

  struct HeatSANDOperator2D::Implementation
  {
    explicit Implementation(const HeatProblem &source_problem,
                            const MaterialInterpolation selected_interpolation,
                            const double selected_penalty,
                            const double selected_ramp_parameter,
                            const double selected_void_ratio)
      : problem(source_problem)
      , interpolation(selected_interpolation)
      , penalty(selected_penalty)
      , ramp_parameter(selected_ramp_parameter)
      , void_ratio(selected_void_ratio)
      , finite_element(checked_degree(problem.polynomial_degree))
      , dof_handler(triangulation)
    {
      validate_problem();
      dealii::GridGenerator::subdivided_hyper_rectangle(
        triangulation,
        {problem.subdivisions_x, problem.subdivisions_y},
        dealii::Point<2>(problem.domain.origin_x, problem.domain.origin_y),
        dealii::Point<2>(problem.domain.x_max(), problem.domain.y_max()));

      std::array<const HeatBoundaryCondition *, 5> conditions{};
      for (const auto &condition : problem.boundaries)
        conditions[condition.boundary_id] = &condition;
      for (const auto &cell : triangulation.active_cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              const unsigned int geometric =
                geometric_boundary_id(face->center(), problem.domain);
              const unsigned int selected = problem.boundary_id_selector ?
                problem.boundary_id_selector(face->center(), geometric) :
                geometric;
              if (selected >= conditions.size() || conditions[selected] == nullptr)
                throw std::invalid_argument(
                  "heat boundary selector returned an unspecified boundary ID");
              face->set_boundary_id(selected);
            }

      dof_handler.distribute_dofs(finite_element);
      const unsigned int dofs = dof_handler.n_dofs();
      dealii::Vector<double> assembled_rhs(dofs);
      dealii::QGauss<2> volume_quadrature(problem.polynomial_degree + 1);
      dealii::QGauss<1> face_quadrature(problem.polynomial_degree + 1);
      dealii::FEValues<2> fe_values(
        finite_element, volume_quadrature,
        dealii::update_values | dealii::update_quadrature_points |
          dealii::update_JxW_values);
      dealii::FEFaceValues<2> face_values(
        finite_element, face_quadrature,
        dealii::update_values | dealii::update_quadrature_points |
          dealii::update_JxW_values);
      dealii::Vector<double> local_rhs(finite_element.n_dofs_per_cell());
      std::vector<dealii::types::global_dof_index> dof_indices(
        finite_element.n_dofs_per_cell());

      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          fe_values.reinit(cell);
          local_rhs = 0.0;
          for (const unsigned int q : fe_values.quadrature_point_indices())
            {
              const auto &point = fe_values.quadrature_point(q);
              const double source = problem.source(point);
              if (!std::isfinite(source))
                throw std::invalid_argument(
                  "heat source returned a non-finite value");
              for (const unsigned int i : fe_values.dof_indices())
                local_rhs[i] += fe_values.shape_value(i, q) * source *
                                fe_values.JxW(q);
            }

          for (const unsigned int face : cell->face_indices())
            if (cell->face(face)->at_boundary())
              {
                const auto *condition =
                  conditions[cell->face(face)->boundary_id()];
                if (condition->type == HeatBoundaryType::flux)
                  {
                    face_values.reinit(cell, face);
                    for (const unsigned int q :
                         face_values.quadrature_point_indices())
                      {
                        const double flux = condition->value(
                          face_values.quadrature_point(q));
                        if (!std::isfinite(flux))
                          throw std::invalid_argument(
                            "heat flux returned a non-finite value");
                        for (const unsigned int i :
                             face_values.dof_indices())
                          local_rhs[i] += face_values.shape_value(i, q) * flux *
                                          face_values.JxW(q);
                      }
                  }
              }

          cell->get_dof_indices(dof_indices);
          for (unsigned int i = 0; i < dof_indices.size(); ++i)
            assembled_rhs[dof_indices[i]] += local_rhs[i];
        }

      rhs = to_std_vector(assembled_rhs);
      std::map<dealii::types::global_dof_index, double> boundary_values;
      for (const auto &condition : problem.boundaries)
        if (condition.type == HeatBoundaryType::dirichlet)
          {
            ScalarCallback value(condition.value);
            dealii::VectorTools::interpolate_boundary_values(
              dof_handler, condition.boundary_id, value, boundary_values);
          }
      dirichlet_values.assign(dofs, 0.0);
      constrained.assign(dofs, 0);
      for (const auto &[dof, value] : boundary_values)
        {
          if (!std::isfinite(value))
            throw std::invalid_argument(
              "Dirichlet temperature returned a non-finite value");
          dirichlet_values[dof] = value;
          constrained[dof] = 1;
        }
      if (std::none_of(constrained.begin(), constrained.end(),
                       [](const unsigned char value) { return value != 0; }))
        throw std::invalid_argument("heat problem has no Dirichlet dofs");
    }

    void validate_problem() const
    {
      if (problem.subdivisions_x == 0 || problem.subdivisions_y == 0 ||
          !problem.domain.is_valid() || !problem.source ||
          problem.polynomial_degree < 1 || problem.polynomial_degree > 2)
        throw std::invalid_argument("invalid 2D SAND heat problem");
      if (!(std::isfinite(problem.conductivity) && problem.conductivity > 0.0) ||
          !(std::isfinite(void_ratio) && void_ratio > 0.0 && void_ratio < 1.0) ||
          !(std::isfinite(penalty) && penalty >= 1.0) ||
          !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
          (interpolation != MaterialInterpolation::simp &&
           interpolation != MaterialInterpolation::ramp))
        throw std::invalid_argument("invalid SAND heat material settings");
      const std::size_t cells = static_cast<std::size_t>(
        problem.subdivisions_x) * problem.subdivisions_y;
      if (!problem.cell_conductivity.empty() &&
          problem.cell_conductivity.size() != cells)
        throw std::invalid_argument(
          "SAND heat cell conductivity count does not match the mesh");
      for (const double value : problem.cell_conductivity)
        if (!(std::isfinite(value) && value > 0.0))
          throw std::invalid_argument(
            "SAND heat cell conductivities must be positive and finite");

      std::array<bool, 5> seen{};
      bool has_dirichlet = false;
      for (const auto &condition : problem.boundaries)
        {
          if (condition.boundary_id >= seen.size() || seen[condition.boundary_id])
            throw std::invalid_argument(
              "SAND heat boundary IDs 0 through 4 must be unique");
          seen[condition.boundary_id] = true;
          if (condition.type != HeatBoundaryType::insulated &&
              !condition.value)
            throw std::invalid_argument(
              "SAND heat Dirichlet and flux boundaries need value fields");
          if (condition.type != HeatBoundaryType::dirichlet &&
              condition.type != HeatBoundaryType::flux &&
              condition.type != HeatBoundaryType::insulated)
            throw std::invalid_argument("unsupported SAND heat boundary type");
          has_dirichlet |= condition.type == HeatBoundaryType::dirichlet;
        }
      if (!std::all_of(seen.begin(), seen.begin() + 4,
                       [](const bool value) { return value; }) || !has_dirichlet)
        throw std::invalid_argument(
          "SAND heat needs geometric boundary IDs 0 through 3 and at least one Dirichlet side");
    }

    void validate_design(const std::vector<double> &density) const
    {
      const std::size_t expected = static_cast<std::size_t>(
        problem.subdivisions_x) * problem.subdivisions_y;
      if (density.size() != expected)
        throw std::invalid_argument("SAND heat density size mismatch");
      for (const double value : density)
        if (!(std::isfinite(value) && value >= 0.0 && value <= 1.0))
          throw std::invalid_argument(
            "SAND heat density must be finite and in [0, 1]");
    }

    void validate_state(const std::vector<double> &state) const
    {
      if (state.size() != dof_handler.n_dofs())
        throw std::invalid_argument("SAND heat state size mismatch");
      validate_finite_vector(state, "SAND heat state");
    }

    double solid_k(const dealii::types::global_cell_index cell) const
    {
      return problem.cell_conductivity.empty() ? problem.conductivity :
        problem.cell_conductivity[cell];
    }

    double k(const double rho, const double base) const
    {
      return material_stiffness(rho, base, void_ratio * base, penalty,
                                ramp_parameter, interpolation);
    }

    double dk(const double rho, const double base) const
    {
      return material_stiffness_derivative(rho, base, void_ratio * base,
                                           penalty, ramp_parameter,
                                           interpolation);
    }

    void apply_stiffness(const std::vector<double> &input,
                         const std::vector<double> &density,
                         dealii::Vector<double> &output,
                         const bool free_rows_only) const
    {
      output = 0.0;
      dealii::QGauss<2> quadrature(problem.polynomial_degree + 1);
      dealii::FEValues<2> fe_values(
        finite_element, quadrature,
        dealii::update_gradients | dealii::update_JxW_values);
      dealii::Vector<double> local_input(finite_element.n_dofs_per_cell());
      dealii::Vector<double> local_output(finite_element.n_dofs_per_cell());
      std::vector<dealii::types::global_dof_index> dof_indices(
        finite_element.n_dofs_per_cell());
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          const unsigned int index = cell->active_cell_index();
          fe_values.reinit(cell);
          cell->get_dof_indices(dof_indices);
          for (unsigned int i = 0; i < dof_indices.size(); ++i)
            local_input[i] = input[dof_indices[i]];
          local_output = 0.0;
          const double conductivity = k(density[index], solid_k(index));
          for (const unsigned int q : fe_values.quadrature_point_indices())
            {
              dealii::Tensor<1, 2> grad_input;
              for (unsigned int j = 0; j < dof_indices.size(); ++j)
                grad_input += local_input[j] * fe_values.shape_grad(j, q);
              for (unsigned int i = 0; i < dof_indices.size(); ++i)
                local_output[i] += conductivity *
                  (fe_values.shape_grad(i, q) * grad_input) * fe_values.JxW(q);
            }
          for (unsigned int i = 0; i < dof_indices.size(); ++i)
            if (!free_rows_only || !constrained[dof_indices[i]])
              output[dof_indices[i]] += local_output[i];
        }
    }

    HeatProblem problem;
    MaterialInterpolation interpolation;
    double penalty;
    double ramp_parameter;
    double void_ratio;
    dealii::Triangulation<2> triangulation;
    dealii::FE_Q<2> finite_element;
    dealii::DoFHandler<2> dof_handler;
    std::vector<double> rhs;
    std::vector<double> dirichlet_values;
    std::vector<unsigned char> constrained;
  };

  HeatSANDOperator2D::HeatSANDOperator2D(
    const HeatProblem &problem,
    const MaterialInterpolation interpolation,
    const double penalty,
    const double ramp_parameter,
    const double minimum_conductivity_ratio)
    : implementation_(std::make_unique<Implementation>(
        problem, interpolation, penalty, ramp_parameter,
        minimum_conductivity_ratio))
  {}

  HeatSANDOperator2D::~HeatSANDOperator2D() = default;
  HeatSANDOperator2D::HeatSANDOperator2D(HeatSANDOperator2D &&) noexcept = default;
  HeatSANDOperator2D &HeatSANDOperator2D::operator=(HeatSANDOperator2D &&) noexcept = default;

  unsigned int HeatSANDOperator2D::n_dofs() const
  {
    return implementation_->dof_handler.n_dofs();
  }

  unsigned int HeatSANDOperator2D::n_cells() const
  {
    return implementation_->problem.subdivisions_x *
           implementation_->problem.subdivisions_y;
  }

  std::vector<double> HeatSANDOperator2D::residual(
    const std::vector<double> &temperature,
    const std::vector<double> &density) const
  {
    const auto &impl = *implementation_;
    impl.validate_state(temperature);
    impl.validate_design(density);
    dealii::Vector<double> stiffness(impl.dof_handler.n_dofs());
    impl.apply_stiffness(temperature, density, stiffness, false);
    std::vector<double> result = to_std_vector(stiffness);
    for (unsigned int i = 0; i < result.size(); ++i)
      result[i] = impl.constrained[i] ?
        temperature[i] - impl.dirichlet_values[i] : result[i] - impl.rhs[i];
    return result;
  }

  std::vector<double> HeatSANDOperator2D::apply_state_jacobian(
    const std::vector<double> &direction,
    const std::vector<double> &density) const
  {
    const auto &impl = *implementation_;
    impl.validate_state(direction);
    impl.validate_design(density);
    dealii::Vector<double> product(impl.dof_handler.n_dofs());
    impl.apply_stiffness(direction, density, product, true);
    for (unsigned int i = 0; i < product.size(); ++i)
      if (impl.constrained[i])
        product[i] = direction[i];
    return to_std_vector(product);
  }

  std::vector<double> HeatSANDOperator2D::apply_state_jacobian_transpose(
    const std::vector<double> &direction,
    const std::vector<double> &density) const
  {
    const auto &impl = *implementation_;
    impl.validate_state(direction);
    impl.validate_design(density);
    std::vector<double> free_direction = direction;
    for (unsigned int i = 0; i < free_direction.size(); ++i)
      if (impl.constrained[i])
        free_direction[i] = 0.0;
    dealii::Vector<double> product(impl.dof_handler.n_dofs());
    impl.apply_stiffness(free_direction, density, product, false);
    for (unsigned int i = 0; i < product.size(); ++i)
      if (impl.constrained[i])
        product[i] += direction[i];
    return to_std_vector(product);
  }

  std::vector<double> HeatSANDOperator2D::apply_design_jacobian(
    const std::vector<double> &temperature,
    const std::vector<double> &density,
    const std::vector<double> &direction) const
  {
    const auto &impl = *implementation_;
    impl.validate_state(temperature);
    impl.validate_design(density);
    if (direction.size() != density.size())
      throw std::invalid_argument("SAND heat design direction size mismatch");
    validate_finite_vector(direction, "SAND heat design direction");
    dealii::Vector<double> result(impl.dof_handler.n_dofs());
    result = 0.0;
    dealii::QGauss<2> quadrature(impl.problem.polynomial_degree + 1);
    dealii::FEValues<2> fe_values(
      impl.finite_element, quadrature,
      dealii::update_gradients | dealii::update_JxW_values);
    std::vector<dealii::types::global_dof_index> dof_indices(
      impl.finite_element.n_dofs_per_cell());
    for (const auto &cell : impl.dof_handler.active_cell_iterators())
      {
        const unsigned int index = cell->active_cell_index();
        fe_values.reinit(cell);
        cell->get_dof_indices(dof_indices);
        dealii::Tensor<1, 2> grad_temperature;
        for (const unsigned int q : fe_values.quadrature_point_indices())
          {
            grad_temperature = {};
            for (unsigned int j = 0; j < dof_indices.size(); ++j)
              grad_temperature += temperature[dof_indices[j]] *
                                  fe_values.shape_grad(j, q);
            for (unsigned int i = 0; i < dof_indices.size(); ++i)
              if (!impl.constrained[dof_indices[i]])
                result[dof_indices[i]] += direction[index] *
                  impl.dk(density[index], impl.solid_k(index)) *
                  (fe_values.shape_grad(i, q) * grad_temperature) *
                  fe_values.JxW(q);
          }
      }
    return to_std_vector(result);
  }

  std::vector<double> HeatSANDOperator2D::apply_design_jacobian_transpose(
    const std::vector<double> &temperature,
    const std::vector<double> &density,
    const std::vector<double> &direction) const
  {
    const auto &impl = *implementation_;
    impl.validate_state(temperature);
    impl.validate_design(density);
    if (direction.size() != temperature.size())
      throw std::invalid_argument(
        "SAND heat residual direction size mismatch");
    validate_finite_vector(direction, "SAND heat residual direction");
    std::vector<double> result(density.size(), 0.0);
    dealii::QGauss<2> quadrature(impl.problem.polynomial_degree + 1);
    dealii::FEValues<2> fe_values(
      impl.finite_element, quadrature,
      dealii::update_gradients | dealii::update_JxW_values);
    std::vector<dealii::types::global_dof_index> dof_indices(
      impl.finite_element.n_dofs_per_cell());
    for (const auto &cell : impl.dof_handler.active_cell_iterators())
      {
        const unsigned int index = cell->active_cell_index();
        fe_values.reinit(cell);
        cell->get_dof_indices(dof_indices);
        double cell_action = 0.0;
        for (const unsigned int q : fe_values.quadrature_point_indices())
          {
            dealii::Tensor<1, 2> grad_temperature;
            dealii::Tensor<1, 2> grad_residual_direction;
            for (unsigned int i = 0; i < dof_indices.size(); ++i)
              {
                grad_temperature += temperature[dof_indices[i]] *
                                   fe_values.shape_grad(i, q);
                if (!impl.constrained[dof_indices[i]])
                  grad_residual_direction += direction[dof_indices[i]] *
                                             fe_values.shape_grad(i, q);
              }
            cell_action +=
              (grad_residual_direction * grad_temperature) * fe_values.JxW(q);
          }
        result[index] = impl.dk(density[index], impl.solid_k(index)) *
                        cell_action;
      }
    return result;
  }

  HeatSANDResponseEvaluation2D
  HeatSANDOperator2D::evaluate_compliance_and_volume(
    const std::vector<double> &temperature,
    const std::vector<double> &density,
    const double maximum_volume_fraction,
    const HeatResponseConstraint *mean_temperature_constraint) const
  {
    const auto &impl = *implementation_;
    impl.validate_state(temperature);
    impl.validate_design(density);
    if (!(std::isfinite(maximum_volume_fraction) &&
          maximum_volume_fraction >= 0.0 && maximum_volume_fraction <= 1.0))
      throw std::invalid_argument(
        "SAND heat maximum volume fraction must lie in [0, 1]");
    for (unsigned int i = 0; i < impl.dirichlet_values.size(); ++i)
      if (impl.constrained[i] && impl.dirichlet_values[i] != 0.0)
        throw std::invalid_argument(
          "SAND heat thermal-compliance partials currently require homogeneous Dirichlet data");

    HeatSANDResponseEvaluation2D evaluation;
    evaluation.thermal_compliance =
      std::inner_product(impl.rhs.begin(), impl.rhs.end(), temperature.begin(), 0.0);
    evaluation.volume_constraint_residual =
      std::accumulate(density.begin(), density.end(), 0.0) /
        density.size() - maximum_volume_fraction;
    evaluation.thermal_compliance_temperature_gradient = impl.rhs;
    evaluation.thermal_compliance_density_gradient.assign(density.size(), 0.0);
    evaluation.volume_temperature_gradient.assign(temperature.size(), 0.0);
    evaluation.volume_density_gradient.assign(
      density.size(), 1.0 / static_cast<double>(density.size()));
    if (mean_temperature_constraint != nullptr)
      {
        const auto &constraint = *mean_temperature_constraint;
        if (constraint.type != "mean_temperature" ||
            constraint.name.empty() ||
            !(std::isfinite(constraint.upper_bound) &&
              std::isfinite(constraint.scale) && constraint.scale > 0.0))
          throw std::invalid_argument(
            "invalid SAND mean-temperature constraint");
        for (unsigned int axis = 0; axis < 2; ++axis)
          if (!(std::isfinite(constraint.lower[axis]) &&
                std::isfinite(constraint.upper[axis]) &&
                0.0 <= constraint.lower[axis] &&
                constraint.lower[axis] < constraint.upper[axis] &&
                constraint.upper[axis] <= 1.0))
            throw std::invalid_argument(
              "SAND mean-temperature region must be ordered inside [0, 1]");

        const auto &domain = impl.problem.domain;
        const double x_min = domain.x(constraint.lower[0]);
        const double x_max = domain.x(constraint.upper[0]);
        const double y_min = domain.y(constraint.lower[1]);
        const double y_max = domain.y(constraint.upper[1]);
        dealii::QGauss<2> quadrature(impl.problem.polynomial_degree + 1);
        dealii::FEValues<2> fe_values(
          impl.finite_element, quadrature,
          dealii::update_values | dealii::update_quadrature_points |
            dealii::update_JxW_values);
        std::vector<dealii::types::global_dof_index> dof_indices(
          impl.finite_element.n_dofs_per_cell());
        double region_volume = 0.0;
        double temperature_integral = 0.0;
        std::vector<double> raw_gradient(temperature.size(), 0.0);
        for (const auto &cell : impl.dof_handler.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                const auto &point = fe_values.quadrature_point(q);
                if (point[0] < x_min || point[0] > x_max ||
                    point[1] < y_min || point[1] > y_max)
                  continue;
                const double weight = fe_values.JxW(q);
                double value = 0.0;
                for (const unsigned int i : fe_values.dof_indices())
                  value += temperature[dof_indices[i]] *
                           fe_values.shape_value(i, q);
                temperature_integral += value * weight;
                region_volume += weight;
                for (const unsigned int i : fe_values.dof_indices())
                  raw_gradient[dof_indices[i]] +=
                    fe_values.shape_value(i, q) * weight;
              }
          }
        if (!(std::isfinite(region_volume) && region_volume > 0.0))
          throw std::invalid_argument(
            "SAND mean-temperature region contains no quadrature points");
        evaluation.mean_temperature = temperature_integral / region_volume;
        evaluation.mean_temperature_constraint_residual =
          (evaluation.mean_temperature - constraint.upper_bound) /
          constraint.scale;
        evaluation.mean_temperature_temperature_gradient.resize(
          raw_gradient.size());
        for (std::size_t i = 0; i < raw_gradient.size(); ++i)
          evaluation.mean_temperature_temperature_gradient[i] =
            raw_gradient[i] / (region_volume * constraint.scale);
        evaluation.mean_temperature_density_gradient.assign(
          density.size(), 0.0);
      }
    return evaluation;
  }
}
