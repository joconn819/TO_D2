#include "Elasticity.hpp"

#include "../Design/DensityFilter.hpp"
#include "DesignMetrics.hpp"
#include "../Models/Material.hpp"
#include "../Optimizers/OptimizerUpdate.hpp"
#include "../Solvers/LinearSolver.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/tools.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools.h>

#include <stdexcept>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>

namespace topd2
{
  namespace
  {
    using namespace dealii;

    class AffineDisplacement : public Function<2>
    {
    public:
      AffineDisplacement()
        : Function<2>(2)
      {}

      double value(const Point<2> &point,
                   const unsigned int component = 0) const override
      {
        if (component == 0)
          return point[0] + 2.0 * point[1];
        return 3.0 * point[0] - point[1];
      }
    };

    struct DensityElasticityEvaluation
    {
      double compliance = 0.0;
      std::vector<double> sensitivities;
    };

    std::vector<unsigned char> centered_load_rows(
      const unsigned int subdivisions_y,
      const ElasticityLoadPatch2D &load_patch)
    {
      std::vector<unsigned char> rows(subdivisions_y, 0);
      double nearest_distance = std::numeric_limits<double>::infinity();
      for (unsigned int y = 0; y < subdivisions_y; ++y)
        {
          const double center = (static_cast<double>(y) + 0.5) /
            subdivisions_y;
          const double distance = std::abs(center - load_patch.center_y);
          nearest_distance = std::min(nearest_distance, distance);
          if (distance <= 0.5 * load_patch.width_y + 1e-12)
            rows[y] = 1;
        }
      if (std::none_of(rows.begin(), rows.end(),
                       [](const unsigned char selected) { return selected != 0; }))
        for (unsigned int y = 0; y < subdivisions_y; ++y)
          {
            const double center = (static_cast<double>(y) + 0.5) /
              subdivisions_y;
            if (std::abs(std::abs(center - load_patch.center_y) -
                         nearest_distance) <= 1e-12)
              rows[y] = 1;
          }
      return rows;
    }

    class ElasticityMatrixFreeOperator
    {
    public:
      ElasticityMatrixFreeOperator(
        const DoFHandler<2> &dof_handler,
        const AffineConstraints<double> &constraints,
        const QGauss<2> &quadrature,
        const std::vector<double> &cell_young_modulus,
        const double poisson_ratio)
        : dof_handler_(dof_handler)
        , constraints_(constraints)
        , quadrature_(quadrature)
        , cell_young_modulus_(cell_young_modulus)
        , lambda_unit_(poisson_ratio /
                       ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio)))
        , mu_unit_(1.0 / (2.0 * (1.0 + poisson_ratio)))
        , diagonal_(dof_handler.n_dofs())
      {
        if (cell_young_modulus_.size() != dof_handler_.get_triangulation().n_active_cells())
          throw std::invalid_argument(
            "cell modulus field does not match elasticity mesh");
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            {
              if (constraints_.is_inhomogeneously_constrained(i) ||
                  !constraints_.get_constraint_entries(i)->empty())
                throw std::invalid_argument(
                  "matrix-free elasticity currently supports homogeneous Dirichlet constraints only");
              diagonal_[i] = 1.0;
            }

        FEValues<2> fe_values(dof_handler_.get_fe(),
                              quadrature_,
                              update_gradients | update_JxW_values);
        const FEValuesExtractors::Vector displacement(0);
        std::vector<types::global_dof_index> dof_indices(
          dof_handler_.get_fe().n_dofs_per_cell());
        for (const auto &cell : dof_handler_.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            const double young_modulus =
              cell_young_modulus_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              if (!constraints_.is_constrained(dof_indices[i]))
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  {
                    const auto strain =
                      fe_values[displacement].symmetric_gradient(i, q);
                    diagonal_[dof_indices[i]] += young_modulus *
                      (2.0 * mu_unit_ * scalar_product(strain, strain) +
                       lambda_unit_ * trace(strain) * trace(strain)) *
                      fe_values.JxW(q);
                  }
          }
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (destination.size() != dof_handler_.n_dofs() ||
            source.size() != dof_handler_.n_dofs())
          throw std::invalid_argument(
            "matrix-free elasticity vector size mismatch");
        destination = 0.0;
        FEValues<2> fe_values(dof_handler_.get_fe(),
                              quadrature_,
                              update_gradients | update_JxW_values);
        const FEValuesExtractors::Vector displacement(0);
        const unsigned int dofs_per_cell =
          dof_handler_.get_fe().n_dofs_per_cell();
        Vector<double> local_source(dofs_per_cell);
        Vector<double> local_destination(dofs_per_cell);
        std::vector<types::global_dof_index> dof_indices(dofs_per_cell);

        for (const auto &cell : dof_handler_.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            const double young_modulus =
              cell_young_modulus_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              local_source[i] = constraints_.is_constrained(dof_indices[i]) ?
                0.0 : source[dof_indices[i]];
            local_destination = 0.0;
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                SymmetricTensor<2, 2> strain;
                for (const unsigned int j : fe_values.dof_indices())
                  strain += local_source[j] *
                    fe_values[displacement].symmetric_gradient(j, q);
                for (const unsigned int i : fe_values.dof_indices())
                  {
                    const auto test_strain =
                      fe_values[displacement].symmetric_gradient(i, q);
                    local_destination[i] += young_modulus *
                      (2.0 * mu_unit_ * scalar_product(test_strain, strain) +
                       lambda_unit_ * trace(test_strain) * trace(strain)) *
                      fe_values.JxW(q);
                  }
              }
            for (const unsigned int i : fe_values.dof_indices())
              if (!constraints_.is_constrained(dof_indices[i]))
                destination[dof_indices[i]] += local_destination[i];
          }
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            destination[i] = source[i];
      }

      const Vector<double> &diagonal() const
      {
        return diagonal_;
      }

    private:
      const DoFHandler<2> &dof_handler_;
      const AffineConstraints<double> &constraints_;
      const QGauss<2> &quadrature_;
      const std::vector<double> &cell_young_modulus_;
      double lambda_unit_;
      double mu_unit_;
      Vector<double> diagonal_;
    };

    // CPU deal.II MatrixFree implementation of the same plane-strain
    // elasticity operator. This is deliberately separate from the existing
    // FEValues-based matrix-free path while its action and diagonal are being
    // validated. The MatrixFree task scheme is serial and its vectors remain
    // dealii::Vector<double>, so the existing CG-Jacobi adapter can be reused.
    class ElasticityCpuMatrixFreeOperator
    {
    public:
      ElasticityCpuMatrixFreeOperator(
        const DoFHandler<2> &dof_handler,
        const AffineConstraints<double> &constraints,
        const QGauss<2> &quadrature,
        const std::vector<double> &cell_young_modulus,
        const double poisson_ratio)
        : dof_handler_(dof_handler)
        , constraints_(constraints)
        , cell_young_modulus_(cell_young_modulus)
        , lambda_unit_(poisson_ratio /
                       ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio)))
        , mu_unit_(1.0 / (2.0 * (1.0 + poisson_ratio)))
        , diagonal_(dof_handler.n_dofs())
      {
        if (cell_young_modulus_.size() !=
            dof_handler_.get_triangulation().n_active_cells())
          throw std::invalid_argument(
            "cell modulus field does not match elasticity mesh");

        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i) &&
              (constraints_.is_inhomogeneously_constrained(i) ||
               !constraints_.get_constraint_entries(i)->empty()))
            throw std::invalid_argument(
              "CPU MatrixFree elasticity supports homogeneous Dirichlet constraints only");

        typename MatrixFree<2, double>::AdditionalData additional_data(
          MatrixFree<2, double>::AdditionalData::none,
          0,
          update_gradients | update_JxW_values);
        matrix_free_data_.reinit(mapping_,
                                 dof_handler_,
                                 constraints_,
                                 quadrature,
                                 additional_data);

        MatrixFreeTools::compute_diagonal(
          matrix_free_data_,
          diagonal_,
          &ElasticityCpuMatrixFreeOperator::local_diagonal,
          this);
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            diagonal_[i] = 1.0;
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (destination.size() != dof_handler_.n_dofs() ||
            source.size() != dof_handler_.n_dofs())
          throw std::invalid_argument(
            "CPU MatrixFree elasticity vector size mismatch");
        matrix_free_data_.cell_loop(
          &ElasticityCpuMatrixFreeOperator::local_apply,
          this,
          destination,
          source,
          true);
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            destination[i] = source[i];
      }

      const Vector<double> &diagonal() const
      {
        return diagonal_;
      }

    private:
      using Integrator = FEEvaluation<2, 1, 2, 2, double>;

      void apply_local_operator(Integrator &phi) const
      {
        using VectorizedNumber = VectorizedArray<double>;
        const unsigned int cell_batch = phi.get_current_cell_index();
        VectorizedNumber young_modulus = 0.0;
        const unsigned int active_lanes =
          matrix_free_data_.n_active_entries_per_cell_batch(cell_batch);
        for (unsigned int lane = 0; lane < active_lanes; ++lane)
          {
            const auto cell = matrix_free_data_.get_cell_iterator(cell_batch,
                                                                  lane);
            young_modulus[lane] =
              cell_young_modulus_[cell->active_cell_index()];
          }

        phi.evaluate(EvaluationFlags::gradients);
        for (unsigned int q = 0; q < phi.n_q_points; ++q)
          {
            const auto strain = phi.get_symmetric_gradient(q);
            auto stress = strain * (2.0 * mu_unit_ * young_modulus);
            const VectorizedNumber volumetric_stress =
              lambda_unit_ * young_modulus * trace(strain);
            stress[0][0] += volumetric_stress;
            stress[1][1] += volumetric_stress;
            phi.submit_symmetric_gradient(stress, q);
          }
        phi.integrate(EvaluationFlags::gradients);
      }

      void local_apply(
        const MatrixFree<2, double> &,
        Vector<double> &destination,
        const Vector<double> &source,
        const std::pair<unsigned int, unsigned int> &cell_range) const
      {
        Integrator phi(matrix_free_data_);
        for (unsigned int cell = cell_range.first;
             cell < cell_range.second;
             ++cell)
          {
            phi.reinit(cell);
            phi.read_dof_values(source);
            apply_local_operator(phi);
            phi.distribute_local_to_global(destination);
          }
      }

      void local_diagonal(Integrator &phi) const
      {
        apply_local_operator(phi);
      }

      const DoFHandler<2> &dof_handler_;
      const AffineConstraints<double> &constraints_;
      const std::vector<double> &cell_young_modulus_;
      double lambda_unit_;
      double mu_unit_;
      MappingQ1<2> mapping_;
      MatrixFree<2, double> matrix_free_data_;
      Vector<double> diagonal_;
    };

    DensityElasticityEvaluation
    solve_density_cantilever(const unsigned int subdivisions_x,
                             const unsigned int subdivisions_y,
                             const double young_modulus,
                             const double poisson_ratio,
                             const double vertical_traction,
                             const double penalty,
                             const double void_fraction,
                             const std::vector<double> &density,
                             const LinearSolverType solver_type =
                               LinearSolverType::sparse_direct,
                             const LinearSolverOptions &solver_options = {},
                             const LinearOperatorRepresentation operator_representation =
                               LinearOperatorRepresentation::assembled,
                             const MaterialInterpolation material_interpolation =
                               MaterialInterpolation::simp,
                             const double ramp_parameter = 3.0,
                             const ElasticityLoadPatch2D &load_patch = {})
    {
      using namespace dealii;
      if (!std::isfinite(load_patch.center_y) ||
          !std::isfinite(load_patch.width_y) ||
          !(load_patch.width_y > 0.0 && load_patch.width_y <= 1.0) ||
          load_patch.center_y - 0.5 * load_patch.width_y < 0.0 ||
          load_patch.center_y + 0.5 * load_patch.width_y > 1.0)
        throw std::invalid_argument("invalid 2D cantilever load patch");
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      const auto selected_load_rows = centered_load_rows(subdivisions_y,
                                                         load_patch);
      if (density.size() != n_cells)
        throw std::invalid_argument("density field does not match cantilever mesh");

      Triangulation<2> triangulation;
      GridGenerator::subdivided_hyper_rectangle(triangulation,
                                                 {subdivisions_x, subdivisions_y},
                                                 Point<2>(0.0, 0.0),
                                                 Point<2>(2.0, 1.0));
      for (const auto &cell : triangulation.active_cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              const double x = face->center()[0];
              if (std::abs(x) < 1e-12)
                face->set_boundary_id(1);
              else if (std::abs(x - 2.0) < 1e-12)
                face->set_boundary_id(2);
            }

      FESystem<2> finite_element(FE_Q<2>(1), 2);
      DoFHandler<2> dof_handler(triangulation);
      dof_handler.distribute_dofs(finite_element);
      AffineConstraints<double> constraints;
      DoFTools::make_hanging_node_constraints(dof_handler, constraints);
      VectorTools::interpolate_boundary_values(dof_handler,
                                               1,
                                               Functions::ZeroFunction<2>(2),
                                               constraints);
      constraints.close();

      std::unique_ptr<SparsityPattern> sparsity;
      std::unique_ptr<SparseMatrix<double>> system_matrix;
      if (operator_representation == LinearOperatorRepresentation::assembled)
        {
          DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
          DoFTools::make_sparsity_pattern(dof_handler,
                                          dynamic_sparsity,
                                          constraints,
                                          false);
          sparsity = std::make_unique<SparsityPattern>();
          sparsity->copy_from(dynamic_sparsity);
          system_matrix = std::make_unique<SparseMatrix<double>>(*sparsity);
        }
      else if (operator_representation != LinearOperatorRepresentation::matrix_free &&
               operator_representation != LinearOperatorRepresentation::matrix_free_cpu)
        throw std::invalid_argument("unsupported elasticity operator representation");
      if ((operator_representation == LinearOperatorRepresentation::matrix_free ||
           operator_representation == LinearOperatorRepresentation::matrix_free_cpu) &&
          (solver_type == LinearSolverType::sparse_direct ||
           solver_type == LinearSolverType::cg_ssor))
        throw std::invalid_argument("matrix-free elasticity currently requires CG-Jacobi");
      Vector<double> system_rhs(dof_handler.n_dofs());
      Vector<double> solution(dof_handler.n_dofs());

      const QGauss<2> quadrature(2);
      const QGauss<1> face_quadrature(2);
      FEValues<2> fe_values(finite_element,
                            quadrature,
                            update_gradients | update_JxW_values);
      FEFaceValues<2> face_values(finite_element,
                                  face_quadrature,
                                  update_values | update_JxW_values |
                                    update_quadrature_points);
      const FEValuesExtractors::Vector displacement(0);
      const double lambda_unit = poisson_ratio /
        ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
      const double mu_unit = 1.0 / (2.0 * (1.0 + poisson_ratio));
      const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
      FullMatrix<double> unit_cell_matrix(dofs_per_cell, dofs_per_cell);
      FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
      Vector<double> cell_rhs(dofs_per_cell);
      std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
      Tensor<1, 2> traction;
      traction[1] = vertical_traction;

      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          fe_values.reinit(cell);
          unit_cell_matrix = 0.0;
          cell_matrix = 0.0;
          cell_rhs = 0.0;
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
              for (unsigned int q = 0; q < quadrature.size(); ++q)
                {
                  const auto strain_i = fe_values[displacement].symmetric_gradient(i, q);
                  const auto strain_j = fe_values[displacement].symmetric_gradient(j, q);
                  unit_cell_matrix(i, j) += young_modulus *
                    (2.0 * mu_unit * scalar_product(strain_i, strain_j) +
                     lambda_unit * trace(strain_i) * trace(strain_j)) *
                    fe_values.JxW(q);
                }

          const double rho = density[cell->active_cell_index()];
          const double material = material_stiffness(
            rho, young_modulus, young_modulus * void_fraction, penalty,
            ramp_parameter, material_interpolation);
          if (system_matrix)
            cell_matrix.equ(material / young_modulus, unit_cell_matrix);

          for (const auto &face : cell->face_iterators())
            if (face->at_boundary() && face->boundary_id() == 2)
              {
                face_values.reinit(cell, face);
                const unsigned int row = static_cast<unsigned int>(std::llround(
                  face->center()[1] * subdivisions_y - 0.5));
                if (row < subdivisions_y && selected_load_rows[row])
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                      cell_rhs(i) +=
                        scalar_product(face_values[displacement].value(i, q), traction) *
                        face_values.JxW(q);
              }

          cell->get_dof_indices(local_dof_indices);
          if (system_matrix)
            constraints.distribute_local_to_global(cell_matrix,
                                                   cell_rhs,
                                                   local_dof_indices,
                                                   *system_matrix,
                                                   system_rhs);
          else
            constraints.distribute_local_to_global(cell_rhs,
                                                   local_dof_indices,
                                                   system_rhs);
        }

      if (system_matrix)
        solve_linear_system(*system_matrix,
                            system_rhs,
                            solution,
                            solver_type,
                            solver_options);
      else if (operator_representation == LinearOperatorRepresentation::matrix_free_cpu)
        {
          std::vector<double> cell_young_modulus(n_cells);
          for (unsigned int i = 0; i < n_cells; ++i)
            cell_young_modulus[i] = material_stiffness(
              density[i], young_modulus, young_modulus * void_fraction, penalty,
              ramp_parameter, material_interpolation);
          ElasticityCpuMatrixFreeOperator matrix_free_operator(
            dof_handler, constraints, quadrature, cell_young_modulus, poisson_ratio);
          DiagonalPreconditioner<Vector<double>> preconditioner(
            matrix_free_operator.diagonal());
          MatrixFreeCGSolver<ElasticityCpuMatrixFreeOperator,
                             Vector<double>,
                             DiagonalPreconditioner<Vector<double>>>
            linear_solver(matrix_free_operator, preconditioner, solver_options);
          linear_solver.solve(system_rhs, solution);
        }
      else
        {
          std::vector<double> cell_young_modulus(n_cells);
          for (unsigned int i = 0; i < n_cells; ++i)
            cell_young_modulus[i] = material_stiffness(
              density[i], young_modulus, young_modulus * void_fraction, penalty,
              ramp_parameter, material_interpolation);
          ElasticityMatrixFreeOperator matrix_free_operator(
            dof_handler, constraints, quadrature, cell_young_modulus, poisson_ratio);
          DiagonalPreconditioner<Vector<double>> preconditioner(
            matrix_free_operator.diagonal());
          MatrixFreeCGSolver<ElasticityMatrixFreeOperator,
                             Vector<double>,
                             DiagonalPreconditioner<Vector<double>>>
            linear_solver(matrix_free_operator, preconditioner, solver_options);
          linear_solver.solve(system_rhs, solution);
        }
      constraints.distribute(solution);

      DensityElasticityEvaluation evaluation;
      evaluation.compliance = system_rhs * solution;
      evaluation.sensitivities.resize(density.size());
      Vector<double> local_solution(dofs_per_cell);
      Vector<double> local_product(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          cell->get_dof_indices(local_dof_indices);
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            local_solution(i) = solution(local_dof_indices[i]);
          fe_values.reinit(cell);
          unit_cell_matrix = 0.0;
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
              for (unsigned int q = 0; q < quadrature.size(); ++q)
                {
                  const auto strain_i = fe_values[displacement].symmetric_gradient(i, q);
                  const auto strain_j = fe_values[displacement].symmetric_gradient(j, q);
                  unit_cell_matrix(i, j) += young_modulus *
                    (2.0 * mu_unit * scalar_product(strain_i, strain_j) +
                     lambda_unit * trace(strain_i) * trace(strain_j)) *
                    fe_values.JxW(q);
                }
          unit_cell_matrix.vmult(local_product, local_solution);
          const double unit_energy = local_solution * local_product;
          const double rho = density[cell->active_cell_index()];
          evaluation.sensitivities[cell->active_cell_index()] =
            -material_stiffness_derivative(
              rho, young_modulus, young_modulus * void_fraction, penalty,
              ramp_parameter, material_interpolation) /
              young_modulus * unit_energy;
        }
      return evaluation;
    }

    DensityElasticityEvaluation
    solve_density_mbb(const unsigned int subdivisions_x,
                      const unsigned int subdivisions_y,
                      const double young_modulus,
                      const double poisson_ratio,
                      const double penalty,
                      const double void_fraction,
                      const double point_load,
                      const std::vector<double> &density,
                      const LinearSolverType solver_type =
                        LinearSolverType::sparse_direct,
                      const LinearSolverOptions &solver_options = {},
                      const MaterialInterpolation material_interpolation =
                        MaterialInterpolation::simp,
                      const double ramp_parameter = 3.0)
    {
      using namespace dealii;
      if (density.size() !=
          static_cast<std::size_t>(subdivisions_x) * subdivisions_y)
        throw std::invalid_argument("density field does not match half-MBB mesh");

      constexpr double width = 3.0;
      constexpr double height = 1.0;
      constexpr double tolerance = 1e-12;
      Triangulation<2> triangulation;
      GridGenerator::subdivided_hyper_rectangle(triangulation,
                                                 {subdivisions_x, subdivisions_y},
                                                 Point<2>(0.0, 0.0),
                                                 Point<2>(width, height));
      for (const auto &cell : triangulation.active_cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && std::abs(face->center()[0]) < tolerance)
            face->set_boundary_id(1);

      FESystem<2> finite_element(FE_Q<2>(1), 2);
      DoFHandler<2> dof_handler(triangulation);
      dof_handler.distribute_dofs(finite_element);
      const FEValuesExtractors::Scalar x_displacement(0);
      const FEValuesExtractors::Scalar y_displacement(1);
      std::map<types::global_dof_index, double> boundary_values;
      const Functions::ZeroFunction<2> zero_displacement(2);
      VectorTools::interpolate_boundary_values(
        dof_handler,
        1,
        zero_displacement,
        boundary_values,
        finite_element.component_mask(x_displacement));
      const IndexSet y_dofs = DoFTools::extract_dofs(
        dof_handler, finite_element.component_mask(y_displacement));
      std::vector<Point<2>> support_points;
      MappingQ1<2> mapping;
      DoFTools::map_dofs_to_support_points(mapping, dof_handler, support_points);
      types::global_dof_index load_dof = numbers::invalid_dof_index;
      types::global_dof_index roller_dof = numbers::invalid_dof_index;
      for (types::global_dof_index dof = 0; dof < support_points.size(); ++dof)
        if (y_dofs.is_element(dof))
          {
            const auto &point = support_points[dof];
            if (std::abs(point[0]) < tolerance &&
                std::abs(point[1]) < tolerance)
              load_dof = dof;
            if (std::abs(point[0] - width) < tolerance &&
                std::abs(point[1] - height) < tolerance)
              roller_dof = dof;
          }
      if (load_dof == numbers::invalid_dof_index ||
          roller_dof == numbers::invalid_dof_index)
        throw std::runtime_error("could not locate half-MBB load or roller node");
      boundary_values[roller_dof] = 0.0;

      DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
      DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
      SparsityPattern sparsity;
      sparsity.copy_from(dynamic_sparsity);
      SparseMatrix<double> system_matrix(sparsity);
      Vector<double> system_rhs(dof_handler.n_dofs());
      Vector<double> solution(dof_handler.n_dofs());
      const QGauss<2> quadrature(2);
      FEValues<2> fe_values(finite_element,
                            quadrature,
                            update_gradients | update_JxW_values);
      const FEValuesExtractors::Vector displacement(0);
      const double shear_modulus = young_modulus / (2.0 * (1.0 + poisson_ratio));
      const double lambda_plane_stress =
        young_modulus * poisson_ratio / (1.0 - poisson_ratio * poisson_ratio);
      const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
      FullMatrix<double> unit_cell_matrix(dofs_per_cell, dofs_per_cell);
      FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
      std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          fe_values.reinit(cell);
          unit_cell_matrix = 0.0;
          for (const unsigned int i : fe_values.dof_indices())
            for (const unsigned int j : fe_values.dof_indices())
              for (const unsigned int q : fe_values.quadrature_point_indices())
                {
                  const auto strain_i =
                    fe_values[displacement].symmetric_gradient(i, q);
                  const auto strain_j =
                    fe_values[displacement].symmetric_gradient(j, q);
                  unit_cell_matrix(i, j) +=
                    (2.0 * shear_modulus * scalar_product(strain_i, strain_j) +
                     lambda_plane_stress * trace(strain_i) * trace(strain_j)) *
                    fe_values.JxW(q);
                }
          const double rho = density[cell->active_cell_index()];
          const double material = material_stiffness(
            rho, young_modulus, young_modulus * void_fraction, penalty,
            ramp_parameter, material_interpolation);
          cell_matrix.equ(material / young_modulus, unit_cell_matrix);
          cell->get_dof_indices(local_dof_indices);
          system_matrix.add(local_dof_indices, cell_matrix);
        }
      system_rhs(load_dof) = point_load;
      const Vector<double> unconstrained_rhs(system_rhs);
      MatrixTools::apply_boundary_values(boundary_values,
                                         system_matrix,
                                         solution,
                                         system_rhs);
      solve_linear_system(system_matrix,
                          system_rhs,
                          solution,
                          solver_type,
                          solver_options);

      DensityElasticityEvaluation evaluation;
      evaluation.compliance = unconstrained_rhs * solution;
      evaluation.sensitivities.resize(density.size());
      Vector<double> local_solution(dofs_per_cell);
      Vector<double> local_product(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          cell->get_dof_indices(local_dof_indices);
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            local_solution(i) = solution(local_dof_indices[i]);
          fe_values.reinit(cell);
          unit_cell_matrix = 0.0;
          for (const unsigned int i : fe_values.dof_indices())
            for (const unsigned int j : fe_values.dof_indices())
              for (const unsigned int q : fe_values.quadrature_point_indices())
                {
                  const auto strain_i =
                    fe_values[displacement].symmetric_gradient(i, q);
                  const auto strain_j =
                    fe_values[displacement].symmetric_gradient(j, q);
                  unit_cell_matrix(i, j) +=
                    (2.0 * shear_modulus * scalar_product(strain_i, strain_j) +
                     lambda_plane_stress * trace(strain_i) * trace(strain_j)) *
                    fe_values.JxW(q);
                }
          unit_cell_matrix.vmult(local_product, local_solution);
          const double unit_energy = local_solution * local_product;
          const double rho = density[cell->active_cell_index()];
          evaluation.sensitivities[cell->active_cell_index()] =
            -material_stiffness_derivative(
              rho, young_modulus, young_modulus * void_fraction, penalty,
              ramp_parameter, material_interpolation) /
              young_modulus * unit_energy;
        }
      return evaluation;
    }

    template <typename ExecutionSpace>
    ElasticityOptimizationResult
    run_cantilever_optimization(const unsigned int subdivisions_x,
                                const unsigned int subdivisions_y,
                                const double young_modulus,
                                const double poisson_ratio,
                                const double vertical_traction,
                                const double volume_fraction,
                                const unsigned int iterations,
                                const double filter_radius,
                                const double move_limit,
                                const LinearSolverType solver_type,
                                const LinearSolverOptions &solver_options,
                                const LinearOperatorRepresentation operator_representation,
                                const OptimizerType optimizer_type,
                                const bool sensitivity_filter,
                                const double penalty,
                                const double penalty_final,
                                const unsigned int penalty_continuation_iterations,
                                const MaterialInterpolation material_interpolation,
                                const double ramp_parameter,
                                const double ramp_parameter_final,
                                const unsigned int ramp_parameter_continuation_iterations,
                                const SmoothProjectionOptions &projection,
                                const DensityRegularizationOptions &regularization,
                                const double change_tolerance,
                                const ElasticityLoadPatch2D &load_patch)
    {
      if (operator_representation == LinearOperatorRepresentation::matrix_free_cpu &&
          !std::is_same_v<ExecutionSpace, Kokkos::Serial>)
        throw std::invalid_argument(
          "matrix_free_cpu elasticity requires the serial backend");
      using MemorySpace = typename ExecutionSpace::memory_space;
      if (!(std::isfinite(penalty) && penalty > 0.0) ||
          !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
          !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
          !(std::isfinite(ramp_parameter_final) &&
            (ramp_parameter_final == -1.0 || ramp_parameter_final >= 0.0)))
        throw std::invalid_argument("SIMP penalties must be positive and finite");
      if (!(std::isfinite(change_tolerance) && change_tolerance >= 0.0 &&
            change_tolerance < 1.0))
        throw std::invalid_argument("change tolerance must be finite and in [0, 1)");
      double current_penalty = penalty;
      const double ramp_target = ramp_parameter_final < 0.0 ?
        ramp_parameter : ramp_parameter_final;
      double current_ramp_parameter = ramp_parameter;
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      const double dx = 2.0 / subdivisions_x;
      const double dy = 1.0 / subdivisions_y;
      const double cell_area = dx * dy;
      constexpr double void_fraction = 1e-3;
      constexpr double minimum_density = 1e-3;
      topd2::DensityFilter<ExecutionSpace> filter(subdivisions_x,
                                                  subdivisions_y,
                                                  dx,
                                                  dy,
                                                  filter_radius);
      Kokkos::View<double *, MemorySpace> design("optimization_design", n_cells);
      Kokkos::View<double *, MemorySpace> filtered("physical_density", n_cells);
      Kokkos::View<double *, MemorySpace> reported("reported_density", n_cells);
      Kokkos::View<double *, MemorySpace> volume_field("volume_density", n_cells);
      Kokkos::View<double *, MemorySpace> unprojected("filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity("physical_sensitivity",
                                                               n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity("design_sensitivity",
                                                             n_cells);
      Kokkos::View<double *, MemorySpace> cell_volume("cell_volume", n_cells);
      Kokkos::View<double *, MemorySpace> design_volume_gradient("design_volume_gradient",
                                                                 n_cells);
      Kokkos::View<double *, MemorySpace> physical_volume_gradient(
        "physical_volume_gradient", n_cells);
      Kokkos::View<double *, MemorySpace> updated_design("updated_design", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_cell_volume = Kokkos::create_mirror_view(cell_volume);
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          host_design(i) = volume_fraction;
          host_cell_volume(i) = cell_area;
        }
      Kokkos::deep_copy(design, host_design);
      Kokkos::deep_copy(cell_volume, host_cell_volume);
      if (projection.enabled && sensitivity_filter)
        throw std::invalid_argument(
          "smooth projection requires density filtering, not sensitivity filtering");
      double current_projection_beta = projection.beta;
      const auto thresholds = projection_thresholds(projection);
      auto update_volume_gradient = [&]() {
        if (sensitivity_filter)
          Kokkos::deep_copy(design_volume_gradient, cell_volume);
        else if (projection.enabled)
          {
            Kokkos::deep_copy(physical_volume_gradient, cell_volume);
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_volume_gradient, current_projection_beta,
              thresholds.dilated);
            filter.apply_transpose(physical_volume_gradient,
                                   design_volume_gradient);
          }
        else
          filter.apply_transpose(cell_volume, design_volume_gradient);
      };

      auto evaluate_current_design = [&]() {
        if (sensitivity_filter)
          Kokkos::deep_copy(unprojected, design);
        else
          filter.apply_density(design, unprojected, minimum_density, 1.0);
        if (projection.enabled)
          {
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, filtered, current_projection_beta,
              thresholds.eroded);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, reported, current_projection_beta,
              thresholds.intermediate);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, volume_field, current_projection_beta,
              thresholds.dilated);
          }
        else
          {
            Kokkos::deep_copy(filtered, unprojected);
            Kokkos::deep_copy(reported, unprojected);
            Kokkos::deep_copy(volume_field, unprojected);
          }
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), filtered);
        std::vector<double> density(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          density[i] = host_filtered(i);
        auto evaluation = solve_density_cantilever(
          subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
          vertical_traction, current_penalty, void_fraction, density,
          solver_type, solver_options, operator_representation,
          material_interpolation, current_ramp_parameter, load_patch);
        if (regularization.type != DensityRegularizationType::none)
          {
            const double value =
              evaluate_density_regularization_design_gradient<ExecutionSpace>(
                filter, unprojected, reported, physical_sensitivity,
                design_sensitivity, subdivisions_x, subdivisions_y, 1, dx, dy,
                1.0, cell_area, regularization, sensitivity_filter,
                projection.enabled, current_projection_beta,
                thresholds.intermediate);
            const auto host_regularization_sensitivity =
              Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_sensitivity);
            evaluation.compliance += value;
            for (unsigned int i = 0; i < n_cells; ++i)
              evaluation.sensitivities[i] +=
                host_regularization_sensitivity(i);
          }
        return evaluation;
      };

      if (projection.enabled)
        correct_projected_design_volume<ExecutionSpace>(
          filter, design, design, unprojected, volume_field, cell_volume,
          volume_fraction * 2.0, 1.0, minimum_density, 1.0,
          current_projection_beta, thresholds.dilated);
      auto current_evaluation = evaluate_current_design();
      update_volume_gradient();
      const double initial_compliance = current_evaluation.compliance;
      std::vector<ElasticityIterationRecord> history;
      history.reserve(iterations + 1);
      auto current_volume_fraction = [&]() {
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), volume_field);
        double physical_volume = 0.0;
        for (unsigned int i = 0; i < n_cells; ++i)
          physical_volume += host_filtered(i) * cell_area;
        return physical_volume / 2.0;
      };
      auto current_gray_fraction = [&]() {
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), reported);
        std::vector<double> density(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          density[i] = host_filtered(i);
        return gray_fraction(density);
      };
      history.push_back({0, current_evaluation.compliance,
                         current_volume_fraction(), 0.0,
                         material_interpolation_name(material_interpolation),
                         material_parameter_value(material_interpolation,
                                                  current_penalty,
                                                  current_ramp_parameter),
                         projection.enabled ? current_projection_beta : 0.0,
                         current_gray_fraction()});
      topd2::OptimalityCriteria<ExecutionSpace> optimality_criteria;
      topd2::MovingAsymptotes<ExecutionSpace> moving_asymptotes;
      unsigned int completed_iterations = 0;
      const auto optimization_loop_start = std::chrono::steady_clock::now();
      for (unsigned int iteration = 0; iteration < iterations; ++iteration)
        {
          if (projection.enabled)
            {
              current_projection_beta = projection_continuation_beta(
                projection.beta, projection.beta_final,
                projection.continuation_iterations, iteration + 1);
              current_evaluation = evaluate_current_design();
            }
          update_volume_gradient();
          const double optimizer_target_volume = projection.enabled ?
            topd2::projection_linearized_volume_target<ExecutionSpace>(
              design, design_volume_gradient,
              current_volume_fraction() * 2.0, volume_fraction * 2.0) :
            volume_fraction * 2.0;
          auto host_sensitivity = Kokkos::create_mirror_view(physical_sensitivity);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_sensitivity(i) = current_evaluation.sensitivities[i];
          Kokkos::deep_copy(physical_sensitivity, host_sensitivity);
          if (projection.enabled)
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_sensitivity, current_projection_beta,
              thresholds.eroded);
          if (sensitivity_filter)
            filter.apply_sensitivity(design, physical_sensitivity,
                                     design_sensitivity,
                                     std::max(minimum_density, 1e-3));
          else
            filter.apply_transpose(physical_sensitivity, design_sensitivity);
          topd2::update_design(optimizer_type,
                               optimality_criteria,
                               moving_asymptotes,
                               design,
                               design_sensitivity,
                               design_volume_gradient,
                               updated_design,
                               optimizer_target_volume,
                               move_limit,
                               minimum_density,
                               1.0);
          if (projection.enabled)
            correct_projected_design_volume<ExecutionSpace>(
              filter, design, updated_design, unprojected, volume_field,
              cell_volume, volume_fraction * 2.0, move_limit,
              minimum_density, 1.0, current_projection_beta,
              thresholds.dilated);
          double max_design_change = 0.0;
          Kokkos::parallel_reduce(
            "oc_max_design_change",
            Kokkos::RangePolicy<ExecutionSpace>(0, n_cells),
            KOKKOS_LAMBDA(const unsigned int i, double &maximum) {
              maximum = fmax(maximum, fabs(updated_design(i) - design(i)));
            },
            Kokkos::Max<double>(max_design_change));
          ExecutionSpace().fence();
          Kokkos::deep_copy(design, updated_design);
          current_penalty = simp_continuation_penalty(
            penalty, penalty_final, penalty_continuation_iterations,
            iteration + 1);
          current_ramp_parameter = ramp_continuation_parameter(
            ramp_parameter, ramp_target, ramp_parameter_continuation_iterations,
            iteration + 1);
          current_evaluation = evaluate_current_design();
          history.push_back({iteration + 1,
                             current_evaluation.compliance,
                             current_volume_fraction(),
                             max_design_change,
                             material_interpolation_name(material_interpolation),
                             material_parameter_value(material_interpolation,
                                                      current_penalty,
                                                      current_ramp_parameter),
                             projection.enabled ? current_projection_beta : 0.0,
                             current_gray_fraction()});
          completed_iterations = iteration + 1;
          if (change_tolerance > 0.0 && max_design_change <= change_tolerance)
            break;
        }
      ExecutionSpace().fence();
      const double optimization_loop_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      optimization_loop_start).count();

      const auto host_final_density = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), reported);
      std::vector<double> final_density(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        final_density[i] = host_final_density(i);
      return {initial_compliance,
              current_evaluation.compliance,
              current_volume_fraction(),
              completed_iterations,
              std::move(history),
              std::move(final_density),
              optimization_loop_seconds};
    }

    template <typename ExecutionSpace>
    ElasticityOptimizationResult run_mbb_optimization(
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y,
      const double young_modulus,
      const double poisson_ratio,
      const double volume_fraction,
      const unsigned int iterations,
      const double filter_radius,
      const double move_limit,
      const double point_load,
      const double penalty,
      const double void_fraction,
      const double change_tolerance,
      const double minimum_density,
      const LinearSolverType solver_type,
      const LinearSolverOptions &solver_options,
      const OptimizerType optimizer_type,
      const bool sensitivity_filter,
      const double penalty_final,
      const unsigned int penalty_continuation_iterations,
      const MaterialInterpolation material_interpolation,
      const double ramp_parameter,
      const double ramp_parameter_final,
      const unsigned int ramp_parameter_continuation_iterations,
      const SmoothProjectionOptions &projection,
      const DensityRegularizationOptions &regularization)
    {
      using MemorySpace = typename ExecutionSpace::memory_space;
      if (!(std::isfinite(penalty) && penalty > 0.0) ||
          !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
          !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
          !(std::isfinite(ramp_parameter_final) &&
            (ramp_parameter_final == -1.0 || ramp_parameter_final >= 0.0)))
        throw std::invalid_argument("SIMP penalties must be positive and finite");
      double current_penalty = penalty;
      const double ramp_target = ramp_parameter_final < 0.0 ?
        ramp_parameter : ramp_parameter_final;
      double current_ramp_parameter = ramp_parameter;
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      constexpr double width = 3.0;
      constexpr double height = 1.0;
      const double dx = width / subdivisions_x;
      const double dy = height / subdivisions_y;
      const double cell_area = dx * dy;
      topd2::DensityFilter<ExecutionSpace> filter(subdivisions_x,
                                                  subdivisions_y,
                                                  dx,
                                                  dy,
                                                  filter_radius);
      Kokkos::View<double *, MemorySpace> design("mbb_design", n_cells);
      Kokkos::View<double *, MemorySpace> filtered("mbb_physical_density", n_cells);
      Kokkos::View<double *, MemorySpace> reported("mbb_reported_density", n_cells);
      Kokkos::View<double *, MemorySpace> volume_field("mbb_volume_density", n_cells);
      Kokkos::View<double *, MemorySpace> unprojected("mbb_filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "mbb_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "mbb_design_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> cell_volume("mbb_cell_volume", n_cells);
      Kokkos::View<double *, MemorySpace> design_volume_gradient(
        "mbb_design_volume_gradient", n_cells);
      Kokkos::View<double *, MemorySpace> physical_volume_gradient(
        "mbb_physical_volume_gradient", n_cells);
      Kokkos::View<double *, MemorySpace> updated_design("mbb_updated_design", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_cell_volume = Kokkos::create_mirror_view(cell_volume);
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          host_design(i) = volume_fraction;
          host_cell_volume(i) = cell_area;
        }
      Kokkos::deep_copy(design, host_design);
      Kokkos::deep_copy(cell_volume, host_cell_volume);
      if (projection.enabled && sensitivity_filter)
        throw std::invalid_argument(
          "smooth projection requires density filtering, not sensitivity filtering");
      double current_projection_beta = projection.beta;
      const auto thresholds = projection_thresholds(projection);
      auto update_volume_gradient = [&]() {
        if (sensitivity_filter)
          Kokkos::deep_copy(design_volume_gradient, cell_volume);
        else if (projection.enabled)
          {
            Kokkos::deep_copy(physical_volume_gradient, cell_volume);
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_volume_gradient, current_projection_beta,
              thresholds.dilated);
            filter.apply_transpose(physical_volume_gradient,
                                   design_volume_gradient);
          }
        else
          filter.apply_transpose(cell_volume, design_volume_gradient);
      };

      auto evaluate_current_design = [&]() {
        if (sensitivity_filter)
          Kokkos::deep_copy(unprojected, design);
        else
          filter.apply_density(design, unprojected, minimum_density, 1.0);
        if (projection.enabled)
          {
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, filtered, current_projection_beta,
              thresholds.eroded);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, reported, current_projection_beta,
              thresholds.intermediate);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, volume_field, current_projection_beta,
              thresholds.dilated);
          }
        else
          {
            Kokkos::deep_copy(filtered, unprojected);
            Kokkos::deep_copy(reported, unprojected);
            Kokkos::deep_copy(volume_field, unprojected);
          }
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), filtered);
        std::vector<double> physical_density(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          physical_density[i] = host_filtered(i);
        auto evaluation = solve_density_mbb(
          subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
          current_penalty, void_fraction, point_load, physical_density,
          solver_type, solver_options, material_interpolation,
          current_ramp_parameter);
        if (regularization.type != DensityRegularizationType::none)
          {
            const double value =
              evaluate_density_regularization_design_gradient<ExecutionSpace>(
                filter, unprojected, reported, physical_sensitivity,
                design_sensitivity, subdivisions_x, subdivisions_y, 1, dx, dy,
                1.0, cell_area, regularization, sensitivity_filter,
                projection.enabled, current_projection_beta,
                thresholds.intermediate);
            const auto host_regularization_sensitivity =
              Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_sensitivity);
            evaluation.compliance += value;
            for (unsigned int i = 0; i < n_cells; ++i)
              evaluation.sensitivities[i] +=
                host_regularization_sensitivity(i);
          }
        return evaluation;
      };

      if (projection.enabled)
        correct_projected_design_volume<ExecutionSpace>(
          filter, design, design, unprojected, volume_field, cell_volume,
          volume_fraction * width, 1.0, minimum_density, 1.0,
          current_projection_beta, thresholds.dilated);
      auto current = evaluate_current_design();
      update_volume_gradient();
      const double initial_compliance = current.compliance;
      std::vector<ElasticityIterationRecord> history;
      history.reserve(iterations + 1);
      auto current_volume_fraction = [&]() {
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), volume_field);
        double physical_volume = 0.0;
        for (unsigned int i = 0; i < n_cells; ++i)
          physical_volume += host_filtered(i) * cell_area;
        return physical_volume / width;
      };
      auto current_gray_fraction = [&]() {
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), reported);
        std::vector<double> density(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          density[i] = host_filtered(i);
        return gray_fraction(density);
      };
      history.push_back({0, current.compliance, current_volume_fraction(), 0.0,
                         material_interpolation_name(material_interpolation),
                         material_parameter_value(material_interpolation,
                                                  current_penalty,
                                                  current_ramp_parameter),
                         projection.enabled ? current_projection_beta : 0.0,
                         current_gray_fraction()});
      topd2::OptimalityCriteria<ExecutionSpace> optimality_criteria;
      topd2::MovingAsymptotes<ExecutionSpace> moving_asymptotes;
      unsigned int completed_iterations = 0;
      const auto optimization_loop_start = std::chrono::steady_clock::now();
      for (unsigned int iteration = 0; iteration < iterations; ++iteration)
        {
          if (projection.enabled)
            {
              current_projection_beta = projection_continuation_beta(
                projection.beta, projection.beta_final,
                projection.continuation_iterations, iteration + 1);
              current = evaluate_current_design();
            }
          update_volume_gradient();
          const double optimizer_target_volume = projection.enabled ?
            topd2::projection_linearized_volume_target<ExecutionSpace>(
              design, design_volume_gradient,
              current_volume_fraction() * width, volume_fraction * width) :
            volume_fraction * width;
          auto host_sensitivity = Kokkos::create_mirror_view(physical_sensitivity);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_sensitivity(i) = current.sensitivities[i];
          Kokkos::deep_copy(physical_sensitivity, host_sensitivity);
          if (projection.enabled)
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_sensitivity, current_projection_beta,
              thresholds.eroded);
          if (sensitivity_filter)
            filter.apply_sensitivity(design, physical_sensitivity,
                                     design_sensitivity,
                                     std::max(minimum_density, 1e-3));
          else
            filter.apply_transpose(physical_sensitivity, design_sensitivity);
          topd2::update_design(optimizer_type,
                               optimality_criteria,
                               moving_asymptotes,
                               design,
                               design_sensitivity,
                               design_volume_gradient,
                               updated_design,
                               optimizer_target_volume,
                               move_limit,
                               minimum_density,
                               1.0);
          if (projection.enabled)
            correct_projected_design_volume<ExecutionSpace>(
              filter, design, updated_design, unprojected, volume_field,
              cell_volume, volume_fraction * width, move_limit,
              minimum_density, 1.0, current_projection_beta,
              thresholds.dilated);
          double max_design_change = 0.0;
          Kokkos::parallel_reduce(
            "mbb_oc_max_design_change",
            Kokkos::RangePolicy<ExecutionSpace>(0, n_cells),
            KOKKOS_LAMBDA(const unsigned int i, double &maximum) {
              maximum = fmax(maximum, fabs(updated_design(i) - design(i)));
            },
            Kokkos::Max<double>(max_design_change));
          ExecutionSpace().fence();
          Kokkos::deep_copy(design, updated_design);
          current_penalty = simp_continuation_penalty(
            penalty, penalty_final, penalty_continuation_iterations,
            iteration + 1);
          current_ramp_parameter = ramp_continuation_parameter(
            ramp_parameter, ramp_target, ramp_parameter_continuation_iterations,
            iteration + 1);
          current = evaluate_current_design();
          history.push_back({iteration + 1,
                             current.compliance,
                             current_volume_fraction(),
                             max_design_change,
                             material_interpolation_name(material_interpolation),
                             material_parameter_value(material_interpolation,
                                                      current_penalty,
                                                      current_ramp_parameter),
                             projection.enabled ? current_projection_beta : 0.0,
                             current_gray_fraction()});
          completed_iterations = iteration + 1;
          if (change_tolerance > 0.0 && max_design_change <= change_tolerance)
            break;
        }
      ExecutionSpace().fence();
      const double optimization_loop_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      optimization_loop_start).count();

      const auto host_final_density = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), reported);
      std::vector<double> final_density(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        final_density[i] = host_final_density(i);
      return {initial_compliance,
              current.compliance,
              current_volume_fraction(),
              completed_iterations,
              std::move(history),
              std::move(final_density),
              optimization_loop_seconds};
    }

    template <typename ExecutionSpace>
    ElasticityComplianceResult
    evaluate_cantilever_compliance(const unsigned int subdivisions_x,
                                   const unsigned int subdivisions_y,
                                   const double young_modulus,
                                   const double poisson_ratio,
                                   const double vertical_traction,
                                   const std::vector<double> &design_density,
                                   const double filter_radius,
                                   const ElasticityLoadPatch2D &load_patch)
    {
      using MemorySpace = typename ExecutionSpace::memory_space;
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      if (design_density.size() != n_cells)
        throw std::invalid_argument("design density size does not match mesh");
      const double dx = 2.0 / subdivisions_x;
      const double dy = 1.0 / subdivisions_y;
      constexpr double penalty = 3.0;
      constexpr double void_fraction = 1e-3;
      topd2::DensityFilter<ExecutionSpace> filter(subdivisions_x,
                                                  subdivisions_y,
                                                  dx,
                                                  dy,
                                                  filter_radius);
      Kokkos::View<double *, MemorySpace> design("gradient_check_design", n_cells);
      Kokkos::View<double *, MemorySpace> physical_density("gradient_check_physical_density",
                                                           n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "gradient_check_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "gradient_check_design_sensitivity", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      for (unsigned int i = 0; i < n_cells; ++i)
        host_design(i) = design_density[i];
      Kokkos::deep_copy(design, host_design);
      filter.apply_density(design, physical_density);
      const auto host_physical_density = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), physical_density);
      std::vector<double> filtered_density(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        filtered_density[i] = host_physical_density(i);

      const auto state = solve_density_cantilever(subdivisions_x,
                                                  subdivisions_y,
                                                  young_modulus,
                                                  poisson_ratio,
                                                  vertical_traction,
                                                  penalty,
                                                  void_fraction,
                                                  filtered_density,
                                                  LinearSolverType::sparse_direct,
                                                  {},
                                                  LinearOperatorRepresentation::assembled,
                                                  MaterialInterpolation::simp,
                                                  3.0,
                                                  load_patch);
      auto host_physical_sensitivity =
        Kokkos::create_mirror_view(physical_sensitivity);
      for (unsigned int i = 0; i < n_cells; ++i)
        host_physical_sensitivity(i) = state.sensitivities[i];
      Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
      filter.apply_transpose(physical_sensitivity, design_sensitivity);
      const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design_sensitivity);
      std::vector<double> sensitivities(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        sensitivities[i] = host_design_sensitivity(i);
      return {state.compliance, std::move(sensitivities)};
    }

    template <typename ExecutionSpace>
    ElasticityComplianceResult evaluate_mbb_compliance(
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y,
      const double young_modulus,
      const double poisson_ratio,
      const std::vector<double> &design_density,
      const double filter_radius,
      const double point_load)
    {
      using MemorySpace = typename ExecutionSpace::memory_space;
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      const double dx = 3.0 / subdivisions_x;
      const double dy = 1.0 / subdivisions_y;
      constexpr double penalty = 3.0;
      constexpr double void_fraction = 1e-3;
      topd2::DensityFilter<ExecutionSpace> filter(subdivisions_x,
                                                  subdivisions_y,
                                                  dx,
                                                  dy,
                                                  filter_radius);
      Kokkos::View<double *, MemorySpace> design("mbb_gradient_design", n_cells);
      Kokkos::View<double *, MemorySpace> physical_density(
        "mbb_gradient_physical_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "mbb_gradient_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "mbb_gradient_design_sensitivity", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      for (unsigned int i = 0; i < n_cells; ++i)
        host_design(i) = design_density[i];
      Kokkos::deep_copy(design, host_design);
      filter.apply_density(design, physical_density);
      const auto host_physical_density = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), physical_density);
      std::vector<double> filtered_density(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        filtered_density[i] = host_physical_density(i);
      const auto state = solve_density_mbb(subdivisions_x,
                                           subdivisions_y,
                                           young_modulus,
                                           poisson_ratio,
                                           penalty,
                                           void_fraction,
                                           point_load,
                                           filtered_density);
      auto host_physical_sensitivity =
        Kokkos::create_mirror_view(physical_sensitivity);
      for (unsigned int i = 0; i < n_cells; ++i)
        host_physical_sensitivity(i) = state.sensitivities[i];
      Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
      filter.apply_transpose(physical_sensitivity, design_sensitivity);
      const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design_sensitivity);
      std::vector<double> sensitivities(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        sensitivities[i] = host_design_sensitivity(i);
      return {state.compliance, std::move(sensitivities)};
    }
  }

  ElasticityPatchResult
  solve_elasticity_affine_patch(const unsigned int subdivisions)
  {
    using namespace dealii;
    if (subdivisions == 0)
      throw std::invalid_argument("subdivisions must be positive");

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_cube(triangulation, subdivisions, 0.0, 1.0);
    FESystem<2> finite_element(FE_Q<2>(1), 2);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);

    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    VectorTools::interpolate_boundary_values(dof_handler,
                                             0,
                                             AffineDisplacement(),
                                             constraints);
    constraints.close();

    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler,
                                    dynamic_sparsity,
                                    constraints,
                                    false);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> system_matrix(sparsity);
    Vector<double>       system_rhs(dof_handler.n_dofs());
    Vector<double>       solution(dof_handler.n_dofs());

    QGauss<2> quadrature(2);
    FEValues<2> fe_values(finite_element,
                          quadrature,
                          update_gradients | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double lambda = 0.3 / (1.3 * 0.4);
    const double mu = 1.0 / (2.0 * 1.3);
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double>     cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          for (unsigned int j = 0; j < dofs_per_cell; ++j)
            for (unsigned int q = 0; q < quadrature.size(); ++q)
              {
                const auto strain_i = fe_values[displacement].symmetric_gradient(i, q);
                const auto strain_j = fe_values[displacement].symmetric_gradient(j, q);
                cell_matrix(i, j) +=
                  (2.0 * mu * scalar_product(strain_i, strain_j) +
                   lambda * trace(strain_i) * trace(strain_j)) *
                  fe_values.JxW(q);
              }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_matrix,
                                               cell_rhs,
                                               local_dof_indices,
                                               system_matrix,
                                               system_rhs);
      }

    solve_linear_system(system_matrix,
                        system_rhs,
                        solution,
                        LinearSolverType::sparse_direct);
    constraints.distribute(solution);

    Vector<double> cell_errors(triangulation.n_active_cells());
    VectorTools::integrate_difference(dof_handler,
                                      solution,
                                      AffineDisplacement(),
                                      cell_errors,
                                      quadrature,
                                      VectorTools::L2_norm);
    const double l2_error = VectorTools::compute_global_error(triangulation,
                                                              cell_errors,
                                                              VectorTools::L2_norm);
    return {static_cast<unsigned int>(dof_handler.n_dofs()), l2_error};
  }

  ElasticityAnalysisResult
  solve_elasticity_cantilever(const unsigned int subdivisions_x,
                              const unsigned int subdivisions_y,
                              const double young_modulus,
                              const double poisson_ratio,
                              const double vertical_traction,
                              const LinearSolverType solver_type,
                              const LinearSolverOptions &solver_options,
                              const LinearOperatorRepresentation operator_representation)
  {
    using namespace dealii;
    if (subdivisions_x == 0 || subdivisions_y == 0 || young_modulus <= 0.0 ||
        poisson_ratio <= -1.0 || poisson_ratio >= 0.5)
      throw std::invalid_argument("invalid cantilever discretization or material");

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(triangulation,
                                               {subdivisions_x, subdivisions_y},
                                               Point<2>(0.0, 0.0),
                                               Point<2>(2.0, 1.0));
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            const double x = face->center()[0];
            if (std::abs(x) < 1e-12)
              face->set_boundary_id(1);
            else if (std::abs(x - 2.0) < 1e-12)
              face->set_boundary_id(2);
          }

    FESystem<2> finite_element(FE_Q<2>(1), 2);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    Functions::ZeroFunction<2> zero_displacement(2);
    VectorTools::interpolate_boundary_values(dof_handler,
                                             1,
                                             zero_displacement,
                                             constraints);
    constraints.close();

    std::unique_ptr<SparsityPattern> sparsity;
    std::unique_ptr<SparseMatrix<double>> system_matrix;
    if (operator_representation == LinearOperatorRepresentation::assembled)
      {
        DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
        DoFTools::make_sparsity_pattern(dof_handler,
                                        dynamic_sparsity,
                                        constraints,
                                        false);
        sparsity = std::make_unique<SparsityPattern>();
        sparsity->copy_from(dynamic_sparsity);
        system_matrix = std::make_unique<SparseMatrix<double>>(*sparsity);
      }
    else if (operator_representation !=
             LinearOperatorRepresentation::matrix_free)
      throw std::invalid_argument("unsupported elasticity operator representation");
    if (operator_representation == LinearOperatorRepresentation::matrix_free &&
        (solver_type == LinearSolverType::sparse_direct ||
         solver_type == LinearSolverType::cg_ssor))
      throw std::invalid_argument(
        "matrix-free elasticity currently requires CG-Jacobi");
    Vector<double> system_rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());

    const QGauss<2> quadrature(2);
    const QGauss<1> face_quadrature(2);
    FEValues<2> fe_values(finite_element,
                          quadrature,
                          update_gradients | update_JxW_values);
    FEFaceValues<2> face_values(finite_element,
                                face_quadrature,
                                update_values | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double lambda = young_modulus * poisson_ratio /
                         ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
    const double mu = young_modulus / (2.0 * (1.0 + poisson_ratio));
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
    Tensor<1, 2> traction;
    traction[1] = vertical_traction;

    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        if (system_matrix)
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
              for (unsigned int q = 0; q < quadrature.size(); ++q)
                {
                  const auto strain_i = fe_values[displacement].symmetric_gradient(i, q);
                  const auto strain_j = fe_values[displacement].symmetric_gradient(j, q);
                  cell_matrix(i, j) +=
                    (2.0 * mu * scalar_product(strain_i, strain_j) +
                     lambda * trace(strain_i) * trace(strain_j)) *
                    fe_values.JxW(q);
                }

        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() == 2)
            {
              face_values.reinit(cell, face);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                  cell_rhs(i) +=
                    scalar_product(face_values[displacement].value(i, q), traction) *
                    face_values.JxW(q);
            }

        cell->get_dof_indices(local_dof_indices);
        if (system_matrix)
          constraints.distribute_local_to_global(cell_matrix,
                                                 cell_rhs,
                                                 local_dof_indices,
                                                 *system_matrix,
                                                 system_rhs);
        else
          constraints.distribute_local_to_global(cell_rhs,
                                                 local_dof_indices,
                                                 system_rhs);
      }

    std::function<LinearSolveDiagnostics(const Vector<double> &,
                                        Vector<double> &)>
      solve_state;
    if (system_matrix)
      {
        auto linear_solver =
          std::make_shared<LinearSystemSolver<SparseMatrix<double>, Vector<double>>>(
            *system_matrix, solver_type, solver_options);
        solve_state = [linear_solver](const Vector<double> &rhs,
                                      Vector<double> &x) {
          return linear_solver->solve(rhs, x);
        };
      }
    else
      {
        auto cell_young_modulus = std::make_shared<std::vector<double>>(
          triangulation.n_active_cells(), young_modulus);
        auto matrix_free_operator = std::make_shared<ElasticityMatrixFreeOperator>(
          dof_handler,
          constraints,
          quadrature,
          *cell_young_modulus,
          poisson_ratio);
        auto preconditioner =
          std::make_shared<DiagonalPreconditioner<Vector<double>>>(
            matrix_free_operator->diagonal());
        auto linear_solver =
          std::make_shared<MatrixFreeCGSolver<ElasticityMatrixFreeOperator,
                                              Vector<double>,
                                              DiagonalPreconditioner<Vector<double>>>>(
            *matrix_free_operator, *preconditioner, solver_options);
        solve_state = [linear_solver,
                       matrix_free_operator,
                       preconditioner,
                       cell_young_modulus](const Vector<double> &rhs,
                                           Vector<double> &x) {
          return linear_solver->solve(rhs, x);
        };
      }
    solve_state(system_rhs, solution);
    constraints.distribute(solution);
    return {static_cast<unsigned int>(dof_handler.n_dofs()),
            system_rhs * solution};
  }

  ElasticitySolidReanalysisResult solve_elasticity_solid_mask(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double width,
    const double height,
    const std::vector<unsigned char> &cell_mask,
    const double young_modulus,
    const double poisson_ratio,
    const double vertical_traction,
    const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options,
    const ElasticityLoadPatch2D &load_patch)
  {
    using namespace dealii;
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        cell_mask.size() != subdivisions_x * subdivisions_y ||
        !(std::isfinite(width) && width > 0.0) ||
        !(std::isfinite(height) && height > 0.0) ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) || !std::isfinite(vertical_traction))
      throw std::invalid_argument("invalid solid reanalysis mesh or material");
    if (!std::isfinite(load_patch.center_y) ||
        !std::isfinite(load_patch.width_y) ||
        !(load_patch.width_y > 0.0 && load_patch.width_y <= 1.0) ||
        load_patch.center_y - 0.5 * load_patch.width_y < 0.0 ||
        load_patch.center_y + 0.5 * load_patch.width_y > 1.0)
      throw std::invalid_argument("invalid solid reanalysis load patch");
    const auto selected_load_rows = centered_load_rows(subdivisions_y,
                                                       load_patch);

    unsigned int retained_cells = 0;
    for (const unsigned char value : cell_mask)
      {
        if (value > 1)
          throw std::invalid_argument("solid reanalysis mask must contain only 0 or 1");
        retained_cells += value;
      }
    if (retained_cells == 0)
      throw std::invalid_argument("solid reanalysis mask is empty");

    std::vector<unsigned char> visited(cell_mask.size(), 0);
    std::queue<unsigned int> pending;
    const auto first_solid = std::find(cell_mask.begin(), cell_mask.end(), 1);
    const unsigned int first_index =
      static_cast<unsigned int>(std::distance(cell_mask.begin(), first_solid));
    pending.push(first_index);
    visited[first_index] = 1;
    unsigned int connected_cells = 0;
    while (!pending.empty())
      {
        const unsigned int index = pending.front();
        pending.pop();
        ++connected_cells;
        const unsigned int x = index % subdivisions_x;
        const unsigned int y = index / subdivisions_x;
        const std::array<std::pair<int, int>, 4> offsets = {
          std::pair<int, int>{-1, 0}, {1, 0}, {0, -1}, {0, 1}};
        for (const auto &[dx, dy] : offsets)
          {
            const int neighbor_x = static_cast<int>(x) + dx;
            const int neighbor_y = static_cast<int>(y) + dy;
            if (neighbor_x < 0 || neighbor_y < 0 ||
                neighbor_x >= static_cast<int>(subdivisions_x) ||
                neighbor_y >= static_cast<int>(subdivisions_y))
              continue;
            const unsigned int neighbor =
              static_cast<unsigned int>(neighbor_y) * subdivisions_x +
              static_cast<unsigned int>(neighbor_x);
            if (cell_mask[neighbor] && !visited[neighbor])
              {
                visited[neighbor] = 1;
                pending.push(neighbor);
              }
          }
      }
    if (connected_cells != retained_cells)
      throw std::invalid_argument("solid reanalysis mask must be edge-connected");

    Triangulation<2> full_grid;
    GridGenerator::subdivided_hyper_rectangle(
      full_grid,
      {subdivisions_x, subdivisions_y},
      Point<2>(0.0, 0.0),
      Point<2>(width, height));
    std::set<Triangulation<2>::active_cell_iterator> cells_to_remove;
    for (const auto &cell : full_grid.active_cell_iterators())
      {
        const unsigned int x = static_cast<unsigned int>(std::llround(
          cell->center()[0] / width * subdivisions_x - 0.5));
        const unsigned int y = static_cast<unsigned int>(std::llround(
          cell->center()[1] / height * subdivisions_y - 0.5));
        if (x >= subdivisions_x || y >= subdivisions_y)
          throw std::runtime_error("could not map solid cell to source mask");
        if (!cell_mask[y * subdivisions_x + x])
          cells_to_remove.insert(cell);
      }
    Triangulation<2> triangulation;
    GridGenerator::create_triangulation_with_removed_cells(
      full_grid, cells_to_remove, triangulation);

    bool has_support = false;
    bool has_load = false;
    const double coordinate_tolerance = 1e-12 * std::max(width, height);
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            const double x = face->center()[0];
            if (std::abs(x) <= coordinate_tolerance)
              {
                face->set_boundary_id(1);
                has_support = true;
              }
            else if (std::abs(x - width) <= coordinate_tolerance)
              {
                const unsigned int row = static_cast<unsigned int>(std::llround(
                  face->center()[1] / height * subdivisions_y - 0.5));
                if (row < subdivisions_y && selected_load_rows[row])
                  {
                    face->set_boundary_id(2);
                    has_load = true;
                  }
              }
          }
    if (!has_support || !has_load)
      throw std::invalid_argument(
        "solid reanalysis must retain cells on both clamp and load boundaries");

    FESystem<2> finite_element(FE_Q<2>(1), 2);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> system_matrix(sparsity);
    Vector<double> system_rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());
    const QGauss<2> quadrature(2);
    const QGauss<1> face_quadrature(2);
    FEValues<2> fe_values(finite_element,
                          quadrature,
                          update_gradients | update_JxW_values);
    FEFaceValues<2> face_values(finite_element,
                                face_quadrature,
                                update_values | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double lambda = young_modulus * poisson_ratio /
      ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
    const double mu = young_modulus / (2.0 * (1.0 + poisson_ratio));
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
    Tensor<1, 2> traction;
    traction[1] = vertical_traction;
    double applied_vertical_force = 0.0;

    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          for (unsigned int j = 0; j < dofs_per_cell; ++j)
            for (unsigned int q = 0; q < quadrature.size(); ++q)
              {
                const auto strain_i =
                  fe_values[displacement].symmetric_gradient(i, q);
                const auto strain_j =
                  fe_values[displacement].symmetric_gradient(j, q);
                cell_matrix(i, j) +=
                  (2.0 * mu * scalar_product(strain_i, strain_j) +
                   lambda * trace(strain_i) * trace(strain_j)) *
                  fe_values.JxW(q);
              }
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() == 2)
            {
              face_values.reinit(cell, face);
              for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                applied_vertical_force +=
                  vertical_traction * face_values.JxW(q);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                  cell_rhs(i) +=
                    scalar_product(face_values[displacement].value(i, q),
                                   traction) *
                    face_values.JxW(q);
            }
        cell->get_dof_indices(local_dof_indices);
        system_matrix.add(local_dof_indices, cell_matrix);
        system_rhs.add(local_dof_indices, cell_rhs);
      }

    std::map<types::global_dof_index, double> boundary_values;
    const Functions::ZeroFunction<2> zero_displacement(2);
    VectorTools::interpolate_boundary_values(
      dof_handler, 1, zero_displacement, boundary_values);
    const IndexSet y_dofs = DoFTools::extract_dofs(
      dof_handler, finite_element.component_mask(
                     FEValuesExtractors::Scalar(1)));
    SparseMatrix<double> unconstrained_matrix(sparsity);
    unconstrained_matrix.copy_from(system_matrix);
    const Vector<double> unconstrained_rhs(system_rhs);
    MatrixTools::apply_boundary_values(boundary_values,
                                       system_matrix,
                                       solution,
                                       system_rhs);
    solve_linear_system(system_matrix,
                        system_rhs,
                        solution,
                        solver_type,
                        solver_options);

    Vector<double> residual(dof_handler.n_dofs());
    unconstrained_matrix.vmult(residual, solution);
    residual -= unconstrained_rhs;
    double free_residual_squared = 0.0;
    double load_norm_squared = 0.0;
    double vertical_support_reaction = 0.0;
    for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
      {
        load_norm_squared += unconstrained_rhs(dof) * unconstrained_rhs(dof);
        if (boundary_values.count(dof) == 0)
          free_residual_squared += residual(dof) * residual(dof);
        else if (y_dofs.is_element(dof))
          vertical_support_reaction += residual(dof);
      }
    const double force_scale = std::max(1.0, std::abs(applied_vertical_force));
    return {static_cast<unsigned int>(dof_handler.n_dofs()),
            retained_cells,
            unconstrained_rhs * solution,
            solution.linfty_norm(),
            std::sqrt(free_residual_squared) /
              std::max(1.0, std::sqrt(load_norm_squared)),
            std::abs(vertical_support_reaction + applied_vertical_force) /
              force_scale};
  }

  ElasticityMBBResult solve_elasticity_mbb_half_beam(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double young_modulus,
    const double poisson_ratio,
    const double point_force,
    const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options)
  {
    using namespace dealii;
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5))
      throw std::invalid_argument("invalid half-MBB mesh or material parameters");

    constexpr double width = 3.0;
    constexpr double height = 1.0;
    constexpr double tolerance = 1e-12;
    if (!(std::isfinite(point_force) && point_force < 0.0))
      throw std::invalid_argument("half-MBB point force must be finite and negative");
    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(triangulation,
                                               {subdivisions_x, subdivisions_y},
                                               Point<2>(0.0, 0.0),
                                               Point<2>(width, height));
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary() && std::abs(face->center()[0]) < tolerance)
          face->set_boundary_id(1);

    FESystem<2> finite_element(FE_Q<2>(1), 2);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    const FEValuesExtractors::Scalar x_displacement(0);
    const FEValuesExtractors::Scalar y_displacement(1);

    std::map<types::global_dof_index, double> boundary_values;
    const Functions::ZeroFunction<2> zero_displacement(2);
    VectorTools::interpolate_boundary_values(
      dof_handler,
      1,
      zero_displacement,
      boundary_values,
      finite_element.component_mask(x_displacement));

    const IndexSet y_dofs = DoFTools::extract_dofs(
      dof_handler, finite_element.component_mask(y_displacement));
    std::vector<Point<2>> support_points;
    MappingQ1<2> mapping;
    DoFTools::map_dofs_to_support_points(mapping, dof_handler, support_points);
    types::global_dof_index load_dof = numbers::invalid_dof_index;
    types::global_dof_index roller_dof = numbers::invalid_dof_index;
    for (types::global_dof_index dof = 0; dof < support_points.size(); ++dof)
      if (y_dofs.is_element(dof))
        {
          const auto &point = support_points[dof];
          if (std::abs(point[0]) < tolerance && std::abs(point[1]) < tolerance)
            load_dof = dof;
          if (std::abs(point[0] - width) < tolerance &&
              std::abs(point[1] - height) < tolerance)
            roller_dof = dof;
        }
    if (load_dof == numbers::invalid_dof_index ||
        roller_dof == numbers::invalid_dof_index)
      throw std::runtime_error("could not locate half-MBB load or roller node");
    boundary_values[roller_dof] = 0.0;

    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> system_matrix(sparsity);
    Vector<double> system_rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());
    const QGauss<2> quadrature(2);
    FEValues<2> fe_values(finite_element,
                          quadrature,
                          update_gradients | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double shear_modulus = young_modulus / (2.0 * (1.0 + poisson_ratio));
    const double lambda_plane_stress =
      young_modulus * poisson_ratio / (1.0 - poisson_ratio * poisson_ratio);
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        for (const unsigned int i : fe_values.dof_indices())
          for (const unsigned int j : fe_values.dof_indices())
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                const auto strain_i =
                  fe_values[displacement].symmetric_gradient(i, q);
                const auto strain_j =
                  fe_values[displacement].symmetric_gradient(j, q);
                cell_matrix(i, j) +=
                  (2.0 * shear_modulus * scalar_product(strain_i, strain_j) +
                   lambda_plane_stress * trace(strain_i) * trace(strain_j)) *
                  fe_values.JxW(q);
              }
        cell->get_dof_indices(local_dof_indices);
        system_matrix.add(local_dof_indices, cell_matrix);
      }

    system_rhs(load_dof) = point_force;
    SparseMatrix<double> unconstrained_matrix(sparsity);
    unconstrained_matrix.copy_from(system_matrix);
    const Vector<double> unconstrained_rhs(system_rhs);
    MatrixTools::apply_boundary_values(boundary_values,
                                       system_matrix,
                                       solution,
                                       system_rhs);
    solve_linear_system(system_matrix,
                        system_rhs,
                        solution,
                        solver_type,
                        solver_options);

    Vector<double> residual(dof_handler.n_dofs());
    unconstrained_matrix.vmult(residual, solution);
    residual -= unconstrained_rhs;
    double free_residual_squared = 0.0;
    double load_norm_squared = 0.0;
    double vertical_support_reaction = 0.0;
    for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
      {
        load_norm_squared += unconstrained_rhs(dof) * unconstrained_rhs(dof);
        if (boundary_values.count(dof) == 0)
          free_residual_squared += residual(dof) * residual(dof);
        else if (y_dofs.is_element(dof))
          vertical_support_reaction += residual(dof);
      }
    const double relative_free_residual =
      std::sqrt(free_residual_squared) / std::max(1.0, std::sqrt(load_norm_squared));
    return {static_cast<unsigned int>(dof_handler.n_dofs()),
            unconstrained_rhs * solution,
            vertical_support_reaction,
            relative_free_residual};
  }

  ElasticityOptimizationResult optimize_elasticity_mbb_half_beam(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double young_modulus,
    const double poisson_ratio,
    const double volume_fraction,
    const unsigned int iterations,
    const double filter_radius,
    const double move_limit,
    const bool use_cuda,
    const double point_force,
    const double penalty,
    const double minimum_stiffness_ratio,
    const double change_tolerance,
    const double minimum_density,
    const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options,
    const OptimizerType optimizer_type,
    const bool sensitivity_filter,
    const double penalty_final,
    const unsigned int penalty_continuation_iterations,
    const MaterialInterpolation material_interpolation,
    const double ramp_parameter,
    const double ramp_parameter_final,
    const unsigned int ramp_parameter_continuation_iterations,
    const SmoothProjectionOptions &projection,
    const DensityRegularizationOptions &regularization)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) ||
        !(std::isfinite(volume_fraction) && volume_fraction > 1e-3 &&
          volume_fraction <= 1.0) ||
        iterations == 0 || !(std::isfinite(filter_radius) && filter_radius > 0.0) ||
        !(std::isfinite(move_limit) && move_limit > 0.0 && move_limit <= 1.0) ||
        !(std::isfinite(point_force) && point_force < 0.0) ||
        !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
        !(std::isfinite(minimum_stiffness_ratio) &&
          minimum_stiffness_ratio > 0.0 && minimum_stiffness_ratio < 1.0) ||
        !(std::isfinite(change_tolerance) && change_tolerance >= 0.0 &&
          change_tolerance < 1.0) ||
        !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density < volume_fraction))
      throw std::invalid_argument("invalid half-MBB optimization parameters");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before optimization");
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_mbb_optimization<Kokkos::Cuda>(subdivisions_x,
                                                  subdivisions_y,
                                                  young_modulus,
                                                  poisson_ratio,
                                                  volume_fraction,
                                                  iterations,
                                                  filter_radius,
                                                  move_limit,
                                                  point_force,
                                                  penalty,
                                                  minimum_stiffness_ratio,
                                                  change_tolerance,
                                                  minimum_density,
                                                  solver_type,
                                                  solver_options,
                                                  optimizer_type,
                                                  sensitivity_filter,
                                                  penalty_final,
                                                  penalty_continuation_iterations,
                                                  material_interpolation,
                                                  ramp_parameter,
                                                  ramp_parameter_final,
                                                  ramp_parameter_continuation_iterations,
                                                  projection,
                                                  regularization);
#else
        throw std::invalid_argument("CUDA MBB optimization requested but unavailable");
#endif
      }
    return run_mbb_optimization<Kokkos::Serial>(subdivisions_x,
                                                subdivisions_y,
                                                young_modulus,
                                                poisson_ratio,
                                                volume_fraction,
                                                iterations,
                                                filter_radius,
                                                move_limit,
                                                point_force,
                                                penalty,
                                                minimum_stiffness_ratio,
                                                change_tolerance,
                                                minimum_density,
                                                solver_type,
                                                solver_options,
                                                optimizer_type,
                                                sensitivity_filter,
                                                penalty_final,
                                                penalty_continuation_iterations,
                                                material_interpolation,
                                                ramp_parameter,
                                                ramp_parameter_final,
                                                ramp_parameter_continuation_iterations,
                                                projection,
                                                regularization);
  }

  ElasticityOptimizationResult
  optimize_elasticity_cantilever(const unsigned int subdivisions_x,
                                 const unsigned int subdivisions_y,
                                 const double young_modulus,
                                 const double poisson_ratio,
                                 const double vertical_traction,
                                 const double volume_fraction,
                                 const unsigned int iterations,
                                 const double filter_radius,
                                 const double move_limit,
                                 const bool use_cuda,
                                 const LinearSolverType solver_type,
                                 const LinearSolverOptions &solver_options,
                                 const LinearOperatorRepresentation operator_representation,
                                 const OptimizerType optimizer_type,
                                 const bool sensitivity_filter,
                                 const double penalty,
                                 const double penalty_final,
                                 const unsigned int penalty_continuation_iterations,
                                 const MaterialInterpolation material_interpolation,
                                 const double ramp_parameter,
                                 const double ramp_parameter_final,
                                 const unsigned int ramp_parameter_continuation_iterations,
                                 const SmoothProjectionOptions &projection,
                                 const DensityRegularizationOptions &regularization,
                                 const double change_tolerance,
                                 const ElasticityLoadPatch2D &load_patch)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 || young_modulus <= 0.0 ||
        poisson_ratio <= -1.0 || poisson_ratio >= 0.5 || volume_fraction <= 1e-3 ||
        volume_fraction > 1.0 || iterations == 0 || filter_radius <= 0.0 ||
        move_limit <= 0.0 || !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
        !(std::isfinite(change_tolerance) && change_tolerance >= 0.0 &&
          change_tolerance < 1.0))
      throw std::invalid_argument("invalid elasticity optimization parameters");
    if (!std::isfinite(load_patch.center_y) ||
        !std::isfinite(load_patch.width_y) ||
        !(load_patch.width_y > 0.0 && load_patch.width_y <= 1.0) ||
        load_patch.center_y - 0.5 * load_patch.width_y < 0.0 ||
        load_patch.center_y + 0.5 * load_patch.width_y > 1.0)
      throw std::invalid_argument("invalid 2D cantilever load patch");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before optimization");

    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_cantilever_optimization<Kokkos::Cuda>(subdivisions_x,
                                                          subdivisions_y,
                                                          young_modulus,
                                                          poisson_ratio,
                                                          vertical_traction,
                                                          volume_fraction,
                                                          iterations,
                                                          filter_radius,
                                                          move_limit,
                                                          solver_type,
                                                          solver_options,
                                                          operator_representation,
                                                          optimizer_type,
                                                          sensitivity_filter,
                                                          penalty,
                                                          penalty_final,
                                                          penalty_continuation_iterations,
                                                          material_interpolation,
                                                          ramp_parameter,
                                                          ramp_parameter_final,
                                                          ramp_parameter_continuation_iterations,
                                                          projection,
                                                          regularization,
                                                          change_tolerance,
                                                          load_patch);
#else
        throw std::invalid_argument("CUDA optimization requested but unavailable");
#endif
      }
    return run_cantilever_optimization<Kokkos::Serial>(subdivisions_x,
                                                        subdivisions_y,
                                                        young_modulus,
                                                        poisson_ratio,
                                                        vertical_traction,
                                                        volume_fraction,
                                                        iterations,
                                                        filter_radius,
                                                        move_limit,
                                                        solver_type,
                                                        solver_options,
                                                        operator_representation,
                                                        optimizer_type,
                                                        sensitivity_filter,
                                                        penalty,
                                                        penalty_final,
                                                        penalty_continuation_iterations,
                                                        material_interpolation,
                                                        ramp_parameter,
                                                        ramp_parameter_final,
                                                        ramp_parameter_continuation_iterations,
                                                        projection,
                                                        regularization,
                                                        change_tolerance,
                                                        load_patch);
  }

  void
  write_elasticity_optimization_history_csv(
    const ElasticityOptimizationResult &result,
    const std::string &file_path)
  {
    if (file_path.empty() || result.history.empty())
      throw std::invalid_argument("CSV output path and optimization history are required");
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error("could not open optimization history CSV: " + file_path);
    output << "iteration,compliance,volume_fraction,max_design_change,material_interpolation,material_parameter,projection_beta,gray_fraction\n";
    output << std::setprecision(17);
    for (const auto &record : result.history)
      output << record.iteration << ',' << record.compliance << ','
             << record.volume_fraction << ',' << record.max_design_change << ','
             << record.material_interpolation << ',' << record.material_parameter
             << ',' << record.projection_beta << ',' << record.gray_fraction << '\n';
    if (!output)
      throw std::runtime_error("failed while writing optimization history CSV: " +
                               file_path);
  }

  void
  write_elasticity_density_vtu(const unsigned int subdivisions_x,
                               const unsigned int subdivisions_y,
                               const std::vector<double> &physical_density,
                               const std::string &file_path,
                               const double domain_width)
  {
    using namespace dealii;
    if (subdivisions_x == 0 || subdivisions_y == 0 || file_path.empty() ||
        !(std::isfinite(domain_width) && domain_width > 0.0) ||
        physical_density.size() != subdivisions_x * subdivisions_y)
      throw std::invalid_argument("invalid density VTU output inputs");
    for (const double density : physical_density)
      if (!std::isfinite(density) || density < 0.0 || density > 1.0)
        throw std::invalid_argument("physical densities must be in [0, 1]");

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(triangulation,
                                               {subdivisions_x, subdivisions_y},
                                               Point<2>(0.0, 0.0),
                                               Point<2>(domain_width, 1.0));
    FE_Q<2> finite_element(1);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    Vector<double> cell_density(triangulation.n_active_cells());
    for (const auto &cell : dof_handler.active_cell_iterators())
      cell_density(cell->active_cell_index()) =
        physical_density[cell->active_cell_index()];

    DataOut<2> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(cell_density,
                             "density",
                             DataOut<2>::type_cell_data);
    data_out.build_patches();
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error("could not open density VTU file: " + file_path);
    data_out.write_vtu(output);
    if (!output)
      throw std::runtime_error("failed while writing density VTU file: " + file_path);
  }

  ElasticityComplianceResult
  evaluate_elasticity_cantilever_compliance(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double young_modulus,
    const double poisson_ratio,
    const double vertical_traction,
    const std::vector<double> &design_density,
    const double filter_radius,
    const bool use_cuda,
    const ElasticityLoadPatch2D &load_patch)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 || young_modulus <= 0.0 ||
        poisson_ratio <= -1.0 || poisson_ratio >= 0.5 || filter_radius <= 0.0 ||
        design_density.size() != subdivisions_x * subdivisions_y)
      throw std::invalid_argument("invalid cantilever compliance evaluation inputs");
    if (!std::isfinite(load_patch.center_y) ||
        !std::isfinite(load_patch.width_y) ||
        !(load_patch.width_y > 0.0 && load_patch.width_y <= 1.0) ||
        load_patch.center_y - 0.5 * load_patch.width_y < 0.0 ||
        load_patch.center_y + 0.5 * load_patch.width_y > 1.0)
      throw std::invalid_argument("invalid 2D cantilever load patch");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before evaluation");
    for (const double density : design_density)
      if (!std::isfinite(density) || density < 1e-3 || density > 1.0)
        throw std::invalid_argument("design densities must be in [1e-3, 1]");

    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return evaluate_cantilever_compliance<Kokkos::Cuda>(
          subdivisions_x,
          subdivisions_y,
          young_modulus,
          poisson_ratio,
          vertical_traction,
          design_density,
          filter_radius,
          load_patch);
#else
        throw std::invalid_argument("CUDA evaluation requested but unavailable");
#endif
      }
    return evaluate_cantilever_compliance<Kokkos::Serial>(subdivisions_x,
                                                           subdivisions_y,
                                                           young_modulus,
                                                           poisson_ratio,
                                                           vertical_traction,
                                                           design_density,
                                                           filter_radius,
                                                           load_patch);
  }

  ElasticityComplianceResult evaluate_elasticity_mbb_compliance(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double young_modulus,
    const double poisson_ratio,
    const std::vector<double> &design_density,
    const double filter_radius,
    const bool use_cuda,
    const double point_force)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) ||
        !(std::isfinite(filter_radius) && filter_radius > 0.0) ||
        !(std::isfinite(point_force) && point_force < 0.0) ||
        design_density.size() !=
          static_cast<std::size_t>(subdivisions_x) * subdivisions_y)
      throw std::invalid_argument("invalid half-MBB compliance evaluation inputs");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before evaluation");
    for (const double density : design_density)
      if (!std::isfinite(density) || density < 1e-3 || density > 1.0)
        throw std::invalid_argument("design densities must be in [1e-3, 1]");
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return evaluate_mbb_compliance<Kokkos::Cuda>(subdivisions_x,
                                                     subdivisions_y,
                                                     young_modulus,
                                                     poisson_ratio,
                                                     design_density,
                                                     filter_radius,
                                                     point_force);
#else
        throw std::invalid_argument("CUDA MBB evaluation requested but unavailable");
#endif
      }
    return evaluate_mbb_compliance<Kokkos::Serial>(subdivisions_x,
                                                   subdivisions_y,
                                                   young_modulus,
                                                   poisson_ratio,
                                                   design_density,
                                                   filter_radius,
                                                   point_force);
  }
}
