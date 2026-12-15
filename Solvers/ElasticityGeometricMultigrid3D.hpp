#pragma once

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/diagonal_matrix.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/vector.h>
#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/tools.h>
#include <deal.II/multigrid/mg_constrained_dofs.h>
#include <deal.II/multigrid/mg_coarse.h>
#include <deal.II/multigrid/mg_smoother.h>
#include <deal.II/multigrid/mg_transfer.h>
#include <deal.II/multigrid/mg_matrix.h>
#include <deal.II/multigrid/multigrid.h>

#include <chrono>
#include <cmath>
#include <memory>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2
{
  namespace mg3d
  {
    using namespace dealii;

    class ElasticityMatrixFreeLevelOperator3D
    {
    public:
      using Integrator = FEEvaluation<3, 1, 2, 3, double>;

      void initialize(const DoFHandler<3> &dof_handler,
                      const AffineConstraints<double> &constraints,
                      const QGauss<3> &quadrature,
                      const std::vector<double> &cell_young_modulus,
                      const double poisson_ratio,
                      const unsigned int level)
      {
        dof_handler_ = &dof_handler;
        constraints_ = &constraints;
        cell_young_modulus_ = &cell_young_modulus;
        level_ = level;
        lambda_unit_ = poisson_ratio /
          ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
        mu_unit_ = 1.0 / (2.0 * (1.0 + poisson_ratio));
        if (cell_young_modulus.size() !=
            dof_handler.get_triangulation().n_cells(level))
          throw std::invalid_argument(
            "MG modulus field does not match level cell count");

        typename MatrixFree<3, double>::AdditionalData additional_data(
          MatrixFree<3, double>::AdditionalData::none,
          0,
          update_gradients | update_JxW_values);
        additional_data.mg_level = level;
        matrix_free_data_.reinit(mapping_,
                                 dof_handler,
                                 constraints,
                                 quadrature,
                                 additional_data);
        diagonal_.reinit(dof_handler.n_dofs(level));
        MatrixFreeTools::compute_diagonal(
          matrix_free_data_,
          diagonal_,
          &ElasticityMatrixFreeLevelOperator3D::local_diagonal,
          this);
        for (types::global_dof_index i = 0; i < diagonal_.size(); ++i)
          if (constraints.is_constrained(i))
            diagonal_[i] = 1.0;
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (dof_handler_ == nullptr || destination.size() != diagonal_.size() ||
            source.size() != diagonal_.size())
          throw std::invalid_argument("invalid MatrixFree MG vector size");
        matrix_free_data_.cell_loop(
          &ElasticityMatrixFreeLevelOperator3D::local_apply,
          this,
          destination,
          source,
          true);
        for (types::global_dof_index i = 0; i < diagonal_.size(); ++i)
          if (constraints_->is_constrained(i))
            destination[i] = source[i];
      }

      types::global_dof_index m() const
      {
        return diagonal_.size();
      }

      types::global_dof_index n() const
      {
        return diagonal_.size();
      }

      double el(const unsigned int row, const unsigned int column) const
      {
        return row == column ? diagonal_[row] : 0.0;
      }

      const Vector<double> &diagonal() const
      {
        return diagonal_;
      }

    private:
      void apply_local_operator(Integrator &phi) const
      {
        using VectorizedNumber = VectorizedArray<double>;
        const unsigned int batch = phi.get_current_cell_index();
        VectorizedNumber young_modulus = 0.0;
        const unsigned int active_lanes =
          matrix_free_data_.n_active_entries_per_cell_batch(batch);
        for (unsigned int lane = 0; lane < active_lanes; ++lane)
          {
            const auto cell = matrix_free_data_.get_cell_iterator(batch, lane);
            young_modulus[lane] =
              (*cell_young_modulus_)[cell->index()];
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
            stress[2][2] += volumetric_stress;
            phi.submit_symmetric_gradient(stress, q);
          }
        phi.integrate(EvaluationFlags::gradients);
      }

      void local_apply(
        const MatrixFree<3, double> &,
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

      const DoFHandler<3> *dof_handler_ = nullptr;
      const AffineConstraints<double> *constraints_ = nullptr;
      const std::vector<double> *cell_young_modulus_ = nullptr;
      unsigned int level_ = 0;
      double lambda_unit_ = 0.0;
      double mu_unit_ = 0.0;
      MappingQ1<3> mapping_;
      MatrixFree<3, double> matrix_free_data_;
      Vector<double> diagonal_;
    };

    class ElasticityMGLevelOperator3D : public EnableObserverPointer
    {
    public:
      void initialize(
        const ElasticityMatrixFreeLevelOperator3D &matrix_free_operator)
      {
        level_matrix_free_operator_ = &matrix_free_operator;
        diagonal_ = matrix_free_operator.diagonal();
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (level_matrix_free_operator_ != nullptr)
          level_matrix_free_operator_->vmult(destination, source);
        else
          throw std::logic_error("uninitialized elasticity MG level operator");
      }

      void Tvmult(Vector<double> &destination,
                  const Vector<double> &source) const
      {
        vmult(destination, source);
      }

      types::global_dof_index m() const
      {
        return diagonal_.size();
      }

      types::global_dof_index n() const
      {
        return diagonal_.size();
      }

      double el(const unsigned int row, const unsigned int column) const
      {
        if (row != column)
          return 0.0;
        return diagonal_[row];
      }

      const Vector<double> &diagonal() const
      {
        return diagonal_;
      }

    private:
      const ElasticityMatrixFreeLevelOperator3D *level_matrix_free_operator_ = nullptr;
      Vector<double> diagonal_;
    };

    class ElasticityGeometricMGPreconditioner3D
    {
    public:
      ElasticityGeometricMGPreconditioner3D(
        const DoFHandler<3> &dof_handler,
        const QGauss<3> &quadrature,
        const double poisson_ratio,
        const std::vector<double> &cell_young_modulus)
        : dof_handler_(dof_handler)
      {
        const auto setup_start = std::chrono::steady_clock::now();
        if (dof_handler_.get_triangulation().n_global_levels() < 2)
          throw std::invalid_argument(
            "CPU MatrixFree geometric MG requires a refined mesh hierarchy");
        const unsigned int max_level =
          dof_handler_.get_triangulation().n_global_levels() - 1;

        mg_constrained_dofs_.initialize(dof_handler_);
        mg_constrained_dofs_.make_zero_boundary_constraints(
          dof_handler_, std::set<types::boundary_id>{1});
        transfer_.initialize_constraints(mg_constrained_dofs_);

        level_constraints_.resize(max_level + 1);
        for (unsigned int level = 0; level <= max_level; ++level)
          {
            for (const types::global_dof_index dof_index :
                 mg_constrained_dofs_.get_boundary_indices(level))
              level_constraints_[level].constrain_dof_to_zero(dof_index);
            level_constraints_[level].close();
          }

        level_modulus_.resize(0, max_level);
        MGLevelObject<std::vector<unsigned int>> level_cell_counts(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          {
            level_modulus_[level].assign(
              dof_handler_.get_triangulation().n_cells(level), 0.0);
            level_cell_counts[level].assign(
              dof_handler_.get_triangulation().n_cells(level), 0);
          }
        for (const auto &active_cell : dof_handler_.active_cell_iterators())
          {
            const double young_modulus =
              cell_young_modulus[active_cell->active_cell_index()];
            DoFHandler<3>::cell_iterator ancestor = active_cell;
            for (int level = static_cast<int>(max_level); level >= 0; --level)
              {
                const unsigned int cell_index = ancestor->index();
                level_modulus_[level][cell_index] += young_modulus;
                ++level_cell_counts[level][cell_index];
                if (level > 0)
                  ancestor = ancestor->parent();
              }
          }
        for (unsigned int level = 0; level <= max_level; ++level)
          for (unsigned int cell = 0; cell < level_modulus_[level].size(); ++cell)
            {
              const unsigned int count = level_cell_counts[level][cell];
              if (count == 0)
                throw std::logic_error(
                  "elasticity MG level cell has no active descendants");
              level_modulus_[level][cell] /= count;
            }

        matrix_free_level_operators_.resize(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          matrix_free_level_operators_[level].initialize(
            dof_handler_,
            level_constraints_[level],
            quadrature,
            level_modulus_[level],
            poisson_ratio,
            level);
        level_operators_.resize(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          level_operators_[level].initialize(matrix_free_level_operators_[level]);

        transfer_.build(dof_handler_);
        smoother_data_.resize(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          {
            Vector<double> inverse_diagonal(
              level_operators_[level].diagonal());
            for (unsigned int i = 0; i < inverse_diagonal.size(); ++i)
              {
                if (!(std::isfinite(inverse_diagonal[i]) &&
                      inverse_diagonal[i] > 0.0))
                  throw std::invalid_argument(
                    "MG Jacobi diagonal must be positive and finite");
                inverse_diagonal[i] = 1.0 / inverse_diagonal[i];
              }
            smoother_data_[level].degree = 3;
            smoother_data_[level].smoothing_range = 15.0;
            smoother_data_[level].eig_cg_n_iterations = 8;
            smoother_data_[level].preconditioner =
              std::make_shared<DiagonalMatrix<Vector<double>>>(
                inverse_diagonal);
          }
        smoother_.initialize(level_operators_, smoother_data_);
        smoother_.set_symmetric(true);

        const unsigned int coarse_size = level_operators_[0].m();
        FullMatrix<double> coarse_matrix(coarse_size, coarse_size);
        Vector<double> coarse_basis(coarse_size);
        Vector<double> coarse_image(coarse_size);
        for (unsigned int column = 0; column < coarse_size; ++column)
          {
            coarse_basis = 0.0;
            coarse_basis[column] = 1.0;
            level_operators_[0].vmult(coarse_image, coarse_basis);
            for (unsigned int row = 0; row < coarse_size; ++row)
              coarse_matrix(row, column) = coarse_image[row];
          }
        coarse_solver_.initialize(coarse_matrix);

        mg_matrix_ = std::make_unique<mg::Matrix<Vector<double>>>(
          level_operators_);
        multigrid_ = std::make_unique<Multigrid<Vector<double>>>(
          *mg_matrix_, coarse_solver_, transfer_, smoother_, smoother_);
        preconditioner_ =
          std::make_unique<PreconditionMG<
            3, Vector<double>, MGTransferPrebuilt<Vector<double>>>>(
            dof_handler_, *multigrid_, transfer_);
        setup_seconds_ = std::chrono::duration<double>(
          std::chrono::steady_clock::now() - setup_start).count();
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        preconditioner_->vmult(destination, source);
      }

      double setup_seconds() const
      {
        return setup_seconds_;
      }

    private:
      using SmootherType =
        PreconditionChebyshev<ElasticityMGLevelOperator3D, Vector<double>>;
      using Smoother = mg::SmootherRelaxation<SmootherType, Vector<double>>;

      const DoFHandler<3> &dof_handler_;
      double setup_seconds_ = 0.0;
      MGConstrainedDoFs mg_constrained_dofs_;
      MGTransferPrebuilt<Vector<double>> transfer_;
      MGLevelObject<std::vector<double>> level_modulus_;
      std::vector<AffineConstraints<double>> level_constraints_;
      MGLevelObject<ElasticityMatrixFreeLevelOperator3D>
        matrix_free_level_operators_;
      MGLevelObject<ElasticityMGLevelOperator3D> level_operators_;
      MGLevelObject<typename SmootherType::AdditionalData> smoother_data_;
      Smoother smoother_;
      MGCoarseGridHouseholder<double, Vector<double>> coarse_solver_;
      std::unique_ptr<mg::Matrix<Vector<double>>> mg_matrix_;
      std::unique_ptr<Multigrid<Vector<double>>> multigrid_;
      std::unique_ptr<PreconditionMG<
        3, Vector<double>, MGTransferPrebuilt<Vector<double>>>> preconditioner_;
    };

  }
}
