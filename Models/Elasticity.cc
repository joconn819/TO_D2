#include "Elasticity.hpp"
#include "PortableElasticityGmsh.hpp"
#include "../Responses/ElasticityStress.hpp"

#include "../Design/DensityFilter.hpp"
#include "../Geometry/BoundaryPatchRows.hpp"
#include "DesignMetrics.hpp"
#include "../Models/Material.hpp"
#include "../Optimizers/BesoInitialDesign.hpp"
#include "../Optimizers/ConstrainedMovingAsymptotes.hpp"
#include "../Optimizers/OptimizerUpdate.hpp"
#include "../Optimizers/ProjectedKKT.hpp"
#include "../Optimizers/SpectralVolumeStep.hpp"
#include "../Optimizers/QuasiNewtonVolumeStep.hpp"
#include "../Optimizers/RestartCheckpoint.hpp"
#include "../Solvers/LinearSolver.hpp"
#include "../Solvers/ElasticityMatrixFreeQ1.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/diagonal_matrix.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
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
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools.h>

#include <stdexcept>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <optional>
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
      unsigned int dofs = 0;
      double compliance = 0.0;
      double vertical_support_reaction = 0.0;
      double horizontal_support_reaction = 0.0;
      double relative_free_residual = 0.0;
      double displacement_projection = 0.0;
      std::vector<double> displacement_projection_sensitivities;
      LinearSolveDiagnostics displacement_adjoint_solve;
      unsigned int constrained_dofs = 0;
      std::vector<double> sensitivities;
      double maximum_von_mises_stress = 0.0;
      double ks_maximum_von_mises_stress = 0.0;
      std::vector<double> ks_von_mises_density_sensitivities;
      LinearSolveDiagnostics ks_von_mises_adjoint_solve;
      double second_ks_stress = 0.0;
      std::vector<double> second_ks_gradient;
      std::vector<double> state_solution;
      std::shared_ptr<SparsityPattern> captured_sparsity;
      std::shared_ptr<SparseMatrix<double>> captured_system_matrix;
      std::vector<types::global_dof_index> captured_cell_dof_indices;
      std::vector<unsigned char> captured_constrained_dofs;
      std::vector<double> captured_unit_cell_matrices;
      LinearSolveDiagnostics state_solve;
    };

    std::vector<unsigned char> centered_load_rows(
      const unsigned int subdivisions_y,
      const ElasticityLoadPatch2D &load_patch)
    {
      return boundary_patch_rows(subdivisions_y, load_patch.center_y, load_patch.width_y);
    }

    template <typename CellIterator>
    double add_clipped_face_traction(
      const CellIterator &cell,
      const FiniteElement<2> &finite_element,
      const double physical_lower,
      const double physical_upper,
      const double vertical_traction,
      Vector<double> &cell_rhs,
      const unsigned int tangent = 1,
      const double horizontal_traction = 0.)
    {
      const MappingQ1<2> mapping;
      // The supported 2D elasticity elements are Q1 and Q2. Three Gauss
      // points integrate either element's face shape functions exactly.
      const QGauss<1> quadrature(3);
      const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
      double applied_force = 0.0;
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary() && face->boundary_id() == 2)
          {
            double face_lower = std::numeric_limits<double>::infinity();
            double face_upper = -std::numeric_limits<double>::infinity();
            for (unsigned int vertex = 0; vertex < GeometryInfo<2>::vertices_per_face;
                 ++vertex)
              {
                face_lower = std::min(face_lower, face->vertex(vertex)[tangent]);
                face_upper = std::max(face_upper, face->vertex(vertex)[tangent]);
              }
            const double lower = std::max(face_lower, physical_lower);
            const double upper = std::min(face_upper, physical_upper);
            if (upper <= lower)
              continue;
            const double length = upper - lower;
            applied_force += vertical_traction * length;
            for (unsigned int q = 0; q < quadrature.size(); ++q)
              {
                Point<2> point = face->center();
                point[tangent] = lower + quadrature.point(q)[0] * length;
                const auto unit_point = mapping.transform_real_to_unit_cell(
                  cell, point);
                const double weight = quadrature.weight(q) * length;
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  cell_rhs(i) += weight * (
                    horizontal_traction * finite_element.shape_value_component(i, unit_point, 0) +
                    vertical_traction * finite_element.shape_value_component(i, unit_point, 1));
              }
          }
      return applied_force;
    }

    void validate_elasticity_load_cases(
      const std::vector<ElasticityLoadCase2D> &load_cases)
    {
      if (load_cases.empty())
        throw std::invalid_argument("at least one elasticity load case is required");
      std::set<std::string> names;
      double total_weight = 0.0;
      for (const auto &load_case : load_cases)
        {
          const bool valid_name = !load_case.name.empty() &&
            ((load_case.name.front() >= 'A' && load_case.name.front() <= 'Z') ||
             (load_case.name.front() >= 'a' && load_case.name.front() <= 'z') ||
             (load_case.name.front() >= '0' && load_case.name.front() <= '9')) &&
            load_case.name.find_first_not_of(
              "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-") ==
              std::string::npos;
          if (!valid_name || !names.insert(load_case.name).second ||
              !(std::isfinite(load_case.weight) && load_case.weight > 0.0) ||
              !std::isfinite(load_case.vertical_traction) ||
              !std::isfinite(load_case.patch.center_y) ||
              !std::isfinite(load_case.patch.width_y) ||
              !(load_case.patch.width_y > 0.0 &&
                load_case.patch.width_y <= 1.0) ||
              load_case.patch.center_y - 0.5 * load_case.patch.width_y < 0.0 ||
              load_case.patch.center_y + 0.5 * load_case.patch.width_y > 1.0)
            throw std::invalid_argument(
              "invalid or duplicate 2D elasticity load case");
          if (load_case.faces)
            {
              const auto &f = *load_case.faces;
              if (load_case.body_force || f.clamp >= 4 || f.side >= 4 ||
                  f.side == f.clamp || !(0. <= f.range[0] && f.range[0] < f.range[1] &&
                                        f.range[1] <= 1.) ||
                  !std::isfinite(f.traction[0]) || !std::isfinite(f.traction[1]) ||
                  (f.traction[0] == 0. && f.traction[1] == 0.))
                throw std::invalid_argument("invalid cantilever clamp or edge traction");
            }
          total_weight += load_case.weight;
        }
      if (!std::isfinite(total_weight) || std::abs(total_weight - 1.0) > 1e-10)
        throw std::invalid_argument(
          "2D elasticity load case weights must sum to one");
    }

    unsigned int shared_structured_refinement_depth(
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y)
    {
      if (subdivisions_y == 0 || subdivisions_x != 2 * subdivisions_y ||
          (subdivisions_y & (subdivisions_y - 1)) != 0)
        return 0;
      unsigned int depth = 0;
      for (unsigned int n = subdivisions_y; n > 1; n >>= 1)
        ++depth;
      return depth;
    }

    unsigned int structured_cell_index(const Point<2> &center,
                                       const unsigned int subdivisions_x,
                                       const unsigned int subdivisions_y,
                                       const DomainGeometry2D &domain)
    {
      const double x = std::clamp((center[0] - domain.origin_x) / domain.width,
                                  0.0, 1.0 - 1e-14);
      const double y = std::clamp((center[1] - domain.origin_y) / domain.height,
                                  0.0, 1.0 - 1e-14);
      const unsigned int ix = std::min(
        subdivisions_x - 1, static_cast<unsigned int>(std::floor(x * subdivisions_x)));
      const unsigned int iy = std::min(
        subdivisions_y - 1,
        static_cast<unsigned int>(std::floor(y * subdivisions_y)));
      return ix + subdivisions_x * iy;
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
        if (dof_handler_.get_fe().degree == 1 && quadrature_.size() == 4)
          {
            q1_ = std::make_unique<ElasticityMatrixFreeQ1<2>>(
              dof_handler_, constraints_, quadrature_, cell_young_modulus_, poisson_ratio);
            diagonal_ = q1_->diagonal();
            return;
          }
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
        if (q1_)
          {
            q1_->vmult(destination, source);
            return;
          }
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
      std::unique_ptr<ElasticityMatrixFreeQ1<2>> q1_;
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

    class ElasticityCpuMatrixFreeLevelOperator
    {
    public:
      using Integrator = FEEvaluation<2, 1, 2, 2, double>;

      void initialize(const DoFHandler<2> &dof_handler,
                      const AffineConstraints<double> &constraints,
                      const QGauss<2> &quadrature,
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

        typename MatrixFree<2, double>::AdditionalData additional_data(
          MatrixFree<2, double>::AdditionalData::none,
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
          &ElasticityCpuMatrixFreeLevelOperator::local_diagonal,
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
          &ElasticityCpuMatrixFreeLevelOperator::local_apply,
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

      const DoFHandler<2> *dof_handler_ = nullptr;
      const AffineConstraints<double> *constraints_ = nullptr;
      const std::vector<double> *cell_young_modulus_ = nullptr;
      unsigned int level_ = 0;
      double lambda_unit_ = 0.0;
      double mu_unit_ = 0.0;
      MappingQ1<2> mapping_;
      MatrixFree<2, double> matrix_free_data_;
      Vector<double> diagonal_;
    };

    class ElasticityMGLevelOperator : public EnableObserverPointer
    {
    public:
      void initialize(
        const ElasticityCpuMatrixFreeLevelOperator &matrix_free_operator)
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
      const ElasticityCpuMatrixFreeLevelOperator *level_matrix_free_operator_ = nullptr;
      Vector<double> diagonal_;
    };

    class ElasticityCpuGeometricMGPreconditioner
    {
    public:
      ElasticityCpuGeometricMGPreconditioner(
        const DoFHandler<2> &dof_handler,
        const QGauss<2> &quadrature,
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
            DoFHandler<2>::cell_iterator ancestor = active_cell;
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
            2, Vector<double>, MGTransferPrebuilt<Vector<double>>>>(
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
        PreconditionChebyshev<ElasticityMGLevelOperator, Vector<double>>;
      using Smoother = mg::SmootherRelaxation<SmootherType, Vector<double>>;

      const DoFHandler<2> &dof_handler_;
      double setup_seconds_ = 0.0;
      MGConstrainedDoFs mg_constrained_dofs_;
      MGTransferPrebuilt<Vector<double>> transfer_;
      MGLevelObject<std::vector<double>> level_modulus_;
      std::vector<AffineConstraints<double>> level_constraints_;
      MGLevelObject<ElasticityCpuMatrixFreeLevelOperator>
        matrix_free_level_operators_;
      MGLevelObject<ElasticityMGLevelOperator> level_operators_;
      MGLevelObject<typename SmootherType::AdditionalData> smoother_data_;
      Smoother smoother_;
      MGCoarseGridHouseholder<double, Vector<double>> coarse_solver_;
      std::unique_ptr<mg::Matrix<Vector<double>>> mg_matrix_;
      std::unique_ptr<Multigrid<Vector<double>>> multigrid_;
      std::unique_ptr<PreconditionMG<
        2, Vector<double>, MGTransferPrebuilt<Vector<double>>>> preconditioner_;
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
                             const ElasticityLoadPatch2D &load_patch = {},
                             const unsigned int polynomial_degree = 1,
                             const DomainGeometry2D &domain =
                               DomainGeometry2D{0.0, 0.0, 2.0, 1.0},
                             const std::vector<double> &initial_solution = {},
                             const bool capture_state_solution = false,
                             const std::optional<ElasticityDisplacementProjectionConstraint2D> &
                               displacement_constraint = {},
                             const bool capture_von_mises_stress = false,
                             const double stress_ks_parameter = 0.0,
                             const std::vector<double> &material_scales = {},
                             const std::vector<double> &poisson_ratios = {},
                             const ElasticityBodyForceGrid2D *body_force = nullptr,
                             const ElasticityFaceLoading2D *faces = nullptr,
                             const ElasticityStressSampling2D &sampling = {})
    {
      using namespace dealii;
      const auto material_scale = [&material_scales](const unsigned int index) {
        return material_scales.empty() ? 1.0 : material_scales[index];
      };
      if (!poisson_ratios.empty() &&
          (poisson_ratios.size() != density.size() ||
           std::any_of(poisson_ratios.begin(), poisson_ratios.end(), [](double nu) {
             return !std::isfinite(nu) || nu <= -1.0 || nu >= 0.5;
           })))
        throw std::invalid_argument("invalid regional Poisson ratios");
      const bool variable_poisson = !poisson_ratios.empty() &&
        std::any_of(poisson_ratios.begin(), poisson_ratios.end(),
          [poisson_ratio](double nu) { return nu != poisson_ratio; });
      if (variable_poisson &&
          ((operator_representation != LinearOperatorRepresentation::assembled &&
            operator_representation != LinearOperatorRepresentation::matrix_free_portable) ||
           capture_von_mises_stress || stress_ks_parameter > 0.0))
        throw std::invalid_argument(
          "variable Poisson ratios require assembled or portable compliance or displacement");
      if (!material_scales.empty() &&
          (material_scales.size() != density.size() ||
           std::any_of(material_scales.begin(), material_scales.end(),
             [](const double value) { return !std::isfinite(value) || value <= 0.0; })))
        throw std::invalid_argument("invalid elasticity material map");
      if (polynomial_degree < 1 || polynomial_degree > 2)
        throw std::invalid_argument("elasticity polynomial degree must be 1 or 2");
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 2D cantilever domain geometry");
      if (body_force)
        {
          const auto &g = *body_force;
          if (g.nx < 2 || g.ny < 2 ||
              static_cast<std::size_t>(g.nx) * g.ny != g.values.size() ||
              g.values.size() > 4096 ||
              std::abs(g.lower[0] - domain.origin_x) > 1e-12 ||
              std::abs(g.lower[1] - domain.origin_y) > 1e-12 ||
              std::abs(g.upper[0] - domain.origin_x - domain.width) > 1e-12 ||
              std::abs(g.upper[1] - domain.origin_y - domain.height) > 1e-12 ||
              subdivisions_x % (g.nx - 1) != 0 ||
              subdivisions_y % (g.ny - 1) != 0 ||
              std::any_of(g.values.begin(), g.values.end(), [](const auto &v) {
                return !std::isfinite(v[0]) || !std::isfinite(v[1]);
              }))
            throw std::invalid_argument("invalid aligned Cartesian body-force grid");
        }
      if (polynomial_degree > 1 &&
          operator_representation == LinearOperatorRepresentation::matrix_free_cpu)
        throw std::invalid_argument(
          "Q2 elasticity does not support the native matrix_free_cpu operator");
      if (stress_ks_parameter != 0.0 &&
          !(std::isfinite(stress_ks_parameter) && stress_ks_parameter > 0.0))
        throw std::invalid_argument(
          "KS maximum stress parameter must be positive and finite");
      if (stress_ks_parameter > 0.0 &&
          operator_representation != LinearOperatorRepresentation::assembled)
        throw std::invalid_argument(
          "total KS stress sensitivities currently require the assembled elasticity operator");
      if (!std::isfinite(load_patch.center_y) ||
          !std::isfinite(load_patch.width_y) ||
          !(load_patch.width_y > 0.0 && load_patch.width_y <= 1.0) ||
          load_patch.center_y - 0.5 * load_patch.width_y < 0.0 ||
          load_patch.center_y + 0.5 * load_patch.width_y > 1.0)
        throw std::invalid_argument("invalid 2D cantilever load patch");
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      if (density.size() != n_cells)
        throw std::invalid_argument("density field does not match cantilever mesh");

      Triangulation<2> triangulation;
      const bool use_matrix_free_mg =
        operator_representation == LinearOperatorRepresentation::matrix_free_cpu &&
        solver_type == LinearSolverType::cg_mg;
      if (use_matrix_free_mg)
        {
          const unsigned int refinement_depth =
            shared_structured_refinement_depth(subdivisions_x, subdivisions_y);
          if (refinement_depth == 0)
            throw std::invalid_argument(
              "matrix_free_cpu requires at least one shared global refinement level");
          const unsigned int factor = 1u << refinement_depth;
          GridGenerator::subdivided_hyper_rectangle(
            triangulation,
            {subdivisions_x / factor, subdivisions_y / factor},
            Point<2>(domain.origin_x, domain.origin_y),
            Point<2>(domain.x_max(), domain.y_max()));
          triangulation.refine_global(refinement_depth);
        }
      else
        GridGenerator::subdivided_hyper_rectangle(triangulation,
                                                   {subdivisions_x, subdivisions_y},
                                                   Point<2>(domain.origin_x,
                                                           domain.origin_y),
                                                   Point<2>(domain.x_max(),
                                                           domain.y_max()));
      const double coordinate_tolerance = domain.coordinate_tolerance();
      // Boundary IDs are consumed by both active and multigrid-level DoFs.
      // Set them on every level before building MGConstrainedDoFs so coarse
      // operators retain the clamped boundary and have no rigid-body modes.
      for (const auto &cell : triangulation.cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              const auto center = face->center();
              const unsigned int side =
                std::abs(center[0] - domain.origin_x) < coordinate_tolerance ? 0 :
                std::abs(center[0] - domain.x_max()) < coordinate_tolerance ? 1 :
                std::abs(center[1] - domain.origin_y) < coordinate_tolerance ? 2 : 3;
              face->set_boundary_id(side == (faces ? faces->clamp : 0) ? 1 :
                                    side == (faces ? faces->side : 1) ? 2 : 0);
            }

      FESystem<2> finite_element(FE_Q<2>(polynomial_degree), 2);
      DoFHandler<2> dof_handler(triangulation);
      dof_handler.distribute_dofs(finite_element);
      if (use_matrix_free_mg)
        dof_handler.distribute_mg_dofs();
      std::vector<unsigned int> structured_index_by_active_cell(n_cells);
      for (const auto &cell : dof_handler.active_cell_iterators())
        structured_index_by_active_cell[cell->active_cell_index()] =
          structured_cell_index(cell->center(),
                                subdivisions_x,
                                subdivisions_y,
                                domain);
      AffineConstraints<double> constraints;
      DoFTools::make_hanging_node_constraints(dof_handler, constraints);
      VectorTools::interpolate_boundary_values(dof_handler,
                                               1,
                                               Functions::ZeroFunction<2>(2),
                                               constraints);
      constraints.close();

      std::shared_ptr<SparsityPattern> sparsity;
      std::shared_ptr<SparseMatrix<double>> system_matrix;
      if (operator_representation == LinearOperatorRepresentation::assembled)
        {
          DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
          DoFTools::make_sparsity_pattern(dof_handler,
                                          dynamic_sparsity,
                                          constraints,
                                          false);
          sparsity = std::make_shared<SparsityPattern>();
          sparsity->copy_from(dynamic_sparsity);
          system_matrix = std::make_shared<SparseMatrix<double>>(*sparsity);
        }
      else if (operator_representation != LinearOperatorRepresentation::matrix_free &&
               operator_representation != LinearOperatorRepresentation::matrix_free_cpu &&
               operator_representation != LinearOperatorRepresentation::matrix_free_portable)
        throw std::invalid_argument("unsupported elasticity operator representation");
      if (operator_representation == LinearOperatorRepresentation::matrix_free &&
          solver_type != LinearSolverType::cg &&
          solver_type != LinearSolverType::cg_jacobi)
        throw std::invalid_argument(
          "legacy matrix-free elasticity requires CG or CG-Jacobi");
      if (operator_representation == LinearOperatorRepresentation::matrix_free_cpu &&
          solver_type != LinearSolverType::cg &&
          solver_type != LinearSolverType::cg_jacobi &&
          solver_type != LinearSolverType::cg_mg)
        throw std::invalid_argument(
          "matrix_free_cpu elasticity requires CG, CG-Jacobi, or CGMG");
      if (solver_type == LinearSolverType::cg_mg &&
          operator_representation != LinearOperatorRepresentation::matrix_free_cpu)
        throw std::invalid_argument(
          "CGMG is supported only with the 2D CPU MatrixFree elasticity path");
      if (displacement_constraint)
        {
          const auto &constraint = *displacement_constraint;
          const double direction_norm = std::hypot(
            constraint.direction[0], constraint.direction[1]);
          if (!(std::isfinite(constraint.point[0]) &&
                std::isfinite(constraint.point[1]) &&
                constraint.point[0] >= 0.0 && constraint.point[0] <= 1.0 &&
                constraint.point[1] >= 0.0 && constraint.point[1] <= 1.0 &&
                (constraint.magnitude ||
                 (std::isfinite(direction_norm) && direction_norm > 0.0)) &&
                std::isfinite(constraint.upper_bound) &&
                std::isfinite(constraint.scale) && constraint.scale > 0.0))
            throw std::invalid_argument(
              "invalid displacement projection constraint in elasticity analysis");
        }
      Vector<double> system_rhs(dof_handler.n_dofs());
      Vector<double> solution(dof_handler.n_dofs());
      Vector<double> displacement_projection_load;
      Vector<double> displacement_adjoint;
      if (displacement_constraint)
        {
          displacement_projection_load.reinit(dof_handler.n_dofs());
          displacement_adjoint.reinit(dof_handler.n_dofs());
        }
      if (!initial_solution.empty())
        {
          if (initial_solution.size() != solution.size())
            throw std::invalid_argument(
              "elasticity warm-start vector does not match the FE system");
          for (types::global_dof_index i = 0; i < solution.size(); ++i)
            solution[i] = initial_solution[i];
        }
      LinearSolverOptions active_solver_options = solver_options;
      active_solver_options.use_initial_guess = !initial_solution.empty();
      DensityElasticityEvaluation evaluation;
      evaluation.dofs = dof_handler.n_dofs();
      std::vector<double> stress_samples;
      if (stress_ks_parameter > 0.0)
        stress_samples.reserve(static_cast<std::size_t>(n_cells) *
                               (polynomial_degree + 1) *
                               (polynomial_degree + 1));

      const QGauss<2> quadrature(polynomial_degree + 1);
      FEValues<2> fe_values(finite_element,
                            quadrature,
                            update_gradients | update_JxW_values |
                            update_values | update_quadrature_points);
      const FEValuesExtractors::Vector displacement(0);
      const double lambda_unit = poisson_ratio /
        ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
      const double mu_unit = 1.0 / (2.0 * (1.0 + poisson_ratio));
      const auto cell_poisson = [&poisson_ratios, poisson_ratio](unsigned int index) {
        return poisson_ratios.empty() ? poisson_ratio : poisson_ratios[index];
      };
      const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
      FullMatrix<double> unit_cell_matrix(dofs_per_cell, dofs_per_cell);
      FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
      Vector<double> cell_rhs(dofs_per_cell);
      std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          const unsigned int design_index =
            structured_index_by_active_cell[cell->active_cell_index()];
          const double nu = cell_poisson(design_index);
          const double lambda_unit = nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
          const double mu_unit = 1.0 / (2.0 * (1.0 + nu));
          cell_matrix = 0.0;
          cell_rhs = 0.0;
          if (system_matrix)
            {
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
            }

          const unsigned int active_cell_index = cell->active_cell_index();
          const double rho = density[design_index];
          const double material = material_scale(design_index) * material_stiffness(
            rho, young_modulus, young_modulus * void_fraction, penalty,
            ramp_parameter, material_interpolation);
          if (system_matrix)
            cell_matrix.equ(material / young_modulus, unit_cell_matrix);

          const unsigned int tangent = faces && faces->side >= 2 ? 0 : 1;
          const double origin = tangent ? domain.origin_y : domain.origin_x;
          const double length = tangent ? domain.height : domain.width;
          const double lo = faces ? faces->range[0] : load_patch.center_y - .5 * load_patch.width_y;
          const double hi = faces ? faces->range[1] : load_patch.center_y + .5 * load_patch.width_y;
          add_clipped_face_traction(cell, finite_element, origin + lo*length, origin + hi*length,
                                    faces ? faces->traction[1] : vertical_traction,
                                    cell_rhs, tangent, faces ? faces->traction[0] : 0.);
          if (body_force)
            {
              fe_values.reinit(cell);
              for (unsigned int q = 0; q < quadrature.size(); ++q)
                {
                  const auto &point = fe_values.quadrature_point(q);
                  const auto force = body_force->evaluate(point[0], point[1]);
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    for (unsigned int component = 0; component < 2; ++component)
                      cell_rhs(i) += force[component] *
                        fe_values.shape_value_component(i, q, component) *
                        fe_values.JxW(q);
                }
            }

          cell->get_dof_indices(local_dof_indices);
          if (capture_state_solution && system_matrix)
            {
              if (evaluation.captured_cell_dof_indices.empty())
                {
                  evaluation.captured_cell_dof_indices.resize(
                    static_cast<std::size_t>(n_cells) * dofs_per_cell);
                  evaluation.captured_unit_cell_matrices.resize(
                    static_cast<std::size_t>(n_cells) * dofs_per_cell *
                    dofs_per_cell);
                }
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  const auto offset = static_cast<std::size_t>(design_index) *
                    dofs_per_cell + i;
                  evaluation.captured_cell_dof_indices[offset] =
                    local_dof_indices[i];
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    evaluation.captured_unit_cell_matrices[
                      (static_cast<std::size_t>(design_index) * dofs_per_cell + i) *
                        dofs_per_cell + j] = unit_cell_matrix(i, j);
                }
            }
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

      std::vector<types::global_dof_index> response_local_dofs(dofs_per_cell);
      std::vector<double> response_local_adjoint(dofs_per_cell);
      auto prepare_displacement_load = [&]() {
          constraints.distribute(solution);
          const auto &constraint = *displacement_constraint;
          std::array<double, 2> direction = constraint.direction;
          const double dx_fraction = constraint.point[0] * subdivisions_x;
          const double dy_fraction = constraint.point[1] * subdivisions_y;
          const unsigned int target_x = std::min(
            subdivisions_x - 1,
            static_cast<unsigned int>(std::floor(dx_fraction)));
          const unsigned int target_y = std::min(
            subdivisions_y - 1,
            static_cast<unsigned int>(std::floor(dy_fraction)));
          const Point<2> reference_point(
            std::clamp(dx_fraction - target_x, 0.0, 1.0),
            std::clamp(dy_fraction - target_y, 0.0, 1.0));
          const unsigned int target_structured_cell =
            target_y * subdivisions_x + target_x;
          bool located_response_cell = false;
          for (const auto &cell : dof_handler.active_cell_iterators())
            if (structured_index_by_active_cell[cell->active_cell_index()] ==
                target_structured_cell)
              {
                cell->get_dof_indices(response_local_dofs);
                if (constraint.magnitude)
                  {
                    std::array<double, 2> point_displacement{{0.0, 0.0}};
                    for (unsigned int i = 0; i < dofs_per_cell; ++i)
                      for (unsigned int component = 0; component < 2; ++component)
                        point_displacement[component] += solution(response_local_dofs[i]) *
                          finite_element.shape_value_component(i, reference_point, component);
                    const double magnitude = std::hypot(point_displacement[0],
                                                        point_displacement[1]);
                    // Choose the zero subgradient at zero displacement.
                    for (unsigned int component = 0; component < 2; ++component)
                      direction[component] = magnitude > 0.0 ?
                        point_displacement[component] / magnitude : 0.0;
                  }
                else
                  {
                    const double norm = std::hypot(direction[0], direction[1]);
                    for (double &value : direction)
                      value /= norm;
                  }
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  {
                    const double coefficient =
                      direction[0] *
                         finite_element.shape_value_component(
                           i, reference_point, 0) +
                       direction[1] *
                         finite_element.shape_value_component(
                           i, reference_point, 1);
                    const auto dof = response_local_dofs[i];
                    if (!constraints.is_constrained(dof))
                      displacement_projection_load[dof] += coefficient;
                  }
                located_response_cell = true;
                break;
              }
          if (!located_response_cell)
            throw std::runtime_error(
              "could not locate displacement projection point in cantilever mesh");
          evaluation.displacement_projection =
            displacement_projection_load * solution;
      };
      // Keep the operator, coefficient storage and preconditioner alive for
      // both right-hand sides. Magnitude needs the solved state to set its direction.
      auto solve_pair = [&](const auto &op, const auto &preconditioner) {
        MatrixFreeCGSolver<std::decay_t<decltype(op)>, Vector<double>,
                           std::decay_t<decltype(preconditioner)>>
          solver(op, preconditioner, active_solver_options);
        evaluation.state_solve = solver.solve(system_rhs, solution);
        if (displacement_constraint)
          {
            prepare_displacement_load();
            displacement_adjoint = 0.;
            evaluation.displacement_adjoint_solve = solver.solve(
              displacement_projection_load, displacement_adjoint);
          }
      };
      std::unique_ptr<PortableElasticityQ1<2>> portable;
      if (operator_representation == LinearOperatorRepresentation::matrix_free_portable)
        {
          if (polynomial_degree != 1 ||
              (solver_type != LinearSolverType::cg &&
               solver_type != LinearSolverType::cg_jacobi))
            throw std::invalid_argument("portable elasticity requires Q1 and CG or CG-Jacobi");
          std::vector<double> cell_young_modulus(n_cells);
          for (const auto &cell : dof_handler.active_cell_iterators())
            {
              const auto active = cell->active_cell_index();
              cell_young_modulus[active] =
                material_scale(structured_index_by_active_cell[active]) * material_stiffness(
                density[structured_index_by_active_cell[active]], young_modulus,
                young_modulus * void_fraction, penalty, ramp_parameter,
                material_interpolation);
            }
          portable = std::make_unique<PortableElasticityQ1<2>>(
            dof_handler, constraints, mu_unit, lambda_unit);
          portable->set_stiffness(cell_young_modulus);
          if (variable_poisson)
            {
              std::vector<double> mu(n_cells), lambda(n_cells);
              for (unsigned int active = 0; active < n_cells; ++active)
                {
                  const double nu = cell_poisson(structured_index_by_active_cell[active]);
                  mu[active] = 1.0 / (2.0 * (1.0 + nu));
                  lambda[active] = nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
                }
              portable->set_constitutive_coefficients(mu, lambda);
            }
          evaluation.state_solve.relative_residual = portable->solve(
            system_rhs, solution, active_solver_options.relative_tolerance,
            active_solver_options.maximum_iterations,
            solver_type == LinearSolverType::cg_jacobi,
            capture_state_solution || capture_von_mises_stress ||
              bool(displacement_constraint));
          evaluation.state_solve.iterations = portable->last_iterations();
        }
      else if (system_matrix)
        evaluation.state_solve = solve_linear_system(*system_matrix,
                                                     system_rhs,
                                                     solution,
                                                     solver_type,
                                                     active_solver_options);
      else
        {
          std::vector<double> cell_young_modulus(n_cells);
          for (unsigned int active = 0; active < n_cells; ++active)
            {
              const auto index = structured_index_by_active_cell[active];
              cell_young_modulus[active] = material_scale(index) * material_stiffness(
                density[index], young_modulus, young_modulus * void_fraction,
                penalty, ramp_parameter, material_interpolation);
            }
          auto solve_cg = [&](const auto &op) {
            if (solver_type == LinearSolverType::cg)
              solve_pair(op, IdentityPreconditioner<Vector<double>>{});
            else
              solve_pair(op, DiagonalPreconditioner<Vector<double>>(op.diagonal()));
          };
          if (operator_representation == LinearOperatorRepresentation::matrix_free_cpu)
            {
              ElasticityCpuMatrixFreeOperator op(
                dof_handler, constraints, quadrature, cell_young_modulus, poisson_ratio);
              if (solver_type == LinearSolverType::cg_mg)
                solve_pair(op, ElasticityCpuGeometricMGPreconditioner(
                  dof_handler, quadrature, poisson_ratio, cell_young_modulus));
              else
                solve_cg(op);
            }
          else
            {
              ElasticityMatrixFreeOperator op(
                dof_handler, constraints, quadrature, cell_young_modulus, poisson_ratio);
              solve_cg(op);
            }
        }
      constraints.distribute(solution);
      if (displacement_constraint && (portable || system_matrix))
        {
          prepare_displacement_load();
          LinearSolverOptions adjoint_options = solver_options;
          adjoint_options.use_initial_guess = false;
          if (portable)
            {
              evaluation.displacement_adjoint_solve.relative_residual =
                portable->solve(displacement_projection_load, displacement_adjoint,
                  active_solver_options.relative_tolerance,
                  active_solver_options.maximum_iterations,
                  solver_type == LinearSolverType::cg_jacobi, true);
              evaluation.displacement_adjoint_solve.iterations = portable->last_iterations();
            }
          else
            evaluation.displacement_adjoint_solve = solve_linear_system(
              *system_matrix, displacement_projection_load,
              displacement_adjoint, solver_type, adjoint_options);
        }
      if (displacement_constraint)
        constraints.distribute(displacement_adjoint);
      if (capture_state_solution)
        {
          evaluation.state_solution.resize(solution.size());
          for (types::global_dof_index i = 0; i < solution.size(); ++i)
            evaluation.state_solution[i] = solution[i];
          if (system_matrix)
            {
              evaluation.captured_sparsity = sparsity;
              evaluation.captured_system_matrix = system_matrix;
              evaluation.captured_constrained_dofs.resize(dof_handler.n_dofs());
              for (types::global_dof_index i = 0; i < dof_handler.n_dofs(); ++i)
                evaluation.captured_constrained_dofs[i] =
                  constraints.is_constrained(i) ? 1 : 0;
            }
        }

      if (portable && !capture_von_mises_stress && stress_ks_parameter == 0.0 &&
          !displacement_constraint)
        {
          evaluation.compliance = portable->state_work();
          evaluation.sensitivities.resize(density.size());
          const auto energies = portable->unit_energies();
          for (unsigned int active = 0; active < energies.size(); ++active)
            {
              const auto design_index = structured_index_by_active_cell[active];
              evaluation.sensitivities[design_index] =
                -material_scale(design_index) * material_stiffness_derivative(
                  density[design_index], young_modulus, young_modulus * void_fraction,
                  penalty, ramp_parameter, material_interpolation) * energies[active];
            }
          return evaluation;
        }
      evaluation.compliance = system_rhs * solution;
      evaluation.sensitivities.resize(density.size());
      if (displacement_constraint)
        evaluation.displacement_projection_sensitivities.resize(density.size());
      const auto &region = sampling.region;
      if (!(0. <= region[0] && region[0] < region[1] && region[1] <= 1. &&
            0. <= region[2] && region[2] < region[3] && region[3] <= 1.))
        throw std::invalid_argument("invalid normalized KS stress region");
      auto in_region = [&](const unsigned int index) {
        const double x = (index % subdivisions_x + .5) / subdivisions_x;
        const double y = (index / subdivisions_x + .5) / subdivisions_y;
        return x >= region[0] && x <= region[1] && y >= region[2] && y <= region[3];
      };
      std::unique_ptr<FEValues<2>> center_values;
      if (sampling.cell_centers)
        center_values = std::make_unique<FEValues<2>>(
          finite_element, QGauss<2>(1), update_gradients);
      auto &stress_values = center_values ? *center_values : fe_values;
      Vector<double> local_solution(dofs_per_cell);
      Vector<double> local_product(dofs_per_cell);
      Vector<double> local_adjoint_product(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          const unsigned int index =
            structured_index_by_active_cell[cell->active_cell_index()];
          const double nu = cell_poisson(index);
          const double lambda_unit = nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
          const double mu_unit = 1.0 / (2.0 * (1.0 + nu));
          cell->get_dof_indices(local_dof_indices);
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            {
              local_solution(i) = solution(local_dof_indices[i]);
              if (displacement_constraint)
                response_local_adjoint[i] =
                  displacement_adjoint(local_dof_indices[i]);
            }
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
          const unsigned int active_cell_index = cell->active_cell_index();
          const unsigned int design_index =
            structured_index_by_active_cell[active_cell_index];
          const double rho = density[design_index];
          const bool selected = stress_ks_parameter > 0. && in_region(design_index);
          if (capture_von_mises_stress || selected)
            {
              const double modulus = material_scale(design_index) * material_stiffness(
                rho, young_modulus, young_modulus * void_fraction, penalty,
                ramp_parameter, material_interpolation);
              auto sample = [&](const FEValues<2> &values, const unsigned int q) {
                SymmetricTensor<2, 2> strain;
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  strain += local_solution(i) *
                    values[displacement].symmetric_gradient(i, q);
                return evaluate_plane_strain_von_mises(
                  strain[0][0], strain[1][1], strain[0][1], modulus, poisson_ratio).value;
              };
              if (capture_von_mises_stress)
                for (unsigned int q = 0; q < quadrature.size(); ++q)
                  evaluation.maximum_von_mises_stress = std::max(
                    evaluation.maximum_von_mises_stress, sample(fe_values, q));
              if (selected)
                {
                  if (center_values)
                    center_values->reinit(cell);
                  for (unsigned int q = 0; q < stress_values.n_quadrature_points; ++q)
                    stress_samples.push_back(sample(stress_values, q));
                }
            }
          unit_cell_matrix.vmult(local_product, local_solution);
          const double unit_energy = local_solution * local_product;
          evaluation.sensitivities[design_index] =
            -material_scale(design_index) * material_stiffness_derivative(
              rho, young_modulus, young_modulus * void_fraction, penalty,
              ramp_parameter, material_interpolation) /
              young_modulus * unit_energy;
          if (displacement_constraint)
            {
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                local_adjoint_product(i) = 0.0;
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                for (unsigned int j = 0; j < dofs_per_cell; ++j)
                  local_adjoint_product(i) +=
                    unit_cell_matrix(i, j) * local_solution(j);
              double response_energy = 0.0;
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                response_energy += response_local_adjoint[i] *
                                   local_adjoint_product(i);
              evaluation.displacement_projection_sensitivities[design_index] =
                -material_scale(design_index) * material_stiffness_derivative(
                  rho, young_modulus, young_modulus * void_fraction, penalty,
                  ramp_parameter, material_interpolation) /
                young_modulus * response_energy;
            }
        }
      if (stress_ks_parameter > 0.0)
        {
          if (stress_samples.empty())
            throw std::invalid_argument("KS stress region contains no cell centers");
          const auto ks = evaluate_ks_maximum_stress(stress_samples,
                                                     stress_ks_parameter);
          evaluation.ks_maximum_von_mises_stress = ks.value;
          evaluation.ks_von_mises_density_sensitivities.assign(n_cells, 0.0);

          Vector<double> response_rhs(dof_handler.n_dofs());
          Vector<double> response_adjoint(dof_handler.n_dofs());
          std::size_t sample_index = 0;
          for (const auto &cell : dof_handler.active_cell_iterators())
            {
              fe_values.reinit(cell);
              cell->get_dof_indices(local_dof_indices);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                local_solution(i) = solution[local_dof_indices[i]];
              const unsigned int design_index =
                structured_index_by_active_cell[cell->active_cell_index()];
              if (!in_region(design_index))
                continue;
              if (center_values)
                center_values->reinit(cell);
              const double modulus = material_scale(design_index) * material_stiffness(
                density[design_index], young_modulus,
                young_modulus * void_fraction, penalty, ramp_parameter,
                material_interpolation);
              for (unsigned int q = 0; q < stress_values.n_quadrature_points; ++q)
                {
                  SymmetricTensor<2, 2> strain;
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    strain += local_solution(i) *
                      stress_values[displacement].symmetric_gradient(i, q);
                  const auto stress = evaluate_plane_strain_von_mises(
                    strain[0][0], strain[1][1], strain[0][1], modulus,
                    poisson_ratio);
                  const double sample_partial = ks.sample_partials[sample_index++];
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    {
                      const auto dof = local_dof_indices[i];
                      if (constraints.is_constrained(dof))
                        continue;
                      const auto strain_i =
                        stress_values[displacement].symmetric_gradient(i, q);
                      response_rhs[dof] += sample_partial *
                        (stress.strain_gradient[0] * strain_i[0][0] +
                         stress.strain_gradient[1] * strain_i[1][1] +
                         stress.strain_gradient[2] * strain_i[0][1]);
                    }
                }
            }

          LinearSolverOptions adjoint_options = solver_options;
          adjoint_options.use_initial_guess = false;
          evaluation.ks_von_mises_adjoint_solve = solve_linear_system(
            *system_matrix, response_rhs, response_adjoint, solver_type,
            adjoint_options);
          constraints.distribute(response_adjoint);

          sample_index = 0;
          for (const auto &cell : dof_handler.active_cell_iterators())
            {
              fe_values.reinit(cell);
              cell->get_dof_indices(local_dof_indices);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                {
                  local_solution(i) = solution[local_dof_indices[i]];
                  local_adjoint_product(i) =
                    response_adjoint[local_dof_indices[i]];
                }

              unit_cell_matrix = 0.0;
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                for (unsigned int j = 0; j < dofs_per_cell; ++j)
                  for (unsigned int q = 0; q < quadrature.size(); ++q)
                    {
                      const auto strain_i =
                        fe_values[displacement].symmetric_gradient(i, q);
                      const auto strain_j =
                        fe_values[displacement].symmetric_gradient(j, q);
                      unit_cell_matrix(i, j) += young_modulus *
                        (2.0 * mu_unit * scalar_product(strain_i, strain_j) +
                         lambda_unit * trace(strain_i) * trace(strain_j)) *
                        fe_values.JxW(q);
                    }
              unit_cell_matrix.vmult(local_product, local_solution);
              const double adjoint_stiffness_action =
                local_adjoint_product * local_product;

              const unsigned int design_index =
                structured_index_by_active_cell[cell->active_cell_index()];
              const double rho = density[design_index];
              const double modulus_derivative = material_scale(design_index) * material_stiffness_derivative(
                rho, young_modulus, young_modulus * void_fraction, penalty,
                ramp_parameter, material_interpolation);
              const double modulus = material_scale(design_index) * material_stiffness(
                rho, young_modulus, young_modulus * void_fraction, penalty,
                ramp_parameter, material_interpolation);
              double direct_density_derivative = 0.0;
              // Unselected cells still contribute through the adjoint stiffness action.
              const bool selected = in_region(design_index);
              if (selected && center_values)
                center_values->reinit(cell);
              for (unsigned int q = 0; selected && q < stress_values.n_quadrature_points; ++q)
                {
                  SymmetricTensor<2, 2> strain;
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    strain += local_solution(i) *
                      stress_values[displacement].symmetric_gradient(i, q);
                  const auto stress = evaluate_plane_strain_von_mises(
                    strain[0][0], strain[1][1], strain[0][1], modulus,
                    poisson_ratio);
                  direct_density_derivative +=
                    ks.sample_partials[sample_index++] *
                    stress.young_modulus_gradient * modulus_derivative;
                }
              evaluation.ks_von_mises_density_sensitivities[design_index] =
                direct_density_derivative -
                modulus_derivative / young_modulus *
                  adjoint_stiffness_action;
            }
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
                      const double ramp_parameter = 3.0,
                      const unsigned int polynomial_degree = 1,
                      const bool full_domain = false,
                      const DomainGeometry2D &domain = canonical_mbb)
    {
      using namespace dealii;
      if (density.size() !=
          static_cast<std::size_t>(subdivisions_x) * subdivisions_y)
          throw std::invalid_argument("density field does not match MBB mesh");

      const double tolerance = domain.coordinate_tolerance();
      if (polynomial_degree < 1 || polynomial_degree > 2)
        throw std::invalid_argument("elasticity polynomial degree must be 1 or 2");
      Triangulation<2> triangulation;
      GridGenerator::subdivided_hyper_rectangle(triangulation,
                                                 {subdivisions_x, subdivisions_y},
                                                 Point<2>(domain.origin_x, domain.origin_y),
                                                 Point<2>(domain.x_max(), domain.y_max()));
      if (!full_domain)
        for (const auto &cell : triangulation.active_cell_iterators())
          for (const auto &face : cell->face_iterators())
            if (face->at_boundary() && std::abs(face->center()[0] - domain.origin_x) < tolerance)
              face->set_boundary_id(1);

      FESystem<2> finite_element(FE_Q<2>(polynomial_degree), 2);
      DoFHandler<2> dof_handler(triangulation);
      dof_handler.distribute_dofs(finite_element);
      const FEValuesExtractors::Scalar x_displacement(0);
      const FEValuesExtractors::Scalar y_displacement(1);
      std::map<types::global_dof_index, double> boundary_values;
      const Functions::ZeroFunction<2> zero_displacement(2);
      if (!full_domain)
        VectorTools::interpolate_boundary_values(
          dof_handler, 1, zero_displacement, boundary_values,
          finite_element.component_mask(x_displacement));
      const IndexSet y_dofs = DoFTools::extract_dofs(
        dof_handler, finite_element.component_mask(y_displacement));
      const IndexSet x_dofs = DoFTools::extract_dofs(
        dof_handler, finite_element.component_mask(x_displacement));
      std::vector<Point<2>> support_points;
      MappingQ1<2> mapping;
      DoFTools::map_dofs_to_support_points(mapping, dof_handler, support_points);
      types::global_dof_index load_dof = numbers::invalid_dof_index;
      types::global_dof_index roller_dof = numbers::invalid_dof_index;
      for (types::global_dof_index dof = 0; dof < support_points.size(); ++dof)
        {
          if (full_domain && x_dofs.is_element(dof) &&
              std::abs(support_points[dof][0] - domain.origin_x) < tolerance &&
              std::abs(support_points[dof][1] - domain.origin_y) < tolerance)
            boundary_values[dof] = 0.0;
          if (y_dofs.is_element(dof))
          {
            const auto &point = support_points[dof];
            if (!full_domain && std::abs(point[0] - domain.origin_x) < tolerance &&
                std::abs(point[1] - domain.origin_y) < tolerance)
              load_dof = dof;
            if (full_domain && std::abs(point[0] - domain.x(.5)) < tolerance &&
                std::abs(point[1] - domain.y_max()) < tolerance)
              load_dof = dof;
            if (full_domain && std::abs(point[0] - domain.origin_x) < tolerance &&
                std::abs(point[1] - domain.origin_y) < tolerance)
              boundary_values[dof] = 0.0;
            if (full_domain && std::abs(point[0] - domain.x_max()) < tolerance &&
                std::abs(point[1] - domain.origin_y) < tolerance)
              roller_dof = dof;
            if (!full_domain && std::abs(point[0] - domain.x_max()) < tolerance &&
                std::abs(point[1] - domain.y_max()) < tolerance)
              roller_dof = dof;
          }
        }
      if (load_dof == numbers::invalid_dof_index ||
          roller_dof == numbers::invalid_dof_index)
        throw std::runtime_error("could not locate MBB load or roller node");
      boundary_values[roller_dof] = 0.0;

      DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
      DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
      SparsityPattern sparsity;
      sparsity.copy_from(dynamic_sparsity);
      SparseMatrix<double> system_matrix(sparsity);
      Vector<double> system_rhs(dof_handler.n_dofs());
      Vector<double> solution(dof_handler.n_dofs());
      const QGauss<2> quadrature(polynomial_degree + 1);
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
      SparseMatrix<double> unconstrained_matrix(sparsity);
      unconstrained_matrix.copy_from(system_matrix);
      system_rhs(load_dof) = point_load;
      const Vector<double> unconstrained_rhs(system_rhs);
      MatrixTools::apply_boundary_values(boundary_values,
                                         system_matrix,
                                         solution,
                                         system_rhs);
      const auto state_solve = solve_linear_system(system_matrix,
                                                   system_rhs,
                                                   solution,
                                                   solver_type,
                                                   solver_options);

      DensityElasticityEvaluation evaluation;
      evaluation.dofs = dof_handler.n_dofs();
      evaluation.compliance = unconstrained_rhs * solution;
      evaluation.state_solve = state_solve;
      evaluation.constrained_dofs = boundary_values.size();
      Vector<double> residual(dof_handler.n_dofs());
      unconstrained_matrix.vmult(residual, solution);
      residual -= unconstrained_rhs;
      double free_residual_sq = 0.0;
      for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
        if (boundary_values.count(dof))
          {
            if (y_dofs.is_element(dof))
              evaluation.vertical_support_reaction += residual(dof);
            if (x_dofs.is_element(dof))
              evaluation.horizontal_support_reaction += residual(dof);
          }
        else
          free_residual_sq += residual(dof) * residual(dof);
      evaluation.relative_free_residual = std::sqrt(free_residual_sq) /
        std::max(1.0, std::abs(point_load));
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
                                const std::vector<ElasticityLoadCase2D> &load_cases,
                                const double minimum_stiffness_ratio,
                                const double minimum_density,
                                const unsigned int polynomial_degree,
                                const DomainGeometry2D &domain, const bool on_the_fly_filter,
                                const OptimizationCheckpointOptions &checkpoint,
                                const BesoEvolutionOptions &beso_options,
                                const DomainRegions2D &domain_regions,
                                const std::optional<ElasticityDisplacementProjectionConstraint2D> &
                                  displacement_constraint,
                                const bool report_maximum_von_mises_stress,
                                const std::optional<ElasticityKsMaximumStressConstraint2D> &
                                  ks_stress_constraint,
                                const bool worst_case_loads,
                                 const std::string &objective_case,
                                 const std::optional<ElasticityKsMaximumStressConstraint2D> &
                                   second_ks_stress_constraint,
                                 const bool oc_line_search = false, const bool spectral_gradient = false,
                                 const bool spectral_density_metric = false,
                                 const bool spectral_quasi_newton = false)
    {
      const bool checkpoint_enabled = !checkpoint.checkpoint_file.empty() ||
                                      !checkpoint.resume_file.empty();
      if ((spectral_quasi_newton && (!spectral_gradient || spectral_density_metric)) ||
          (spectral_density_metric && !spectral_gradient) ||
          (spectral_gradient && !oc_line_search))
        throw std::invalid_argument("spectral gradient requires OC line search");
      if (oc_line_search &&
          (optimizer_type != OptimizerType::optimality_criteria ||
           sensitivity_filter || displacement_constraint ||
           ks_stress_constraint || second_ks_stress_constraint ||
           !domain_regions.empty() || load_cases.size() != 1 ||
           (regularization.type != DensityRegularizationType::none &&
            !(spectral_quasi_newton && projection.enabled &&
              regularization.type == DensityRegularizationType::phase_field &&
              regularization.continuation_iterations == 0)) ||
           penalty_continuation_iterations != 0 ||
           ramp_parameter_continuation_iterations != 0 ||
           projection.continuation_iterations != 0 || checkpoint_enabled))
        throw std::invalid_argument(
          "OC line search requires fixed density-filtered single-load elasticity compliance without regions, constraints or checkpointing");
      if (checkpoint_enabled &&
          (optimizer_type != OptimizerType::moving_asymptotes ||
           material_interpolation != MaterialInterpolation::ramp ||
           regularization.type != DensityRegularizationType::none ||
           load_cases.size() != 1 || checkpoint.identity.empty() ||
           checkpoint.every_updates == 0 ||
           (checkpoint.resume_file.empty() && checkpoint.checkpoint_file.empty())))
        throw std::invalid_argument(
          "checkpoints require 2D single-load MMA/RAMP without regularization");
      if (optimizer_type ==
            OptimizerType::gcmma &&
          (projection.enabled ||
           regularization.type != DensityRegularizationType::none ||
           sensitivity_filter ||
           (material_interpolation == MaterialInterpolation::simp &&
            (penalty < 1.0 || penalty_final < 1.0))))
        throw std::invalid_argument(
          "GCMMA currently requires a 2D cantilever with identity or two-field density mapping, differentiable SIMP/RAMP, no projection, and no regularization");
      if (second_ks_stress_constraint &&
          (!ks_stress_constraint || displacement_constraint ||
           !(std::isfinite(second_ks_stress_constraint->upper_bound) &&
             std::isfinite(second_ks_stress_constraint->scale) &&
             second_ks_stress_constraint->scale > 0. &&
             std::isfinite(second_ks_stress_constraint->ks_parameter) &&
             second_ks_stress_constraint->ks_parameter > 0.)))
        throw std::invalid_argument("invalid second KS stress constraint");
      if ((displacement_constraint || ks_stress_constraint) &&
          (optimizer_type != OptimizerType::moving_asymptotes ||
           (ks_stress_constraint &&
            operator_representation != LinearOperatorRepresentation::assembled) ||
           sensitivity_filter || projection.enabled ||
           regularization.type != DensityRegularizationType::none ||
           checkpoint_enabled || is_beso_optimizer(optimizer_type)))
        throw std::invalid_argument(
          "elasticity responses require NAND MMA, assembled operators for KS stress, two-field density filtering, no projection, regularization, or checkpoint");
      if (!checkpoint.initial_design.empty() &&
          (checkpoint_enabled || optimizer_type != OptimizerType::moving_asymptotes ||
           !domain_regions.empty() || projection.enabled || sensitivity_filter ||
           regularization.type != DensityRegularizationType::none ||
           checkpoint.initial_design.size() !=
             static_cast<std::size_t>(subdivisions_x) * subdivisions_y))
        throw std::invalid_argument(
          "elasticity design warm start requires structured 2D MMA without regions or projection");
      if (displacement_constraint && displacement_constraint->objective &&
          (ks_stress_constraint || !domain_regions.empty() || load_cases.size() != 1))
        throw std::invalid_argument(
          "displacement objective requires one load and no response constraints or domain regions");
      if (ks_stress_constraint &&
          !(std::isfinite(ks_stress_constraint->upper_bound) &&
            std::isfinite(ks_stress_constraint->scale) &&
            ks_stress_constraint->scale > 0.0 &&
            std::isfinite(ks_stress_constraint->ks_parameter) &&
            ks_stress_constraint->ks_parameter > 0.0))
        throw std::invalid_argument("invalid KS maximum stress constraint");
      std::optional<RestartCheckpointData> restart_state;
      if (!checkpoint.resume_file.empty())
        restart_state = read_restart_checkpoint(
          checkpoint.resume_file, checkpoint.identity, subdivisions_x,
          subdivisions_y);
      if (restart_state &&
          (restart_state->completed_updates > iterations ||
           restart_state->initial_load_cases.size() != load_cases.size()))
        throw std::invalid_argument(
          "restart checkpoint position or response count is incompatible with this run");

      const auto model_setup_start = std::chrono::steady_clock::now();
      if (polynomial_degree < 1 || polynomial_degree > 2 ||
          (polynomial_degree > 1 &&
           operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
        throw std::invalid_argument(
          "Q2 elasticity does not support matrix_free_cpu");
      if (operator_representation == LinearOperatorRepresentation::matrix_free_cpu &&
          !std::is_same_v<ExecutionSpace, Kokkos::Serial>)
        throw std::invalid_argument(
          "matrix_free_cpu elasticity requires the serial backend");
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 2D cantilever domain geometry");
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
      topd2::validate_optimizer_design_mapping(
        optimizer_type, filter_radius, sensitivity_filter, projection.enabled,
        regularization.type != topd2::DensityRegularizationType::none,
        minimum_density,
        (material_interpolation == topd2::MaterialInterpolation::simp &&
         penalty == 1.0 && penalty_final == 1.0) ||
          (material_interpolation == topd2::MaterialInterpolation::ramp &&
           ramp_parameter == 0.0 &&
           (ramp_parameter_final == 0.0 || ramp_parameter_final == -1.0)));
      auto current_regularization = regularization;
      double current_penalty = penalty;
      const double ramp_target = ramp_parameter_final < 0.0 ?
        ramp_parameter : ramp_parameter_final;
      double current_ramp_parameter = ramp_parameter;
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      const double dx = domain.width / subdivisions_x;
      const double dy = domain.height / subdivisions_y;
      const double cell_area = dx * dy;
      const double domain_area = domain.width * domain.height;
      struct DomainRoleMapping
      {
        std::vector<DomainRegionRole> roles;
        std::vector<unsigned int> active_cells;
        std::vector<double> material_scales;
        std::vector<double> poisson_ratios;
      } role_mapping;
      const bool has_domain_regions = !domain_regions.empty();
      if (has_domain_regions)
        {
          role_mapping.roles.assign(n_cells, DomainRegionRole::design);
          role_mapping.material_scales.assign(n_cells, 1.0);
          role_mapping.poisson_ratios.assign(n_cells, poisson_ratio);
          std::vector<unsigned char> assigned(n_cells, 0);
          std::set<std::string> names;
          const double tolerance = domain.coordinate_tolerance();
          const auto aligned_index = [tolerance](const double coordinate,
                                                 const double origin,
                                                 const double spacing,
                                                 const unsigned int extent) {
            const double position = (coordinate - origin) / spacing;
            if (!std::isfinite(position) || position < -1e-10 ||
                position > static_cast<double>(extent) + 1e-10)
              throw std::invalid_argument(
                "elasticity domain region bounds must lie inside the generated mesh");
            const auto index = static_cast<long long>(std::llround(position));
            if (index < 0 || index > static_cast<long long>(extent) ||
                std::abs(coordinate -
                         (origin + static_cast<double>(index) * spacing)) >
                  tolerance)
              throw std::invalid_argument(
                "elasticity domain region bounds must align with generated cell faces");
            return static_cast<unsigned int>(index);
          };
          for (const auto &region : domain_regions)
            {
              if (!std::isfinite(region.material_scale) || region.material_scale <= 0.0 ||
                  (region.role == DomainRegionRole::nondesign_void &&
                   region.material_scale != 1.0))
                throw std::invalid_argument("invalid elasticity region material scale");
              if (region.poisson_ratio != -2.0 &&
                  (!std::isfinite(region.poisson_ratio) ||
                   region.poisson_ratio <= -1.0 || region.poisson_ratio >= 0.5 ||
                   region.role == DomainRegionRole::nondesign_void))
                throw std::invalid_argument("invalid regional Poisson ratio");
              if (region.name.empty() || !names.insert(region.name).second)
                throw std::invalid_argument(
                  "elasticity domain region names must be nonempty and unique");
              if (region.role != DomainRegionRole::design &&
                  region.role != DomainRegionRole::nondesign_solid &&
                  region.role != DomainRegionRole::nondesign_void)
                throw std::invalid_argument(
                  "unsupported elasticity domain region role");
              for (unsigned int axis = 0; axis < 2; ++axis)
                if (!std::isfinite(region.lower[axis]) ||
                    !std::isfinite(region.upper[axis]) ||
                    !(region.lower[axis] < region.upper[axis]))
                  throw std::invalid_argument(
                    "elasticity domain region bounds must be finite increasing intervals");
              const unsigned int x0 = aligned_index(
                region.lower[0], domain.origin_x, dx, subdivisions_x);
              const unsigned int x1 = aligned_index(
                region.upper[0], domain.origin_x, dx, subdivisions_x);
              const unsigned int y0 = aligned_index(
                region.lower[1], domain.origin_y, dy, subdivisions_y);
              const unsigned int y1 = aligned_index(
                region.upper[1], domain.origin_y, dy, subdivisions_y);
              if (x0 == x1 || y0 == y1)
                throw std::invalid_argument(
                  "elasticity domain region must select at least one cell");
              for (unsigned int y = y0; y < y1; ++y)
                for (unsigned int x = x0; x < x1; ++x)
                  {
                    const unsigned int cell = y * subdivisions_x + x;
                    if (assigned[cell])
                      throw std::invalid_argument(
                        "elasticity domain regions may not overlap selected cells");
                    assigned[cell] = 1;
                    role_mapping.roles[cell] = region.role;
                    role_mapping.material_scales[cell] = region.material_scale;
                    if (region.poisson_ratio != -2.0)
                      role_mapping.poisson_ratios[cell] = region.poisson_ratio;
                  }
            }
          for (unsigned int cell = 0; cell < n_cells; ++cell)
            if (role_mapping.roles[cell] == DomainRegionRole::design)
              role_mapping.active_cells.push_back(cell);
          if (role_mapping.active_cells.empty())
            throw std::invalid_argument(
              "elasticity domain regions must leave at least one design cell");
          for (unsigned int y = 0; y < subdivisions_y; ++y)
            {
              const double cell_lower_y =
                static_cast<double>(y) / subdivisions_y;
              const double cell_upper_y =
                static_cast<double>(y + 1) / subdivisions_y;
              const double load_lower_y = load_cases.front().patch.center_y -
                0.5 * load_cases.front().patch.width_y;
              const double load_upper_y = load_cases.front().patch.center_y +
                0.5 * load_cases.front().patch.width_y;
              const bool load_attachment =
                std::min(cell_upper_y, load_upper_y) >
                std::max(cell_lower_y, load_lower_y) + 1e-12;
              for (const unsigned int x : {0u, subdivisions_x - 1})
                if ((x == 0 || load_attachment) &&
                    role_mapping.roles[y * subdivisions_x + x] !=
                      DomainRegionRole::design)
                  throw std::invalid_argument(
                    "elasticity domain regions may not make clamp or load attachment cells passive");
            }
          if (optimizer_type != OptimizerType::optimality_criteria &&
              optimizer_type != OptimizerType::moving_asymptotes &&
              optimizer_type != OptimizerType::gcmma)
            throw std::invalid_argument(
              "elasticity domain regions currently support OC, MMA, and GCMMA only");
          if (sensitivity_filter ||
              (projection.enabled && optimizer_type == OptimizerType::gcmma) ||
              regularization.type != DensityRegularizationType::none ||
              checkpoint_enabled || load_cases.size() > 1)
            throw std::invalid_argument(
              "elasticity domain regions require density filtering, no regularization, no checkpoint, one load case, and OC or MMA when projected");
        }
      const unsigned int n_design = has_domain_regions ?
        static_cast<unsigned int>(role_mapping.active_cells.size()) : n_cells;
      const double design_area = n_design * cell_area;
      const double volume_constraint_area = has_domain_regions ?
        design_area : domain_area;
      const double void_fraction = minimum_stiffness_ratio;
      topd2::DensityFilter<ExecutionSpace> filter(subdivisions_x,
                                                  subdivisions_y,
                                                  dx,
                                                  dy,
                                                  filter_radius, on_the_fly_filter);
      Kokkos::View<double *, MemorySpace> design("optimization_design", n_design);
      Kokkos::View<double *, MemorySpace> filter_input;
      if (has_domain_regions)
        filter_input = Kokkos::View<double *, MemorySpace>(
          "optimization_filter_input", n_cells);
      else
        filter_input = design;
      Kokkos::View<double *, MemorySpace> unprojected("filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> filtered;
      Kokkos::View<double *, MemorySpace> reported;
      Kokkos::View<double *, MemorySpace> volume_field;
      Kokkos::View<double *, MemorySpace> physical_sensitivity("physical_sensitivity",
                                                               n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity("design_sensitivity",
                                                             n_design);
      Kokkos::View<double *, MemorySpace> full_design_sensitivity;
      if (has_domain_regions)
        full_design_sensitivity = Kokkos::View<double *, MemorySpace>(
          "full_design_sensitivity", n_cells);
      else
        full_design_sensitivity = design_sensitivity;
      Kokkos::View<double *, MemorySpace> cell_volume("cell_volume", n_cells);
      Kokkos::View<double *, MemorySpace> design_volume_gradient("design_volume_gradient",
                                                                 n_design);
      Kokkos::View<double *, MemorySpace> full_design_volume_gradient;
      if (has_domain_regions)
        full_design_volume_gradient = Kokkos::View<double *, MemorySpace>(
          "full_design_volume_gradient", n_cells);
      else
        full_design_volume_gradient = design_volume_gradient;
      Kokkos::View<double *, MemorySpace> physical_volume_gradient;
      if (projection.enabled)
        {
          filtered = Kokkos::View<double *, MemorySpace>("physical_density", n_cells);
          reported = Kokkos::View<double *, MemorySpace>("reported_density", n_cells);
          volume_field = Kokkos::View<double *, MemorySpace>("volume_density", n_cells);
          if (!sensitivity_filter)
            physical_volume_gradient = Kokkos::View<double *, MemorySpace>(
              "physical_volume_gradient", n_cells);
        }
      else
        {
          filtered = unprojected;
          reported = unprojected;
          volume_field = unprojected;
        }
      Kokkos::View<double *, MemorySpace> updated_design("updated_design", n_design);
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_cell_volume = Kokkos::create_mirror_view(cell_volume);
      for (unsigned int i = 0; i < n_design; ++i)
        {
          host_design(i) = topd2::is_binary_design_optimizer(optimizer_type) ?
            1.0 : volume_fraction;
        }
      for (unsigned int i = 0; i < n_cells; ++i)
        host_cell_volume(i) = !has_domain_regions ||
            role_mapping.roles[i] == DomainRegionRole::design ?
          cell_area : 0.0;
      if (!has_domain_regions && beso_options.initialization == "connected_random")
        {
          const auto initial_mask =
            topd2::make_connected_random_beso_initial_design(
              subdivisions_x, subdivisions_y, volume_fraction,
              load_cases.front().patch.center_y,
              load_cases.front().patch.width_y,
              static_cast<std::uint32_t>(beso_options.initial_seed));
          for (unsigned int i = 0; i < n_cells; ++i)
            host_design(i) = initial_mask[i] ? 1.0 : 0.0;
        }
      if (restart_state)
        {
          for (unsigned int i = 0; i < n_cells; ++i)
            {
              const double value = restart_state->design[i];
              if (!(std::isfinite(value) && value >= minimum_density &&
                    value <= 1.0))
                throw std::invalid_argument(
                  "restart checkpoint design is outside current density bounds");
              host_design(i) = value;
            }
          current_ramp_parameter = ramp_continuation_parameter(
            ramp_parameter, ramp_target, ramp_parameter_continuation_iterations,
            restart_state->completed_updates);
        }
      if (!checkpoint.initial_design.empty())
        for (unsigned int i = 0; i < n_design; ++i)
          {
            const double value = checkpoint.initial_design[i];
            if (!std::isfinite(value) || value < minimum_density || value > 1.0)
              throw std::invalid_argument("elasticity warm-start density outside bounds");
            host_design(i) = value;
          }
      Kokkos::deep_copy(design, host_design);
      Kokkos::deep_copy(cell_volume, host_cell_volume);
      if (projection.enabled && sensitivity_filter)
        throw std::invalid_argument(
          "smooth projection requires density filtering, not sensitivity filtering");
      double current_projection_beta = projection.beta;
      if (restart_state && projection.enabled)
        current_projection_beta = projection_continuation_beta(
          projection.beta, projection.beta_final, projection.continuation_iterations,
          restart_state->completed_updates);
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
                                   full_design_volume_gradient);
          }
        else
          filter.apply_transpose(cell_volume, full_design_volume_gradient);
        if (has_domain_regions && !sensitivity_filter)
          {
            const auto host_full = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), full_design_volume_gradient);
            auto host_active = Kokkos::create_mirror_view(
              design_volume_gradient);
            for (unsigned int i = 0; i < n_design; ++i)
              host_active(i) = host_full(role_mapping.active_cells[i]);
            Kokkos::deep_copy(design_volume_gradient, host_active);
          }
      };

      std::vector<ElasticityLinearSolveRecord> linear_solve_history;
      std::vector<double> regularization_design_gradient;
      Kokkos::View<double *, MemorySpace> regularization_sensitivity(
        "elasticity_regularization_sensitivity", n_cells);
      unsigned int linear_solve_evaluation = 0;
      unsigned int linear_solve_optimization_iteration = 0;
      std::string linear_solve_phase = "initial_design";
      std::vector<ElasticityLoadCaseResponse> current_load_case_responses;

      // Candidate and accepted states must use identical filtering, supports,
      // load aggregation and material data. Only the active input changes.
      auto evaluate_current_design = [&](const auto &trial_design) {
        const auto input = has_domain_regions ? filter_input : trial_design;
        if (has_domain_regions)
          {
            const auto host_active = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), trial_design);
            auto host_full = Kokkos::create_mirror_view(input);
            for (unsigned int i = 0; i < n_cells; ++i)
              host_full(i) = role_mapping.roles[i] ==
                  DomainRegionRole::nondesign_solid ? 1.0 : minimum_density;
            for (unsigned int i = 0; i < n_design; ++i)
              host_full(role_mapping.active_cells[i]) = host_active(i);
            Kokkos::deep_copy(input, host_full);
          }
        if (sensitivity_filter)
          Kokkos::deep_copy(unprojected, input);
        else
          filter.apply_density(input, unprojected, minimum_density, 1.0);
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
        if (has_domain_regions)
          {
            auto set_fixed_roles = [&](auto &field) {
              auto host = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), field);
              for (unsigned int i = 0; i < n_cells; ++i)
                if (role_mapping.roles[i] != DomainRegionRole::design)
                  host(i) = role_mapping.roles[i] ==
                      DomainRegionRole::nondesign_solid ? 1.0 : minimum_density;
              Kokkos::deep_copy(field, host);
            };
            set_fixed_roles(filtered);
            if (reported.data() != filtered.data())
              set_fixed_roles(reported);
            if (volume_field.data() != filtered.data() &&
                volume_field.data() != reported.data())
              set_fixed_roles(volume_field);
          }
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), filtered);
        std::vector<double> density(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          density[i] = host_filtered(i);
        DensityElasticityEvaluation evaluation;
        evaluation.sensitivities.assign(n_cells, 0.0);
        if (displacement_constraint)
          evaluation.displacement_projection_sensitivities.assign(n_cells, 0.0);
        if (ks_stress_constraint)
          evaluation.ks_von_mises_density_sensitivities.assign(n_cells, 0.0);
        if (second_ks_stress_constraint)
          evaluation.second_ks_gradient.assign(n_cells, 0.0);
        current_load_case_responses.clear();
        const ElasticityLoadScope objective_scope{objective_case, worst_case_loads};
        for (const auto &load_case : load_cases)
          {
            const bool use_displacement = displacement_constraint &&
              displacement_constraint->scope.applies(load_case.name);
            const bool use_stress = ks_stress_constraint &&
              ks_stress_constraint->scope.applies(load_case.name);
            std::optional<double> second_stress_for_load;
            auto load_evaluation = solve_density_cantilever(
              subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
              load_case.vertical_traction, current_penalty, void_fraction,
              density, solver_type, solver_options, operator_representation,
              material_interpolation, current_ramp_parameter, load_case.patch,
              polynomial_degree, domain, {},
              beso_options.candidate_reanalysis_count > 0,
              use_displacement ? displacement_constraint : std::nullopt,
              report_maximum_von_mises_stress,
              use_stress ?
                ks_stress_constraint->ks_parameter : 0.0,
              role_mapping.material_scales, role_mapping.poisson_ratios,
              load_case.body_force ? &*load_case.body_force : nullptr,
              load_case.faces ? &*load_case.faces : nullptr,
              use_stress ? ks_stress_constraint->sampling : ElasticityStressSampling2D{});
            // Each response selects its own value and matching total gradient.
            // Start with the first load even for negative projections. Exact
            // ties retain the first declared load's subgradient.
            auto accumulate = [&](const ElasticityLoadScope &scope,
                                  const double value, const std::vector<double> &gradient,
                                  double &aggregate, std::vector<double> &derivative) {
              if (!scope.applies(load_case.name))
                return;
              if (scope.worst_case || !scope.load_case.empty())
                {
                  if (!scope.worst_case || current_load_case_responses.empty() ||
                      value > aggregate)
                    {
                      aggregate = value;
                      derivative = gradient;
                    }
                  return;
                }
              aggregate += load_case.weight * value;
              for (unsigned int i = 0; i < n_cells; ++i)
                derivative[i] += load_case.weight * gradient[i];
            };
            accumulate(objective_scope, load_evaluation.compliance,
                       load_evaluation.sensitivities, evaluation.compliance,
                       evaluation.sensitivities);
            evaluation.maximum_von_mises_stress = std::max(
              evaluation.maximum_von_mises_stress,
              load_evaluation.maximum_von_mises_stress);
            if (use_stress)
              accumulate(ks_stress_constraint->scope,
                         load_evaluation.ks_maximum_von_mises_stress,
                         load_evaluation.ks_von_mises_density_sensitivities,
                         evaluation.ks_maximum_von_mises_stress,
                         evaluation.ks_von_mises_density_sensitivities);
            if (second_ks_stress_constraint &&
                second_ks_stress_constraint->scope.applies(load_case.name))
              {
                const auto &constraint = *second_ks_stress_constraint;
                // A separate state and adjoint retain this constraint's sampling
                // and load scope even when the first stress constraint differs.
                auto second = solve_density_cantilever(
                  subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
                  load_case.vertical_traction, current_penalty, void_fraction,
                  density, solver_type, solver_options, operator_representation,
                  material_interpolation, current_ramp_parameter, load_case.patch,
                  polynomial_degree, domain, {}, false, std::nullopt,
                  false, constraint.ks_parameter, role_mapping.material_scales,
                  role_mapping.poisson_ratios,
                  load_case.body_force ? &*load_case.body_force : nullptr,
                  load_case.faces ? &*load_case.faces : nullptr, constraint.sampling);
                second_stress_for_load = second.ks_maximum_von_mises_stress;
                accumulate(constraint.scope, second.ks_maximum_von_mises_stress,
                           second.ks_von_mises_density_sensitivities,
                           evaluation.second_ks_stress, evaluation.second_ks_gradient);
                linear_solve_history.push_back({linear_solve_evaluation++,
                  linear_solve_optimization_iteration, linear_solve_phase,
                  second.state_solve, "state_for_second_ks_stress"});
                linear_solve_history.push_back({linear_solve_evaluation++,
                  linear_solve_optimization_iteration, linear_solve_phase,
                  second.ks_von_mises_adjoint_solve, "adjoint_for_second_ks_stress"});
              }
            if (use_displacement)
              accumulate(displacement_constraint->scope,
                         load_evaluation.displacement_projection,
                         load_evaluation.displacement_projection_sensitivities,
                         evaluation.displacement_projection,
                         evaluation.displacement_projection_sensitivities);
            evaluation.state_solve = load_evaluation.state_solve;
            evaluation.dofs = load_evaluation.dofs;
            if (beso_options.candidate_reanalysis_count > 0)
              {
                evaluation.state_solution =
                  std::move(load_evaluation.state_solution);
                evaluation.captured_sparsity =
                  std::move(load_evaluation.captured_sparsity);
                evaluation.captured_system_matrix =
                  std::move(load_evaluation.captured_system_matrix);
                evaluation.captured_cell_dof_indices =
                  std::move(load_evaluation.captured_cell_dof_indices);
                evaluation.captured_constrained_dofs =
                  std::move(load_evaluation.captured_constrained_dofs);
                evaluation.captured_unit_cell_matrices =
                  std::move(load_evaluation.captured_unit_cell_matrices);
              }
            ElasticityLoadCaseResponse response{
              load_case.name, load_case.weight, load_evaluation.compliance, {}, {}};
            auto record_solve = [&](const auto &solve, const std::string &role) {
              linear_solve_history.push_back({linear_solve_evaluation++,
                linear_solve_optimization_iteration, linear_solve_phase, solve, role});
            };
            record_solve(load_evaluation.state_solve, "state_for_compliance");
            if (use_displacement)
              {
                response.displacement = load_evaluation.displacement_projection;
                record_solve(load_evaluation.displacement_adjoint_solve,
                             "adjoint_for_displacement_projection");
              }
            if (use_stress)
              {
                response.ks_stress = load_evaluation.ks_maximum_von_mises_stress;
                record_solve(load_evaluation.ks_von_mises_adjoint_solve,
                             "adjoint_for_ks_maximum_von_mises_stress");
              }
            else if (second_stress_for_load)
              response.ks_stress = *second_stress_for_load;
            current_load_case_responses.push_back(std::move(response));
          }
        if (displacement_constraint && displacement_constraint->objective)
          {
            evaluation.compliance = evaluation.displacement_projection /
                                    displacement_constraint->scale;
            evaluation.sensitivities = evaluation.displacement_projection_sensitivities;
            for (double &value : evaluation.sensitivities)
              value /= displacement_constraint->scale;
          }
        if (regularization.type != DensityRegularizationType::none)
          {
            const double value =
              evaluate_density_regularization_design_gradient<ExecutionSpace>(
                filter, unprojected, reported, physical_sensitivity,
                regularization_sensitivity, subdivisions_x, subdivisions_y, 1, dx, dy,
                1.0, cell_area, current_regularization, sensitivity_filter,
                projection.enabled, current_projection_beta,
                thresholds.intermediate);
            const auto host_regularization_sensitivity =
              Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), regularization_sensitivity);
            evaluation.compliance += value;
            regularization_design_gradient.resize(n_cells);
            for (unsigned int i = 0; i < n_cells; ++i)
              regularization_design_gradient[i] = host_regularization_sensitivity(i);
          }
        return evaluation;
      };

      double projection_volume_correction_seconds = 0.0;
      double gradient_evaluation_seconds = 0.0;
      double optimizer_update_seconds = 0.0;
      const double model_setup_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - model_setup_start).count();
      auto evaluate_timed_design = [&]() {
        const auto gradient_start = std::chrono::steady_clock::now();
        auto evaluated = evaluate_current_design(design);
        gradient_evaluation_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - gradient_start).count();
        return evaluated;
      };
      auto time_projection_correction = [&](auto &&...arguments) {
        ExecutionSpace().fence();
        const auto correction_start = std::chrono::steady_clock::now();
        correct_projected_design_volume<ExecutionSpace>(arguments...);
        ExecutionSpace().fence();
        projection_volume_correction_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - correction_start).count();
      };
      std::vector<double> regional_fixed_input;
      if (has_domain_regions && projection.enabled)
        {
          regional_fixed_input.resize(n_cells, minimum_density);
          for (unsigned int i = 0; i < n_cells; ++i)
            if (role_mapping.roles[i] == DomainRegionRole::nondesign_solid)
              regional_fixed_input[i] = 1.0;
        }
      auto correct_volume = [&](const auto &original, const auto &candidate,
                                const double move) {
        if (!has_domain_regions)
          time_projection_correction(
            filter, original, candidate, unprojected, volume_field, cell_volume,
            volume_fraction * domain_area, move, minimum_density, 1.0,
            current_projection_beta, thresholds.dilated);
        else
          {
            ExecutionSpace().fence();
            const auto start = std::chrono::steady_clock::now();
            correct_regional_projected_design_volume<ExecutionSpace>(
              filter, original, candidate, filter_input, unprojected, volume_field,
              cell_volume, role_mapping.active_cells, regional_fixed_input,
              volume_fraction * design_area, move, minimum_density,
              current_projection_beta, thresholds.dilated);
            ExecutionSpace().fence();
            projection_volume_correction_seconds += std::chrono::duration<double>(
              std::chrono::steady_clock::now() - start).count();
          }
      };
      auto time_optimizer_update = [&](auto update) {
        ExecutionSpace().fence();
        const auto update_start = std::chrono::steady_clock::now();
        update();
        ExecutionSpace().fence();
        optimizer_update_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - update_start).count();
      };
      if (projection.enabled)
        correct_volume(design, design, domain_area);
      auto current_evaluation = evaluate_timed_design();
      auto initial_load_case_responses = current_load_case_responses;
      update_volume_gradient();
      const double initial_compliance = restart_state ?
        restart_state->initial_objective : current_evaluation.compliance;
      std::vector<ElasticityIterationRecord> history;
      history.reserve(iterations + 1);
      const bool is_eso = optimizer_type == OptimizerType::evolutionary_structural_optimization;
      std::size_t eso_cells = n_cells;
      auto current_volume_fraction = [&]() {
        if (is_eso)
          return static_cast<double>(eso_cells) / n_cells;
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), volume_field);
        double physical_volume = 0.0;
        for (unsigned int i = 0; i < n_cells; ++i)
          physical_volume += host_filtered(i) *
            (has_domain_regions ?
               (role_mapping.roles[i] == DomainRegionRole::design ?
                  cell_area : 0.0) : cell_area);
        return physical_volume /
          (has_domain_regions ? design_area : domain_area);
      };
      const auto beso_target_cells = static_cast<std::size_t>(std::floor(
        volume_fraction * static_cast<double>(n_cells) + 1e-12));
      const double beso_target_volume_fraction =
        static_cast<double>(beso_target_cells) / n_cells;
      auto current_gray_fraction = [&]() {
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), reported_projection_field(
            projection.output_field, filtered, reported, volume_field));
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
      if (displacement_constraint)
        {
          history.back().displacement_projection =
            current_evaluation.displacement_projection;
          history.back().displacement_constraint_residual =
            displacement_constraint->objective ? 0.0 :
            (current_evaluation.displacement_projection -
             displacement_constraint->upper_bound) /
            displacement_constraint->scale;
        }
      if (ks_stress_constraint)
        {
          history.back().ks_maximum_von_mises_stress =
            current_evaluation.ks_maximum_von_mises_stress;
          history.back().ks_maximum_von_mises_constraint_residual =
            (current_evaluation.ks_maximum_von_mises_stress -
             ks_stress_constraint->upper_bound) / ks_stress_constraint->scale;
        }
      if (second_ks_stress_constraint)
        {
          history.back().second_ks_stress = current_evaluation.second_ks_stress;
          history.back().second_ks_stress_residual =
            (current_evaluation.second_ks_stress - second_ks_stress_constraint->upper_bound) /
            second_ks_stress_constraint->scale;
        }
      std::vector<double> best_beso_design;
      std::vector<BesoCandidateReanalysisRecord> beso_candidate_reanalysis;
      unsigned int beso_candidate_reanalysis_states = 0;
      unsigned int beso_candidate_reanalysis_next_iteration = 0;
      auto should_reanalyze_beso_candidates = [&](const unsigned int current_iteration) {
        return beso_options.candidate_reanalysis_count > 0 &&
          beso_candidate_reanalysis_states <
            beso_options.candidate_reanalysis_state_count &&
          std::abs(current_volume_fraction() -
                   beso_target_volume_fraction) <= 1e-12 &&
          (beso_candidate_reanalysis_states == 0 ||
           current_iteration >= beso_candidate_reanalysis_next_iteration);
      };
      double best_beso_compliance = std::numeric_limits<double>::infinity();
      unsigned int best_beso_iteration = 0;
      bool best_beso_design_restored = false;
      std::map<std::vector<unsigned char>, unsigned int> seen_beso_designs;
      unsigned int beso_cycle_start_iteration = 0;
      unsigned int beso_cycle_period = 0;
      const auto binary_load_rows = is_binary_design_optimizer(optimizer_type) ?
        centered_load_rows(subdivisions_y, load_cases.front().patch) :
        std::vector<unsigned char>{};
      std::vector<unsigned char> eso_required;
      if (is_eso)
        {
          eso_required.assign(n_cells, 0);
          for (unsigned int y = 0; y < subdivisions_y; ++y)
            {
              eso_required[y * subdivisions_x] = 1;
              if (binary_load_rows[y])
                eso_required[(y + 1) * subdivisions_x - 1] = 1;
            }
        }
      auto record_best_beso_design = [&](const unsigned int design_iteration) {
        if (!is_beso_optimizer(optimizer_type) ||
            std::abs(current_volume_fraction() -
                     beso_target_volume_fraction) > 1e-12 ||
            !(current_evaluation.compliance < best_beso_compliance))
          return;
        const auto host_design = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), design);
        best_beso_design.resize(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          best_beso_design[i] = host_design(i);
        best_beso_compliance = current_evaluation.compliance;
        best_beso_iteration = design_iteration;
      };
      record_best_beso_design(0);
      auto record_beso_cycle_state = [&](const unsigned int design_iteration,
                                         const double max_design_change) {
        if (!is_beso_optimizer(optimizer_type) ||
            (design_iteration > 0 && max_design_change == 0.0) ||
            std::abs(current_volume_fraction() -
                     beso_target_volume_fraction) > 1e-12)
          return false;
        const auto host_design = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), design);
        std::vector<unsigned char> state(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          state[i] = host_design(i) >= 0.5 ? 1 : 0;
        const auto [found, inserted] =
          seen_beso_designs.emplace(std::move(state), design_iteration);
        if (inserted || found->second == design_iteration)
          return false;
        const unsigned int period = design_iteration - found->second;
        if (period < 2)
          return false;
        beso_cycle_start_iteration = found->second;
        beso_cycle_period = period;
        return true;
      };
      record_beso_cycle_state(0, 0.0);
      topd2::OptimalityCriteria<ExecutionSpace> optimality_criteria;
      topd2::MovingAsymptotes<ExecutionSpace> moving_asymptotes;
      topd2::ConstrainedMovingAsymptotes<ExecutionSpace>
        constrained_moving_asymptotes;
      topd2::GCMMA<ExecutionSpace> globally_convergent_moving_asymptotes;
      topd2::BidirectionalEvolution<ExecutionSpace> bidirectional_evolution;
      topd2::ConnectedBidirectionalEvolution<ExecutionSpace>
        connected_bidirectional_evolution;
      unsigned int completed_iterations = restart_state ?
        restart_state->completed_updates : 0;
      if (restart_state)
        {
          if (restart_state->history.empty())
            throw std::runtime_error(
              "restart checkpoint is missing required response history");
          history.clear();
          for (const auto &item : restart_state->history)
            history.push_back({item.iteration, item.compliance,
                               item.volume_fraction, item.max_design_change,
                               item.material_interpolation,
                               item.material_parameter, item.projection_beta,
                               item.gray_fraction});
          initial_load_case_responses.clear();
          for (const auto &item : restart_state->initial_load_cases)
            initial_load_case_responses.push_back(
              {item.name, item.weight, item.compliance});
          typename topd2::MovingAsymptotes<ExecutionSpace>::State mma_state;
          mma_state.initialized = restart_state->mma_state.initialized;
          mma_state.asymptote_lower = restart_state->mma_state.asymptote_lower;
          mma_state.asymptote_upper = restart_state->mma_state.asymptote_upper;
          mma_state.previous_design = restart_state->mma_state.previous_design;
          mma_state.older_design = restart_state->mma_state.older_design;
          moving_asymptotes.import_state(mma_state, n_cells);

          // The restored density needs one fresh PDE evaluation to rebuild
          // sensitivities. Do not duplicate that already archived evaluation
          // in the concatenated solver trace.
          linear_solve_history.clear();
          for (const auto &item : restart_state->linear_solves)
            linear_solve_history.push_back(
              {item.evaluation, item.optimization_iteration, item.phase,
               {item.iterations, item.relative_residual,
                item.preconditioner_setup_seconds,
                item.preconditioner_apply_seconds}});
          linear_solve_evaluation = linear_solve_history.size();
          linear_solve_optimization_iteration = completed_iterations;
          linear_solve_phase = "updated_design";
        }
      std::string stop_reason = iterations == 0 ? "fixed_density_reference" :
                                                  "iteration_limit";
      if (is_eso && iterations && eso_cells == beso_target_cells)
        stop_reason = "eso_target_volume";
      unsigned int beso_stable_updates = 0;
      const auto optimization_loop_start = std::chrono::steady_clock::now();
      SpectralVolumeStep spectral_step;
      QuasiNewtonVolumeStep quasi_newton_step;
      for (unsigned int iteration = completed_iterations;
           iteration < iterations && (!is_eso || eso_cells > beso_target_cells); ++iteration)
        {
          if (projection.enabled)
            {
              const double previous_beta = current_projection_beta;
              current_projection_beta = projection_continuation_beta(
                projection.beta, projection.beta_final,
                projection.continuation_iterations, iteration + 1);
              if (current_projection_beta != previous_beta)
                {
                  linear_solve_optimization_iteration = iteration + 1;
                  linear_solve_phase = "pre_update_projected_design";
                  current_evaluation = evaluate_timed_design();
                }
            }
          update_volume_gradient();
          double optimizer_target_volume = projection.enabled ?
            topd2::projection_linearized_volume_target<ExecutionSpace>(
              design, design_volume_gradient,
              current_volume_fraction() * volume_constraint_area,
              volume_fraction * volume_constraint_area) :
            volume_fraction * volume_constraint_area;
          if (has_domain_regions && !projection.enabled)
            {
              const auto host_active_design =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design);
              const auto host_active_volume_gradient =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design_volume_gradient);
              double linearized_design_volume = 0.0;
              for (unsigned int i = 0; i < n_design; ++i)
                linearized_design_volume += host_active_design(i) *
                  host_active_volume_gradient(i);
              const double fixed_volume_offset =
                current_volume_fraction() * volume_constraint_area -
                linearized_design_volume;
              optimizer_target_volume -= fixed_volume_offset;
            }
          auto host_sensitivity = Kokkos::create_mirror_view(physical_sensitivity);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_sensitivity(i) = has_domain_regions &&
                role_mapping.roles[i] != DomainRegionRole::design ?
              0.0 : current_evaluation.sensitivities[i];
          Kokkos::deep_copy(physical_sensitivity, host_sensitivity);
          if (projection.enabled)
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_sensitivity, current_projection_beta,
              thresholds.eroded);
          if (sensitivity_filter)
            {
              if (is_beso_optimizer(optimizer_type))
                filter.apply_sensitivity(
                  design, physical_sensitivity, design_sensitivity,
                  std::max(minimum_density, 1e-3));
              else
                filter.apply_sensitivity(
                  design, physical_sensitivity, design_sensitivity,
                  std::max(minimum_density, 1e-3));
            }
          else
            {
              filter.apply_transpose(physical_sensitivity,
                                     full_design_sensitivity);
              if (has_domain_regions)
                {
                  const auto host_full = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), full_design_sensitivity);
                  auto host_active = Kokkos::create_mirror_view(
                    design_sensitivity);
                  for (unsigned int i = 0; i < n_design; ++i)
                    host_active(i) = host_full(role_mapping.active_cells[i]);
                  Kokkos::deep_copy(design_sensitivity, host_active);
                }
            }
          if (!regularization_design_gradient.empty())
            {
              auto host_gradient = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_sensitivity);
              for (unsigned int i = 0; i < n_design; ++i)
                host_gradient(i) += regularization_design_gradient[i];
              Kokkos::deep_copy(design_sensitivity, host_gradient);
            }
          if (is_beso_optimizer(optimizer_type))
            {
              auto host_design_sensitivity =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design_sensitivity);
              for (unsigned int i = 0; i < n_cells; ++i)
                {
                  const unsigned int x = i % subdivisions_x;
                  const unsigned int y = i / subdivisions_x;
                  const bool clamp_cell = x == 0;
                  const bool load_cell = x + 1 == subdivisions_x && binary_load_rows[y];
                  if (clamp_cell || load_cell)
                    host_design_sensitivity(i) = -1e30;
                }
              Kokkos::deep_copy(design_sensitivity, host_design_sensitivity);
            }
          double iteration_move_limit = move_limit;
          if (is_beso_optimizer(optimizer_type))
            iteration_move_limit = beso_evolutionary_rate(
              move_limit, beso_options.final_evolutionary_rate,
              beso_options.rate_decay_iterations, iteration);
          else if (optimizer_type ==
                   OptimizerType::evolutionary_structural_optimization)
            iteration_move_limit = std::min(move_limit, 0.02);
          double iteration_target_volume = optimizer_target_volume;
          double maximum_addition_ratio = -1.0;
          double swap_budget_ratio = 0.0;
          if (is_beso_optimizer(optimizer_type))
            {
              maximum_addition_ratio =
                beso_options.maximum_addition_ratio;
              swap_budget_ratio = beso_options.swap_budget_ratio;
              if (beso_options.volume_evolution_rate > 0.0)
                {
                  const double current_physical_volume =
                    current_volume_fraction() * domain_area;
                  iteration_target_volume = beso_next_target_volume(
                    current_physical_volume, optimizer_target_volume,
                    beso_options.volume_evolution_rate);
                }
            }
          if ((displacement_constraint && !displacement_constraint->objective) ||
              ks_stress_constraint)
            {
              using ConstraintGradientView = typename
                topd2::ConstrainedMovingAsymptotes<ExecutionSpace>::
                  ConstraintGradientView;
              const unsigned int count = 1 + unsigned(displacement_constraint.has_value()) +
                                         unsigned(ks_stress_constraint.has_value()) +
                                         unsigned(second_ks_stress_constraint.has_value());
              ConstraintGradientView gradients("elasticity_constraint_gradients",
                                               count, n_design);
              auto host_gradients = Kokkos::create_mirror_view(gradients);
              const auto host_volume = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_volume_gradient);
              for (unsigned int i = 0; i < n_design; ++i)
                host_gradients(0, i) = host_volume(i);
              std::vector<double> residuals{
                current_volume_fraction() * volume_constraint_area -
                  optimizer_target_volume};
              unsigned int row = 1;
              auto add_response = [&](const std::vector<double> &physical_gradient,
                                      const double value, const double bound,
                                      const double scale) {
                Kokkos::View<double *, MemorySpace> physical(
                  "elasticity_response_physical_sensitivity", n_cells);
                Kokkos::View<double *, MemorySpace> full(
                  "elasticity_response_full_sensitivity", n_cells);
                auto host_physical = Kokkos::create_mirror_view(physical);
                for (unsigned int i = 0; i < n_cells; ++i)
                  host_physical(i) = has_domain_regions &&
                      role_mapping.roles[i] != DomainRegionRole::design ?
                    0.0 : physical_gradient[i] / scale;
                Kokkos::deep_copy(physical, host_physical);
                filter.apply_transpose(physical, full);
                const auto host_full = Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), full);
                for (unsigned int i = 0; i < n_design; ++i)
                  host_gradients(row, i) = host_full(
                    has_domain_regions ? role_mapping.active_cells[i] : i);
                residuals.push_back((value - bound) / scale);
                ++row;
              };
              if (displacement_constraint && !displacement_constraint->objective)
                add_response(current_evaluation.displacement_projection_sensitivities,
                             current_evaluation.displacement_projection,
                             displacement_constraint->upper_bound,
                             displacement_constraint->scale);
              if (ks_stress_constraint)
                add_response(current_evaluation.ks_von_mises_density_sensitivities,
                             current_evaluation.ks_maximum_von_mises_stress,
                             ks_stress_constraint->upper_bound,
                             ks_stress_constraint->scale);
              if (second_ks_stress_constraint)
                add_response(current_evaluation.second_ks_gradient,
                             current_evaluation.second_ks_stress,
                             second_ks_stress_constraint->upper_bound,
                             second_ks_stress_constraint->scale);
              Kokkos::deep_copy(gradients, host_gradients);
              time_optimizer_update([&]() {
                topd2::update_design_with_constraints(
                  optimizer_type, constrained_moving_asymptotes, design,
                  design_sensitivity, gradients, residuals,
                  updated_design, move_limit, minimum_density, 1.0);
              });
            }
          else if (optimizer_type ==
              OptimizerType::gcmma)
            {
              typename topd2::GCMMA<ExecutionSpace>::ObjectiveEvaluator
                evaluate_actual_objective =
                  [&](const std::vector<double> &candidate_design_host) {
                    if (candidate_design_host.size() != n_design)
                      throw std::invalid_argument(
                        "GCMMA candidate does not match the elasticity mesh");
                    Kokkos::View<double *, MemorySpace> candidate_design(
                      "gcmma_candidate_design", n_design);
                    auto host_candidate = Kokkos::create_mirror_view(candidate_design);
                    for (unsigned int i = 0; i < n_design; ++i)
                      host_candidate(i) = candidate_design_host[i];
                    Kokkos::deep_copy(candidate_design, host_candidate);
                    linear_solve_optimization_iteration = iteration + 1;
                    linear_solve_phase = "gcmma_conservative_candidate";
                    return evaluate_current_design(candidate_design).compliance;
                  };
              time_optimizer_update([&]() {
                topd2::update_design_with_gcmma(
                  globally_convergent_moving_asymptotes, design,
                  design_sensitivity, design_volume_gradient, updated_design,
                  current_evaluation.compliance, optimizer_target_volume,
                  move_limit, minimum_density, 1.0,
                  evaluate_actual_objective);
              });
            }
          else
            time_optimizer_update([&]() {
              if (is_eso)
                {
                  validate_optimizer_request(optimizer_type, OptimizationFormulation::nand,
                                             1, 0, false, true);
                  EvolutionaryStructuralOptimization<ExecutionSpace> eso;
                  eso_cells = eso.update(design, design_sensitivity, design_volume_gradient,
                                         updated_design, beso_target_cells * cell_area,
                                         iteration_move_limit, eso_required);
                  return;
                }
              update_design(optimizer_type,
                               optimality_criteria,
                               moving_asymptotes,
                               bidirectional_evolution,
                               design,
                               design_sensitivity,
                               design_volume_gradient,
                               updated_design,
                               iteration_target_volume,
                               iteration_move_limit,
                               minimum_density,
                               1.0,
                               &connected_bidirectional_evolution,
                               subdivisions_x,
                               subdivisions_y,
                               maximum_addition_ratio,
                               swap_budget_ratio,
                               beso_options.swap_tabu_updates,
                               beso_options.maximum_member_width_cells,
                               beso_options.maximum_member_width_penalty,
                               beso_options.local_volume_radius_cells,
                               beso_options.local_volume_max_fraction,
                               beso_options.local_volume_dual_step,
                               beso_options.local_volume_multiplier_cap,
                               beso_options.local_volume_ks_tolerance,
                               should_reanalyze_beso_candidates(iteration) ?
                                 beso_options.candidate_reanalysis_count : 0);
            });
          const auto &candidate_swaps =
            connected_bidirectional_evolution.candidate_swaps();
          if (should_reanalyze_beso_candidates(iteration))
            {
              if (!current_evaluation.captured_system_matrix ||
                  !current_evaluation.captured_sparsity ||
                  current_evaluation.state_solution.empty())
                throw std::runtime_error(
                  "BESO Woodbury diagnostic requires captured assembled state data");
              const auto &woodbury_matrix =
                *current_evaluation.captured_system_matrix;
              const unsigned int dofs_per_cell = 8;
              const double stiffness_delta =
                (material_stiffness(1.0, young_modulus,
                                    young_modulus * void_fraction, current_penalty,
                                    current_ramp_parameter,
                                    material_interpolation) -
                 material_stiffness(0.0, young_modulus,
                                    young_modulus * void_fraction, current_penalty,
                                    current_ramp_parameter,
                                    material_interpolation)) / young_modulus;
              const auto woodbury_factorization_start =
                std::chrono::steady_clock::now();
              LinearSystemSolver<SparseMatrix<double>, Vector<double>>
                woodbury_solver(woodbury_matrix,
                                LinearSolverType::sparse_direct);
              const double woodbury_factorization_seconds =
                std::chrono::duration<double>(
                  std::chrono::steady_clock::now() -
                  woodbury_factorization_start).count();
              auto estimate_woodbury_change =
                [&](const unsigned int add_cell, const unsigned int remove_cell) {
                  std::vector<types::global_dof_index> local_dofs;
                  for (const auto cell_index : {add_cell, remove_cell})
                    for (unsigned int i = 0; i < dofs_per_cell; ++i)
                      {
                        const auto dof =
                          current_evaluation.captured_cell_dof_indices[
                            static_cast<std::size_t>(cell_index) * dofs_per_cell + i];
                        if (!current_evaluation.captured_constrained_dofs[dof] &&
                            std::find(local_dofs.begin(), local_dofs.end(), dof) ==
                              local_dofs.end())
                          local_dofs.push_back(dof);
                      }
                  std::sort(local_dofs.begin(), local_dofs.end());
                  if (local_dofs.empty())
                    throw std::runtime_error(
                      "BESO Woodbury candidate has no unconstrained DoFs");
                  std::map<types::global_dof_index, unsigned int> local_index;
                  for (unsigned int i = 0; i < local_dofs.size(); ++i)
                    local_index.emplace(local_dofs[i], i);

                  FullMatrix<double> local_delta(local_dofs.size(), local_dofs.size());
                  for (const auto [cell_index, sign] :
                       {std::pair<unsigned int, double>{add_cell, 1.0},
                        std::pair<unsigned int, double>{remove_cell, -1.0}})
                    for (unsigned int i = 0; i < dofs_per_cell; ++i)
                      {
                        const auto dof_i =
                          current_evaluation.captured_cell_dof_indices[
                            static_cast<std::size_t>(cell_index) * dofs_per_cell + i];
                        if (current_evaluation.captured_constrained_dofs[dof_i])
                          continue;
                        const unsigned int row = local_index.at(dof_i);
                        for (unsigned int j = 0; j < dofs_per_cell; ++j)
                          {
                            const auto dof_j =
                              current_evaluation.captured_cell_dof_indices[
                                static_cast<std::size_t>(cell_index) * dofs_per_cell + j];
                            if (current_evaluation.captured_constrained_dofs[dof_j])
                              continue;
                            const unsigned int column = local_index.at(dof_j);
                            const double unit_entry =
                              current_evaluation.captured_unit_cell_matrices[
                                (static_cast<std::size_t>(cell_index) * dofs_per_cell + i) *
                                  dofs_per_cell + j];
                            local_delta(row, column) +=
                              sign * stiffness_delta * unit_entry;
                          }
                      }

                  const unsigned int n_local = local_dofs.size();
                  FullMatrix<double> gram(n_local, n_local);
                  Vector<double> local_state(n_local);
                  for (unsigned int i = 0; i < n_local; ++i)
                    local_state[i] = current_evaluation.state_solution[local_dofs[i]];
                  for (unsigned int column = 0; column < n_local; ++column)
                    {
                      Vector<double> rhs(woodbury_matrix.m());
                      rhs[local_dofs[column]] = 1.0;
                      Vector<double> inverse_column(woodbury_matrix.m());
                      woodbury_solver.solve(rhs, inverse_column);
                      for (unsigned int row = 0; row < n_local; ++row)
                        gram(row, column) = inverse_column[local_dofs[row]];
                    }

                  FullMatrix<double> small_system(n_local, n_local);
                  Vector<double> small_rhs(n_local);
                  for (unsigned int i = 0; i < n_local; ++i)
                    {
                      for (unsigned int j = 0; j < n_local; ++j)
                        {
                          double product = 0.0;
                          for (unsigned int k = 0; k < n_local; ++k)
                            product += local_delta(i, k) * gram(k, j);
                          small_system(i, j) = product + (i == j ? 1.0 : 0.0);
                          small_rhs[i] += local_delta(i, j) * local_state[j];
                        }
                    }
                  small_system.gauss_jordan();
                  Vector<double> correction(n_local);
                  small_system.vmult(correction, small_rhs);
                  return -(local_state * correction);
                };
              const auto baseline_design = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design);
              const auto &candidate_raw_sensitivity =
                current_evaluation.sensitivities;
              beso_candidate_reanalysis.reserve(candidate_swaps.size());
              for (const auto &candidate : candidate_swaps)
                {
                  if (candidate.add_cell >= n_cells ||
                      candidate.remove_cell >= n_cells ||
                      candidate.add_cell == candidate.remove_cell)
                    continue;
                  std::vector<double> candidate_density(n_cells);
                  for (unsigned int i = 0; i < n_cells; ++i)
                    candidate_density[i] = baseline_design(i);
                  candidate_density[candidate.add_cell] = 1.0;
                  candidate_density[candidate.remove_cell] = 0.0;
                  LinearSolverOptions cgm_options;
                  cgm_options.relative_tolerance = 1e-15;
                  cgm_options.maximum_iterations =
                    beso_options.candidate_reanalysis_cg_iterations;
                  cgm_options.use_initial_guess = true;
                  cgm_options.allow_incomplete_solution = true;
                  const auto cgm_evaluation = solve_density_cantilever(
                    subdivisions_x, subdivisions_y, young_modulus,
                    poisson_ratio, load_cases.front().vertical_traction,
                    current_penalty, void_fraction, candidate_density,
                    LinearSolverType::cg_jacobi, cgm_options,
                    LinearOperatorRepresentation::assembled,
                    material_interpolation, current_ramp_parameter,
                    load_cases.front().patch, polynomial_degree, domain,
                    current_evaluation.state_solution);
                  linear_solve_history.push_back({
                    linear_solve_evaluation++, iteration,
                    "beso_cgm_candidate_estimate",
                    cgm_evaluation.state_solve});
                  const auto direct_reanalysis_start =
                    std::chrono::steady_clock::now();
                  double direct_compliance = 0.0;
                  for (const auto &load_case : load_cases)
                    {
                      const auto candidate_evaluation = solve_density_cantilever(
                        subdivisions_x, subdivisions_y, young_modulus,
                        poisson_ratio, load_case.vertical_traction,
                        current_penalty, void_fraction, candidate_density,
                        solver_type, solver_options, operator_representation,
                        material_interpolation, current_ramp_parameter,
                        load_case.patch, polynomial_degree, domain);
                      direct_compliance += load_case.weight *
                        candidate_evaluation.compliance;
                      linear_solve_history.push_back({
                        linear_solve_evaluation++, iteration,
                        "beso_candidate_reanalysis",
                        candidate_evaluation.state_solve});
                    }
                  const double direct_reanalysis_seconds =
                    std::chrono::duration<double>(
                      std::chrono::steady_clock::now() -
                      direct_reanalysis_start).count();
                  BesoCandidateReanalysisRecord record;
                  record.iteration = iteration;
                  record.add_cell = static_cast<unsigned int>(candidate.add_cell);
                  record.remove_cell = static_cast<unsigned int>(candidate.remove_cell);
                  record.filtered_ranking_gain = candidate.ranking_gain;
                  record.first_order_compliance_change =
                    candidate_raw_sensitivity[candidate.add_cell] -
                    candidate_raw_sensitivity[candidate.remove_cell];
                  record.cgm_compliance_change =
                    cgm_evaluation.compliance - current_evaluation.compliance;
                  record.cgm_iterations = cgm_evaluation.state_solve.iterations;
                  record.cgm_relative_residual =
                    cgm_evaluation.state_solve.relative_residual;
                  const auto woodbury_start =
                    std::chrono::steady_clock::now();
                  record.woodbury_compliance_change = estimate_woodbury_change(
                    candidate.add_cell, candidate.remove_cell);
                  record.woodbury_seconds = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - woodbury_start).count();
                  record.woodbury_factorization_seconds =
                    woodbury_factorization_seconds;
                  record.direct_reanalysis_seconds = direct_reanalysis_seconds;
                  record.direct_compliance_change =
                    direct_compliance - current_evaluation.compliance;
                  beso_candidate_reanalysis.push_back(record);
                }
              ++beso_candidate_reanalysis_states;
              beso_candidate_reanalysis_next_iteration = iteration +
                beso_options.candidate_reanalysis_state_interval;
            }
          const double beso_local_volume_multiplier_before_update =
            connected_bidirectional_evolution.local_volume_multiplier();
          const double beso_local_volume_ks_violation =
            connected_bidirectional_evolution.local_volume_violation();
          const double beso_local_volume_max_local_fraction =
            connected_bidirectional_evolution.local_volume_max_fraction();
          if (projection.enabled)
            correct_volume(design, updated_design, move_limit);
          if (spectral_gradient)
            {
              const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
              const auto g = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_sensitivity);
              const auto v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_volume_gradient);
              std::vector<double> xv(n_design), gv(n_design), vv(n_design);
              for (unsigned int i = 0; i < n_design; ++i)
                { xv[i] = x(i); gv[i] = g(i); vv[i] = v(i); }
              const double slack = (projection.enabled ? volume_fraction * volume_constraint_area : optimizer_target_volume) -
                                   current_volume_fraction() * volume_constraint_area;
              const auto proposal_values = spectral_quasi_newton ?
                quasi_newton_step.propose(xv, gv, vv, slack, minimum_density, move_limit) :
                spectral_step.propose(xv, gv, vv, slack, minimum_density, move_limit,
                                      spectral_density_metric);
              auto proposal_host = Kokkos::create_mirror_view(updated_design);
              for (unsigned int i = 0; i < n_design; ++i) proposal_host(i) = proposal_values[i];
              Kokkos::deep_copy(updated_design, proposal_host);
            }
          std::optional<decltype(current_evaluation)> spectral_accepted;
          if (oc_line_search)
            {
              Kokkos::View<double *, MemorySpace> proposal("elasticity_oc_proposal", n_design);
              Kokkos::deep_copy(proposal, updated_design);
              bool accepted = false;
              for (unsigned int backtrack = 0; backtrack < 20; ++backtrack)
                {
                  const double step = std::ldexp(1.0, -static_cast<int>(backtrack));
                  const auto original = design;
                  const auto trial = updated_design;
                  Kokkos::parallel_for(
                    "elasticity_oc_line_search_trial", Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
                    KOKKOS_LAMBDA(const unsigned int i) {
                      trial(i) = fmin(1., fmax(minimum_density, original(i) + step * (proposal(i) - original(i))));
                    });
                  if (projection.enabled)
                    correct_volume(design, updated_design, move_limit);
                  const auto host_trial = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), updated_design);
                  const auto host_original = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), design);
                  const auto host_gradient = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), design_sensitivity);
                  double slope = 0.0;
                  for (unsigned int i = 0; i < n_design; ++i)
                    slope += host_gradient(i) * (host_trial(i) - host_original(i));
                  if (slope >= 0.0)
                    continue;
                  linear_solve_optimization_iteration = iteration + 1;
                  linear_solve_phase = "oc_line_search_candidate";
                  const auto start = std::chrono::steady_clock::now();
                  auto evaluated = evaluate_current_design(updated_design);
                  gradient_evaluation_seconds += std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - start).count();
                  if (evaluated.compliance <= current_evaluation.compliance + 1e-4 * slope)
                    {
                      if (spectral_gradient && !projection.enabled) spectral_accepted = std::move(evaluated);
                      accepted = true;
                      break;
                    }
                }
              if (!accepted)
                {
                  linear_solve_optimization_iteration = iteration;
                  linear_solve_phase = "line_search_restore";
                  current_evaluation = evaluate_timed_design();
                  stop_reason = "line_search_limit";
                  break;
                }
            }
          double max_design_change = 0.0;
          if (is_binary_design_optimizer(optimizer_type))
            {
              Kokkos::parallel_reduce(
                "binary_fractional_design_change",
                Kokkos::RangePolicy<ExecutionSpace>(0, n_cells),
                KOKKOS_LAMBDA(const unsigned int i, double &changed) {
                  changed += updated_design(i) != design(i) ? 1.0 : 0.0;
                },
                max_design_change);
              max_design_change /= n_cells;
            }
          else
            Kokkos::parallel_reduce(
              "oc_max_design_change",
              Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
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
          current_regularization = regularization_at_iteration(regularization, iteration + 1);
          linear_solve_optimization_iteration = iteration + 1;
          linear_solve_phase = "updated_design";
          if (spectral_accepted)
            current_evaluation = std::move(*spectral_accepted);
          else
            current_evaluation = evaluate_timed_design();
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
          if (displacement_constraint)
            {
              history.back().displacement_projection =
                current_evaluation.displacement_projection;
              history.back().displacement_constraint_residual =
                displacement_constraint->objective ? 0.0 :
                (current_evaluation.displacement_projection -
                 displacement_constraint->upper_bound) /
                displacement_constraint->scale;
            }
          if (ks_stress_constraint)
            {
              history.back().ks_maximum_von_mises_stress =
                current_evaluation.ks_maximum_von_mises_stress;
              history.back().ks_maximum_von_mises_constraint_residual =
                (current_evaluation.ks_maximum_von_mises_stress -
                 ks_stress_constraint->upper_bound) /
                ks_stress_constraint->scale;
            }
          if (second_ks_stress_constraint)
            {
              history.back().second_ks_stress = current_evaluation.second_ks_stress;
              history.back().second_ks_stress_residual =
                (current_evaluation.second_ks_stress - second_ks_stress_constraint->upper_bound) /
                second_ks_stress_constraint->scale;
            }
          history.back().beso_local_volume_multiplier_before_update =
            beso_local_volume_multiplier_before_update;
          history.back().beso_local_volume_ks_violation =
            beso_local_volume_ks_violation;
          history.back().beso_local_volume_max_local_fraction =
            beso_local_volume_max_local_fraction;
          record_best_beso_design(iteration + 1);
          if (((spectral_gradient && std::getenv("TOPD2_SPECTRAL_PROGRESS")) ||
               std::getenv("TOPD2_OPTIMIZATION_PROGRESS")) &&
              (iteration + 1) % 25 == 0)
            std::cerr << (spectral_gradient ? "spectral_progress update=" : "optimization_progress update=") << iteration + 1
                      << " objective=" << current_evaluation.compliance
                      << " volume=" << current_volume_fraction()
                      << " change=" << max_design_change << std::endl;
          completed_iterations = iteration + 1;
          if (checkpoint_enabled &&
              (completed_iterations % checkpoint.every_updates == 0 ||
               completed_iterations == iterations ||
               (change_tolerance > 0.0 &&
                max_design_change <= change_tolerance)))
            {
              RestartCheckpointData data;
              data.identity = checkpoint.identity;
              data.subdivisions_x = subdivisions_x;
              data.subdivisions_y = subdivisions_y;
              data.completed_updates = completed_iterations;
              data.initial_objective = initial_compliance;
              const auto host_checkpoint_design =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
              data.design.resize(n_cells);
              for (unsigned int i = 0; i < n_cells; ++i)
                data.design[i] = host_checkpoint_design(i);
              const auto optimizer_state = moving_asymptotes.export_state();
              data.mma_state.initialized = optimizer_state.initialized;
              data.mma_state.asymptote_lower = optimizer_state.asymptote_lower;
              data.mma_state.asymptote_upper = optimizer_state.asymptote_upper;
              data.mma_state.previous_design = optimizer_state.previous_design;
              data.mma_state.older_design = optimizer_state.older_design;
              for (const auto &item : history)
                data.history.push_back(
                  {item.iteration, item.compliance, item.volume_fraction,
                   item.max_design_change, item.material_interpolation,
                   item.material_parameter, item.projection_beta,
                   item.gray_fraction});
              for (const auto &item : linear_solve_history)
                data.linear_solves.push_back(
                  {item.evaluation, item.optimization_iteration, item.phase,
                   item.state_solve.iterations,
                   item.state_solve.relative_residual,
                   item.state_solve.preconditioner_setup_seconds,
                   item.state_solve.preconditioner_apply_seconds});
              for (const auto &item : initial_load_case_responses)
                data.initial_load_cases.push_back(
                  {item.name, item.weight, item.compliance});
              const auto path = checkpoint.checkpoint_file.empty() ?
                checkpoint.resume_file : checkpoint.checkpoint_file;
              write_restart_checkpoint(path, data);
            }
          if (is_eso && eso_cells == beso_target_cells)
            {
              stop_reason = "eso_target_volume";
              break;
            }
          if (record_beso_cycle_state(completed_iterations,
                                      max_design_change))
            {
              stop_reason = "beso_cycle";
              break;
            }
          bool stationarity_passed = true;
          if (oc_line_search && change_tolerance > 0.0 &&
              max_design_change <= change_tolerance)
            {
              update_volume_gradient();
              const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
              const auto v = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_volume_gradient);
              auto physical_gradient = Kokkos::create_mirror_view(physical_sensitivity);
              for (unsigned int i = 0; i < n_design; ++i)
                physical_gradient(i) = current_evaluation.sensitivities[i];
              Kokkos::deep_copy(physical_sensitivity, physical_gradient);
              if (projection.enabled)
                apply_smooth_heaviside_derivative<ExecutionSpace>(
                  unprojected, physical_sensitivity, current_projection_beta, thresholds.eroded);
              filter.apply_transpose(physical_sensitivity, design_sensitivity);
              const auto g = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_sensitivity);
              std::vector<double> values(n_design), gradient(n_design), volume_gradient(n_design);
              double scale = 0.0;
              for (unsigned int i = 0; i < n_design; ++i)
                {
                  values[i] = x(i);
                  gradient[i] = g(i) + (regularization_design_gradient.empty() ?
                    0. : regularization_design_gradient[i]);
                  scale = std::max(scale, std::abs(gradient[i]));
                  volume_gradient[i] = v(i) / volume_constraint_area;
                }
              if (scale > 0.0)
                for (double &entry : gradient)
                  entry /= scale;
              const auto kkt = fit_projected_kkt(gradient,
                {{current_volume_fraction() - volume_fraction, volume_gradient}},
                values, minimum_density, 1.0);
              stationarity_passed = kkt.stationarity <= change_tolerance &&
                kkt.complementarity <= change_tolerance &&
                current_volume_fraction() <= volume_fraction + 1e-8;
            }
          if (change_tolerance > 0.0 && max_design_change <= change_tolerance &&
              stationarity_passed)
            {
              stop_reason = "change_tolerance";
              break;
            }
          if (is_beso_optimizer(optimizer_type) &&
              beso_options.stability_window > 0 &&
              !connected_bidirectional_evolution.has_active_swap_tabu())
            {
              const bool at_target_volume =
                std::abs(current_volume_fraction() -
                         beso_target_volume_fraction) <= 1e-12;
              beso_stable_updates = at_target_volume && max_design_change == 0.0 ?
                beso_stable_updates + 1 : 0;
              if (beso_stable_updates >= beso_options.stability_window)
                {
                  stop_reason = "beso_stability_window";
                  break;
                }
            }
        }
      if (!best_beso_design.empty() &&
          best_beso_compliance +
              1e-12 * std::max(1.0, std::abs(best_beso_compliance)) <
            current_evaluation.compliance)
        {
          best_beso_design_restored = true;
          auto host_best_design = Kokkos::create_mirror_view(design);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_best_design(i) = best_beso_design[i];
          Kokkos::deep_copy(design, host_best_design);
          linear_solve_optimization_iteration = completed_iterations;
          linear_solve_phase = "best_beso_design_reanalysis";
          current_evaluation = evaluate_timed_design();
        }
      ExecutionSpace().fence();
      const double optimization_loop_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      optimization_loop_start).count();

      const auto host_final_density = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), reported_projection_field(
            projection.output_field, filtered, reported, volume_field));
      std::vector<double> final_density(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        final_density[i] = host_final_density(i);
      ElasticityOptimizationResult result;
      result.optimization_dofs = current_evaluation.dofs;
      result.filter_neighbor_count = filter.neighbor_count();
      result.initial_compliance = initial_compliance;
      result.final_compliance = current_evaluation.compliance;
      result.final_volume_fraction = current_volume_fraction();
      result.maximum_von_mises_stress =
        current_evaluation.maximum_von_mises_stress;
      result.has_displacement_objective =
        displacement_constraint && displacement_constraint->objective;
      result.has_displacement_constraint =
        displacement_constraint && !displacement_constraint->objective;
      result.has_displacement_magnitude_constraint =
        displacement_constraint && displacement_constraint->magnitude;
      if (displacement_constraint)
        {
          result.initial_displacement_projection =
            history.front().displacement_projection;
          result.final_displacement_projection =
            current_evaluation.displacement_projection;
          result.displacement_constraint_upper_bound =
            displacement_constraint->upper_bound;
          result.displacement_constraint_scale = displacement_constraint->scale;
          result.final_displacement_constraint_residual =
            history.back().displacement_constraint_residual;
        }
      result.has_ks_maximum_von_mises_constraint =
        ks_stress_constraint.has_value();
      if (ks_stress_constraint)
        {
          result.initial_ks_maximum_von_mises_stress =
            history.front().ks_maximum_von_mises_stress;
          result.final_ks_maximum_von_mises_stress =
            current_evaluation.ks_maximum_von_mises_stress;
          result.ks_maximum_von_mises_constraint_upper_bound =
            ks_stress_constraint->upper_bound;
          result.ks_maximum_von_mises_constraint_scale =
            ks_stress_constraint->scale;
          result.ks_maximum_von_mises_constraint_parameter =
            ks_stress_constraint->ks_parameter;
          result.final_ks_maximum_von_mises_constraint_residual =
            history.back().ks_maximum_von_mises_constraint_residual;
        }
      result.iterations = completed_iterations;
      result.stop_reason = stop_reason;
      result.history = std::move(history);
      record_regularization_weights(result.history, regularization);
      result.linear_solve_history = std::move(linear_solve_history);
      result.final_density = std::move(final_density);
      if (projection.enabled ||
          (optimizer_type == OptimizerType::optimality_criteria && oc_line_search) ||
          displacement_constraint || !checkpoint.initial_design.empty())
        {
          const auto raw = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
          result.final_design.resize(n_design);
          for (unsigned int i = 0; i < n_design; ++i)
            result.final_design[i] = raw(i);
        }
      result.optimization_loop_seconds = optimization_loop_seconds;
      result.initial_load_case_responses = initial_load_case_responses;
      result.final_load_case_responses = current_load_case_responses;
      result.model_setup_seconds = model_setup_seconds;
      result.projection_volume_correction_seconds = projection_volume_correction_seconds;
      result.gradient_evaluation_seconds = gradient_evaluation_seconds;
      result.optimizer_update_seconds = optimizer_update_seconds;
      result.best_beso_design_restored = best_beso_design_restored;
      result.best_beso_design_iteration = best_beso_iteration;
      result.beso_cycle_start_iteration = beso_cycle_start_iteration;
      result.beso_cycle_period = beso_cycle_period;
      result.beso_local_volume_radius_cells =
        beso_options.local_volume_radius_cells;
      result.beso_local_volume_limit_fraction =
        beso_options.local_volume_max_fraction;
      result.beso_local_volume_multiplier =
        connected_bidirectional_evolution.local_volume_multiplier();
      result.beso_local_volume_violation =
        connected_bidirectional_evolution.local_volume_violation();
      result.beso_local_volume_max_fraction =
        connected_bidirectional_evolution.local_volume_max_fraction();
      result.beso_candidate_reanalysis = std::move(beso_candidate_reanalysis);
      return result;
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
      const DensityRegularizationOptions &regularization,
      const unsigned int polynomial_degree, const bool on_the_fly_filter,
      const bool full_domain = false,
      const DomainGeometry2D &domain = canonical_mbb)
    {
      const auto model_setup_start = std::chrono::steady_clock::now();
      if (optimizer_type == OptimizerType::gcmma)
        throw std::invalid_argument(
            "GCMMA currently supports 2D cantilever compliance only; MBB is unsupported");
      if (polynomial_degree < 1 || polynomial_degree > 2)
        throw std::invalid_argument("elasticity polynomial degree must be 1 or 2");
      using MemorySpace = typename ExecutionSpace::memory_space;
      if (topd2::is_binary_design_optimizer(optimizer_type))
        throw std::invalid_argument(
          "binary evolutionary optimizers currently support cantilever elasticity only; MBB is unsupported");
      topd2::validate_optimizer_design_mapping(
        optimizer_type, filter_radius, sensitivity_filter, projection.enabled,
        regularization.type != topd2::DensityRegularizationType::none,
        minimum_density,
        (material_interpolation == topd2::MaterialInterpolation::simp &&
         penalty == 1.0 && penalty_final == 1.0) ||
          (material_interpolation == topd2::MaterialInterpolation::ramp &&
           ramp_parameter == 0.0 &&
           (ramp_parameter_final == 0.0 || ramp_parameter_final == -1.0)));
      if (!(std::isfinite(penalty) && penalty > 0.0) ||
          !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
          !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
          !(std::isfinite(ramp_parameter_final) &&
            (ramp_parameter_final == -1.0 || ramp_parameter_final >= 0.0)))
        throw std::invalid_argument("SIMP penalties must be positive and finite");
      auto current_regularization = regularization;
      double current_penalty = penalty;
      const double ramp_target = ramp_parameter_final < 0.0 ?
        ramp_parameter : ramp_parameter_final;
      double current_ramp_parameter = ramp_parameter;
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      const double area = domain.width * domain.height;
      const double dx = domain.width / subdivisions_x;
      const double dy = domain.height / subdivisions_y;
      const double cell_area = dx * dy;
      topd2::DensityFilter<ExecutionSpace> filter(subdivisions_x,
                                                  subdivisions_y,
                                                  dx,
                                                  dy,
                                                  filter_radius, on_the_fly_filter);
      Kokkos::View<double *, MemorySpace> design("mbb_design", n_cells);
      Kokkos::View<double *, MemorySpace> unprojected("mbb_filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> filtered;
      Kokkos::View<double *, MemorySpace> reported;
      Kokkos::View<double *, MemorySpace> volume_field;
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "mbb_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "mbb_design_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> cell_volume("mbb_cell_volume", n_cells);
      Kokkos::View<double *, MemorySpace> design_volume_gradient(
        "mbb_design_volume_gradient", n_cells);
      Kokkos::View<double *, MemorySpace> physical_volume_gradient;
      if (projection.enabled)
        {
          filtered = Kokkos::View<double *, MemorySpace>(
            "mbb_physical_density", n_cells);
          reported = Kokkos::View<double *, MemorySpace>(
            "mbb_reported_density", n_cells);
          volume_field = Kokkos::View<double *, MemorySpace>(
            "mbb_volume_density", n_cells);
          if (!sensitivity_filter)
            physical_volume_gradient = Kokkos::View<double *, MemorySpace>(
              "mbb_physical_volume_gradient", n_cells);
        }
      else
        {
          filtered = unprojected;
          reported = unprojected;
          volume_field = unprojected;
        }
      Kokkos::View<double *, MemorySpace> updated_design("mbb_updated_design", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_cell_volume = Kokkos::create_mirror_view(cell_volume);
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          host_design(i) = topd2::is_beso_optimizer(optimizer_type) ?
            1.0 : volume_fraction;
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

      std::vector<ElasticityLinearSolveRecord> linear_solve_history;
      unsigned int linear_solve_evaluation = 0;
      unsigned int linear_solve_optimization_iteration = 0;
      std::string linear_solve_phase = "initial_design";
      std::vector<double> regularization_design_gradient;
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
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), filtered);
        std::vector<double> physical_density(n_cells);
        for (unsigned int i = 0; i < n_cells; ++i)
          physical_density[i] = host_filtered(i);
        auto evaluation = solve_density_mbb(
          subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
          current_penalty, void_fraction, point_load, physical_density,
          solver_type, solver_options, material_interpolation,
          current_ramp_parameter, polynomial_degree, full_domain, domain);
        linear_solve_history.push_back({linear_solve_evaluation++,
                                        linear_solve_optimization_iteration,
                                        linear_solve_phase,
                                        evaluation.state_solve});
        if (regularization.type != DensityRegularizationType::none)
          {
            const double value =
              evaluate_density_regularization_design_gradient<ExecutionSpace>(
                filter, unprojected, reported, physical_sensitivity,
                design_sensitivity, subdivisions_x, subdivisions_y, 1, dx, dy,
                1.0, cell_area, current_regularization, sensitivity_filter,
                projection.enabled, current_projection_beta,
                thresholds.intermediate);
            const auto host_regularization_sensitivity =
              Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_sensitivity);
            evaluation.compliance += value;
            regularization_design_gradient.resize(n_cells);
            for (unsigned int i = 0; i < n_cells; ++i)
              regularization_design_gradient[i] = host_regularization_sensitivity(i);
          }
        return evaluation;
      };

      double projection_volume_correction_seconds = 0.0;
      double gradient_evaluation_seconds = 0.0;
      double optimizer_update_seconds = 0.0;
      const double model_setup_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - model_setup_start).count();
      auto evaluate_timed_design = [&]() {
        const auto gradient_start = std::chrono::steady_clock::now();
        auto evaluated = evaluate_current_design();
        gradient_evaluation_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - gradient_start).count();
        return evaluated;
      };
      auto time_projection_correction = [&](auto &&...arguments) {
        ExecutionSpace().fence();
        const auto correction_start = std::chrono::steady_clock::now();
        correct_projected_design_volume<ExecutionSpace>(arguments...);
        ExecutionSpace().fence();
        projection_volume_correction_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - correction_start).count();
      };
      auto time_optimizer_update = [&](auto update) {
        ExecutionSpace().fence();
        const auto update_start = std::chrono::steady_clock::now();
        update();
        ExecutionSpace().fence();
        optimizer_update_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - update_start).count();
      };
      if (projection.enabled)
        time_projection_correction(
          filter, design, design, unprojected, volume_field, cell_volume,
          volume_fraction * area, 1.0, minimum_density, 1.0,
          current_projection_beta, thresholds.dilated);
      auto current = evaluate_timed_design();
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
        return physical_volume / area;
      };
      auto current_gray_fraction = [&]() {
        const auto host_filtered = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), reported_projection_field(
            projection.output_field, filtered, reported, volume_field));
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
      topd2::BidirectionalEvolution<ExecutionSpace> bidirectional_evolution;
      unsigned int completed_iterations = 0;
      std::string stop_reason = iterations == 0 ? "fixed_density_reference" :
                                                  "iteration_limit";
      const auto optimization_loop_start = std::chrono::steady_clock::now();
      for (unsigned int iteration = 0; iteration < iterations; ++iteration)
        {
          if (projection.enabled)
            {
              const double previous_beta = current_projection_beta;
              current_projection_beta = projection_continuation_beta(
                projection.beta, projection.beta_final,
                projection.continuation_iterations, iteration + 1);
              if (current_projection_beta != previous_beta)
                {
                  linear_solve_optimization_iteration = iteration + 1;
                  linear_solve_phase = "pre_update_projected_design";
                  current = evaluate_timed_design();
                }
            }
          linear_solve_optimization_iteration = iteration + 1;
          linear_solve_phase = "updated_design";
          update_volume_gradient();
          const double optimizer_target_volume = projection.enabled ?
            topd2::projection_linearized_volume_target<ExecutionSpace>(
              design, design_volume_gradient,
              current_volume_fraction() * area, volume_fraction * area) :
            volume_fraction * area;
          auto host_sensitivity = Kokkos::create_mirror_view(physical_sensitivity);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_sensitivity(i) = current.sensitivities[i];
          Kokkos::deep_copy(physical_sensitivity, host_sensitivity);
          if (projection.enabled)
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_sensitivity, current_projection_beta,
              thresholds.eroded);
          if (sensitivity_filter)
            {
              if (is_beso_optimizer(optimizer_type))
                filter.apply_sensitivity(
                  design, physical_sensitivity, design_sensitivity,
                  std::max(minimum_density, 1e-3));
              else
              filter.apply_sensitivity(design, physical_sensitivity,
                                       design_sensitivity,
                                       std::max(minimum_density, 1e-3));
            }
          else
            filter.apply_transpose(physical_sensitivity, design_sensitivity);
          if (!regularization_design_gradient.empty())
            {
              auto host_gradient = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_sensitivity);
              for (unsigned int i = 0; i < n_cells; ++i)
                host_gradient(i) += regularization_design_gradient[i];
              Kokkos::deep_copy(design_sensitivity, host_gradient);
            }
          time_optimizer_update([&]() { update_design(optimizer_type,
                               optimality_criteria,
                               moving_asymptotes,
                               bidirectional_evolution,
                               design,
                               design_sensitivity,
                               design_volume_gradient,
                               updated_design,
                               optimizer_target_volume,
                               move_limit,
                               minimum_density,
                               1.0); });
          if (projection.enabled)
            time_projection_correction(
              filter, design, updated_design, unprojected, volume_field,
              cell_volume, volume_fraction * area, move_limit,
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
          current_regularization = regularization_at_iteration(regularization, iteration + 1);
          current = evaluate_timed_design();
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
            {
              stop_reason = "change_tolerance";
              break;
            }
        }
      ExecutionSpace().fence();
      const double optimization_loop_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      optimization_loop_start).count();

      const auto host_final_density = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), reported_projection_field(
            projection.output_field, filtered, reported, volume_field));
      std::vector<double> final_density(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        final_density[i] = host_final_density(i);
      ElasticityOptimizationResult result;
      result.optimization_dofs = current.dofs;
      result.filter_neighbor_count = filter.neighbor_count();
      result.initial_compliance = initial_compliance;
      result.final_compliance = current.compliance;
      result.final_volume_fraction = current_volume_fraction();
      result.iterations = completed_iterations;
      result.stop_reason = stop_reason;
      result.history = std::move(history);
      record_regularization_weights(result.history, regularization);
      result.final_density = std::move(final_density);
      result.optimization_loop_seconds = optimization_loop_seconds;
      result.model_setup_seconds = model_setup_seconds;
      result.projection_volume_correction_seconds = projection_volume_correction_seconds;
      result.gradient_evaluation_seconds = gradient_evaluation_seconds;
      result.optimizer_update_seconds = optimizer_update_seconds;
      result.linear_solve_history = std::move(linear_solve_history);
      return result;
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
                                   const ElasticityLoadPatch2D &load_patch,
                                   const DomainGeometry2D &domain,
                                   const std::optional<ElasticityDisplacementProjectionConstraint2D> &
                                     displacement_constraint)
    {
      using MemorySpace = typename ExecutionSpace::memory_space;
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 2D cantilever domain geometry");
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      if (design_density.size() != n_cells)
        throw std::invalid_argument("design density size does not match mesh");
      const double dx = domain.width / subdivisions_x;
      const double dy = domain.height / subdivisions_y;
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
                                                  load_patch,
                                                  1,
                                                  domain,
                                                  {},
                                                  false,
                                                  displacement_constraint,
                                                  true);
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
      ElasticityComplianceResult result;
      result.compliance = state.compliance;
      result.design_sensitivities = std::move(sensitivities);
      result.maximum_von_mises_stress = state.maximum_von_mises_stress;
      if (displacement_constraint)
        {
          Kokkos::View<double *, MemorySpace> response_physical(
            "gradient_check_displacement_physical", n_cells);
          Kokkos::View<double *, MemorySpace> response_design(
            "gradient_check_displacement_design", n_cells);
          auto host_response = Kokkos::create_mirror_view(response_physical);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_response(i) = state.displacement_projection_sensitivities[i];
          Kokkos::deep_copy(response_physical, host_response);
          filter.apply_transpose(response_physical, response_design);
          const auto host_response_design = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), response_design);
          result.displacement_projection = state.displacement_projection;
          result.displacement_projection_sensitivities.resize(n_cells);
          for (unsigned int i = 0; i < n_cells; ++i)
            result.displacement_projection_sensitivities[i] =
              host_response_design(i);
        }
      return result;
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

  ElasticityGmshReferenceResult solve_elasticity_gmsh_reference(
    const ElasticityGmshReferenceProblem &problem)
  {
    using namespace dealii;
    if (problem.mesh_file.empty() ||
        problem.clamp_boundary_physical_id == 0 ||
        problem.load_boundary_physical_id == 0 ||
        problem.clamp_boundary_physical_id ==
          problem.load_boundary_physical_id ||
        !(std::isfinite(problem.young_modulus) &&
          problem.young_modulus > 0.0) ||
        !(std::isfinite(problem.poisson_ratio) &&
          problem.poisson_ratio > -1.0 && problem.poisson_ratio < 0.5) ||
        !std::isfinite(problem.vertical_traction))
      throw std::invalid_argument("invalid imported elasticity reference settings");

    Triangulation<2> triangulation;
    std::ifstream input(problem.mesh_file);
    if (!input)
      throw std::invalid_argument("could not open Gmsh mesh file: " +
                                  problem.mesh_file);
    GridIn<2> grid_in;
    grid_in.attach_triangulation(triangulation);
    grid_in.read_msh(input);
    if (triangulation.n_active_cells() == 0)
      throw std::invalid_argument("Gmsh mesh contains no active cells");

    bool has_clamp = false;
    bool has_load = false;
    for (const auto &cell : triangulation.active_cell_iterators())
      {
        if (!cell->reference_cell().is_hyper_cube())
          throw std::invalid_argument(
            "fixed-density elasticity import currently requires quadrilateral cells");
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              has_clamp |= face->boundary_id() ==
                           problem.clamp_boundary_physical_id;
              has_load |= face->boundary_id() ==
                          problem.load_boundary_physical_id;
            }
      }
    if (!has_clamp || !has_load)
      throw std::invalid_argument(
        "Gmsh mesh must contain the selected clamp and load physical boundaries");

    FESystem<2> finite_element(FE_Q<2>(1), 2);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    Functions::ZeroFunction<2> zero_displacement(2);
    VectorTools::interpolate_boundary_values(
      dof_handler, problem.clamp_boundary_physical_id,
      zero_displacement, constraints);
    constraints.close();

    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity,
                                    constraints, false);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> system_matrix(sparsity);
    Vector<double> system_rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());

    const QGauss<2> quadrature(2);
    const QGauss<1> face_quadrature(2);
    FEValues<2> fe_values(finite_element, quadrature,
                          update_gradients | update_JxW_values);
    FEFaceValues<2> face_values(finite_element, face_quadrature,
                                update_values | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double lambda = problem.plane_stress ?
      problem.young_modulus * problem.poisson_ratio /
        (1.0 - problem.poisson_ratio * problem.poisson_ratio) :
      problem.young_modulus * problem.poisson_ratio /
        ((1.0 + problem.poisson_ratio) * (1.0 - 2.0 * problem.poisson_ratio));
    const double mu = problem.young_modulus / (2.0 * (1.0 + problem.poisson_ratio));
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
    Tensor<1, 2> traction;
    traction[1] = problem.vertical_traction;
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
          if (face->at_boundary() &&
              face->boundary_id() == problem.load_boundary_physical_id)
            {
              face_values.reinit(cell, face);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                  cell_rhs(i) += scalar_product(
                    face_values[displacement].value(i, q), traction) *
                    face_values.JxW(q);
              for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                applied_vertical_force +=
                  problem.vertical_traction * face_values.JxW(q);
            }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(
          cell_matrix, cell_rhs, local_dof_indices, system_matrix, system_rhs);
      }

    LinearSystemSolver<SparseMatrix<double>, Vector<double>> solver(
      system_matrix, LinearSolverType::sparse_direct);
    const LinearSolveDiagnostics diagnostics = solver.solve(system_rhs, solution);
    constraints.distribute(solution);
    return {static_cast<unsigned int>(dof_handler.n_dofs()),
            system_rhs * solution,
            diagnostics.relative_residual,
            applied_vertical_force};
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
    return solve_elasticity_solid_mask(
      subdivisions_x, subdivisions_y,
      DomainGeometry2D{0.0, 0.0, width, height}, cell_mask, young_modulus,
      poisson_ratio, vertical_traction, solver_type, solver_options, load_patch);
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
    const ElasticityLoadPatch2D &load_patch,
    const DomainGeometry2D &domain)
  {
    if (!std::isfinite(width) || !std::isfinite(height) ||
        std::abs(width - domain.width) > 1e-12 * std::max(1.0, domain.width) ||
        std::abs(height - domain.height) > 1e-12 * std::max(1.0, domain.height))
      throw std::invalid_argument(
        "solid reanalysis dimensions must match domain geometry");
    return solve_elasticity_solid_mask(
      subdivisions_x, subdivisions_y, domain, cell_mask, young_modulus,
      poisson_ratio, vertical_traction, solver_type, solver_options, load_patch);
  }

  ElasticitySolidReanalysisResult solve_elasticity_solid_mask(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const DomainGeometry2D &domain,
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
        !domain.is_valid() ||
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
      Point<2>(domain.origin_x, domain.origin_y),
      Point<2>(domain.x_max(), domain.y_max()));
    std::set<Triangulation<2>::active_cell_iterator> cells_to_remove;
    for (const auto &cell : full_grid.active_cell_iterators())
      {
        const unsigned int x = static_cast<unsigned int>(std::llround(
          (cell->center()[0] - domain.origin_x) / domain.width *
            subdivisions_x - 0.5));
        const unsigned int y = static_cast<unsigned int>(std::llround(
          (cell->center()[1] - domain.origin_y) / domain.height *
            subdivisions_y - 0.5));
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
    const double coordinate_tolerance = domain.coordinate_tolerance();
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            const double x = face->center()[0];
            if (std::abs(x - domain.origin_x) <= coordinate_tolerance)
              {
                face->set_boundary_id(1);
                has_support = true;
              }
            else if (std::abs(x - domain.x_max()) <= coordinate_tolerance)
              {
                const unsigned int row = static_cast<unsigned int>(std::llround(
                  (face->center()[1] - domain.origin_y) / domain.height *
                    subdivisions_y - 0.5));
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
    const FEValuesExtractors::Vector displacement(0);
    const double lambda = young_modulus * poisson_ratio /
      ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
    const double mu = young_modulus / (2.0 * (1.0 + poisson_ratio));
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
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
              applied_vertical_force += add_clipped_face_traction(
                cell, finite_element,
                domain.origin_y + (load_patch.center_y -
                  0.5 * load_patch.width_y) * domain.height,
                domain.origin_y + (load_patch.center_y +
                  0.5 * load_patch.width_y) * domain.height,
                vertical_traction, cell_rhs);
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
              force_scale,
            applied_vertical_force};
  }

  ElasticitySolidReanalysisResult solve_elasticity_mbb_solid_mask(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const std::vector<unsigned char> &cell_mask,
    const double young_modulus,
    const double poisson_ratio,
    const double point_force,
    const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options,
    const unsigned int polynomial_degree,
    const unsigned int refinement_level,
    const bool full_domain,
    const bool q2_memory_probe,
    const DomainGeometry2D &domain)
  {
    using namespace dealii;
    const double tolerance = domain.coordinate_tolerance();
    const std::size_t coarse_cell_count =
      static_cast<std::size_t>(subdivisions_x) * subdivisions_y;
    if (!domain.is_valid() || subdivisions_x == 0 || subdivisions_y == 0 ||
        cell_mask.size() != coarse_cell_count ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) ||
        !(std::isfinite(point_force) && point_force < 0.0) ||
        polynomial_degree < 1 || polynomial_degree > 2 ||
        refinement_level > 4 ||
      (full_domain && subdivisions_x % 2 != 0) ||
        (polynomial_degree > 1 && refinement_level > 2 &&
         !(q2_memory_probe && !full_domain && subdivisions_x == 60 &&
           subdivisions_y == 20 && polynomial_degree == 2 && refinement_level == 3)))
      throw std::invalid_argument("invalid MBB solid reanalysis inputs");

    const unsigned int refinement_factor = 1u << refinement_level;
    if (subdivisions_x > std::numeric_limits<unsigned int>::max() /
                           refinement_factor ||
        subdivisions_y > std::numeric_limits<unsigned int>::max() /
                           refinement_factor)
      throw std::invalid_argument("MBB solid refinement overflows the mesh size");
    const unsigned int nx = subdivisions_x * refinement_factor;
    const unsigned int ny = subdivisions_y * refinement_factor;
    const std::size_t cell_count = static_cast<std::size_t>(nx) * ny;
    std::vector<unsigned char> refined_mask(cell_count, 0);
    for (unsigned int coarse_y = 0; coarse_y < subdivisions_y; ++coarse_y)
      for (unsigned int coarse_x = 0; coarse_x < subdivisions_x; ++coarse_x)
        {
          const unsigned char value =
            cell_mask[coarse_y * subdivisions_x + coarse_x];
          if (value > 1)
            throw std::invalid_argument("MBB solid mask must contain only 0 or 1");
          if (!value)
            continue;
          for (unsigned int local_y = 0; local_y < refinement_factor; ++local_y)
            for (unsigned int local_x = 0; local_x < refinement_factor; ++local_x)
              refined_mask[(coarse_y * refinement_factor + local_y) * nx +
                           coarse_x * refinement_factor + local_x] = 1;
        }

    unsigned int retained_cells = 0;
    for (const unsigned char value : refined_mask)
      retained_cells += value;
    if (retained_cells == 0)
      throw std::invalid_argument("MBB solid mask is empty");

    std::vector<unsigned char> visited(cell_count, 0);
    std::queue<unsigned int> pending;
    const auto first_solid =
      std::find(refined_mask.begin(), refined_mask.end(), 1);
    pending.push(static_cast<unsigned int>(
      std::distance(refined_mask.begin(), first_solid)));
    visited[pending.front()] = 1;
    unsigned int connected_cells = 0;
    while (!pending.empty())
      {
        const unsigned int index = pending.front();
        pending.pop();
        ++connected_cells;
        const unsigned int x = index % nx;
        const unsigned int y = index / nx;
        const std::array<std::pair<int, int>, 4> offsets = {
          std::pair<int, int>{-1, 0}, {1, 0}, {0, -1}, {0, 1}};
        for (const auto &[dx, dy] : offsets)
          {
            const int neighbor_x = static_cast<int>(x) + dx;
            const int neighbor_y = static_cast<int>(y) + dy;
            if (neighbor_x < 0 || neighbor_y < 0 ||
                neighbor_x >= static_cast<int>(nx) ||
                neighbor_y >= static_cast<int>(ny))
              continue;
            const unsigned int neighbor =
              static_cast<unsigned int>(neighbor_y) * nx +
              static_cast<unsigned int>(neighbor_x);
            if (refined_mask[neighbor] && !visited[neighbor])
              {
                visited[neighbor] = 1;
                pending.push(neighbor);
              }
          }
      }
    if (connected_cells != retained_cells)
      throw std::invalid_argument("MBB solid mask must be edge-connected");

    Triangulation<2> full_grid;
    GridGenerator::subdivided_hyper_rectangle(
      full_grid,
      {nx, ny},
      Point<2>(domain.origin_x, domain.origin_y),
      Point<2>(domain.x_max(), domain.y_max()));
    std::set<Triangulation<2>::active_cell_iterator> cells_to_remove;
    for (const auto &cell : full_grid.active_cell_iterators())
      {
        const unsigned int x = static_cast<unsigned int>(std::llround(
          (cell->center()[0] - domain.origin_x) / domain.width * nx - 0.5));
        const unsigned int y = static_cast<unsigned int>(std::llround(
          (cell->center()[1] - domain.origin_y) / domain.height * ny - 0.5));
        if (x >= nx || y >= ny)
          throw std::runtime_error("could not map MBB solid cell");
        if (!refined_mask[y * nx + x])
          cells_to_remove.insert(cell);
      }
    Triangulation<2> triangulation;
    GridGenerator::create_triangulation_with_removed_cells(
      full_grid, cells_to_remove, triangulation);

    if (!full_domain)
      for (const auto &cell : triangulation.active_cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && std::abs(face->center()[0] - domain.origin_x) < tolerance)
            face->set_boundary_id(1);

    FESystem<2> finite_element(FE_Q<2>(polynomial_degree), 2);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    const FEValuesExtractors::Scalar x_displacement(0);
    const FEValuesExtractors::Scalar y_displacement(1);
    std::map<types::global_dof_index, double> boundary_values;
    const Functions::ZeroFunction<2> zero_displacement(2);
    if (!full_domain)
      VectorTools::interpolate_boundary_values(
        dof_handler,
        1,
        zero_displacement,
        boundary_values,
        finite_element.component_mask(x_displacement));

    const IndexSet x_dofs = DoFTools::extract_dofs(
      dof_handler, finite_element.component_mask(x_displacement));
    const IndexSet y_dofs = DoFTools::extract_dofs(
      dof_handler, finite_element.component_mask(y_displacement));
    std::vector<Point<2>> support_points;
    MappingQ1<2> mapping;
    DoFTools::map_dofs_to_support_points(mapping, dof_handler, support_points);
    types::global_dof_index load_dof = numbers::invalid_dof_index;
    types::global_dof_index roller_dof = numbers::invalid_dof_index;
    types::global_dof_index pin_x_dof = numbers::invalid_dof_index;
    types::global_dof_index pin_y_dof = numbers::invalid_dof_index;
    const double load_x = full_domain ? domain.x(.5) : domain.origin_x;
    const double load_y = full_domain ? domain.y_max() : domain.origin_y;
    const double roller_y = full_domain ? domain.origin_y : domain.y_max();
    for (types::global_dof_index dof = 0; dof < support_points.size(); ++dof)
      {
        if (full_domain && x_dofs.is_element(dof) &&
            std::abs(support_points[dof][0] - domain.origin_x) < tolerance &&
            std::abs(support_points[dof][1] - domain.origin_y) < tolerance)
          pin_x_dof = dof;
        if (y_dofs.is_element(dof))
        {
          const auto &point = support_points[dof];
          if (std::abs(point[0] - load_x) < tolerance &&
              std::abs(point[1] - load_y) < tolerance)
            load_dof = dof;
          if (std::abs(point[0] - domain.x_max()) < tolerance &&
              std::abs(point[1] - roller_y) < tolerance)
            roller_dof = dof;
          if (full_domain && std::abs(point[0] - domain.origin_x) < tolerance &&
              std::abs(point[1] - domain.origin_y) < tolerance)
            pin_y_dof = dof;
        }
      }
    if (load_dof == numbers::invalid_dof_index ||
        roller_dof == numbers::invalid_dof_index ||
        (full_domain && (pin_x_dof == numbers::invalid_dof_index ||
                         pin_y_dof == numbers::invalid_dof_index)))
      throw std::invalid_argument(
        "MBB solid mask must retain all loaded and supported nodes");
    if (full_domain)
      {
        boundary_values[pin_x_dof] = 0.0;
        boundary_values[pin_y_dof] = 0.0;
      }
    boundary_values[roller_dof] = 0.0;

    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> system_matrix(sparsity);
    Vector<double> system_rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());
    system_rhs(load_dof) = point_force;
    const Vector<double> unconstrained_rhs(system_rhs);
    const QGauss<2> quadrature(polynomial_degree + 1);
    FEValues<2> fe_values(finite_element,
                          quadrature,
                          update_gradients | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double mu = young_modulus / (2.0 * (1.0 + poisson_ratio));
    const double lambda_plane_stress =
      young_modulus * poisson_ratio / (1.0 - poisson_ratio * poisson_ratio);
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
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
                   lambda_plane_stress * trace(strain_i) * trace(strain_j)) *
                  fe_values.JxW(q);
              }
        cell->get_dof_indices(local_dof_indices);
        system_matrix.add(local_dof_indices, cell_matrix);
      }

    SparseMatrix<double> unconstrained_matrix(sparsity);
    unconstrained_matrix.copy_from(system_matrix);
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
    const double force_scale = std::max(1.0, std::abs(point_force));
    return {static_cast<unsigned int>(dof_handler.n_dofs()),
            retained_cells,
            unconstrained_rhs * solution,
            solution.linfty_norm(),
            std::sqrt(free_residual_squared) /
              std::max(1.0, std::sqrt(load_norm_squared)),
            std::abs(vertical_support_reaction + point_force) / force_scale};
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

  ElasticityMBBResult solve_elasticity_mbb_full_beam(
    const unsigned int subdivisions_x, const unsigned int subdivisions_y,
    const double young_modulus, const double poisson_ratio,
    const double point_force, const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        subdivisions_x % 2 != 0 ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 && poisson_ratio < 0.5) ||
        !(std::isfinite(point_force) && point_force < 0.0))
      throw std::invalid_argument("invalid full MBB adaptation parameters; nx must be even");
    std::vector<double> density(static_cast<std::size_t>(subdivisions_x) * subdivisions_y, 1.0);
    const auto evaluation = solve_density_mbb(
      subdivisions_x, subdivisions_y, young_modulus, poisson_ratio, 1.0, 0.0,
      point_force, density, solver_type, solver_options,
      MaterialInterpolation::simp, 3.0, 1, true);
    return {evaluation.dofs, evaluation.compliance,
            evaluation.vertical_support_reaction,
            evaluation.relative_free_residual,
            evaluation.constrained_dofs, point_force, 1.5, 1.0,
            evaluation.horizontal_support_reaction};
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
    const DensityRegularizationOptions &regularization,
    const unsigned int polynomial_degree, const bool on_the_fly_filter,
    const DomainGeometry2D &domain)
  {
    if (!domain.is_valid() || !std::isfinite(domain.width * domain.height) ||
        !(domain.width * domain.height > 0.) || subdivisions_x == 0 || subdivisions_y == 0 ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) ||
        !(std::isfinite(volume_fraction) && volume_fraction > 1e-3 &&
          volume_fraction <= 1.0) ||
        !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
        !(std::isfinite(move_limit) && move_limit > 0.0 && move_limit <= 1.0) ||
        !(std::isfinite(point_force) && point_force < 0.0) ||
        !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
        !(std::isfinite(minimum_stiffness_ratio) &&
          minimum_stiffness_ratio > 0.0 && minimum_stiffness_ratio < 1.0) ||
        !(std::isfinite(change_tolerance) && change_tolerance >= 0.0 &&
          change_tolerance < 1.0) ||
        !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density < volume_fraction) ||
        polynomial_degree < 1 || polynomial_degree > 2)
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
                                                  regularization,
                                                  polynomial_degree, on_the_fly_filter, false, domain);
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
                                                regularization,
                                                polynomial_degree, on_the_fly_filter, false, domain);
  }

  ElasticityOptimizationResult optimize_elasticity_mbb_full_beam(
    const unsigned int nx, const unsigned int ny, const double young,
    const double poisson, const double volume, const unsigned int iterations,
    const double filter_radius, const double move_limit, const bool use_cuda,
    const double point_force, const double penalty, const double minimum_stiffness,
    const double change_tolerance, const double minimum_density,
    const LinearSolverType solver, const LinearSolverOptions &solver_options,
    const OptimizerType optimizer, const bool sensitivity_filter,
    const double penalty_final, const unsigned int penalty_continuation,
    const MaterialInterpolation interpolation, const double ramp_parameter,
    const double ramp_final, const unsigned int ramp_continuation,
    const SmoothProjectionOptions &projection,
    const DensityRegularizationOptions &regularization,
    const unsigned int degree, const bool on_the_fly_filter)
  {
    if (nx % 2 != 0)
      throw std::invalid_argument("full MBB adaptation requires an even nx for the center load node");
    auto invoke = [&](auto space) {
      using Space = decltype(space);
      return run_mbb_optimization<Space>(nx, ny, young, poisson, volume, iterations,
        filter_radius, move_limit, point_force, penalty, minimum_stiffness,
        change_tolerance, minimum_density, solver, solver_options, optimizer,
        sensitivity_filter, penalty_final, penalty_continuation, interpolation,
        ramp_parameter, ramp_final, ramp_continuation, projection, regularization,
        degree, on_the_fly_filter, true);
    };
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return invoke(Kokkos::Cuda{});
#else
        throw std::invalid_argument("CUDA MBB optimization requested but unavailable");
#endif
      }
    return invoke(Kokkos::Serial{});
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
                                 const ElasticityLoadPatch2D &load_patch,
                                 const double minimum_stiffness_ratio,
                                 const double minimum_density,
                                 const std::vector<ElasticityLoadCase2D> &load_cases,
                                 const unsigned int polynomial_degree,
                                 const DomainGeometry2D domain, const bool on_the_fly_filter,
                                 const OptimizationCheckpointOptions &checkpoint,
                                 const BesoEvolutionOptions &beso_options,
                                 const DomainRegions2D &domain_regions,
                                 const std::optional<ElasticityDisplacementProjectionConstraint2D> &
                                   displacement_constraint,
                                 const bool report_maximum_von_mises_stress,
                                 const std::optional<ElasticityKsMaximumStressConstraint2D> &
                                   ks_stress_constraint,
                                 const bool worst_case_loads,
                                 const std::string &objective_case,
                                 const std::optional<ElasticityKsMaximumStressConstraint2D> &
                                   second_ks_stress_constraint, const bool oc_line_search, const bool spectral_gradient, const bool spectral_density_metric, const bool spectral_quasi_newton)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 || young_modulus <= 0.0 ||
        poisson_ratio <= -1.0 || poisson_ratio >= 0.5 || volume_fraction <= 1e-3 ||
        volume_fraction > 1.0 || filter_radius < 0.0 ||
        move_limit <= 0.0 || !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
        !(std::isfinite(change_tolerance) && change_tolerance >= 0.0 &&
          change_tolerance < 1.0) ||
        !(std::isfinite(minimum_stiffness_ratio) &&
          minimum_stiffness_ratio > 0.0 && minimum_stiffness_ratio < 1.0) ||
        !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density < volume_fraction) ||
        polynomial_degree < 1 || polynomial_degree > 2 ||
        (polynomial_degree > 1 &&
         operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
      throw std::invalid_argument("invalid elasticity optimization parameters");
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 2D cantilever domain geometry");
    if (!std::isfinite(load_patch.center_y) ||
        !std::isfinite(load_patch.width_y) ||
        !(load_patch.width_y > 0.0 && load_patch.width_y <= 1.0) ||
        load_patch.center_y - 0.5 * load_patch.width_y < 0.0 ||
        load_patch.center_y + 0.5 * load_patch.width_y > 1.0)
      throw std::invalid_argument("invalid 2D cantilever load patch");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before optimization");
    if (beso_options.candidate_reanalysis_count > 0 &&
        (polynomial_degree != 1 ||
         operator_representation != LinearOperatorRepresentation::assembled))
      throw std::invalid_argument(
        "BESO finite-variation diagnostics currently require assembled Q1 elasticity");
    if (is_beso_optimizer(optimizer_type))
      {
        const double maximum_rate = std::min(move_limit, 0.02);
        if ((beso_options.rate_decay_iterations != 0 &&
             beso_options.rate_decay_iterations < 2) ||
            !(std::isfinite(beso_options.final_evolutionary_rate) &&
              beso_options.final_evolutionary_rate > 0.0) ||
            (beso_options.rate_decay_iterations > 0 &&
             beso_options.final_evolutionary_rate > maximum_rate))
          throw std::invalid_argument("invalid BESO evolutionary-rate schedule");
        if (!(std::isfinite(beso_options.volume_evolution_rate) &&
              beso_options.volume_evolution_rate >= 0.0 &&
              beso_options.volume_evolution_rate < 1.0) ||
            !(std::isfinite(beso_options.maximum_addition_ratio) &&
              beso_options.maximum_addition_ratio > 0.0 &&
              beso_options.maximum_addition_ratio <= 1.0) ||
            !(std::isfinite(beso_options.swap_budget_ratio) &&
              beso_options.swap_budget_ratio >= 0.0 &&
              beso_options.swap_budget_ratio <= 1.0) ||
            !(std::isfinite(beso_options.maximum_member_width_penalty) &&
              beso_options.maximum_member_width_penalty >= 0.0 &&
              beso_options.maximum_member_width_penalty <= 10.0) ||
            ((beso_options.maximum_member_width_cells == 0) !=
             (beso_options.maximum_member_width_penalty == 0.0)) ||
            (beso_options.maximum_member_width_cells > 0 &&
             optimizer_type != OptimizerType::connected_bidirectional_evolution) ||
            (beso_options.local_volume_radius_cells > 0 &&
             optimizer_type != OptimizerType::connected_bidirectional_evolution) ||
            (beso_options.local_volume_radius_cells > 0 &&
             beso_options.maximum_member_width_penalty > 0.0) ||
            beso_options.candidate_reanalysis_count > 8 ||
            beso_options.candidate_reanalysis_state_count < 1 ||
            beso_options.candidate_reanalysis_state_count > 8 ||
            beso_options.candidate_reanalysis_state_interval < 1 ||
            beso_options.candidate_reanalysis_state_interval > 1000 ||
            beso_options.candidate_reanalysis_cg_iterations < 1 ||
            beso_options.candidate_reanalysis_cg_iterations > 1000 ||
            (beso_options.candidate_reanalysis_count == 0 &&
             beso_options.candidate_reanalysis_cg_iterations != 40) ||
            (beso_options.candidate_reanalysis_count == 0 &&
             beso_options.candidate_reanalysis_state_count != 1) ||
            (beso_options.candidate_reanalysis_count > 0 &&
             optimizer_type != OptimizerType::connected_bidirectional_evolution) ||
            (beso_options.initialization != "full" &&
             beso_options.initialization != "connected_random") ||
            (beso_options.initialization == "connected_random" &&
             optimizer_type != OptimizerType::connected_bidirectional_evolution) ||
            beso_options.initial_seed > 1000000 ||
            (beso_options.initialization == "full" &&
             beso_options.initial_seed != 0) ||
            (beso_options.candidate_reanalysis_count > 0 &&
             (beso_options.local_volume_radius_cells > 0 ||
              beso_options.maximum_member_width_penalty > 0.0)) ||
            !(std::isfinite(beso_options.local_volume_max_fraction) &&
              beso_options.local_volume_max_fraction > 0.0 &&
              beso_options.local_volume_max_fraction < 1.0) ||
            !(std::isfinite(beso_options.local_volume_dual_step) &&
              beso_options.local_volume_dual_step > 0.0) ||
            !(std::isfinite(beso_options.local_volume_multiplier_cap) &&
              beso_options.local_volume_multiplier_cap > 0.0) ||
            !(std::isfinite(beso_options.local_volume_ks_tolerance) &&
              beso_options.local_volume_ks_tolerance > 0.0 &&
              beso_options.local_volume_ks_tolerance < 1.0) ||
            (beso_options.volume_evolution_rate > 0.0 &&
             (beso_options.rate_decay_iterations != 0 ||
              beso_options.swap_budget_ratio <= 0.0 ||
              beso_options.volume_evolution_rate > maximum_rate)))
          throw std::invalid_argument("invalid BESO volume/swap schedule");
      }
    else if (beso_options.rate_decay_iterations != 0 ||
             beso_options.initialization != "full" || beso_options.initial_seed != 0 ||
             beso_options.final_evolutionary_rate != 0.005 ||
             beso_options.stability_window != 0 ||
             beso_options.volume_evolution_rate != 0.0 ||
             beso_options.swap_budget_ratio != 0.0 ||
             beso_options.swap_tabu_updates != 0 ||
             beso_options.maximum_member_width_cells != 0 ||
             beso_options.maximum_member_width_penalty != 0.0 ||
             beso_options.local_volume_radius_cells != 0 ||
             beso_options.candidate_reanalysis_count != 0 ||
             beso_options.maximum_addition_ratio != 0.02)
      throw std::invalid_argument("BESO evolution options require a BESO optimizer");

    std::vector<ElasticityLoadCase2D> active_load_cases = load_cases;
    if (active_load_cases.empty())
      active_load_cases.push_back({"default", 1.0, vertical_traction, load_patch});
    validate_elasticity_load_cases(active_load_cases);
    if (std::any_of(active_load_cases.begin(), active_load_cases.end(),
                    [](const auto &load) { return load.faces.has_value(); }) &&
        (active_load_cases.size() < 2 ||
         operator_representation != LinearOperatorRepresentation::assembled ||
         (optimizer_type != OptimizerType::optimality_criteria &&
          optimizer_type != OptimizerType::moving_asymptotes &&
          optimizer_type != OptimizerType::gcmma)))
      throw std::invalid_argument("explicit cantilever faces require assembled multi-load OC, MMA or GCMMA");
    if (std::any_of(active_load_cases.begin(), active_load_cases.end(),
                    [](const auto &load) { return load.body_force.has_value(); }) &&
        (active_load_cases.size() != 1 || !domain_regions.empty() ||
         displacement_constraint || ks_stress_constraint ||
         (optimizer_type != OptimizerType::optimality_criteria &&
          optimizer_type != OptimizerType::moving_asymptotes)))
      throw std::invalid_argument(
        "sampled body force requires single-load OC/MMA without regions or response constraints");
    auto validate_scope = [&](const ElasticityLoadScope &scope) {
      if (scope.worst_case || !scope.load_case.empty())
        {
          if (active_load_cases.size() < 2 ||
              (scope.worst_case && !scope.load_case.empty()) ||
              std::none_of(active_load_cases.begin(), active_load_cases.end(),
                [&](const auto &load) { return scope.applies(load.name); }))
            throw std::invalid_argument("invalid elasticity response load scope");
        }
    };
    validate_scope({objective_case, worst_case_loads});
    if (displacement_constraint)
      validate_scope(displacement_constraint->scope);
    if (ks_stress_constraint)
      validate_scope(ks_stress_constraint->scope);
    if (second_ks_stress_constraint)
      validate_scope(second_ks_stress_constraint->scope);
    if ((worst_case_loads || !objective_case.empty()) &&
        ((optimizer_type != OptimizerType::optimality_criteria &&
          optimizer_type != OptimizerType::moving_asymptotes &&
          optimizer_type != OptimizerType::gcmma) ||
         !domain_regions.empty() || !checkpoint.checkpoint_file.empty() ||
         !checkpoint.resume_file.empty()))
      throw std::invalid_argument(
        "selected elasticity objectives require multiple loads, OC, MMA or GCMMA, and no regions or checkpoint");
    if (topd2::is_binary_design_optimizer(optimizer_type))
      {
        if (active_load_cases.size() != 1)
          throw std::invalid_argument("binary evolutionary optimization currently requires one cantilever load case");
        const auto &patch = active_load_cases.front().patch;
        const auto load_rows = centered_load_rows(subdivisions_y, patch);
        const auto loaded = std::count(load_rows.begin(), load_rows.end(), 1);
        if (loaded == 0)
          throw std::invalid_argument("binary traction patch has no positive face overlap");
        const std::size_t passive_cells = subdivisions_y + (subdivisions_x > 1 ? loaded : 0);
        const auto target_cells = static_cast<std::size_t>(std::floor(
          volume_fraction * subdivisions_x * subdivisions_y + 1e-12));
        if (target_cells < passive_cells)
          throw std::invalid_argument(
            "binary evolutionary target volume is smaller than its required clamp and load attachment cells");
        if (optimizer_type == OptimizerType::evolutionary_structural_optimization &&
            (change_tolerance != 0.0 || !std::isfinite(move_limit) ||
             (target_cells < static_cast<std::size_t>(subdivisions_x) * subdivisions_y &&
              std::min(move_limit, 0.02) * subdivisions_x * subdivisions_y + 1e-12 < 1.0)))
          throw std::invalid_argument(
            "ESO requires zero change tolerance and a removal budget of at least one cell");
        if (optimizer_type == OptimizerType::connected_bidirectional_evolution &&
            subdivisions_x > 2 && target_cells < passive_cells + subdivisions_x - 2)
          throw std::invalid_argument(
            "BESO target volume is too small for a connected support path");
      }

    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_cantilever_optimization<Kokkos::Cuda>(subdivisions_x,
                                                          subdivisions_y,
                                                          young_modulus,
                                                          poisson_ratio,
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
                                                          active_load_cases,
                                                          minimum_stiffness_ratio,
                                                          minimum_density,
                                                          polynomial_degree,
                                                          domain, on_the_fly_filter,
                                                          checkpoint, beso_options,
                                                          domain_regions,
                                                          displacement_constraint,
                                                          report_maximum_von_mises_stress,
                                                          ks_stress_constraint,
                                                          worst_case_loads, objective_case,
                                                          second_ks_stress_constraint, oc_line_search, spectral_gradient, spectral_density_metric, spectral_quasi_newton);
#else
        throw std::invalid_argument("CUDA optimization requested but unavailable");
#endif
      }
    return run_cantilever_optimization<Kokkos::Serial>(subdivisions_x,
                                                        subdivisions_y,
                                                        young_modulus,
                                                        poisson_ratio,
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
                                                        active_load_cases,
                                                        minimum_stiffness_ratio,
                                                        minimum_density,
                                                        polynomial_degree,
                                                        domain, on_the_fly_filter,
                                                        checkpoint, beso_options,
                                                        domain_regions,
                                                        displacement_constraint,
                                                        report_maximum_von_mises_stress,
                                                        ks_stress_constraint,
                                                        worst_case_loads, objective_case,
                                                        second_ks_stress_constraint, oc_line_search, spectral_gradient, spectral_density_metric, spectral_quasi_newton);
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
    output << "iteration," << (result.has_displacement_objective ? "objective" : "compliance")
           << ",volume_fraction,max_design_change,material_interpolation,material_parameter,projection_beta,gray_fraction,beso_local_volume_multiplier_before_update,beso_local_volume_ks_violation,beso_local_volume_max_local_fraction,"
           << (result.has_displacement_magnitude_constraint ? "displacement_magnitude" : "displacement_projection")
           << ",displacement_constraint_residual,regularization_weight\n";
    output << std::setprecision(17);
    for (const auto &record : result.history)
      output << record.iteration << ',' << record.compliance << ','
             << record.volume_fraction << ',' << record.max_design_change << ','
             << record.material_interpolation << ',' << record.material_parameter
             << ',' << record.projection_beta << ',' << record.gray_fraction
             << ',' << record.beso_local_volume_multiplier_before_update
             << ',' << record.beso_local_volume_ks_violation
             << ',' << record.beso_local_volume_max_local_fraction
             << ',' << record.displacement_projection
             << ',' << record.displacement_constraint_residual
             << ',' << record.regularization_weight << '\n';
    if (!output)
      throw std::runtime_error("failed while writing optimization history CSV: " +
                               file_path);
  }

  void
  write_elasticity_linear_solve_history_csv(
    const ElasticityOptimizationResult &result,
    const std::string &file_path)
  {
    if (file_path.empty() || result.linear_solve_history.empty())
      throw std::invalid_argument(
        "CSV output path and linear solve history are required");
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error(
        "could not open linear solve history CSV: " + file_path);
    output << "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual,preconditioner_setup_seconds,preconditioner_apply_seconds\n";
    output << std::setprecision(17);
    for (const auto &record : result.linear_solve_history)
      output << record.evaluation << ',' << record.optimization_iteration << ','
             << record.phase << ',' << record.solve_role << ','
             << record.state_solve.iterations << ','
             << record.state_solve.relative_residual << ','
             << record.state_solve.preconditioner_setup_seconds << ','
             << record.state_solve.preconditioner_apply_seconds << '\n';
    if (!output)
      throw std::runtime_error(
        "failed while writing linear solve history CSV: " + file_path);
  }

  void
  write_elasticity_density_vtu(const unsigned int subdivisions_x,
                               const unsigned int subdivisions_y,
                               const std::vector<double> &physical_density,
                               const std::string &file_path,
                               const double domain_width)
  {
    write_elasticity_density_vtu(
      subdivisions_x, subdivisions_y, physical_density, file_path,
      DomainGeometry2D{0.0, 0.0, domain_width, 1.0});
  }

  void
  write_elasticity_density_vtu(const unsigned int subdivisions_x,
                               const unsigned int subdivisions_y,
                               const std::vector<double> &physical_density,
                               const std::string &file_path,
                               const DomainGeometry2D &domain)
  {
    using namespace dealii;
    if (subdivisions_x == 0 || subdivisions_y == 0 || file_path.empty() ||
        !domain.is_valid() ||
        physical_density.size() != subdivisions_x * subdivisions_y)
      throw std::invalid_argument("invalid density VTU output inputs");
    for (const double density : physical_density)
      if (!std::isfinite(density) || density < 0.0 || density > 1.0)
        throw std::invalid_argument("physical densities must be in [0, 1]");

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(triangulation,
                                               {subdivisions_x, subdivisions_y},
                                               Point<2>(domain.origin_x,
                                                        domain.origin_y),
                                               Point<2>(domain.x_max(),
                                                        domain.y_max()));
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
    const ElasticityLoadPatch2D &load_patch,
    const DomainGeometry2D &domain,
    const std::optional<ElasticityDisplacementProjectionConstraint2D> &
      displacement_constraint)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 || young_modulus <= 0.0 ||
        poisson_ratio <= -1.0 || poisson_ratio >= 0.5 || filter_radius < 0.0 ||
        design_density.size() != subdivisions_x * subdivisions_y)
      throw std::invalid_argument("invalid cantilever compliance evaluation inputs");
    if (!std::isfinite(load_patch.center_y) ||
        !std::isfinite(load_patch.width_y) ||
        !(load_patch.width_y > 0.0 && load_patch.width_y <= 1.0) ||
        load_patch.center_y - 0.5 * load_patch.width_y < 0.0 ||
        load_patch.center_y + 0.5 * load_patch.width_y > 1.0)
      throw std::invalid_argument("invalid 2D cantilever load patch");
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 2D cantilever domain geometry");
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
          load_patch,
          domain,
          displacement_constraint);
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
                                                           load_patch,
                                                           domain,
                                                           displacement_constraint);
  }

  ElasticityFixedDensityAnalysisResult
  analyze_elasticity_cantilever_fixed_density(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double young_modulus,
    const double poisson_ratio,
    const double vertical_traction,
    const std::vector<double> &physical_density,
    const double simp_penalty,
    const double minimum_stiffness_ratio,
    const LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const ElasticityLoadPatch2D &load_patch,
    const DomainGeometry2D &domain)
  {
    const std::size_t cell_count =
      static_cast<std::size_t>(subdivisions_x) * subdivisions_y;
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        physical_density.size() != cell_count ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) || !std::isfinite(vertical_traction) ||
        !(std::isfinite(simp_penalty) && simp_penalty > 0.0) ||
        !(std::isfinite(minimum_stiffness_ratio) &&
          minimum_stiffness_ratio > 0.0 && minimum_stiffness_ratio < 1.0) ||
        !domain.is_valid())
      throw std::invalid_argument(
        "invalid fixed-density cantilever analysis settings");
    for (const double density : physical_density)
      if (!(std::isfinite(density) && density >= 0.0 && density <= 1.0))
        throw std::invalid_argument(
          "fixed physical densities must be finite and in [0, 1]");

    const auto analysis = solve_density_cantilever(
      subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
      vertical_traction, simp_penalty, minimum_stiffness_ratio,
      physical_density, solver, solver_options,
      LinearOperatorRepresentation::assembled, MaterialInterpolation::simp,
      3.0, load_patch, 1, domain, {}, false, {}, false, 0.0);
    return {analysis.dofs, analysis.compliance,
            analysis.relative_free_residual, analysis.state_solve};
  }

  ElasticityKsStressResult evaluate_elasticity_cantilever_ks_maximum_von_mises(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double young_modulus,
    const double poisson_ratio,
    const double vertical_traction,
    const std::vector<double> &physical_density,
    const double ks_parameter,
    const LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const LinearOperatorRepresentation operator_representation,
    const double penalty,
    const double minimum_stiffness_ratio,
    const MaterialInterpolation material_interpolation,
    const double ramp_parameter,
    const ElasticityLoadPatch2D &load_patch,
    const unsigned int polynomial_degree,
    const DomainGeometry2D &domain)
  {
    const std::size_t cell_count =
      static_cast<std::size_t>(subdivisions_x) * subdivisions_y;
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        cell_count > std::numeric_limits<unsigned int>::max() ||
        physical_density.size() != cell_count ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) || !std::isfinite(vertical_traction) ||
        !(std::isfinite(ks_parameter) && ks_parameter > 0.0) ||
        !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(minimum_stiffness_ratio) &&
          minimum_stiffness_ratio > 0.0 && minimum_stiffness_ratio < 1.0) ||
        !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
        polynomial_degree < 1 || polynomial_degree > 2 ||
        operator_representation != LinearOperatorRepresentation::assembled ||
        !domain.is_valid())
      throw std::invalid_argument(
        "invalid KS maximum stress evaluation settings; assembled elasticity is required");
    for (const double rho : physical_density)
      if (!(std::isfinite(rho) && rho >= 0.0 && rho <= 1.0))
        throw std::invalid_argument(
          "physical densities for KS stress must be finite and in [0, 1]");

    const auto state = solve_density_cantilever(
      subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
      vertical_traction, penalty, minimum_stiffness_ratio, physical_density,
      solver, solver_options, operator_representation, material_interpolation,
      ramp_parameter, load_patch, polynomial_degree, domain, {}, false, {},
      false, ks_parameter);
    ElasticityKsStressResult result;
    result.value = state.ks_maximum_von_mises_stress;
    result.quadrature_sample_count = cell_count *
      static_cast<std::size_t>(polynomial_degree + 1) *
      (polynomial_degree + 1);
    result.physical_density_sensitivities =
      state.ks_von_mises_density_sensitivities;
    result.adjoint_solve = state.ks_von_mises_adjoint_solve;
    return result;
  }

  ElasticityComplianceResult evaluate_elasticity_cantilever_compliance_multi(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double young_modulus,
    const double poisson_ratio,
    const std::vector<ElasticityLoadCase2D> &load_cases,
    const std::vector<double> &design_density,
    const double filter_radius,
    const bool use_cuda,
    const DomainGeometry2D &domain)
  {
    validate_elasticity_load_cases(load_cases);
    if (std::any_of(load_cases.begin(), load_cases.end(),
                    [](const auto &load) { return load.faces.has_value(); }))
      throw std::invalid_argument("explicit support faces require the native optimization path");
    const std::size_t n_cells =
      static_cast<std::size_t>(subdivisions_x) * subdivisions_y;
    ElasticityComplianceResult aggregate;
    aggregate.design_sensitivities.assign(n_cells, 0.0);
    for (const auto &load_case : load_cases)
      {
        const auto response = evaluate_elasticity_cantilever_compliance(
          subdivisions_x, subdivisions_y, young_modulus, poisson_ratio,
          load_case.vertical_traction, design_density, filter_radius, use_cuda,
          load_case.patch, domain);
        aggregate.compliance += load_case.weight * response.compliance;
        for (std::size_t i = 0; i < n_cells; ++i)
          aggregate.design_sensitivities[i] +=
            load_case.weight * response.design_sensitivities[i];
      }
    return aggregate;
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
        !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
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
