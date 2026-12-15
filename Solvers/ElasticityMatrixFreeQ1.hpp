#pragma once

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>
#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/tools.h>

#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2
{
  // Q1 elasticity action with cellwise Young's modulus and homogeneous
  // Dirichlet constraints. Higher-order cases retain the general operator.
  template <int dim>
  class ElasticityMatrixFreeQ1
  {
  public:
    ElasticityMatrixFreeQ1(
      const dealii::DoFHandler<dim> &dofs,
      const dealii::AffineConstraints<double> &constraints,
      const dealii::Quadrature<dim> &quadrature,
      const std::vector<double> &young,
      const double poisson)
      : dofs_(dofs), constraints_(constraints), young_(young),
        lambda_(poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))),
        mu_(1.0 / (2.0 * (1.0 + poisson))), diagonal_(dofs.n_dofs())
    {
      if (dofs.get_fe().degree != 1 || quadrature.size() != (1u << dim) ||
          young.size() != dofs.get_triangulation().n_active_cells())
        throw std::invalid_argument("invalid Q1 elasticity operator inputs");
      for (dealii::types::global_dof_index i = 0; i < dofs.n_dofs(); ++i)
        if (constraints.is_constrained(i) &&
            (constraints.is_inhomogeneously_constrained(i) ||
             !constraints.get_constraint_entries(i)->empty()))
          throw std::invalid_argument("Q1 elasticity requires homogeneous Dirichlet constraints");
      typename dealii::MatrixFree<dim, double>::AdditionalData data(
        dealii::MatrixFree<dim, double>::AdditionalData::none, 0,
        dealii::update_gradients | dealii::update_JxW_values);
      matrix_free_.reinit(mapping_, dofs, constraints, quadrature, data);
      dealii::MatrixFreeTools::compute_diagonal(
        matrix_free_, diagonal_, &ElasticityMatrixFreeQ1::local_diagonal, this);
      for (dealii::types::global_dof_index i = 0; i < dofs.n_dofs(); ++i)
        if (constraints.is_constrained(i))
          diagonal_[i] = 1.0;
    }

    void vmult(dealii::Vector<double> &dst, const dealii::Vector<double> &src) const
    {
      if (dst.size() != dofs_.n_dofs() || src.size() != dofs_.n_dofs())
        throw std::invalid_argument("Q1 elasticity vector size mismatch");
      matrix_free_.cell_loop(&ElasticityMatrixFreeQ1::local_apply, this, dst, src, true);
      for (dealii::types::global_dof_index i = 0; i < dofs_.n_dofs(); ++i)
        if (constraints_.is_constrained(i))
          dst[i] = src[i];
    }

    const dealii::Vector<double> &diagonal() const { return diagonal_; }

  private:
    using Integrator = dealii::FEEvaluation<dim, 1, 2, dim, double>;

    void apply_local(Integrator &phi) const
    {
      using Number = dealii::VectorizedArray<double>;
      Number young = 0.0;
      const auto batch = phi.get_current_cell_index();
      for (unsigned int lane = 0;
           lane < matrix_free_.n_active_entries_per_cell_batch(batch); ++lane)
        young[lane] = young_[matrix_free_.get_cell_iterator(batch, lane)->active_cell_index()];
      phi.evaluate(dealii::EvaluationFlags::gradients);
      for (unsigned int q = 0; q < phi.n_q_points; ++q)
        {
          const auto strain = phi.get_symmetric_gradient(q);
          auto stress = strain * (2.0 * mu_ * young);
          const Number pressure = lambda_ * young * dealii::trace(strain);
          for (unsigned int d = 0; d < dim; ++d)
            stress[d][d] += pressure;
          phi.submit_symmetric_gradient(stress, q);
        }
      phi.integrate(dealii::EvaluationFlags::gradients);
    }

    void local_apply(const dealii::MatrixFree<dim, double> &,
                     dealii::Vector<double> &dst, const dealii::Vector<double> &src,
                     const std::pair<unsigned int, unsigned int> &range) const
    {
      Integrator phi(matrix_free_);
      for (unsigned int cell = range.first; cell < range.second; ++cell)
        {
          phi.reinit(cell);
          phi.read_dof_values(src);
          apply_local(phi);
          phi.distribute_local_to_global(dst);
        }
    }

    void local_diagonal(Integrator &phi) const { apply_local(phi); }

    const dealii::DoFHandler<dim> &dofs_;
    const dealii::AffineConstraints<double> &constraints_;
    const std::vector<double> &young_;
    double lambda_, mu_;
    dealii::MappingQ1<dim> mapping_;
    dealii::MatrixFree<dim, double> matrix_free_;
    dealii::Vector<double> diagonal_;
  };
}
