#pragma once

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>
#include <memory>
#include <vector>

namespace topd2
{
  // Single-rank Q1 operator on the imported quadrilateral mesh.
  class PortableElasticityGmsh
  {
  public:
    PortableElasticityGmsh(const dealii::DoFHandler<2> &dofs,
                           const dealii::AffineConstraints<double> &constraints,
                           double mu, double lambda);
    ~PortableElasticityGmsh();
    void set_stiffness(const std::vector<double> &active_cell_values);
    double solve(const dealii::Vector<double> &rhs, dealii::Vector<double> &solution,
                 double tolerance, unsigned int max_iterations, bool jacobi,
                 bool copy_solution = true);
    double state_work() const;
    std::vector<double> unit_energies() const;
  private:
    struct Impl;
    std::unique_ptr<Impl> impl;
  };
}
