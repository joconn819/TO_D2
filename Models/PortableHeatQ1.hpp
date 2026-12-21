#pragma once

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>
#include <memory>
#include <vector>

namespace topd2
{
  // Single-rank scalar Q1 heat operator on a quadrilateral or hexahedral mesh.
  template <int dim>
  class PortableHeatQ1
  {
  public:
    PortableHeatQ1(const dealii::DoFHandler<dim> &dofs,
                   const dealii::AffineConstraints<double> &constraints);
    ~PortableHeatQ1();
    void set_conductivity(const std::vector<double> &active_cell_values);
    double solve(const dealii::Vector<double> &rhs, dealii::Vector<double> &solution,
                 double tolerance, unsigned int max_iterations, bool jacobi,
                 bool copy_solution = true);
    double state_work() const;
    unsigned int last_iterations() const;
    std::vector<double> unit_energies() const;
  private:
    struct Impl;
    std::unique_ptr<Impl> impl;
  };
}
