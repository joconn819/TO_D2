#pragma once

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/vector.h>
#include <memory>
#include <vector>

namespace topd2
{
  // Single-rank Q1 elasticity on a quadrilateral or hexahedral mesh.
  template <int dim>
  class PortableElasticityQ1
  {
  public:
    PortableElasticityQ1(const dealii::DoFHandler<dim> &dofs,
                         const dealii::AffineConstraints<double> &constraints,
                         double mu, double lambda);
    ~PortableElasticityQ1();
    void set_stiffness(const std::vector<double> &active_cell_values);
    void set_constitutive_coefficients(const std::vector<double> &active_cell_mu,
                                       const std::vector<double> &active_cell_lambda);
    double solve(const dealii::Vector<double> &rhs, dealii::Vector<double> &solution,
                 double tolerance, unsigned int max_iterations, bool jacobi,
                 bool copy_solution = true);
    // Save quadrature strains before solving an adjoint, then contract them
    // with the current state on the execution space.
    void save_state_strains();
    std::vector<double> cross_energies() const;
    // Mode 0 selects von Mises, 1 maximum principal, and 2 negated minimum principal.
    struct StressKS
    {
      double maximum, value;
      std::vector<double> weighted_cell_values;
    };
    StressKS stress_ks(const std::vector<double> &active_quadrature_mask,
                            double parameter, int mode = 0);
    void assemble_saved_stress_rhs();
    double solve_saved_rhs(double tolerance, unsigned int max_iterations, bool jacobi);
    double state_work() const;
    unsigned int last_iterations() const;
    std::vector<double> unit_energies() const;
  private:
  public:
    double solve_internal(const dealii::Vector<double> &rhs, dealii::Vector<double> &solution,
                          double tolerance, unsigned int max_iterations, bool jacobi,
                          bool copy_solution, bool device_rhs);
  private:
  private:
    struct Impl;
    std::unique_ptr<Impl> impl;
  };

  using PortableElasticityGmsh = PortableElasticityQ1<2>;
}
