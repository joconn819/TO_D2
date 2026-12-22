#include "ElasticityGmshSolidReanalysis.hpp"

#include "Material.hpp"
#include "PortableElasticityGmsh.hpp"
#include "../Responses/ElasticityStress.hpp"

#include <deal.II/base/function_lib.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace topd2
{
  ElasticityGmshSolidReanalysisResult
  solve_elasticity_gmsh_solid_mask(
    const ElasticityGmshSolidReanalysisProblem &problem)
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
        !(std::isfinite(problem.vertical_resultant) &&
          problem.vertical_resultant != 0.0))
      throw std::invalid_argument("invalid Gmsh solid reanalysis settings");
    if (problem.solver != LinearSolverType::sparse_direct &&
        problem.solver != LinearSolverType::cg &&
        problem.solver != LinearSolverType::cg_jacobi &&
        problem.solver != LinearSolverType::cg_ssor)
      throw std::invalid_argument(
        "Gmsh solid reanalysis supports direct, CG, CG-Jacobi, or CG-SSOR");
    if (problem.portable_matrix_free && problem.solver != LinearSolverType::cg &&
        problem.solver != LinearSolverType::cg_jacobi)
      throw std::invalid_argument("matrix-free solid reanalysis requires CG or CGJacobi");
    std::map<unsigned int, ElasticityGmshOptimizationProblem::Material> materials;
    for (const auto &material : problem.materials)
      if (material.physical_id == 0 ||
          !std::isfinite(material.young_modulus) || material.young_modulus <= 0 ||
          !std::isfinite(material.poisson_ratio) || material.poisson_ratio <= -1 ||
          material.poisson_ratio >= 0.5 ||
          !materials.emplace(material.physical_id, material).second)
        throw std::invalid_argument("invalid or duplicate Gmsh elastic material");

    Triangulation<2> triangulation;
    std::ifstream input(problem.mesh_file);
    if (!input)
      throw std::invalid_argument("could not open Gmsh mesh file: " +
                                  problem.mesh_file);
    GridIn<2> grid_in;
    grid_in.attach_triangulation(triangulation);
    grid_in.read_msh(input);
    const unsigned int n_cells = triangulation.n_active_cells();
    if (n_cells == 0 || problem.retained_active_cells.size() != n_cells)
      throw std::invalid_argument(
        "retained-cell mask must match the imported active-cell count");

    unsigned int retained_cells = 0;
    for (const unsigned char value : problem.retained_active_cells)
      {
        if (value > 1)
          throw std::invalid_argument(
            "Gmsh solid reanalysis mask must contain only 0 or 1");
        retained_cells += value;
      }
    if (retained_cells == 0)
      throw std::invalid_argument("Gmsh solid reanalysis mask is empty");

    FE_Q<2> scalar_element(1);
    FESystem<2> finite_element(scalar_element, 2);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    const QGauss<2> quadrature(2);
    const QGauss<1> face_quadrature(2);
    FEValues<2> fe_values(finite_element, quadrature,
                          update_gradients | update_JxW_values);
    FEFaceValues<2> face_values(finite_element, face_quadrature,
                                update_values | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const FEValuesExtractors::Scalar x_component(0);
    const FEValuesExtractors::Scalar y_component(1);

    struct CellData
    {
      std::vector<types::global_dof_index> dofs;
      std::vector<double> load;
    };
    std::vector<CellData> cells(n_cells);
    std::vector<unsigned int> dof_cell_use_count(dof_handler.n_dofs(), 0);
    std::vector<unsigned char> seen(n_cells, 0);
    std::vector<double> mu(n_cells), lambda(n_cells);
    FullMatrix<double> local_stiffness(dofs_per_cell, dofs_per_cell);
    std::set<unsigned int> used_materials;
    bool has_clamp = false;
    bool has_load = false;
    double load_boundary_measure = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        if (!cell->reference_cell().is_hyper_cube())
          throw std::invalid_argument(
            "Gmsh solid reanalysis requires quadrilateral cells");
        const unsigned int cell_index = cell->active_cell_index();
        if (cell_index >= n_cells || seen[cell_index])
          throw std::logic_error(
            "Gmsh active-cell order is not unique and contiguous");
        seen[cell_index] = 1;
        if (materials.count(cell->material_id()))
          used_materials.insert(cell->material_id());
        const bool retained = problem.retained_active_cells[cell_index] != 0;
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              const bool is_clamp = face->boundary_id() ==
                problem.clamp_boundary_physical_id;
              const bool is_load = face->boundary_id() ==
                problem.load_boundary_physical_id;
              has_clamp = has_clamp || is_clamp;
              has_load = has_load || is_load;
              if ((is_clamp || is_load) && !retained)
                throw std::invalid_argument(
                  "solid mask omits a named clamp or load boundary cell");
              if (retained && is_load)
                {
                  face_values.reinit(cell, face);
                  for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                    load_boundary_measure += face_values.JxW(q);
                }
            }
      }
    if (std::find(seen.begin(), seen.end(), 0) != seen.end())
      throw std::logic_error("Gmsh active-cell order contains an index gap");
    if (used_materials.size() != materials.size())
      throw std::invalid_argument("Gmsh elastic material ID has no cells");
    if (!has_clamp || !has_load || !(load_boundary_measure > 0.0))
      throw std::invalid_argument(
        "Gmsh mesh must contain nonempty selected clamp and load boundaries");

    // The complete load measure must be known before normalizing any face's
    // traction. A one-pass measure and assembly loop over-normalizes the first
    // load faces and makes results depend on active-cell ordering.
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        const unsigned int cell_index = cell->active_cell_index();
        const auto material = materials.find(cell->material_id());
        const double young = material == materials.end() ?
          problem.young_modulus : material->second.young_modulus;
        const double nu = material == materials.end() ?
          problem.poisson_ratio : material->second.poisson_ratio;
        mu[cell_index] = young / (2.0 * (1.0 + nu));
        lambda[cell_index] = problem.plane_stress ?
          young * nu / (1.0 - nu * nu) :
          young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        if (!problem.retained_active_cells[cell_index])
          continue;

        CellData &data = cells[cell_index];
        data.dofs.resize(dofs_per_cell);
        cell->get_dof_indices(data.dofs);
        for (const auto dof : data.dofs)
          ++dof_cell_use_count[dof];

        data.load.assign(dofs_per_cell, 0.0);
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() ==
              problem.load_boundary_physical_id)
            {
              face_values.reinit(cell, face);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                  data.load[i] +=
                    (problem.vertical_resultant / load_boundary_measure) *
                    face_values[displacement].value(i, q)[1] *
                    face_values.JxW(q);
            }
      }
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    const Functions::ZeroFunction<2> zero_displacement(2);
    std::map<types::global_dof_index, double> support_boundary_values;
    VectorTools::interpolate_boundary_values(
      dof_handler, problem.clamp_boundary_physical_id,
      zero_displacement, support_boundary_values);
    for (types::global_dof_index dof = 0;
         dof < dof_handler.n_dofs(); ++dof)
      if (dof_cell_use_count[dof] == 0 &&
          support_boundary_values.count(dof) == 0)
        constraints.add_line(dof);
    for (const auto &[dof, value] : support_boundary_values)
      {
        if (dof_cell_use_count[dof] == 0)
          throw std::invalid_argument(
            "selected support boundary contains an unused solid degree of freedom");
        if (!constraints.is_constrained(dof))
          constraints.add_line(dof);
        constraints.set_inhomogeneity(dof, value);
      }
    constraints.close();

    SparsityPattern sparsity;
    SparseMatrix<double> system_matrix;
    if (!problem.portable_matrix_free)
      {
        DynamicSparsityPattern pattern(dof_handler.n_dofs());
        DoFTools::make_sparsity_pattern(dof_handler, pattern, constraints, false);
        for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
          pattern.add(dof, dof);
        sparsity.copy_from(pattern);
        system_matrix.reinit(sparsity);
      }
    Vector<double> system_rhs(dof_handler.n_dofs());
    Vector<double> force_rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());
    Vector<double> local_rhs(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        const auto index = cell->active_cell_index();
        if (!problem.retained_active_cells[index])
          continue;
        const CellData &data = cells[index];
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          {
            local_rhs(i) = data.load[i];
            force_rhs(data.dofs[i]) += data.load[i];
          }
        if (problem.portable_matrix_free)
          {
            constraints.distribute_local_to_global(local_rhs, data.dofs, system_rhs);
            continue;
          }
        fe_values.reinit(cell);
        local_stiffness = 0.0;
        for (unsigned int i = 0; i < dofs_per_cell; ++i)
          for (unsigned int j = 0; j < dofs_per_cell; ++j)
            for (unsigned int q = 0; q < quadrature.size(); ++q)
              {
                const auto strain_i = fe_values[displacement].symmetric_gradient(i, q);
                const auto strain_j = fe_values[displacement].symmetric_gradient(j, q);
                local_stiffness(i, j) +=
                  (2.0 * mu[index] * scalar_product(strain_i, strain_j) +
                   lambda[index] * trace(strain_i) * trace(strain_j)) *
                  fe_values.JxW(q);
              }
        constraints.distribute_local_to_global(local_stiffness, local_rhs,
                                               data.dofs, system_matrix, system_rhs);
      }
    unsigned int solver_iterations = 0;
    if (problem.portable_matrix_free)
      {
        // Void cells carry exactly zero stiffness. Their unused nodes and
        // the clamped degrees of freedom are constrained to zero above.
        PortableElasticityGmsh op(dof_handler, constraints, mu.front(), lambda.front());
        op.set_constitutive_coefficients(mu, lambda);
        op.set_stiffness(std::vector<double>(problem.retained_active_cells.begin(),
                                             problem.retained_active_cells.end()));
        op.solve(system_rhs, solution, problem.solver_options.relative_tolerance,
                 problem.solver_options.maximum_iterations,
                 problem.solver == LinearSolverType::cg_jacobi);
        solver_iterations = op.last_iterations();
      }
    else
      {
        for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
          if (dof_cell_use_count[dof] == 0)
            system_matrix.set(dof, dof, 1.0);
        solver_iterations = solve_linear_system(system_matrix, system_rhs, solution,
          problem.solver, problem.solver_options).iterations;
      }
    constraints.distribute(solution);

    const IndexSet y_dofs = DoFTools::extract_dofs(
      dof_handler, finite_element.component_mask(y_component));
    // The face traction is normalized by load_boundary_measure, so its
    // prescribed resultant is exactly the requested total force. Report that
    // physical load directly; summing nodal components depends on the FE
    // component ordering and is not a reliable resultant calculation here.
    const double applied_force = problem.vertical_resultant;

    // Recover unconstrained reactions from quadrature on the host, independently
    // of the solve operator. No per-cell stiffness matrices are retained.
    Vector<double> internal_residual(force_rhs);
    internal_residual *= -1.;
    std::vector<SymmetricTensor<2, 2>> sampled_strains(quadrature.size());
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        const auto index = cell->active_cell_index();
        if (!problem.retained_active_cells[index])
          continue;
        fe_values.reinit(cell);
        fe_values[displacement].get_function_symmetric_gradients(solution, sampled_strains);
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            {
              const auto test = fe_values[displacement].symmetric_gradient(i, q);
              internal_residual(cells[index].dofs[i]) +=
                (2. * mu[index] * scalar_product(test, sampled_strains[q]) +
                 lambda[index] * trace(test) * trace(sampled_strains[q])) *
                fe_values.JxW(q);
            }
      }

    const IndexSet x_dofs = DoFTools::extract_dofs(
      dof_handler, finite_element.component_mask(x_component));
    std::vector<Point<2>> support_points(dof_handler.n_dofs());
    MappingQ1<2> mapping;
    DoFTools::map_dofs_to_support_points(mapping, dof_handler, support_points);
    // Point has no ordering operator in deal.II; use coordinate arrays as
    // lexicographically ordered keys to pair vector components by node.
    std::map<std::array<double, 2>, std::array<double, 2>> nodal_displacement;
    double free_residual_squared = 0.0;
    for (types::global_dof_index dof = 0;
         dof < dof_handler.n_dofs(); ++dof)
      if (dof_cell_use_count[dof] != 0)
        {
          if (x_dofs.is_element(dof))
            nodal_displacement[std::array<double, 2>{{support_points[dof][0],
                                                       support_points[dof][1]}}][0] =
              solution(dof);
          else if (y_dofs.is_element(dof))
            nodal_displacement[std::array<double, 2>{{support_points[dof][0],
                                                       support_points[dof][1]}}][1] =
              solution(dof);
          if (support_boundary_values.count(dof) == 0)
            free_residual_squared += internal_residual(dof) *
                                     internal_residual(dof);
        }

    double support_reaction = 0.0;
    for (const auto &[dof, value] : support_boundary_values)
      {
        (void)value;
        if (dof_cell_use_count[dof] != 0 && y_dofs.is_element(dof))
          support_reaction += internal_residual(dof);
      }
    double maximum_displacement = 0.0;
    for (const auto &[point, displacement_value] : nodal_displacement)
      {
        (void)point;
        maximum_displacement = std::max(
          maximum_displacement,
          std::hypot(displacement_value[0], displacement_value[1]));
      }

    double maximum_sampled_von_mises_stress = 0.0;
    unsigned int stress_sample_count = 0;
    for (const auto &cell : dof_handler.active_cell_iterators())
      if (problem.retained_active_cells[cell->active_cell_index()])
        {
          fe_values.reinit(cell);
          const auto material = materials.find(cell->material_id());
          const double young = material == materials.end() ?
            problem.young_modulus : material->second.young_modulus;
          const double nu = material == materials.end() ?
            problem.poisson_ratio : material->second.poisson_ratio;
          fe_values[displacement].get_function_symmetric_gradients(
            solution, sampled_strains);
          for (unsigned int q = 0; q < quadrature.size(); ++q)
            {
              const auto &strain = sampled_strains[q];
              const auto stress = problem.plane_stress ?
                evaluate_plane_stress_von_mises(
                  strain[0][0], strain[1][1], strain[0][1],
                  young, nu) :
                evaluate_plane_strain_von_mises(
                  strain[0][0], strain[1][1], strain[0][1],
                  young, nu);
              maximum_sampled_von_mises_stress = std::max(
                maximum_sampled_von_mises_stress, stress.value);
              ++stress_sample_count;
            }
        }

    ElasticityGmshSolidReanalysisResult result;
    result.dofs = dof_handler.n_dofs();
    result.solver_iterations = solver_iterations;
    result.retained_cells = retained_cells;
    result.compliance = force_rhs * solution;
    result.maximum_displacement = maximum_displacement;
    result.applied_vertical_force = applied_force;
    result.vertical_support_reaction = support_reaction;
    result.relative_free_residual = std::sqrt(free_residual_squared) /
      std::max(force_rhs.l2_norm(), 1e-30);
    result.relative_vertical_force_imbalance =
      std::abs(support_reaction + applied_force) /
      std::max(std::abs(applied_force), 1e-30);
    result.maximum_sampled_von_mises_stress =
      maximum_sampled_von_mises_stress;
    result.stress_sample_count = stress_sample_count;
    return result;
  }
}
