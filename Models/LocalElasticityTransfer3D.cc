#include "LocalPatchIndicator.hpp"
#include "LocalElasticityTransfer3D.hpp"
#include "LocalRefinementIndicator.hpp"

#include <deal.II/base/function_lib.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/hp/fe_collection.h>
#include <deal.II/hp/fe_values.h>
#include <deal.II/hp/q_collection.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/vector_tools.h>

#include <cmath>
#include <stdexcept>

namespace topd2
{
  LocalElasticityTransferResult3D evaluate_local_elasticity_transfer(
    const LocalElasticityTransferProblem3D &problem, const std::string &policy,
    const std::vector<double> &design)
  {
    using namespace dealii;
    if (policy != "coarse" && policy != "local" && policy != "uniform" &&
        policy != "p" && policy != "hp" && policy != "adaptive" && policy != "adaptive_hp" && policy != "adaptive_patch" && policy != "patch_pilot" && policy != "fixed_patch")
      throw std::invalid_argument("unknown local elasticity refinement policy");
    if (!std::isfinite(problem.young_modulus) || !std::isfinite(problem.void_modulus) ||
        problem.void_modulus <= 0 || problem.young_modulus <= problem.void_modulus ||
        !std::isfinite(problem.poisson_ratio) || problem.poisson_ratio <= -1 ||
        problem.poisson_ratio >= .5 || !std::isfinite(problem.vertical_traction) ||
        problem.vertical_traction == 0 || (problem.bridge_support && problem.nx % 20 != 0))
      throw std::invalid_argument("invalid local elasticity material or load");
    if ((policy == "adaptive_patch" || policy == "fixed_patch" || policy == "patch_pilot") && problem.bridge_support)
      throw std::invalid_argument("patch indicator requires the standard cantilever support and load");
    const auto transfer = make_local_design_transfer(problem, design);
    const auto &rho = transfer.density;
    const double dx = transfer.dx, dy = transfer.dy, dz = transfer.dz;
    const auto parent = [&](const auto &cell) {
      const auto center = cell->center();
      return (std::min(problem.nz-1, unsigned(center[2]/dz)) * problem.ny +
              std::min(problem.ny-1, unsigned(center[1]/dy))) * problem.nx +
             std::min(problem.nx-1, unsigned(center[0]/dx));
    };
    std::vector<unsigned int> selected;
    std::vector<bool> refine(problem.nx*problem.ny*problem.nz, false);
    if (policy == "fixed_patch")
      {
        select_fixed_local_parents(problem.fixed_parents, refine);
        selected = problem.fixed_parents;
      }
    else if (policy == "adaptive" || policy == "adaptive_hp" || policy == "adaptive_patch")
      {
        const auto pilot = evaluate_local_elasticity_transfer(problem, policy == "adaptive_patch" ? "patch_pilot" : "coarse", design);
        selected = pilot.selected_parents;
        for (const auto p : selected)
          refine[p] = true;
      }
    // Promote the highest ranked half of the selected parents to Q2.
    std::vector<bool> promote(refine.size(), false);
    if (policy == "adaptive_hp")
      for (std::size_t i = 0; i < (selected.size()+1)/2; ++i)
        promote[selected[i]] = true;
    Triangulation<3> mesh;
    GridGenerator::subdivided_hyper_rectangle(mesh, {problem.nx, problem.ny, problem.nz},
      Point<3>(0, 0, 0), Point<3>(problem.width, problem.height, problem.depth));
    if (policy == "uniform")
      mesh.refine_global(1);
    else if (policy == "local" || policy == "hp" || (policy == "adaptive" || policy == "adaptive_hp" || policy == "adaptive_patch" || policy == "fixed_patch"))
      {
        for (const auto &cell : mesh.active_cell_iterators())
          if (((policy == "adaptive" || policy == "adaptive_hp" || policy == "adaptive_patch" || policy == "fixed_patch") && refine[parent(cell)]) ||
              ((policy != "adaptive" && policy != "adaptive_hp" && policy != "adaptive_patch" && policy != "fixed_patch") && cell->center()[0] > .5*problem.width &&
               cell->center()[1] > .5*problem.height && cell->center()[2] > .5*problem.depth))
            cell->set_refine_flag();
        mesh.execute_coarsening_and_refinement();
      }
    for (const auto &cell : mesh.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            if (problem.bridge_support)
              {
                const auto c = face->center();
                if (std::abs(c[2]) < 1e-12 &&
                    (c[0] < .05*problem.width || c[0] > .95*problem.width))
                  face->set_boundary_id(1);
                else if (std::abs(c[2]-problem.depth) < 1e-12)
                  face->set_boundary_id(2);
              }
            else if (std::abs(face->center()[0]) < 1e-12)
              face->set_boundary_id(1);
            else if (std::abs(face->center()[0]-problem.width) < 1e-12)
              face->set_boundary_id(2);
          }
    hp::FECollection<3> elements;
    elements.push_back(FESystem<3>(FE_Q<3>(1), 3));
    elements.push_back(FESystem<3>(FE_Q<3>(2), 3));
    DoFHandler<3> dofs(mesh);
    unsigned int q2_cells = 0;
    for (const auto &cell : dofs.active_cell_iterators())
      if ((policy == "adaptive_hp" && promote[parent(cell)]) || policy == "p" || (policy == "hp" && cell->center()[0] > .75*problem.width &&
                            cell->center()[1] > .75*problem.height &&
                            cell->center()[2] > .75*problem.depth))
        {
          cell->set_active_fe_index(1);
          ++q2_cells;
        }
    dofs.distribute_dofs(elements);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dofs, constraints);
    const unsigned int hanging = constraints.n_constraints();
    VectorTools::interpolate_boundary_values(
      dofs, 1, Functions::ZeroFunction<3>(3), constraints);
    constraints.close();
    DynamicSparsityPattern dynamic(dofs.n_dofs());
    DoFTools::make_sparsity_pattern(dofs, dynamic, constraints, false);
    SparsityPattern pattern;
    pattern.copy_from(dynamic);
    SparseMatrix<double> matrix(pattern);
    Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs()), residual(dofs.n_dofs());
    hp::QCollection<3> volume_quadrature;
    volume_quadrature.push_back(QGauss<3>(2));
    volume_quadrature.push_back(QGauss<3>(3));
    hp::QCollection<2> face_quadrature;
    face_quadrature.push_back(QGauss<2>(2));
    face_quadrature.push_back(QGauss<2>(3));
    hp::FEValues<3> hp_fe(elements, volume_quadrature,
      update_gradients | update_JxW_values);
    hp::FEFaceValues<3> hp_face(elements, face_quadrature,
      update_values | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double mu = 1 / (2*(1+problem.poisson_ratio));
    const double lambda = problem.poisson_ratio /
      ((1+problem.poisson_ratio)*(1-2*problem.poisson_ratio));
    LocalElasticityTransferResult3D result;
    result.analysis_cells = mesh.n_active_cells();
    result.design_cells = rho.size();
    result.hanging_nodes = hanging;
    result.degrees_of_freedom = dofs.n_dofs();
    result.q2_cells = q2_cells;
    result.physical_density.resize(problem.roles.size());
    for (unsigned int p = 0; p < problem.roles.size(); ++p)
      result.physical_density[p] = transfer.active_index[p] >= 0 ?
        rho[transfer.active_index[p]] : (problem.roles[p] == 1 ? 1. : 0.);
    for (const double value : rho)
      result.volume += value / rho.size();
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const unsigned int p = parent(cell);
        const int index = transfer.active_index[p];
        const double r = index >= 0 ? rho[index] : (problem.roles[p] == 1 ? 1. : 0.);
        const double young = problem.void_modulus +
          (problem.young_modulus-problem.void_modulus)*r*r*r;
        hp_fe.reinit(cell);
        const auto &fe = hp_fe.get_present_fe_values();
        const unsigned int n = cell->get_fe().n_dofs_per_cell();
        FullMatrix<double> local(n, n);
        Vector<double> load(n);
        std::vector<types::global_dof_index> indices(n);
        for (unsigned int q = 0; q < fe.n_quadrature_points; ++q)
          for (unsigned int i = 0; i < n; ++i)
            for (unsigned int j = 0; j < n; ++j)
              {
                const auto ei = fe[displacement].symmetric_gradient(i, q);
                const auto ej = fe[displacement].symmetric_gradient(j, q);
                local(i,j) += young * (2*mu*scalar_product(ei, ej) +
                  lambda*trace(ei)*trace(ej)) * fe.JxW(q);
              }
        for (unsigned int face = 0; face < GeometryInfo<3>::faces_per_cell; ++face)
          if (cell->face(face)->at_boundary() && cell->face(face)->boundary_id() == 2)
            {
              hp_face.reinit(cell, face);
              const auto &values = hp_face.get_present_fe_values();
              for (unsigned int q = 0; q < values.n_quadrature_points; ++q)
                {
                  result.loaded_area += values.JxW(q);
                  for (unsigned int i = 0; i < n; ++i)
                    load(i) += problem.vertical_traction *
                      values[displacement].value(i, q)[problem.bridge_support ? 2 : 1] * values.JxW(q);
                }
            }
        cell->get_dof_indices(indices);
        constraints.distribute_local_to_global(local, load, indices, matrix, rhs);
      }
    const double expected_area = problem.bridge_support ?
      problem.width*problem.height : problem.height*problem.depth;
    if (std::abs(result.loaded_area-expected_area) > 1e-10*expected_area)
      throw std::runtime_error("local elasticity load boundary coverage mismatch");
    result.vertical_resultant = result.loaded_area * problem.vertical_traction;
    SparseDirectUMFPACK solver;
    solver.initialize(matrix);
    solver.vmult(solution, rhs);
    matrix.vmult(residual, solution);
    residual -= rhs;
    result.free_residual = residual.l2_norm()/rhs.l2_norm();
    result.compliance = rhs * solution;
    constraints.distribute(solution);
    result.selected_parents = selected;
    if (policy == "coarse")
      {
        std::vector<std::array<std::array<double, 3>, 3>> stress(problem.nx*problem.ny*problem.nz);
        for (const auto &cell : dofs.active_cell_iterators())
          {
            const unsigned int p = parent(cell);
            const int index = transfer.active_index[p];
            const double r = index >= 0 ? rho[index] : (problem.roles[p] == 1 ? 1. : 0.);
            const double modulus = problem.void_modulus +
              (problem.young_modulus-problem.void_modulus)*r*r*r;
            std::vector<types::global_dof_index> indices(cell->get_fe().n_dofs_per_cell());
            cell->get_dof_indices(indices);
            hp_fe.reinit(cell);
            const auto &fe = hp_fe.get_present_fe_values();
            SymmetricTensor<2, 3> average;
            for (unsigned int q = 0; q < fe.n_quadrature_points; ++q)
              for (unsigned int i = 0; i < indices.size(); ++i)
                average += solution(indices[i])*fe[displacement].symmetric_gradient(i,q)*
                           fe.JxW(q)/cell->measure();
            SymmetricTensor<2, 3> sigma = 2*mu*average;
            for (unsigned int d = 0; d < 3; ++d)
              sigma[d][d] += lambda*trace(average);
            for (unsigned int d = 0; d < 3; ++d)
              for (unsigned int a = 0; a < 3; ++a)
                stress[p][d][a] = modulus*sigma[d][a];
          }
        result.selected_parents = select_traction_jump_parents<3>(
          {{problem.nx, problem.ny, problem.nz}}, {{dx, dy, dz}}, stress);
      }
    std::vector<double> physical_gradient(rho.size(), 0.);
    if (policy == "patch_pilot")
      {
        const unsigned int cells = problem.nx*problem.ny*problem.nz;
        std::vector<double> coefficient(cells);
        for (unsigned int p = 0; p < cells; ++p)
          {
            const int index = transfer.active_index[p];
            const double r = index >= 0 ? rho[index] : (problem.roles[p] == 1 ? 1. : 0.);
            coefficient[p] = problem.void_modulus + (problem.young_modulus-problem.void_modulus)*r*r*r;
          }
        const auto indicators = local_patch_indicators<3>(
          {{problem.nx, problem.ny, problem.nz}}, {{problem.width, problem.height, problem.depth}}, coefficient, dofs, solution,
          true, problem.vertical_traction, problem.poisson_ratio);
        result.patch_scores = indicators;
        result.selected_parents.resize(cells);
        std::iota(result.selected_parents.begin(), result.selected_parents.end(), 0u);
        std::stable_sort(result.selected_parents.begin(), result.selected_parents.end(),
          [&](unsigned int a, unsigned int b) { return indicators[a] > indicators[b]; });
        result.selected_parents.resize(std::max(1u, (cells + 7) / 8));
      }
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const int index = transfer.active_index[parent(cell)];
        if (index < 0)
          continue;
        const unsigned int n = cell->get_fe().n_dofs_per_cell();
        std::vector<types::global_dof_index> indices(n);
        cell->get_dof_indices(indices);
        hp_fe.reinit(cell);
        const auto &fe = hp_fe.get_present_fe_values();
        double energy = 0;
        for (unsigned int q = 0; q < fe.n_quadrature_points; ++q)
          {
            SymmetricTensor<2, 3> strain;
            for (unsigned int i = 0; i < n; ++i)
              strain += solution(indices[i])*fe[displacement].symmetric_gradient(i, q);
            energy += (2*mu*scalar_product(strain, strain) +
              lambda*trace(strain)*trace(strain))*fe.JxW(q);
          }
        physical_gradient[index] -= 3*(problem.young_modulus-problem.void_modulus) *
          rho[index]*rho[index]*energy;
      }
    result.gradient = transfer.transpose(physical_gradient);
    result.volume_gradient = transfer.volume_gradient;
    return result;
  }
}
