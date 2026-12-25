#include "LocalPatchIndicator.hpp"
#include "LocalHeatTransfer3D.hpp"

#include <deal.II/base/function_lib.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>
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

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace topd2
{
  LocalHeatTransferResult3D evaluate_local_heat_transfer(
    const LocalHeatTransferProblem3D &problem, const std::string &policy,
    const std::vector<double> &design)
  {
    using namespace dealii;
    if (policy != "coarse" && policy != "local" && policy != "uniform" &&
        policy != "p" && policy != "hp" && policy != "adaptive" && policy != "adaptive_hp" &&
        policy != "adaptive_weighted" && policy != "adaptive_patch" && policy != "patch_pilot" && policy != "fixed_patch")
      throw std::invalid_argument("unknown local heat refinement policy");
    if (!std::isfinite(problem.conductivity) ||
        !std::isfinite(problem.void_conductivity) ||
        problem.void_conductivity <= 0 ||
        problem.conductivity <= problem.void_conductivity ||
        !std::isfinite(problem.source) || problem.source == 0)
      throw std::invalid_argument("invalid local heat problem");
    const auto transfer = make_local_design_transfer(problem, design);
    const auto &active_index = transfer.active_index;
    const auto &rho = transfer.density;
    const unsigned int cells = problem.nx * problem.ny * problem.nz;
    const unsigned int active_count = rho.size();
    const double dx_cell = transfer.dx, dy_cell = transfer.dy, dz_cell = transfer.dz;
    std::vector<double> physical_gradient(active_count, 0.);
    std::vector<unsigned int> selected;
    std::vector<bool> refine(cells, false);
    const bool adaptive = policy == "adaptive" || policy == "adaptive_hp" ||
                          policy == "adaptive_weighted" || policy == "adaptive_patch" || policy == "fixed_patch";
    if (policy == "fixed_patch")
      {
        select_fixed_local_parents(problem.fixed_parents, refine);
        selected = problem.fixed_parents;
      }
    else if (adaptive)
      {
        const auto pilot = evaluate_local_heat_transfer(problem, policy == "adaptive_patch" ? "patch_pilot" : "coarse", design);
        selected.resize(cells);
        for (unsigned int p = 0; p < cells; ++p)
          selected[p] = p;
        std::stable_sort(selected.begin(), selected.end(),
          [&](unsigned int a, unsigned int b) {
            const auto &indicators = (policy == "adaptive_weighted" || policy == "adaptive_patch") ?
              pilot.weighted_cell_indicators : pilot.cell_indicators;
            return indicators[a] > indicators[b];
          });
        selected.resize(std::max(1u, (cells + 7) / 8));
        for (const auto p : selected)
          refine[p] = true;
      }

    // Promote the highest ranked half of the selected parents to Q2.
    std::vector<bool> promote(refine.size(), false);
    if (policy == "adaptive_hp")
      for (std::size_t i = 0; i < (selected.size()+1)/2; ++i)
        promote[selected[i]] = true;
    const auto coarse_parent = [&](const auto &cell) {
      const auto c = cell->center();
      return (std::min(problem.nz-1, unsigned(c[2]/dz_cell))*problem.ny +
              std::min(problem.ny-1, unsigned(c[1]/dy_cell)))*problem.nx +
             std::min(problem.nx-1, unsigned(c[0]/dx_cell));
    };
    Triangulation<3> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation, {problem.nx, problem.ny, problem.nz}, Point<3>(0, 0, 0),
      Point<3>(problem.width, problem.height, problem.depth));
    if (policy == "uniform")
      triangulation.refine_global(1);
    else if (policy == "local" || policy == "hp" || adaptive)
      {
        for (const auto &cell : triangulation.active_cell_iterators())
          if ((!adaptive && cell->center()[0] > .5 * problem.width &&
               cell->center()[1] > .5 * problem.height &&
               cell->center()[2] > .5 * problem.depth) ||
              (adaptive &&
               refine[(std::min(problem.nz-1, unsigned(cell->center()[2]/dz_cell))*problem.ny +
                       std::min(problem.ny-1, unsigned(cell->center()[1]/dy_cell)))*problem.nx +
                       std::min(problem.nx-1, unsigned(cell->center()[0]/dx_cell))]))
            cell->set_refine_flag();
        triangulation.execute_coarsening_and_refinement();
      }
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary() && std::abs(face->center()[0]) < 1e-12)
          face->set_boundary_id(1);

    hp::FECollection<3> elements;
    elements.push_back(FE_Q<3>(1));
    elements.push_back(FE_Q<3>(2));
    DoFHandler<3> dofs(triangulation);
    unsigned int q2_cells = 0;
    for (const auto &cell : dofs.active_cell_iterators())
      if ((policy == "adaptive_hp" && promote[coarse_parent(cell)]) || policy == "p" ||
          (policy == "hp" && cell->center()[0] > .75 * problem.width &&
           cell->center()[1] > .75 * problem.height &&
           cell->center()[2] > .75 * problem.depth))
        {
          cell->set_active_fe_index(1);
          ++q2_cells;
        }
    dofs.distribute_dofs(elements);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dofs, constraints);
    const auto hanging = constraints.n_constraints();
    VectorTools::interpolate_boundary_values(
      dofs, 1, Functions::ZeroFunction<3>(), constraints);
    constraints.close();
    DynamicSparsityPattern dynamic(dofs.n_dofs());
    DoFTools::make_sparsity_pattern(dofs, dynamic, constraints, false);
    SparsityPattern pattern;
    pattern.copy_from(dynamic);
    SparseMatrix<double> matrix(pattern);
    Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs()), residual(dofs.n_dofs());
    hp::QCollection<3> quadratures;
    quadratures.push_back(QGauss<3>(2));
    quadratures.push_back(QGauss<3>(3));
    hp::FEValues<3> hp_fe(elements, quadratures,
                         update_values | update_gradients | update_JxW_values);
    const auto parent = [&](const auto &cell) {
      const auto c = cell->center();
      return (std::min(problem.nz - 1, unsigned(c[2] / dz_cell)) * problem.ny +
              std::min(problem.ny - 1, unsigned(c[1] / dy_cell))) * problem.nx +
             std::min(problem.nx - 1, unsigned(c[0] / dx_cell));
    };
    LocalHeatTransferResult3D result;
    result.physical_density.resize(cells);
    for (unsigned int p = 0; p < cells; ++p)
      result.physical_density[p] = active_index[p] >= 0 ?
        rho[active_index[p]] : (problem.roles[p] == 1 ? 1. : 0.);
    result.analysis_cells = triangulation.n_active_cells();
    result.design_cells = active_count;
    result.hanging_nodes = hanging;
    result.degrees_of_freedom = dofs.n_dofs();
    result.q2_cells = q2_cells;
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const unsigned int p = parent(cell);
        const int index = active_index[p];
        const double r = index >= 0 ? rho[index] : (problem.roles[p] == 1 ? 1. : 0.);
        const double conductivity = problem.void_conductivity +
          (problem.conductivity - problem.void_conductivity) * r * r * r;
        if (index >= 0)
          result.volume += cell->measure() * r / (active_count * dx_cell * dy_cell * dz_cell);
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() == 1)
            result.sink_area += face->measure();
        hp_fe.reinit(cell);
        const auto &fe = hp_fe.get_present_fe_values();
        const unsigned int nd = cell->get_fe().n_dofs_per_cell();
        FullMatrix<double> local(nd, nd);
        Vector<double> load(nd);
        std::vector<types::global_dof_index> indices(nd);
        for (unsigned int q = 0; q < fe.n_quadrature_points; ++q)
          for (unsigned int i = 0; i < nd; ++i)
            {
              load(i) += problem.source * fe.shape_value(i, q) * fe.JxW(q);
              for (unsigned int j = 0; j < nd; ++j)
                local(i, j) += conductivity *
                  (fe.shape_grad(i, q) * fe.shape_grad(j, q)) * fe.JxW(q);
            }
        cell->get_dof_indices(indices);
        constraints.distribute_local_to_global(local, load, indices, matrix, rhs);
      }
    SparseDirectUMFPACK direct;
    direct.initialize(matrix);
    direct.vmult(solution, rhs);
    matrix.vmult(residual, solution);
    residual -= rhs;
    result.free_residual = residual.l2_norm() / rhs.l2_norm();
    result.compliance = rhs * solution;
    constraints.distribute(solution);
    result.selected_parents = selected;
    if (policy == "coarse")
      {
        std::vector<std::array<double, 3>> flux(cells);
        for (const auto &cell : dofs.active_cell_iterators())
          {
            const unsigned int p = parent(cell);
            const int index = active_index[p];
            const double r = index >= 0 ? rho[index] : (problem.roles[p] == 1 ? 1. : 0.);
            const double k = problem.void_conductivity +
              (problem.conductivity-problem.void_conductivity)*r*r*r;
            std::vector<types::global_dof_index> indices(cell->get_fe().n_dofs_per_cell());
            cell->get_dof_indices(indices);
            hp_fe.reinit(cell);
            const auto &fe = hp_fe.get_present_fe_values();
            Tensor<1, 3> average;
            for (unsigned int q = 0; q < fe.n_quadrature_points; ++q)
              for (unsigned int i = 0; i < indices.size(); ++i)
                average += solution(indices[i])*fe.shape_grad(i,q)*fe.JxW(q)/cell->measure();
            for (unsigned int d = 0; d < 3; ++d)
              flux[p][d] = k*average[d];
          }
        result.cell_indicators.assign(cells, 0.);
        const double h = std::sqrt(dx_cell*dx_cell + dy_cell*dy_cell + dz_cell*dz_cell);
        const unsigned int plane = problem.nx*problem.ny;
        for (unsigned int k = 0; k < problem.nz; ++k)
          for (unsigned int j = 0; j < problem.ny; ++j)
            for (unsigned int i = 0; i < problem.nx; ++i)
              {
                const unsigned int p = k*plane+j*problem.nx+i;
                result.cell_indicators[p] += h*h*dx_cell*dy_cell*dz_cell*problem.source*problem.source;
                const auto add_face = [&](unsigned int neighbor, unsigned int axis, double area) {
                  const double jump = flux[p][axis]-flux[neighbor][axis];
                  const double term = .5*h*area*jump*jump;
                  result.cell_indicators[p] += term;
                  result.cell_indicators[neighbor] += term;
                };
                if (i+1 < problem.nx) add_face(p+1, 0, dy_cell*dz_cell);
                if (j+1 < problem.ny) add_face(p+problem.nx, 1, dx_cell*dz_cell);
                if (k+1 < problem.nz) add_face(p+plane, 2, dx_cell*dy_cell);
              }
        std::vector<double> conductivity(cells);
        result.weighted_cell_indicators.resize(cells);
        for (unsigned int p = 0; p < cells; ++p)
          {
            const int index = active_index[p];
            const double r = index >= 0 ? rho[index] : (problem.roles[p] == 1 ? 1. : 0.);
            conductivity[p] = problem.void_conductivity +
              (problem.conductivity-problem.void_conductivity)*r*r*r;
            result.weighted_cell_indicators[p] = h*h*dx_cell*dy_cell*dz_cell*
              problem.source*problem.source/conductivity[p];
          }
        for (unsigned int k = 0; k < problem.nz; ++k)
          for (unsigned int j = 0; j < problem.ny; ++j)
            for (unsigned int i = 0; i < problem.nx; ++i)
              {
                const unsigned int p = k*plane+j*problem.nx+i;
                const auto add_face = [&](unsigned int n, unsigned int axis, double area) {
                  const double jump = flux[p][axis]-flux[n][axis];
                  const double term = h*area*jump*jump/(conductivity[p]+conductivity[n]);
                  result.weighted_cell_indicators[p] += term;
                  result.weighted_cell_indicators[n] += term;
                };
                if (i+1 < problem.nx) add_face(p+1, 0, dy_cell*dz_cell);
                if (j+1 < problem.ny) add_face(p+problem.nx, 1, dx_cell*dz_cell);
                if (k+1 < problem.nz) add_face(p+plane, 2, dx_cell*dy_cell);
              }
      }
    if (policy == "patch_pilot")
      {
        const unsigned int cells = problem.nx*problem.ny*problem.nz;
        std::vector<double> coefficient(cells);
        for (unsigned int p = 0; p < cells; ++p)
          {
            const int index = transfer.active_index[p];
            const double r = index >= 0 ? rho[index] : (problem.roles[p] == 1 ? 1. : 0.);
            coefficient[p] = problem.void_conductivity + (problem.conductivity-problem.void_conductivity)*r*r*r;
          }
        const auto indicators = local_patch_indicators<3>(
          {{problem.nx, problem.ny, problem.nz}}, {{problem.width, problem.height, problem.depth}}, coefficient, dofs, solution,
          false, problem.source, .3);
        result.patch_scores = indicators;
        result.weighted_cell_indicators = indicators;
      }
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const int index = active_index[parent(cell)];
        if (index < 0)
          continue;
        const unsigned int nd = cell->get_fe().n_dofs_per_cell();
        std::vector<types::global_dof_index> indices(nd);
        cell->get_dof_indices(indices);
        hp_fe.reinit(cell);
        const auto &fe = hp_fe.get_present_fe_values();
        double energy = 0;
        for (unsigned int q = 0; q < fe.n_quadrature_points; ++q)
          {
            Tensor<1, 3> gradient;
            for (unsigned int i = 0; i < nd; ++i)
              gradient += solution(indices[i]) * fe.shape_grad(i, q);
            energy += (gradient * gradient) * fe.JxW(q);
          }
        physical_gradient[index] -= 3 *
          (problem.conductivity - problem.void_conductivity) *
          rho[index] * rho[index] * energy;
      }
    result.gradient = transfer.transpose(physical_gradient);
    result.volume_gradient = transfer.volume_gradient;
    return result;
  }
}
