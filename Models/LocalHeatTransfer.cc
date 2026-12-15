#include "LocalHeatTransfer.hpp"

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
#include <cmath>
#include <stdexcept>
#include <utility>

namespace topd2
{
  LocalHeatTransferResult evaluate_local_heat_transfer(
    const std::string &policy, const std::vector<double> &design)
  {
    LocalHeatTransferProblem problem;
    problem.roles.assign(16, 0);
    problem.roles[4] = problem.roles[8] = 1;
    problem.roles[15] = -1;
    return evaluate_local_heat_transfer(problem, policy, design);
  }

  LocalHeatTransferResult evaluate_local_heat_transfer(
    const LocalHeatTransferProblem &problem, const std::string &policy,
    const std::vector<double> &design)
  {
    using namespace dealii;
    if (policy != "coarse" && policy != "local" && policy != "uniform" &&
        policy != "p" && policy != "hp")
      throw std::invalid_argument("unknown local heat refinement policy");
    if (problem.nx == 0 || problem.ny == 0 ||
        static_cast<unsigned long long>(problem.nx) * problem.ny > 100000 ||
        !std::isfinite(problem.width) || problem.width <= 0 ||
        !std::isfinite(problem.height) || problem.height <= 0 ||
        !std::isfinite(problem.filter_radius) || problem.filter_radius <= 0 ||
        !std::isfinite(problem.conductivity) ||
        !std::isfinite(problem.void_conductivity) ||
        problem.void_conductivity <= 0 ||
        problem.conductivity <= problem.void_conductivity ||
        !std::isfinite(problem.source) || problem.source == 0)
      throw std::invalid_argument("invalid local heat problem");
    const unsigned int cells = problem.nx * problem.ny;
    if (problem.roles.size() != cells)
      throw std::invalid_argument("local heat role count mismatch");
    std::vector<int> active_index(cells, -1);
    std::vector<unsigned int> parents;
    unsigned int active_count = 0;
    for (unsigned int p = 0; p < cells; ++p)
      {
        if (problem.roles[p] < -1 || problem.roles[p] > 1)
          throw std::invalid_argument("invalid local heat role");
        if (problem.roles[p] == 0)
          {
            active_index[p] = active_count++;
            parents.push_back(p);
          }
      }
    if (!active_count)
      throw std::invalid_argument("local heat problem needs design cells");
    if (design.size() != active_count)
      throw std::invalid_argument("local heat design size mismatch");
    for (const double x : design)
      if (!std::isfinite(x) || x < .001 || x > 1)
        throw std::invalid_argument("local heat design outside bounds");

    using Weight = std::pair<unsigned int, double>;
    std::vector<std::vector<Weight>> filter(active_count);
    const double dx_cell = problem.width / problem.nx;
    const double dy_cell = problem.height / problem.ny;
    std::vector<double> rho(active_count, 0.), physical_gradient(active_count, 0.);
    for (unsigned int i = 0; i < active_count; ++i)
      {
        double sum = 0;
        const int x = parents[i] % problem.nx, y = parents[i] / problem.nx;
        const int rx = static_cast<int>(std::min<double>(problem.nx,
          std::ceil(problem.filter_radius / dx_cell)));
        const int ry = static_cast<int>(std::min<double>(problem.ny,
          std::ceil(problem.filter_radius / dy_cell)));
        for (int yy = std::max(0, y - ry); yy <= std::min(int(problem.ny)-1, y+ry); ++yy)
          for (int xx = std::max(0, x - rx); xx <= std::min(int(problem.nx)-1, x+rx); ++xx)
          {
            const int j = active_index[yy * problem.nx + xx];
            const double weight = problem.filter_radius -
              std::hypot((xx-x)*dx_cell, (yy-y)*dy_cell);
            if (j >= 0 && weight > 0)
              {
                filter[i].emplace_back(j, weight);
                sum += weight;
              }
          }
        for (auto &entry : filter[i])
          {
            entry.second /= sum;
            rho[i] += entry.second * design[entry.first];
          }
      }

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation, {problem.nx, problem.ny}, Point<2>(0, 0),
      Point<2>(problem.width, problem.height));
    if (policy == "uniform")
      triangulation.refine_global(1);
    else if (policy == "local" || policy == "hp")
      {
        for (const auto &cell : triangulation.active_cell_iterators())
          if (cell->center()[0] > .5 * problem.width &&
              cell->center()[1] > .5 * problem.height)
            cell->set_refine_flag();
        triangulation.execute_coarsening_and_refinement();
      }
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary() && std::abs(face->center()[0]) < 1e-12)
          face->set_boundary_id(1);

    hp::FECollection<2> elements;
    elements.push_back(FE_Q<2>(1));
    elements.push_back(FE_Q<2>(2));
    DoFHandler<2> dofs(triangulation);
    unsigned int q2_cells = 0;
    for (const auto &cell : dofs.active_cell_iterators())
      if (policy == "p" ||
          (policy == "hp" && cell->center()[0] > .75 * problem.width &&
           cell->center()[1] > .75 * problem.height))
        {
          cell->set_active_fe_index(1);
          ++q2_cells;
        }
    dofs.distribute_dofs(elements);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dofs, constraints);
    const auto hanging = constraints.n_constraints();
    VectorTools::interpolate_boundary_values(
      dofs, 1, Functions::ZeroFunction<2>(), constraints);
    constraints.close();
    DynamicSparsityPattern dynamic(dofs.n_dofs());
    DoFTools::make_sparsity_pattern(dofs, dynamic, constraints, false);
    SparsityPattern pattern;
    pattern.copy_from(dynamic);
    SparseMatrix<double> matrix(pattern);
    Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs()), residual(dofs.n_dofs());
    hp::QCollection<2> quadratures;
    quadratures.push_back(QGauss<2>(2));
    quadratures.push_back(QGauss<2>(3));
    hp::FEValues<2> hp_fe(elements, quadratures,
                         update_values | update_gradients | update_JxW_values);
    const auto parent = [&](const auto &cell) {
      const auto c = cell->center();
      return std::min(problem.ny - 1, unsigned(c[1] / dy_cell)) * problem.nx +
             std::min(problem.nx - 1, unsigned(c[0] / dx_cell));
    };
    LocalHeatTransferResult result;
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
          result.volume += cell->measure() * r / (active_count * dx_cell * dy_cell);
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() == 1)
            result.sink_length += face->measure();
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
            Tensor<1, 2> gradient;
            for (unsigned int i = 0; i < nd; ++i)
              gradient += solution(indices[i]) * fe.shape_grad(i, q);
            energy += (gradient * gradient) * fe.JxW(q);
          }
        physical_gradient[index] -= 3 *
          (problem.conductivity - problem.void_conductivity) *
          rho[index] * rho[index] * energy;
      }
    result.gradient.assign(active_count, 0.);
    result.volume_gradient.assign(active_count, 0.);
    for (unsigned int i = 0; i < active_count; ++i)
      for (const auto &entry : filter[i])
        {
          result.gradient[entry.first] += entry.second * physical_gradient[i];
          result.volume_gradient[entry.first] += entry.second / active_count;
        }
    return result;
  }
}
