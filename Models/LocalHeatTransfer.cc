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
#include <array>
#include <cmath>
#include <stdexcept>

namespace topd2
{
  LocalHeatTransferResult evaluate_local_heat_transfer(
    const std::string &policy, const std::vector<double> &design)
  {
    using namespace dealii;
    if (policy != "coarse" && policy != "local" && policy != "uniform" &&
        policy != "p" && policy != "hp")
      throw std::invalid_argument("unknown local heat refinement policy");
    std::array<int, 16> active_index;
    active_index.fill(-1);
    unsigned int active_count = 0;
    for (unsigned int j = 0; j < 4; ++j)
      for (unsigned int i = 0; i < 4; ++i)
        if (!((i == 0 && (j == 1 || j == 2)) || (i == 3 && j == 3)))
          active_index[j * 4 + i] = active_count++;
    if (design.size() != active_count)
      throw std::invalid_argument("local heat design size mismatch");
    for (const double x : design)
      if (!std::isfinite(x) || x < .001 || x > 1)
        throw std::invalid_argument("local heat design outside bounds");

    std::array<std::array<double, 13>, 13> filter{};
    std::array<unsigned int, 13> parents{};
    for (unsigned int p = 0; p < 16; ++p)
      if (active_index[p] >= 0)
        parents[active_index[p]] = p;
    for (unsigned int i = 0; i < active_count; ++i)
      {
        double sum = 0;
        for (unsigned int j = 0; j < active_count; ++j)
          {
            const double dx = (int(parents[i] % 4) - int(parents[j] % 4)) / 4.;
            const double dy = (int(parents[i] / 4) - int(parents[j] / 4)) / 4.;
            sum += filter[i][j] = std::max(0., .38 - std::hypot(dx, dy));
          }
        for (double &weight : filter[i])
          weight /= sum;
      }
    std::array<double, 13> rho{}, physical_gradient{};
    for (unsigned int i = 0; i < active_count; ++i)
      for (unsigned int j = 0; j < active_count; ++j)
        rho[i] += filter[i][j] * design[j];

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_cube(triangulation, 4, 0., 1.);
    if (policy == "uniform")
      triangulation.refine_global(1);
    else if (policy == "local" || policy == "hp")
      {
        for (const auto &cell : triangulation.active_cell_iterators())
          if (cell->center()[0] > .5 && cell->center()[1] > .5)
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
          (policy == "hp" && cell->center()[0] > .75 &&
           cell->center()[1] > .75))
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
    const auto parent = [](const auto &cell) {
      const auto c = cell->center();
      return std::min(3u, unsigned(c[1] * 4)) * 4 +
             std::min(3u, unsigned(c[0] * 4));
    };
    LocalHeatTransferResult result;
    result.analysis_cells = triangulation.n_active_cells();
    result.design_cells = active_count;
    result.hanging_nodes = hanging;
    result.degrees_of_freedom = dofs.n_dofs();
    result.q2_cells = q2_cells;
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const unsigned int p = parent(cell);
        const int index = active_index[p];
        const double r = index >= 0 ? rho[index] :
          ((p == 4 || p == 8) ? 1. : 0.);
        const double conductivity = .001 + .999 * r * r * r;
        if (index >= 0)
          result.volume += cell->measure() * r / (active_count / 16.);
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
              load(i) += fe.shape_value(i, q) * fe.JxW(q);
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
        physical_gradient[index] -= 3 * .999 * rho[index] * rho[index] * energy;
      }
    result.gradient.assign(active_count, 0.);
    for (unsigned int i = 0; i < active_count; ++i)
      for (unsigned int j = 0; j < active_count; ++j)
        result.gradient[j] += filter[i][j] * physical_gradient[i];
    return result;
  }
}
