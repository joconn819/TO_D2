#include "../Geometry/ConformalCutTriangulation2D.hpp"
#include "../Geometry/LevelSetEvolution2D.hpp"

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/cell_data.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace
{
  using namespace dealii;
  constexpr double pi = 3.14159265358979323846;
  constexpr double source = 4.0;

  void check_cut_cells()
  {
    using namespace topd2::geometry;
    for (const double negative : {-1.0, -2.0})
      {
        const SampledLevelSet2D field(0, 1, 0, 1, 2, 2,
                                     {negative, 1.5, 1.5, negative});
        const auto mesh = triangulate_cut_region_2d(field);
        const std::size_t expected = negative == -1.0 ? 2 : 4;
        if (mesh.triangles.size() != expected)
          throw std::runtime_error("incorrect saddle triangulation");
      }
    bool rejected = false;
    try
      {
        triangulate_cut_region_2d(SampledLevelSet2D(0, 1, 0, 1, 2, 2,
                                                    {-1, 1, 1, 0}));
      }
    catch (const std::invalid_argument &) { rejected = true; }
    if (!rejected) throw std::runtime_error("unresolved nodal contact accepted");
  }

  void run(const unsigned int nodes, const bool two_disks)
  {
    if (nodes < 17 || nodes > 513)
      throw std::invalid_argument("nodes must be in [17,513]");
    std::vector<double> samples;
    for (unsigned int j = 0; j < nodes; ++j)
      for (unsigned int i = 0; i < nodes; ++i)
        {
          const double x = -1.0 + 2.0*i/(nodes-1);
          const double y = -1.0 + 2.0*j/(nodes-1);
          const double phi = two_disks ?
            std::min(std::hypot(x+0.43,y-0.03)-0.29,
                     std::hypot(x-0.39,y+0.07)-0.34) :
            std::hypot(x-0.037,y+0.023)-0.72;
          samples.push_back(phi);
        }
    const topd2::geometry::SampledLevelSet2D initial(
      -1, 1, -1, 1, nodes, nodes, std::move(samples));
    const auto field = two_disks ? initial :
      topd2::geometry::seed_circular_void_2d(initial, {0.037,-0.023}, 0.21);
    const auto mesh = topd2::geometry::triangulate_cut_region_2d(field);

    // Check manifold edges, closed boundary loops and connected components.
    using Edge = std::pair<std::size_t,std::size_t>;
    std::map<Edge,unsigned int> edges;
    std::vector<std::vector<std::size_t>> adjacency(mesh.vertices.size());
    for (const auto &t : mesh.triangles)
      for (unsigned int k = 0; k < 3; ++k)
        {
          const auto a = t[k], b = t[(k+1)%3];
          ++edges[std::minmax(a,b)];
          adjacency[a].push_back(b);
          adjacency[b].push_back(a);
        }
    std::vector<unsigned int> boundary_degree(mesh.vertices.size());
    for (const auto &[edge, count] : edges)
      {
        if (count == 1)
          { ++boundary_degree[edge.first]; ++boundary_degree[edge.second]; }
        else if (count != 2)
          throw std::runtime_error("nonmanifold triangle edge");
      }
    for (const auto degree : boundary_degree)
      if (degree != 0 && degree != 2)
        throw std::runtime_error("open conformal boundary");
    std::vector<bool> visited(mesh.vertices.size());
    unsigned int components = 0;
    for (std::size_t i = 0; i < visited.size(); ++i)
      if (!visited[i])
        {
          ++components;
          std::vector<std::size_t> stack{i};
          visited[i] = true;
          while (!stack.empty())
            {
              const auto v = stack.back(); stack.pop_back();
              for (const auto w : adjacency[v])
                if (!visited[w]) { visited[w] = true; stack.push_back(w); }
            }
        }
    const long long euler = static_cast<long long>(mesh.vertices.size()) -
      static_cast<long long>(edges.size()) + static_cast<long long>(mesh.triangles.size());
    if (components != (two_disks ? 2u : 1u) || euler != (two_disks ? 2 : 0))
      throw std::runtime_error("incorrect conformal topology");

    std::vector<Point<2>> vertices;
    for (const auto p : mesh.vertices) vertices.emplace_back(p.x,p.y);
    std::vector<CellData<2>> cells;
    for (const auto &t : mesh.triangles)
      {
        CellData<2> cell(3);
        for (unsigned int k = 0; k < 3; ++k)
          cell.vertices[k] = static_cast<unsigned int>(t[k]);
        cells.push_back(cell);
      }
    Triangulation<2> triangulation;
    triangulation.create_triangulation(vertices, cells, SubCellData());
    FE_SimplexP<2> fe(1);
    DoFHandler<2> dofs(triangulation);
    dofs.distribute_dofs(fe);
    AffineConstraints<double> constraints;
    DoFTools::make_zero_boundary_constraints(dofs, constraints);
    constraints.close();
    DynamicSparsityPattern dsp(dofs.n_dofs());
    DoFTools::make_sparsity_pattern(dofs, dsp, constraints, false);
    SparsityPattern sparsity;
    sparsity.copy_from(dsp);
    SparseMatrix<double> matrix(sparsity);
    Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs());
    const QGaussSimplex<2> quadrature(2);
    FEValues<2> values(fe, quadrature, update_values | update_gradients | update_JxW_values);
    const unsigned int nd = fe.n_dofs_per_cell();
    FullMatrix<double> local(nd,nd);
    Vector<double> load(nd);
    std::vector<types::global_dof_index> indices(nd);
    double area = 0;
    for (const auto &cell : dofs.active_cell_iterators())
      {
        values.reinit(cell); local = 0; load = 0;
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          {
            const double w = values.JxW(q);
            area += w;
            for (unsigned int i = 0; i < nd; ++i)
              {
                load(i) += source * values.shape_value(i,q) * w;
                for (unsigned int j = 0; j < nd; ++j)
                  local(i,j) += values.shape_grad(i,q)*values.shape_grad(j,q)*w;
              }
          }
        cell->get_dof_indices(indices);
        constraints.distribute_local_to_global(local, load, indices, matrix, rhs);
      }
    SparseDirectUMFPACK solver;
    solver.initialize(matrix);
    solver.vmult(solution, rhs);
    Vector<double> residual(rhs.size());
    matrix.vmult(residual, solution);
    residual -= rhs;
    const double relative_residual = residual.l2_norm()/rhs.l2_norm();
    const double compliance = rhs*solution;
    const auto disk = [](const double r) { return source*source*pi*std::pow(r,4)/8; };
    const double exact = two_disks ? disk(0.29)+disk(0.34) :
      source*source*pi/8 * (std::pow(0.72,4)-std::pow(0.21,4) -
        std::pow(0.72*0.72-0.21*0.21,2)/std::log(0.72/0.21));
    const double exact_area = two_disks ? pi*(0.29*0.29+0.34*0.34) :
      pi*(0.72*0.72-0.21*0.21);
    const double error = std::abs(compliance-exact)/exact;
    std::cout << std::setprecision(12) << "nodes=" << nodes
              << " geometry=" << (two_disks ? "two_disks" : "annulus")
              << " components=" << components << " euler=" << euler
              << " triangles=" << mesh.triangles.size() << " area=" << area
              << " exact_area=" << exact_area << " compliance=" << compliance
              << " exact=" << exact << " relative_error=" << error
              << " residual=" << relative_residual << '\n';
    if (relative_residual > 1e-8 || std::abs(area-exact_area)/exact_area > 0.05 ||
        error > 0.10)
      throw std::runtime_error("conformal heat reference gate failed");
  }
}

int main(int argc, char **argv)
{
  try
    {
      const unsigned int nodes = argc > 1 ? std::stoul(argv[1]) : 65;
      check_cut_cells();
      run(nodes, false);
      run(nodes, true);
      return EXIT_SUCCESS;
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      return EXIT_FAILURE;
    }
}
