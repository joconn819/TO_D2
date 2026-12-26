#include "ElasticityGmshDesignExport.hpp"
#include "PortableElasticityGmsh.hpp"

#include "Material.hpp"
#include "../Responses/ElasticityStress.hpp"
#include "../Design/DensityFilterFromPoints.hpp"
#include "../Optimizers/ConstrainedMovingAsymptotes.hpp"
#include "../Optimizers/MovingAsymptotes.hpp"
#include "../Solvers/LinearSolver.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/function_lib.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/fe/mapping_q1.h>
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
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace topd2
{
  namespace
  {
    using namespace dealii;

    struct GmshCellData
    {
      std::vector<types::global_dof_index> dofs;
      std::vector<double> unit_stiffness;
      std::vector<double> load;
      std::vector<std::vector<std::array<double, 3>>> stress_strain_shapes;
      double measure = 0.0;
      double young_modulus = 0.0;
      double poisson_ratio = 0.0;
    };

    VonMisesEvaluation plane_stress_principal(
      const std::array<double,3> &strain, const double young,
      const double nu, const PrincipalStress selection)
    {
      const double a = young/(1-nu*nu);
      const double xx = a*(strain[0]+nu*strain[1]);
      const double yy = a*(strain[1]+nu*strain[0]);
      const double xy = young/(1+nu)*strain[2];
      const auto principal = evaluate_principal_stress({{xx,yy,0,xy,0,0}}, selection);
      const auto &p = principal.projector;
      VonMisesEvaluation result;
      result.value = principal.value;
      result.strain_gradient = {{a*(p[0]+nu*p[1]), a*(p[1]+nu*p[0]),
                                 2*young/(1+nu)*p[3]}};
      result.young_modulus_gradient = result.value/young;
      return result;
    }

    template <typename ExecutionSpace>
    ElasticityGmshOptimizationResult
    optimize_gmsh_l_bracket(const ElasticityGmshOptimizationProblem &problem,
                           std::vector<double> *raw_design = nullptr,
                           const std::optional<PrincipalStress> principal = {},
                           const bool stress_objective = false,
                           const GmshDesignRoles &roles = {})
    {
      using MemorySpace = typename ExecutionSpace::memory_space;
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
            std::isfinite(problem.horizontal_resultant) &&
            std::hypot(problem.vertical_resultant, problem.horizontal_resultant) > 0.) ||
          !(std::isfinite(problem.volume_fraction) &&
            problem.volume_fraction > 0.0 &&
            problem.volume_fraction <= 1.0) ||
          !(std::isfinite(problem.filter_radius) &&
            problem.filter_radius >= 0.0) ||
          !(std::isfinite(problem.simp_penalty) &&
            problem.simp_penalty >= 1.0) ||
          !(std::isfinite(problem.minimum_stiffness_ratio) &&
            problem.minimum_stiffness_ratio > 0.0 &&
            problem.minimum_stiffness_ratio < 1.0) ||
          !(std::isfinite(problem.minimum_density) &&
            problem.minimum_density >= 0.0 &&
            problem.minimum_density < problem.volume_fraction) ||
          !(std::isfinite(problem.move_limit) &&
            problem.move_limit > 0.0 && problem.move_limit <= 1.0) ||
          !(std::isfinite(problem.change_tolerance) &&
            problem.change_tolerance >= 0.0 &&
            problem.change_tolerance < 1.0) ||
          !(std::isfinite(problem.stationarity_tolerance) &&
            problem.stationarity_tolerance >= 0.0 && problem.stationarity_tolerance < 1.0))
        throw std::invalid_argument(
          "invalid L-bracket optimization settings");
      if (problem.stress_constraint &&
          (!problem.plane_stress ||
           !(std::isfinite(problem.stress_constraint->upper_bound) &&
             (principal || problem.stress_constraint->upper_bound > 0) &&
             std::isfinite(problem.stress_constraint->scale) &&
             problem.stress_constraint->scale > 0 &&
             std::isfinite(problem.stress_constraint->ks_parameter) &&
             problem.stress_constraint->ks_parameter > 0)))
        throw std::invalid_argument("invalid L-bracket stress constraint");
      if (problem.secondary_displacement)
        {
          const auto &d = *problem.secondary_displacement;
          if (!problem.stress_constraint || stress_objective || principal ||
              problem.body_force || d.objective ||
              !std::isfinite(d.upper_bound) || !std::isfinite(d.scale) || d.scale <= 0. ||
              !std::isfinite(d.point[0]) || !std::isfinite(d.point[1]) ||
              !std::isfinite(d.direction[0]) || !std::isfinite(d.direction[1]) ||
              (!d.magnitude && std::abs(std::hypot(d.direction[0], d.direction[1])-1.) > 1e-10) ||
              !std::isfinite(problem.secondary_resultant[0]) ||
              !std::isfinite(problem.secondary_resultant[1]) ||
              std::hypot(problem.secondary_resultant[0], problem.secondary_resultant[1]) == 0.)
            throw std::invalid_argument("invalid independent Gmsh displacement load or constraint");
        }
      if (problem.body_force)
        {
          const auto &g = *problem.body_force;
          if (problem.stress_constraint || g.nx < 2 || g.ny < 2 ||
              g.nx > 4096 / g.ny || g.values.size() != g.nx * g.ny ||
              !(std::isfinite(g.lower[0]) && std::isfinite(g.lower[1]) &&
                std::isfinite(g.upper[0]) && std::isfinite(g.upper[1]) &&
                g.upper[0] > g.lower[0] && g.upper[1] > g.lower[1]) ||
              std::any_of(g.values.begin(), g.values.end(), [](const auto &v) {
                return !std::isfinite(v[0]) || !std::isfinite(v[1]);
              }))
            throw std::invalid_argument(
              "imported body force requires a finite bilinear grid of at most 4096 nodes without stress constraints");
        }
      if (!Kokkos::is_initialized())
        throw std::logic_error("Kokkos must be initialized before optimization");
      std::map<unsigned int, ElasticityGmshOptimizationProblem::Material> materials;
      for (const auto &material : problem.materials)
        if (material.physical_id == 0 ||
            !std::isfinite(material.young_modulus) || material.young_modulus <= 0 ||
            !std::isfinite(material.poisson_ratio) || material.poisson_ratio <= -1 ||
            material.poisson_ratio >= 0.5 ||
            !materials.emplace(material.physical_id, material).second)
          throw std::invalid_argument("invalid or duplicate Gmsh elastic material");
      if (problem.portable_matrix_free &&
          problem.solver != LinearSolverType::cg &&
          problem.solver != LinearSolverType::cg_jacobi)
        throw std::invalid_argument("portable Gmsh elasticity requires CG or CGJacobi");
      if (problem.portable_matrix_free &&
          !std::is_same_v<ExecutionSpace, Kokkos::DefaultExecutionSpace>)
        throw std::invalid_argument(
          "portable Gmsh elasticity requires the build's default execution space");

      Triangulation<2> triangulation;
      std::ifstream input(problem.mesh_file);
      if (!input)
        throw std::invalid_argument("could not open Gmsh mesh file: " +
                                    problem.mesh_file);
      GridIn<2> grid_in;
      grid_in.attach_triangulation(triangulation);
      grid_in.read_msh(input);
      const unsigned int n_cells = triangulation.n_active_cells();
      if (n_cells == 0)
        throw std::invalid_argument("Gmsh mesh contains no active cells");
      if (!problem.initial_design_active_cell_order.empty() &&
          problem.initial_design_active_cell_order.size() != n_cells)
        throw std::invalid_argument(
          "initial L-bracket design must match active-cell order");
      for (const double value : problem.initial_design_active_cell_order)
        if (!std::isfinite(value) || value < problem.minimum_density ||
            value > 1.0)
          throw std::invalid_argument(
            "initial L-bracket design density is outside its bounds");

      FE_Q<2> scalar_element(1);
      FESystem<2> finite_element(scalar_element, 2);
      DoFHandler<2> dof_handler(triangulation);
      dof_handler.distribute_dofs(finite_element);
      AffineConstraints<double> constraints;
      DoFTools::make_hanging_node_constraints(dof_handler, constraints);
      Functions::ZeroFunction<2> zero_displacement(2);
      VectorTools::interpolate_boundary_values(
        dof_handler, problem.clamp_boundary_physical_id,
        zero_displacement, constraints);
      constraints.close();

      const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
      const QGauss<2> quadrature(problem.body_force ? 3 : 2);
      const QGauss<1> face_quadrature(2);
      FEValues<2> fe_values(finite_element, quadrature,
                            update_gradients | update_JxW_values |
                            update_quadrature_points | update_values);
      FEFaceValues<2> face_values(finite_element, face_quadrature,
                                  update_values | update_JxW_values);
      const FEValuesExtractors::Vector displacement(0);
      const double mu = problem.young_modulus /
        (2.0 * (1.0 + problem.poisson_ratio));
      const double lambda = problem.plane_stress ?
        problem.young_modulus * problem.poisson_ratio /
          (1.0 - problem.poisson_ratio * problem.poisson_ratio) :
        problem.young_modulus * problem.poisson_ratio /
          ((1.0 + problem.poisson_ratio) *
           (1.0 - 2.0 * problem.poisson_ratio));

      std::vector<DomainRegionRole> role(n_cells, DomainRegionRole::design);
      std::set<unsigned int> assigned_groups;
      std::vector<GmshCellData> cells(n_cells);
      using Filter = DensityFilterFromPoints<ExecutionSpace, 2>;
      std::vector<typename Filter::Point> centers(n_cells);
      std::vector<double> measures(n_cells, 0.0);
      std::vector<unsigned char> seen(n_cells, 0);
      std::set<unsigned int> used_materials;
      std::vector<double> cell_mu(n_cells), cell_lambda(n_cells);
      double load_boundary_measure = 0.0;
      bool has_clamp = false;
      bool has_load = false;
      std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
      FullMatrix<double> unit_matrix(dofs_per_cell, dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          if (!cell->reference_cell().is_hyper_cube())
            throw std::invalid_argument(
              "L-bracket optimization currently requires quadrilateral cells");
          const unsigned int cell_index = cell->active_cell_index();
          if (cell_index >= n_cells || seen[cell_index])
            throw std::logic_error("Gmsh active-cell order is not unique/contiguous");
          seen[cell_index] = 1;
          if (!roles.empty())
            {
              const auto entry = roles.find(cell->material_id());
              if (entry == roles.end())
                throw std::invalid_argument("missing role for imported cell group");
              assigned_groups.insert(entry->first);
              role[cell_index] = entry->second;
            }
          const auto material = materials.find(cell->material_id());
          if (material != materials.end())
            used_materials.insert(material->first);
          const double young = material == materials.end() ?
            problem.young_modulus : material->second.young_modulus;
          const double nu = material == materials.end() ?
            problem.poisson_ratio : material->second.poisson_ratio;
          cells[cell_index].young_modulus = young;
          cells[cell_index].poisson_ratio = nu;
          const double mu_cell = young / (2.0 * (1.0 + nu));
          const double lambda_cell = problem.plane_stress ?
            young * nu / (1.0 - nu * nu) :
            young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
          cell_mu[cell_index] = mu_cell;
          cell_lambda[cell_index] = lambda_cell;
          cells[cell_index].measure = cell->measure();
          if (!(std::isfinite(cells[cell_index].measure) &&
                cells[cell_index].measure > 0.0))
            throw std::invalid_argument("Gmsh cells must have positive measure");
          measures[cell_index] = cells[cell_index].measure;
          centers[cell_index] = {{cell->center()[0], cell->center()[1]}};
          cells[cell_index].dofs.resize(dofs_per_cell);
          cell->get_dof_indices(cells[cell_index].dofs);
          unit_matrix = 0.0;
          fe_values.reinit(cell);
          if (problem.stress_constraint)
            for (unsigned int q = 0; q < quadrature.size(); ++q)
              {
                const auto point = fe_values.quadrature_point(q);
                const double x = point[0], y = point[1];
                if (y >= .9 || std::hypot(x-.4, y-.4) < .1 ||
                    std::hypot(x-.975, y-.4) < .1)
                  continue;
                std::vector<std::array<double, 3>> shapes(dofs_per_cell);
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  {
                    const auto strain =
                      fe_values[displacement].symmetric_gradient(i, q);
                    shapes[i] = {{strain[0][0], strain[1][1], strain[0][1]}};
                  }
                cells[cell_index].stress_strain_shapes.push_back(shapes);
              }
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
              for (unsigned int q = 0; q < quadrature.size(); ++q)
                {
                  const auto strain_i =
                    fe_values[displacement].symmetric_gradient(i, q);
                  const auto strain_j =
                    fe_values[displacement].symmetric_gradient(j, q);
                  unit_matrix(i, j) +=
                    (2.0 * mu_cell * scalar_product(strain_i, strain_j) +
                     lambda_cell * trace(strain_i) * trace(strain_j)) *
                    fe_values.JxW(q);
                }
          cells[cell_index].unit_stiffness.resize(
            static_cast<std::size_t>(dofs_per_cell) * dofs_per_cell);
          for (unsigned int i = 0; i < dofs_per_cell; ++i)
            for (unsigned int j = 0; j < dofs_per_cell; ++j)
              cells[cell_index].unit_stiffness[
                static_cast<std::size_t>(i) * dofs_per_cell + j] =
                unit_matrix(i, j);
          cells[cell_index].load.assign(dofs_per_cell, 0.0);
          if (problem.body_force)
            {
              const auto &grid = *problem.body_force;
              // A Q1 cell must lie inside a single interpolation patch.
              // Check the actual vertices, including native CLI inputs that
              // did not pass through the structured mesh inspector.
              for (unsigned int axis = 0; axis < 2; ++axis)
                {
                  const unsigned int intervals = (axis == 0 ? grid.nx : grid.ny) - 1;
                  double low = std::numeric_limits<double>::infinity();
                  double high = -low;
                  for (const auto vertex : cell->vertex_indices())
                    {
                      const double coordinate =
                        (cell->vertex(vertex)[axis] - grid.lower[axis]) /
                        (grid.upper[axis] - grid.lower[axis]) * intervals;
                      low = std::min(low, coordinate);
                      high = std::max(high, coordinate);
                    }
                  const double tolerance = 1e-12 * intervals;
                  if (low < -tolerance || high > intervals + tolerance)
                    throw std::invalid_argument("imported mesh extends outside body-force bounds");
                  if (std::floor(low + tolerance) + 1 < high - tolerance)
                    throw std::invalid_argument("body-force grid lines must align with imported mesh faces");
                }
              for (unsigned int q = 0; q < quadrature.size(); ++q)
                {
                  const auto point = fe_values.quadrature_point(q);
                  const auto force = grid.evaluate(point[0], point[1]);
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    cells[cell_index].load[i] +=
                      (force[0] * fe_values[displacement].value(i, q)[0] +
                       force[1] * fe_values[displacement].value(i, q)[1]) *
                      fe_values.JxW(q);
                }
            }
          for (const auto &face : cell->face_iterators())
            if (face->at_boundary())
              {
                if (role[cell_index] == DomainRegionRole::nondesign_void &&
                    (face->boundary_id() == problem.clamp_boundary_physical_id ||
                     face->boundary_id() == problem.load_boundary_physical_id))
                  throw std::invalid_argument("keep-out cells cannot carry a clamp or load");
                if (face->boundary_id() ==
                    problem.clamp_boundary_physical_id)
                  has_clamp = true;
                if (face->boundary_id() == problem.load_boundary_physical_id)
                  {
                    has_load = true;
                    face_values.reinit(cell, face);
                    for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                      load_boundary_measure += face_values.JxW(q);
                  }
              }
        }
      if (std::find(seen.begin(), seen.end(), 0) != seen.end())
        throw std::logic_error("Gmsh active-cell order has an index gap");
      if (used_materials.size() != materials.size())
        throw std::invalid_argument("Gmsh elastic material ID has no cells");
      if (!has_clamp || !has_load || !(load_boundary_measure > 0.0))
        throw std::invalid_argument(
          "Gmsh mesh must contain nonempty selected clamp and load boundaries");
      const double traction = problem.vertical_resultant / load_boundary_measure;
      double applied_vertical_resultant = 0.0;
      for (const auto &cell : dof_handler.active_cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() ==
              problem.load_boundary_physical_id)
            {
              face_values.reinit(cell, face);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                  for (unsigned int d = 0; d < 2; ++d)
                    cells[cell->active_cell_index()].load[i] +=
                      (d == 0 ? problem.horizontal_resultant / load_boundary_measure : traction) *
                      face_values[displacement].value(i, q)[d] * face_values.JxW(q);
              for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                applied_vertical_resultant += traction * face_values.JxW(q);
            }
      if (std::abs(applied_vertical_resultant - problem.vertical_resultant) >
          1e-12 * std::max(1.0, std::abs(problem.vertical_resultant)))
        throw std::runtime_error("integrated Gmsh load does not match resultant");

      // Assemble the independent traction and point response once. Both
      // states share the stiffness, and each adjoint uses its own state.
      Vector<double> secondary_rhs(dof_handler.n_dofs());
      std::array<Vector<double>, 2> point_shapes;
      if (problem.secondary_displacement)
        {
          for (const auto &cell : dof_handler.active_cell_iterators())
            for (const auto &face : cell->face_iterators())
              if (face->at_boundary() && face->boundary_id() == problem.load_boundary_physical_id)
                {
                  face_values.reinit(cell, face);
                  Vector<double> local(dofs_per_cell);
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                      for (unsigned int d = 0; d < 2; ++d)
                        local(i) += problem.secondary_resultant[d] / load_boundary_measure *
                          face_values[displacement].value(i, q)[d] * face_values.JxW(q);
                  cell->get_dof_indices(local_dof_indices);
                  constraints.distribute_local_to_global(local, local_dof_indices, secondary_rhs);
                }
          const MappingQ1<2> mapping;
          const auto &point = problem.secondary_displacement->point;
          const auto located = GridTools::find_active_cell_around_point(
            mapping, dof_handler, Point<2>(point[0], point[1]));
          const Quadrature<2> point_quadrature(located.second);
          FEValues<2> point_values(mapping, finite_element, point_quadrature, update_values);
          point_values.reinit(located.first);
          located.first->get_dof_indices(local_dof_indices);
          for (unsigned int d = 0; d < 2; ++d)
            {
              point_shapes[d].reinit(dof_handler.n_dofs());
              Vector<double> local(dofs_per_cell);
              for (unsigned int i = 0; i < dofs_per_cell; ++i)
                local(i) = point_values[displacement].value(i, 0)[d];
              constraints.distribute_local_to_global(local, local_dof_indices, point_shapes[d]);
            }
        }

      DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
      SparsityPattern sparsity;
      SparseMatrix<double> system_matrix;
      std::unique_ptr<PortableElasticityGmsh> portable;
      if (problem.portable_matrix_free)
        {
          portable = std::make_unique<PortableElasticityGmsh>(
            dof_handler, constraints, mu, lambda);
          portable->set_constitutive_coefficients(cell_mu, cell_lambda);
        }
      else
        {
          DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity,
                                          constraints, false);
          sparsity.copy_from(dynamic_sparsity);
          system_matrix.reinit(sparsity);
        }
      Vector<double> system_rhs(dof_handler.n_dofs());
      Vector<double> solution(dof_handler.n_dofs());
      Vector<double> local_rhs(dofs_per_cell);
      FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
      Vector<double> local_solution(dofs_per_cell);
      Vector<double> local_product(dofs_per_cell);

      Filter filter(centers, measures, problem.filter_radius);
      const double active_domain_measure =
        std::accumulate(measures.begin(), measures.end(), 0.0);
      if (!(std::isfinite(active_domain_measure) &&
            active_domain_measure > 0.0))
        throw std::invalid_argument("Gmsh active domain has invalid measure");
      if (assigned_groups.size() != roles.size())
        throw std::invalid_argument("unknown Gmsh cell group in role map");
      std::vector<unsigned int> variables;
      double design_measure = 0.;
      for (unsigned int i = 0; i < n_cells; ++i)
        if (role[i] == DomainRegionRole::design)
          {
            variables.push_back(i);
            design_measure += measures[i];
          }
      const unsigned int n_design = variables.size();
      if (!n_design)
        throw std::invalid_argument("Gmsh role map has no design cells");
      const bool passive = n_design != n_cells;
      using View = Kokkos::View<double *, MemorySpace>;
      View design("gmsh_l_design", n_design);
      View density("gmsh_l_density", n_cells);
      View physical_gradient("gmsh_l_physical_gradient", n_cells);
      View design_gradient("gmsh_l_design_gradient", n_design);
      View volume_gradient("gmsh_l_volume_gradient", n_design);
      View cell_measure("gmsh_l_cell_measure", n_cells);
      View updated("gmsh_l_updated", n_design);
      View full = passive ? View("gmsh_l_full_design", n_cells) : design;
      View scratch = passive ? View("gmsh_l_transpose", n_cells) : volume_gradient;
      Kokkos::View<unsigned int *, MemorySpace> indices("gmsh_l_indices", passive ? n_design : 0);
      auto host_indices = Kokkos::create_mirror_view(indices);
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_measure = Kokkos::create_mirror_view(cell_measure);
      auto host_full = Kokkos::create_mirror_view(full);
      std::vector<unsigned int> initial_order(n_cells);
      std::iota(initial_order.begin(), initial_order.end(), 0);
      if (problem.initial_design_structured_order)
        std::sort(initial_order.begin(), initial_order.end(), [&](unsigned int a, unsigned int b) {
          if (std::abs(centers[a][1] - centers[b][1]) > 1e-10)
            return centers[a][1] < centers[b][1];
          return centers[a][0] < centers[b][0];
        });
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          const auto c = initial_order[i];
          const double fixed = role[c] == DomainRegionRole::nondesign_solid ?
            1. : problem.minimum_density;
          host_full(c) = role[c] == DomainRegionRole::design ? problem.volume_fraction : fixed;
          if (!problem.initial_design_active_cell_order.empty())
            {
              const double value = problem.initial_design_active_cell_order[i];
              if (role[c] != DomainRegionRole::design && value != fixed)
                throw std::invalid_argument("initial design changes a fixed Gmsh cell");
              host_full(c) = value;
            }
          host_measure(c) = role[c] == DomainRegionRole::design ? measures[c] : 0.;
        }
      Kokkos::deep_copy(cell_measure, host_measure);
      // Only design rows contribute to filtered volume. Fixed columns
      // contribute a constant to the linear constraint used by MMA.
      filter.apply_transpose(cell_measure, scratch);
      const auto weights = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), scratch);
      double fixed_offset = 0.;
      auto host_volume_gradient = Kokkos::create_mirror_view(volume_gradient);
      for (unsigned int i = 0; i < n_cells; ++i)
        if (role[i] != DomainRegionRole::design)
          fixed_offset += weights(i) * host_full(i);
      double variable_weight = 0.;
      for (unsigned int j = 0; j < n_design; ++j)
        {
          const auto i = variables[j];
          if (passive) host_indices(j) = i;
          host_volume_gradient(j) = weights(i);
          variable_weight += weights(i);
        }
      const double maximum_volume = problem.volume_fraction * design_measure;
      if (fixed_offset + variable_weight * problem.minimum_density > maximum_volume + 1e-12)
        throw std::invalid_argument("fixed Gmsh cells make the filtered volume target infeasible");
      if (passive && problem.initial_design_active_cell_order.empty())
        {
          const double uniform = std::clamp((maximum_volume-fixed_offset)/variable_weight,
                                            problem.minimum_density, 1.);
          for (const auto i : variables) host_full(i) = uniform;
        }
      for (unsigned int j = 0; j < n_design; ++j)
        host_design(j) = host_full(variables[j]);
      Kokkos::deep_copy(full, host_full);
      Kokkos::deep_copy(design, host_design);
      Kokkos::deep_copy(volume_gradient, host_volume_gradient);
      if (passive) Kokkos::deep_copy(indices, host_indices);
      const auto transpose = [&]() {
        if (!passive)
          {
            filter.apply_transpose(physical_gradient, design_gradient);
            return;
          }
        Kokkos::parallel_for("gmsh_mask_gradient", Kokkos::RangePolicy<ExecutionSpace>(0, n_cells),
          KOKKOS_LAMBDA(const unsigned int i) {
            if (cell_measure(i) == 0.) physical_gradient(i) = 0.;
          });
        filter.apply_transpose(physical_gradient, scratch);
        Kokkos::parallel_for("gmsh_gather_gradient", Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
          KOKKOS_LAMBDA(const unsigned int j) { design_gradient(j) = scratch(indices(j)); });
      };
      MovingAsymptotes<ExecutionSpace> mma;
      ConstrainedMovingAsymptotes<ExecutionSpace> constrained_mma;

      struct Evaluation
      {
        double compliance = 0.0;
        double volume = 0.0;
        double residual = 0.0;
        double stress = 0.0;
        double displacement = 0.0;
        std::vector<double> physical_gradient;
        std::vector<double> stress_gradient;
        std::vector<double> displacement_gradient;
      };
      const double stiffness_floor = problem.minimum_stiffness_ratio;
      const auto evaluate = [&]() {
        Evaluation evaluation;
        if (passive)
          Kokkos::parallel_for("gmsh_scatter_design", Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
            KOKKOS_LAMBDA(const unsigned int j) { full(indices(j)) = design(j); });
        filter.apply_density(full, density, problem.minimum_density, 1.0);
        if (passive)
          Kokkos::parallel_for("gmsh_fix_density", Kokkos::RangePolicy<ExecutionSpace>(0, n_cells),
            KOKKOS_LAMBDA(const unsigned int i) {
              if (cell_measure(i) == 0.) density(i) = full(i);
            });
        const auto host_density = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), density);
        for (unsigned int i = 0; i < n_cells; ++i)
          evaluation.volume += host_density(i) * host_measure(i);

        if (!portable) system_matrix = 0.0;
        system_rhs = 0.0;
        std::vector<double> stiffness_values(portable ? n_cells : 0);
        for (unsigned int cell_index = 0; cell_index < n_cells; ++cell_index)
          {
            const double rho = host_density(cell_index);
            const double stiffness_factor = material_stiffness(
              rho, 1.0, stiffness_floor, problem.simp_penalty, 0.0,
              MaterialInterpolation::simp);
            for (unsigned int i = 0; i < dofs_per_cell; ++i)
              local_rhs(i) = cells[cell_index].load[i];
            if (portable)
              {
                stiffness_values[cell_index] = stiffness_factor;
                constraints.distribute_local_to_global(
                  local_rhs, cells[cell_index].dofs, system_rhs);
              }
            else
              {
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    cell_matrix(i, j) = stiffness_factor *
                      cells[cell_index].unit_stiffness[
                        static_cast<std::size_t>(i) * dofs_per_cell + j];
                constraints.distribute_local_to_global(
                  cell_matrix, local_rhs, cells[cell_index].dofs,
                  system_matrix, system_rhs);
              }
          }
        solution = 0.0;
        if (portable)
          {
            portable->set_stiffness(stiffness_values);
            evaluation.residual = portable->solve(system_rhs, solution,
              problem.solver_options.relative_tolerance,
              problem.solver_options.maximum_iterations,
              problem.solver == LinearSolverType::cg_jacobi,
              problem.stress_constraint.has_value());
          }
        else
          evaluation.residual = solve_linear_system(
            system_matrix, system_rhs, solution, problem.solver,
            problem.solver_options).relative_residual;
        if (!portable || problem.stress_constraint)
          constraints.distribute(solution);
        evaluation.compliance = portable ? portable->state_work() :
          system_rhs * solution;
        const auto portable_energy = portable ? portable->unit_energies() :
          std::vector<double>();
        evaluation.physical_gradient.assign(n_cells, 0.0);
        for (unsigned int cell_index = 0; cell_index < n_cells; ++cell_index)
          {
            double unit_energy = 0.;
            if (portable)
              unit_energy = portable_energy[cell_index];
            else
              {
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  local_solution(i) = solution(cells[cell_index].dofs[i]);
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  {
                    double value = 0.0;
                    for (unsigned int j = 0; j < dofs_per_cell; ++j)
                      value += cells[cell_index].unit_stiffness[
                        static_cast<std::size_t>(i) * dofs_per_cell + j] *
                        local_solution(j);
                    local_product(i) = value;
                  }
                unit_energy = local_solution * local_product;
              }
            const double derivative = material_stiffness_derivative(
              host_density(cell_index), 1.0, stiffness_floor,
              problem.simp_penalty, 0.0, MaterialInterpolation::simp);
            evaluation.physical_gradient[cell_index] =
              -derivative * unit_energy;
          }
        if (problem.stress_constraint)
          {
            std::vector<VonMisesEvaluation> samples;
            for (unsigned int c = 0; c < n_cells; ++c)
              {
                const double modulus = cells[c].young_modulus * material_stiffness(
                  host_density(c), 1., stiffness_floor, problem.simp_penalty,
                  0., MaterialInterpolation::simp);
                for (const auto &shapes : cells[c].stress_strain_shapes)
                  {
                    std::array<double, 3> strain{};
                    for (unsigned int i = 0; i < dofs_per_cell; ++i)
                      for (unsigned int a = 0; a < 3; ++a)
                        strain[a] += solution(cells[c].dofs[i]) * shapes[i][a];
                    auto sample = principal ?
                      plane_stress_principal(strain, modulus, cells[c].poisson_ratio, *principal) :
                      evaluate_plane_stress_von_mises(strain[0], strain[1], strain[2],
                                                     modulus, cells[c].poisson_ratio);
                    if (principal && *principal == PrincipalStress::minimum)
                      {
                        sample.value *= -1;
                        sample.young_modulus_gradient *= -1;
                        for (double &g : sample.strain_gradient) g *= -1;
                      }
                    samples.push_back(sample);
                  }
              }
            if (samples.empty())
              throw std::invalid_argument("L-bracket stress sampling region is empty");
            std::vector<double> values;
            values.reserve(samples.size());
            for (const auto &sample : samples)
              values.push_back(sample.value);
            const double parameter = problem.stress_constraint->ks_parameter;
            const auto ks = evaluate_ks_maximum_stress(values, parameter);
            evaluation.stress = ks.value;
            if (problem.stress_constraint->aggregation ==
                ElasticityKsStressAggregation::volume_normalized_log_mean_exp)
              evaluation.stress -=
                std::log(static_cast<double>(values.size())) / parameter;
            Vector<double> response_rhs(dof_handler.n_dofs());
            Vector<double> adjoint(dof_handler.n_dofs());
            std::size_t sample_index = 0;
            for (unsigned int c = 0; c < n_cells; ++c)
              {
                local_rhs = 0.;
                for (const auto &shapes : cells[c].stress_strain_shapes)
                  {
                    const auto &sample = samples[sample_index];
                    const double weight = ks.sample_partials[sample_index++];
                    for (unsigned int i = 0; i < dofs_per_cell; ++i)
                      for (unsigned int a = 0; a < 3; ++a)
                        local_rhs(i) += weight * sample.strain_gradient[a] *
                                        shapes[i][a];
                  }
                constraints.distribute_local_to_global(
                  local_rhs, cells[c].dofs, response_rhs);
              }
            auto adjoint_options = problem.solver_options;
            adjoint_options.use_initial_guess = false;
            if (portable)
              portable->solve(response_rhs, adjoint,
                adjoint_options.relative_tolerance,
                adjoint_options.maximum_iterations,
                problem.solver == LinearSolverType::cg_jacobi);
            else
              solve_linear_system(system_matrix, response_rhs, adjoint,
                                  problem.solver, adjoint_options);
            constraints.distribute(adjoint);
            evaluation.stress_gradient.assign(n_cells, 0.);
            sample_index = 0;
            for (unsigned int c = 0; c < n_cells; ++c)
              {
                const double derivative = material_stiffness_derivative(
                  host_density(c), 1., stiffness_floor, problem.simp_penalty,
                  0., MaterialInterpolation::simp);
                double direct = 0.;
                for (std::size_t q = 0; q < cells[c].stress_strain_shapes.size(); ++q)
                  {
                    direct += ks.sample_partials[sample_index] *
                              samples[sample_index].young_modulus_gradient *
                              cells[c].young_modulus * derivative;
                    ++sample_index;
                  }
                double contraction = 0.;
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    contraction += adjoint(cells[c].dofs[i]) *
                      cells[c].unit_stiffness[
                        static_cast<std::size_t>(i) * dofs_per_cell + j] *
                      solution(cells[c].dofs[j]);
                evaluation.stress_gradient[c] = direct - derivative * contraction;
              }
            if (principal && *principal == PrincipalStress::minimum)
              {
                evaluation.stress *= -1;
                for (double &g : evaluation.stress_gradient) g *= -1;
              }
          }
        if (problem.secondary_displacement)
          {
            const auto &spec = *problem.secondary_displacement;
            Vector<double> secondary_state(dof_handler.n_dofs());
            Vector<double> response_rhs(dof_handler.n_dofs());
            Vector<double> adjoint(dof_handler.n_dofs());
            auto solve_rhs = [&](const Vector<double> &rhs, Vector<double> &state) {
              if (rhs.l2_norm() == 0.)
                {
                  state = 0.;
                  return 0.;
                }
              if (portable)
                return portable->solve(rhs, state, problem.solver_options.relative_tolerance,
                  problem.solver_options.maximum_iterations, problem.solver == LinearSolverType::cg_jacobi);
              auto options = problem.solver_options;
              options.use_initial_guess = false;
              return solve_linear_system(system_matrix, rhs, state, problem.solver, options).relative_residual;
            };
            evaluation.residual = std::max(evaluation.residual,
              solve_rhs(secondary_rhs, secondary_state));
            constraints.distribute(secondary_state);
            const std::array<double, 2> components{{
              point_shapes[0] * secondary_state, point_shapes[1] * secondary_state}};
            std::array<double, 2> direction = spec.direction;
            if (spec.magnitude)
              {
                evaluation.displacement = std::hypot(components[0], components[1]);
                direction = evaluation.displacement > 0. ?
                  std::array<double, 2>{{components[0]/evaluation.displacement,
                                         components[1]/evaluation.displacement}} :
                  std::array<double, 2>{{0., 0.}};
              }
            else
              evaluation.displacement = direction[0]*components[0]+direction[1]*components[1];
            for (unsigned int d = 0; d < 2; ++d)
              response_rhs.add(direction[d], point_shapes[d]);
            evaluation.residual = std::max(evaluation.residual, solve_rhs(response_rhs, adjoint));
            constraints.distribute(adjoint);
            evaluation.displacement_gradient.resize(n_cells);
            for (unsigned int c = 0; c < n_cells; ++c)
              {
                double contraction = 0.;
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  for (unsigned int j = 0; j < dofs_per_cell; ++j)
                    contraction += adjoint(cells[c].dofs[i]) *
                      cells[c].unit_stiffness[static_cast<std::size_t>(i)*dofs_per_cell+j] *
                      secondary_state(cells[c].dofs[j]);
                evaluation.displacement_gradient[c] = -contraction *
                  material_stiffness_derivative(host_density(c), 1., stiffness_floor,
                    problem.simp_penalty, 0., MaterialInterpolation::simp);
              }
          }
        return evaluation;
      };

      ElasticityGmshOptimizationResult result;
      result.dofs = dof_handler.n_dofs();
      result.active_cells = n_cells;
      result.active_domain_measure = active_domain_measure;
      result.requested_vertical_resultant = problem.vertical_resultant;
      result.applied_vertical_resultant = applied_vertical_resultant;
      result.filter_neighbor_count = filter.neighbor_count();
      auto current = evaluate();
      const bool feasible_line_search = stress_objective || (problem.stress_constraint &&
        problem.stress_constraint->feasible_line_search);
      const double stress_sign = principal && *principal == PrincipalStress::minimum ? -1. : 1.;
      const auto stress_residual = [&](const double stress) {
        return stress_sign*(stress-problem.stress_constraint->upper_bound);
      };
      if (feasible_line_search &&
          (current.volume > maximum_volume + 1e-9 * design_measure ||
           (problem.secondary_displacement &&
            current.displacement > problem.secondary_displacement->upper_bound +
              1e-6 * problem.secondary_displacement->scale) ||
           (!stress_objective &&
            stress_residual(current.stress) > 1e-6 * problem.stress_constraint->scale)))
        throw std::invalid_argument(
          "L-bracket stress line search requires a feasible initial design");
      result.initial_compliance = current.compliance;
      result.initial_ks_von_mises_stress = current.stress;
      result.initial_displacement = current.displacement;
      const double objective_scale = stress_objective ?
        std::max(std::abs(current.stress), 1e-12) : 1.;
      std::ofstream line_search_trace;
      if (const char *path = std::getenv("TOPD2_GMSH_BRACKET_LINE_SEARCH_TRACE"))
        {
          line_search_trace.open(path);
          if (!line_search_trace)
            throw std::runtime_error("cannot open bracket line-search trace");
          line_search_trace << std::setprecision(17)
            << "iteration,attempt,step,change,compliance,volume,stress,accepted\n";
        }
      auto host_physical_gradient = Kokkos::create_mirror_view(
        physical_gradient);
      for (unsigned int i = 0; i < n_cells; ++i)
        host_physical_gradient(i) = stress_objective ?
          stress_sign * current.stress_gradient[i] / objective_scale :
          current.physical_gradient[i];
      Kokkos::deep_copy(physical_gradient, host_physical_gradient);
      transpose();
      const auto host_initial_objective_gradient =
        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),
                                             design_gradient);
      result.initial_design_objective_gradient.resize(n_cells);
      result.initial_design_volume_gradient.resize(n_cells);
      for (unsigned int j = 0; j < n_design; ++j)
        {
          result.initial_design_objective_gradient[variables[j]] = host_initial_objective_gradient(j);
          result.initial_design_volume_gradient[variables[j]] = host_volume_gradient(j);
        }
      if (problem.stress_constraint)
        {
          for (unsigned int i = 0; i < n_cells; ++i)
            host_physical_gradient(i) = current.stress_gradient[i];
          Kokkos::deep_copy(physical_gradient, host_physical_gradient);
          transpose();
          const auto gradient = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), design_gradient);
          result.initial_design_stress_gradient.resize(n_cells);
          for (unsigned int j = 0; j < n_design; ++j)
            result.initial_design_stress_gradient[variables[j]] = gradient(j);
        }
      if (problem.secondary_displacement)
        {
          for (unsigned int i = 0; i < n_cells; ++i)
            host_physical_gradient(i) = current.displacement_gradient[i];
          Kokkos::deep_copy(physical_gradient, host_physical_gradient);
          transpose();
          const auto gradient = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), design_gradient);
          result.initial_design_displacement_gradient.resize(n_cells);
          for (unsigned int j = 0; j < n_design; ++j)
            result.initial_design_displacement_gradient[variables[j]] = gradient(j);
        }
      auto record = [&](const unsigned int iteration,
                        const double change,
                        const Evaluation &evaluation) {
        result.history.push_back({iteration, evaluation.compliance,
          evaluation.volume / design_measure, change,
          evaluation.residual, evaluation.stress, evaluation.displacement});
      };
      const auto check_stationarity = [&]() {
        if (problem.stationarity_tolerance == 0.) return false;
        const auto host_design = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
        std::vector<double> raw(n_design), objective_gradient(n_design), volume_gradient_values(n_design);
        for (unsigned int i = 0; i < n_cells; ++i)
          host_physical_gradient(i) = stress_objective ?
            stress_sign * current.stress_gradient[i] / objective_scale : current.physical_gradient[i];
        Kokkos::deep_copy(physical_gradient, host_physical_gradient);
        transpose();
        const auto objective_values = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_gradient);
        for (unsigned int i = 0; i < n_design; ++i)
          {
            raw[i] = host_design(i);
            objective_gradient[i] = objective_values(i);
            volume_gradient_values[i] = host_volume_gradient(i) / design_measure;
          }
        std::vector<OriginalInequalityKKTConstraint> constraints{
          {current.volume / design_measure - problem.volume_fraction, std::move(volume_gradient_values)}};
        if (problem.stress_constraint && !stress_objective)
          {
            for (unsigned int i = 0; i < n_cells; ++i)
              host_physical_gradient(i) = stress_sign * current.stress_gradient[i] /
                problem.stress_constraint->scale;
            Kokkos::deep_copy(physical_gradient, host_physical_gradient);
            transpose();
            const auto stress_values = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_gradient);
            std::vector<double> stress_gradient(n_design);
            for (unsigned int i = 0; i < n_design; ++i) stress_gradient[i] = stress_values(i);
            constraints.push_back({stress_residual(current.stress) / problem.stress_constraint->scale,
                                   std::move(stress_gradient)});
          }
        if (problem.secondary_displacement)
          {
            for (unsigned int i = 0; i < n_cells; ++i)
              host_physical_gradient(i) = current.displacement_gradient[i] /
                problem.secondary_displacement->scale;
            Kokkos::deep_copy(physical_gradient, host_physical_gradient);
            transpose();
            const auto values = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_gradient);
            std::vector<double> gradient(n_design);
            for (unsigned int i = 0; i < n_design; ++i) gradient[i] = values(i);
            constraints.push_back({(current.displacement-problem.secondary_displacement->upper_bound) /
              problem.secondary_displacement->scale, std::move(gradient)});
          }
        result.kkt = estimate_original_inequality_kkt(objective_gradient, constraints, raw,
          problem.minimum_density, 1., 1e-8, problem.stationarity_tolerance);
        return result.kkt->converged;
      };
      record(0, 0.0, current);
      bool stationarity_reached = check_stationarity();
      if (stationarity_reached) result.stop_reason = "stationarity_tolerance";
      for (unsigned int iteration = 0;
           iteration < problem.maximum_iterations && !stationarity_reached; ++iteration)
        {
          host_physical_gradient = Kokkos::create_mirror_view(
            physical_gradient);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_physical_gradient(i) = stress_objective ?
              stress_sign * current.stress_gradient[i] / objective_scale :
              current.physical_gradient[i];
          Kokkos::deep_copy(physical_gradient, host_physical_gradient);
          transpose();
          if (stress_objective)
            {
              using GradientView = typename
                ConstrainedMovingAsymptotes<ExecutionSpace>::ConstraintGradientView;
              GradientView gradients("gmsh_l_volume_constraint", 1, n_design);
              auto host_gradients = Kokkos::create_mirror_view(gradients);
              for (unsigned int i = 0; i < n_design; ++i)
                host_gradients(0,i) = host_volume_gradient(i) / design_measure;
              Kokkos::deep_copy(gradients, host_gradients);
              constrained_mma.update(design, design_gradient, gradients,
                {(current.volume-maximum_volume)/design_measure}, updated,
                problem.move_limit, problem.minimum_density, 1.);
            }
          else if (problem.stress_constraint)
            {
              View objective_gradient("gmsh_l_objective_gradient", n_design);
              Kokkos::deep_copy(objective_gradient, design_gradient);
              for (unsigned int i = 0; i < n_cells; ++i)
                host_physical_gradient(i) = stress_sign * current.stress_gradient[i] /
                  problem.stress_constraint->scale;
              Kokkos::deep_copy(physical_gradient, host_physical_gradient);
              transpose();
              using GradientView = typename
                ConstrainedMovingAsymptotes<ExecutionSpace>::ConstraintGradientView;
              GradientView gradients("gmsh_l_constraint_gradients",
                                     problem.secondary_displacement ? 3 : 2, n_design);
              auto host_gradients = Kokkos::create_mirror_view(gradients);
              const auto stress = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_gradient);
              for (unsigned int i = 0; i < n_design; ++i)
                {
                  host_gradients(0, i) = host_volume_gradient(i);
                  host_gradients(1, i) = stress(i);
                }
              Kokkos::deep_copy(gradients, host_gradients);
              std::vector<double> values{
                current.volume - maximum_volume,
                stress_residual(current.stress) /
                  problem.stress_constraint->scale};
              if (problem.secondary_displacement)
                {
                  for (unsigned int i = 0; i < n_cells; ++i)
                    host_physical_gradient(i) = current.displacement_gradient[i] /
                      problem.secondary_displacement->scale;
                  Kokkos::deep_copy(physical_gradient, host_physical_gradient);
                  transpose();
                  const auto displacement_values = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), design_gradient);
                  for (unsigned int i = 0; i < n_design; ++i)
                    host_gradients(2, i) = displacement_values(i);
                  Kokkos::deep_copy(gradients, host_gradients);
                  values.push_back((current.displacement-problem.secondary_displacement->upper_bound) /
                    problem.secondary_displacement->scale);
                }
              constrained_mma.update(design, objective_gradient, gradients,
                                     values, updated, problem.move_limit,
                                     problem.minimum_density, 1.);
            }
          else
            mma.update(design, design_gradient, volume_gradient, updated,
                       maximum_volume - fixed_offset, problem.move_limit,
                       problem.minimum_density, 1.0);
          const auto host_old = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), design);
          const auto host_updated = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), updated);
          double maximum_change = 0.0;
          if (feasible_line_search)
            {
              // Preserve the old values because host mirrors may alias Serial
              // views. Evaluate the actual filtered constraints at each step.
              std::vector<double> old_values(n_design), proposed(n_design);
              for (unsigned int i = 0; i < n_design; ++i)
                {
                  old_values[i] = host_old(i);
                  proposed[i] = host_updated(i);
                }
              auto trial = Kokkos::create_mirror_view(design);
              double step = 1.0;
              bool accepted = false;
              for (unsigned int attempt = 0; attempt < 20; ++attempt)
                {
                  maximum_change = 0.0;
                  for (unsigned int i = 0; i < n_design; ++i)
                    {
                      trial(i) = std::clamp(
                        old_values[i] + step * (proposed[i] - old_values[i]),
                        problem.minimum_density, 1.0);
                    }
                  // The two-field filter makes volume affine in the raw design.
                  // Keep KKT-enabled trials inside the volume bound so repeated
                  // acceptance at the line-search tolerance cannot exhaust the
                  // feasible slack near a stationary design.
                  if (problem.stationarity_tolerance > 0.)
                    {
                      double trial_volume = fixed_offset;
                      for (unsigned int i = 0; i < n_design; ++i)
                        trial_volume += host_volume_gradient(i) * trial(i);
                      const double anchor_volume = fixed_offset +
                        variable_weight * problem.minimum_density;
                      const double target = maximum_volume - 1e-13 * design_measure;
                      if (trial_volume > target && target > anchor_volume)
                        {
                          const double fraction = (target - anchor_volume) /
                            (trial_volume - anchor_volume);
                          for (unsigned int i = 0; i < n_design; ++i)
                            trial(i) = problem.minimum_density + fraction *
                              (trial(i) - problem.minimum_density);
                        }
                    }
                  for (unsigned int i = 0; i < n_design; ++i)
                    {
                      maximum_change = std::max(maximum_change,
                        std::abs(trial(i) - old_values[i]));
                    }
                  Kokkos::deep_copy(design, trial);
                  auto candidate = evaluate();
                  const bool stress_acceptable = stress_objective ?
                    stress_sign*(candidate.stress-current.stress) <= 1e-10*objective_scale :
                    stress_residual(candidate.stress) <= 1e-6 * problem.stress_constraint->scale;
                  const bool candidate_accepted =
                    candidate.volume <= maximum_volume + 1e-9 * design_measure &&
                    stress_acceptable && (!problem.secondary_displacement ||
                      candidate.displacement <= problem.secondary_displacement->upper_bound +
                        1e-6 * problem.secondary_displacement->scale);
                  if (line_search_trace.is_open())
                    line_search_trace << iteration+1 << ',' << attempt << ',' << step << ','
                      << maximum_change << ',' << candidate.compliance << ',' << candidate.volume
                      << ',' << candidate.stress << ',' << candidate_accepted << '\n';
                  if (candidate_accepted)
                    {
                      current = std::move(candidate);
                      accepted = true;
                      break;
                    }
                  step *= .5;
                }
              if (!accepted)
                {
                  for (unsigned int i = 0; i < n_design; ++i)
                    trial(i) = old_values[i];
                  Kokkos::deep_copy(design, trial);
                  current = evaluate();
                  result.stop_reason = "feasible_step_not_found";
                  break;
                }
              if (step < 1.0)
                constrained_mma = ConstrainedMovingAsymptotes<ExecutionSpace>{};
            }
          else
            {
              for (unsigned int i = 0; i < n_design; ++i)
                maximum_change = std::max(maximum_change,
                  std::abs(host_updated(i) - host_old(i)));
              Kokkos::deep_copy(design, updated);
              current = evaluate();
            }
          record(iteration + 1, maximum_change, current);
          result.iterations = iteration + 1;
          stationarity_reached = check_stationarity();
          if (stationarity_reached)
            {
              result.stop_reason = "stationarity_tolerance";
              break;
            }
          if (problem.change_tolerance > 0.0 &&
              maximum_change <= problem.change_tolerance)
            {
              result.stop_reason = "change_tolerance";
              break;
            }
        }
      result.final_compliance = current.compliance;
      result.final_ks_von_mises_stress = current.stress;
      result.final_displacement = current.displacement;
      result.final_active_volume_fraction =
        current.volume / design_measure;
      result.relative_solve_residual = current.residual;
      const auto host_final_density = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), density);
      if (raw_design)
        {
          const auto host_final_design = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), full);
          raw_design->resize(n_cells);
          for (unsigned int i = 0; i < n_cells; ++i)
            (*raw_design)[i] = host_final_design(i);
        }
      result.final_density_active_cell_order.resize(n_cells);
      result.final_cell_centers_active_cell_order.resize(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          result.final_density_active_cell_order[i] = host_final_density(i);
          result.final_cell_centers_active_cell_order[i] =
            {{centers[i][0], centers[i][1]}};
        }
      return result;
    }
  }

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_regions(
    const ElasticityGmshOptimizationProblem &problem, const bool use_cuda,
    const GmshDesignRoles &roles, std::vector<double> *design,
    const std::optional<PrincipalStress> principal, const bool stress_objective)
  {
    if (roles.empty() || ((principal || stress_objective) && !problem.stress_constraint))
      throw std::invalid_argument("missing Gmsh region or stress settings");
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return optimize_gmsh_l_bracket<Kokkos::Cuda>(
          problem, design, principal, stress_objective, roles);
#else
        throw std::invalid_argument("CUDA Gmsh elasticity optimization unavailable");
#endif
      }
    return optimize_gmsh_l_bracket<Kokkos::Serial>(
      problem, design, principal, stress_objective, roles);
  }

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket(
    const ElasticityGmshOptimizationProblem &problem,
    const bool use_cuda)
  {
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return optimize_gmsh_l_bracket<Kokkos::Cuda>(problem);
#else
        throw std::invalid_argument(
          "CUDA Gmsh elasticity optimization requested but unavailable");
#endif
      }
    return optimize_gmsh_l_bracket<Kokkos::Serial>(problem);
  }

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket_with_design(
    const ElasticityGmshOptimizationProblem &problem,
    const bool use_cuda,
    std::vector<double> &design)
  {
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return optimize_gmsh_l_bracket<Kokkos::Cuda>(problem, &design);
#else
        throw std::invalid_argument(
          "CUDA Gmsh elasticity optimization requested but unavailable");
#endif
      }
    return optimize_gmsh_l_bracket<Kokkos::Serial>(problem, &design);
  }

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket_principal(
    const ElasticityGmshOptimizationProblem &problem, const bool use_cuda,
    const PrincipalStress selection, std::vector<double> *design)
  {
    if (!problem.stress_constraint)
      throw std::invalid_argument("principal stress requires a constraint");
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return optimize_gmsh_l_bracket<Kokkos::Cuda>(problem, design, selection);
#else
        throw std::invalid_argument("CUDA Gmsh elasticity optimization unavailable");
#endif
      }
    return optimize_gmsh_l_bracket<Kokkos::Serial>(problem, design, selection);
  }

  ElasticityGmshOptimizationResult optimize_elasticity_gmsh_l_bracket_stress_objective(
    const ElasticityGmshOptimizationProblem &problem, const bool use_cuda,
    const std::optional<PrincipalStress> selection, std::vector<double> *design)
  {
    if (!problem.stress_constraint)
      throw std::invalid_argument("stress objective requires stress response settings");
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return optimize_gmsh_l_bracket<Kokkos::Cuda>(problem, design, selection, true);
#else
        throw std::invalid_argument("CUDA Gmsh elasticity optimization unavailable");
#endif
      }
    return optimize_gmsh_l_bracket<Kokkos::Serial>(problem, design, selection, true);
  }
}
