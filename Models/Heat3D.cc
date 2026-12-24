#include "Heat.hpp"
#include "PortableHeatQ1.hpp"

#include "../Design/DensityFilter3D.hpp"
#include "DesignMetrics.hpp"
#include "Material.hpp"
#include "../Optimizers/OptimizerUpdate.hpp"
#include "../Optimizers/ConstrainedMovingAsymptotes.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <queue>
#include <set>
#include <stdexcept>
#include <vector>

namespace topd2
{
  namespace
  {
    using namespace dealii;

    class HeatFunction3D : public Function<3>
    {
    public:
      explicit HeatFunction3D(const HeatScalarField3D &function)
        : function_(function)
      {}

      double value(const Point<3> &point,
                   const unsigned int = 0) const override
      {
        return function_(point);
      }

    private:
      const HeatScalarField3D &function_;
    };

    Point<3> box_corner(const DomainGeometry3D &domain, const double fraction)
    {
      return Point<3>(domain.position(0, fraction), domain.position(1, fraction),
                      domain.position(2, fraction));
    }

    unsigned int cube_boundary_id(const Point<3> &point)
    {
      constexpr double tolerance = 1e-12;
      if (std::abs(point[0]) < tolerance)
        return 0;
      if (std::abs(point[0] - 1.0) < tolerance)
        return 1;
      if (std::abs(point[1]) < tolerance)
        return 2;
      if (std::abs(point[1] - 1.0) < tolerance)
        return 3;
      if (std::abs(point[2]) < tolerance)
        return 4;
      if (std::abs(point[2] - 1.0) < tolerance)
        return 5;
      throw std::logic_error("unit-cube face has no boundary id");
    }

    std::vector<bool> selected_axis_cells(const unsigned int count,
                                          const double lower,
                                          const double upper)
    {
      std::vector<bool> selected(count, false);
      for (unsigned int i = 0; i < count; ++i)
        {
          const double center = (i + 0.5) / count;
          selected[i] = lower <= center && center <= upper;
        }
      if (std::none_of(selected.begin(), selected.end(),
                       [](const bool value) { return value; }))
        selected[std::min(count - 1, static_cast<unsigned int>(
          0.5 * (lower + upper) * count))] = true;
      return selected;
    }

    void configure_sink_patch_3d(HeatProblem3D &problem,
                                 const HeatSinkPatch3D &patch)
    {
      if (!(std::isfinite(patch.y_min) && std::isfinite(patch.y_max) &&
            std::isfinite(patch.z_min) && std::isfinite(patch.z_max) &&
            0.0 <= patch.y_min && patch.y_min < patch.y_max &&
            patch.y_max <= 1.0 && 0.0 <= patch.z_min &&
            patch.z_min < patch.z_max && patch.z_max <= 1.0))
        throw std::invalid_argument(
          "3D heat sink patch ranges must be ordered inside [0, 1]");
      const auto selected_y = selected_axis_cells(
        problem.subdivisions_y, patch.y_min, patch.y_max);
      const auto selected_z = selected_axis_cells(
        problem.subdivisions_z, patch.z_min, patch.z_max);
      problem.boundary_id_selector =
        [selected_y, selected_z](const Point<3> &point,
                                 const unsigned int geometric_id) {
          if (geometric_id != 0)
            return geometric_id;
          const auto y = std::min(selected_y.size() - 1,
            static_cast<std::size_t>(point[1] * selected_y.size()));
          const auto z = std::min(selected_z.size() - 1,
            static_cast<std::size_t>(point[2] * selected_z.size()));
          return selected_y[y] && selected_z[z] ? 6u : 0u;
        };
    }

    std::vector<HeatBoundaryCondition3D> sink_patch_boundaries_3d(
      const HeatBoundaryFluxes3D &fluxes = {})
    {
      std::vector<HeatBoundaryCondition3D> boundaries;
      for (unsigned int id = 0; id < 6; ++id)
        boundaries.push_back({id, HeatBoundaryType::insulated, {}});
      boundaries.push_back({6, HeatBoundaryType::dirichlet,
                            [](const Point<3> &) { return 0.0; }});
      for (const auto &[id, value] : fluxes)
        {
          if (id < 1 || id > 5 || !std::isfinite(value) || value == 0. ||
              boundaries[id].type != HeatBoundaryType::insulated)
            throw std::invalid_argument("3D heat fluxes require unique faces 1..5 and finite nonzero values");
          boundaries[id] = {id, HeatBoundaryType::flux,
                            [flux = value](const Point<3> &) { return flux; }};
        }
      return boundaries;
    }

    std::size_t checked_heat_cell_count_3d(const unsigned int nx,
                                           const unsigned int ny,
                                           const unsigned int nz)
    {
      if (nx == 0 || ny == 0 || nz == 0)
        throw std::invalid_argument("3D heat grid dimensions must be positive");
      const auto size_x = static_cast<std::size_t>(nx);
      const auto size_y = static_cast<std::size_t>(ny);
      const auto size_z = static_cast<std::size_t>(nz);
      const auto max_size = std::numeric_limits<std::size_t>::max();
      if (size_x > max_size / size_y ||
          size_x * size_y > max_size / size_z)
        throw std::invalid_argument("3D heat grid cell count overflows size_t");
      const std::size_t n_cells = size_x * size_y * size_z;
      if (n_cells > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("3D heat grid is too large");
      return n_cells;
    }

    class HeatMatrixFreeOperator3D
    {
    public:
      HeatMatrixFreeOperator3D(
        const DoFHandler<3> &dof_handler,
        const AffineConstraints<double> &constraints,
        const QGauss<3> &quadrature,
        const std::vector<double> &cell_conductivity,
        const double conductivity)
        : dof_handler_(dof_handler)
        , constraints_(constraints)
        , quadrature_(quadrature)
        , cell_conductivity_(cell_conductivity)
        , conductivity_(conductivity)
        , diagonal_(dof_handler.n_dofs())
      {
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            {
              if (constraints_.is_inhomogeneously_constrained(i) ||
                  !constraints_.get_constraint_entries(i)->empty())
                throw std::invalid_argument(
                  "3D matrix-free heat supports homogeneous Dirichlet constraints only");
              diagonal_[i] = 1.0;
            }

        FEValues<3> fe_values(dof_handler_.get_fe(),
                              quadrature_,
                              update_gradients | update_JxW_values);
        std::vector<types::global_dof_index> dof_indices(
          dof_handler_.get_fe().n_dofs_per_cell());
        for (const auto &cell : dof_handler_.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            const double local_conductivity = cell_conductivity_.empty() ?
              conductivity_ : cell_conductivity_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              if (!constraints_.is_constrained(dof_indices[i]))
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  diagonal_[dof_indices[i]] += local_conductivity *
                    fe_values.shape_grad(i, q) * fe_values.shape_grad(i, q) *
                    fe_values.JxW(q);
          }
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (destination.size() != dof_handler_.n_dofs() ||
            source.size() != dof_handler_.n_dofs())
          throw std::invalid_argument("3D matrix-free heat vector size mismatch");
        destination = 0.0;
        FEValues<3> fe_values(dof_handler_.get_fe(),
                              quadrature_,
                              update_gradients | update_JxW_values);
        const unsigned int dofs_per_cell =
          dof_handler_.get_fe().n_dofs_per_cell();
        Vector<double> local_source(dofs_per_cell);
        Vector<double> local_destination(dofs_per_cell);
        std::vector<types::global_dof_index> dof_indices(dofs_per_cell);
        for (const auto &cell : dof_handler_.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            const double local_conductivity = cell_conductivity_.empty() ?
              conductivity_ : cell_conductivity_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              local_source[i] = constraints_.is_constrained(dof_indices[i]) ?
                0.0 : source[dof_indices[i]];
            local_destination = 0.0;
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                Tensor<1, 3> gradient;
                for (const unsigned int j : fe_values.dof_indices())
                  gradient += local_source[j] * fe_values.shape_grad(j, q);
                for (const unsigned int i : fe_values.dof_indices())
                  local_destination[i] += local_conductivity *
                    (fe_values.shape_grad(i, q) * gradient) * fe_values.JxW(q);
              }
            for (const unsigned int i : fe_values.dof_indices())
              if (!constraints_.is_constrained(dof_indices[i]))
                destination[dof_indices[i]] += local_destination[i];
          }
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            destination[i] = source[i];
      }

      const Vector<double> &diagonal() const
      {
        return diagonal_;
      }

    private:
      const DoFHandler<3> &dof_handler_;
      const AffineConstraints<double> &constraints_;
      const QGauss<3> &quadrature_;
      const std::vector<double> &cell_conductivity_;
      double conductivity_;
      Vector<double> diagonal_;
    };
  }

  static HeatManufacturedResult solve_heat_3d_impl(const HeatProblem3D &problem,
                                                   const bool compute_boundary_flux)
  {
    using namespace dealii;
    const auto &domain = problem.domain;
    if (!domain.is_valid() || !(std::isfinite(problem.conductivity) && problem.conductivity > 0.0) ||
        !problem.source || problem.subdivisions_x == 0 ||
        problem.subdivisions_y == 0 || problem.subdivisions_z == 0 ||
        problem.polynomial_degree < 1 || problem.polynomial_degree > 2)
      throw std::invalid_argument("invalid 3D heat problem inputs");
    if (problem.polynomial_degree > 1 &&
        problem.operator_representation == LinearOperatorRepresentation::matrix_free_cpu)
      throw std::invalid_argument("Q2 3D heat does not support matrix_free_cpu");
    const bool use_portable = problem.operator_representation ==
      LinearOperatorRepresentation::matrix_free_portable;
    if (use_portable &&
        (problem.polynomial_degree != 1 ||
         (problem.linear_solver != LinearSolverType::cg &&
          problem.linear_solver != LinearSolverType::cg_jacobi) ||
         problem.linear_solver_options.preconditioner !=
           LinearPreconditionerType::automatic))
      throw std::invalid_argument(
        "portable 3D heat requires Q1, CG or CGJacobi, and automatic preconditioning");
    if (use_portable && !Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized for portable heat");
    const std::size_t n_cells = static_cast<std::size_t>(problem.subdivisions_x) *
      problem.subdivisions_y * problem.subdivisions_z;
    if (!problem.cell_conductivity.empty() &&
        problem.cell_conductivity.size() != n_cells)
      throw std::invalid_argument("3D heat conductivity field size mismatch");
    for (const double value : problem.cell_conductivity)
      if (!(std::isfinite(value) && value > 0.0))
        throw std::invalid_argument(
          "3D heat cell conductivities must be positive and finite");
    if (!problem.cell_sources.empty() && problem.cell_sources.size() != n_cells)
      throw std::invalid_argument("3D heat source field size mismatch");
    for (const double value : problem.cell_sources)
      if (!(std::isfinite(value) && value >= 0.0))
        throw std::invalid_argument("3D heat cell sources must be nonnegative and finite");
    const bool has_temperature_response =
      !problem.mean_temperature_region.name.empty();
    const bool use_ks_temperature_response = has_temperature_response &&
      problem.mean_temperature_region.response_type ==
        "ks_maximum_temperature";
    if (has_temperature_response)
      {
        const auto &region = problem.mean_temperature_region;
        if (region.response_type != "mean_temperature" &&
            region.response_type != "ks_maximum_temperature")
          throw std::invalid_argument(
            "unsupported 3D heat temperature response type");
        if (use_ks_temperature_response &&
            !(std::isfinite(region.ks_parameter) && region.ks_parameter > 0.0))
          throw std::invalid_argument(
            "3D KS maximum-temperature response requires a positive finite ks_parameter");
        if (!(std::isfinite(region.x_min) && std::isfinite(region.x_max) &&
              std::isfinite(region.y_min) && std::isfinite(region.y_max) &&
              std::isfinite(region.z_min) && std::isfinite(region.z_max) &&
              region.x_min >= 0.0 && region.x_max <= 1.0 &&
              region.y_min >= 0.0 && region.y_max <= 1.0 &&
              region.z_min >= 0.0 && region.z_max <= 1.0 &&
              region.x_min < region.x_max && region.y_min < region.y_max &&
              region.z_min < region.z_max))
          throw std::invalid_argument(
            "3D temperature-response region bounds must be inside the domain");
      }
    const auto point_in_response_region = [&](const Point<3> &physical) {
      const auto point = normalized_heat_point(physical, domain);
      const auto &region = problem.mean_temperature_region;
      return has_temperature_response &&
        point[0] >= region.x_min && point[0] <= region.x_max &&
        point[1] >= region.y_min && point[1] <= region.y_max &&
        point[2] >= region.z_min && point[2] <= region.z_max;
    };

    std::array<const HeatBoundaryCondition3D *, 7> boundaries{};
    bool has_dirichlet = false;
    for (const auto &condition : problem.boundaries)
      {
        if (condition.boundary_id >= boundaries.size() ||
            boundaries[condition.boundary_id] != nullptr)
          throw std::invalid_argument(
            "3D heat boundary ids must be unique values in [0, 6]");
        if (condition.type != HeatBoundaryType::insulated && !condition.value)
          throw std::invalid_argument(
            "3D heat Dirichlet and flux boundaries require a value field");
        has_dirichlet = has_dirichlet ||
          condition.type == HeatBoundaryType::dirichlet;
        boundaries[condition.boundary_id] = &condition;
      }
    for (unsigned int id = 0; id < 6; ++id)
      if (boundaries[id] == nullptr)
        throw std::invalid_argument("all six 3D heat boundary ids are required");
    if (problem.boundary_id_selector && boundaries[6] == nullptr)
      throw std::invalid_argument(
        "3D heat boundary selector requires boundary id 6");
    if (!has_dirichlet)
      throw std::invalid_argument("3D heat requires at least one Dirichlet face");

    Triangulation<3> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation,
      {problem.subdivisions_x, problem.subdivisions_y, problem.subdivisions_z},
      box_corner(domain, 0.), box_corner(domain, 1.));
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            const auto center = normalized_heat_point(face->center(), domain);
            const unsigned int geometric_id = cube_boundary_id(center);
            const unsigned int selected_id = problem.boundary_id_selector ?
              problem.boundary_id_selector(center, geometric_id) :
              geometric_id;
            if (selected_id >= boundaries.size() || boundaries[selected_id] == nullptr)
              throw std::invalid_argument(
                "3D heat boundary selector returned an undefined ID");
            face->set_boundary_id(selected_id);
          }

    FE_Q<3> finite_element(problem.polynomial_degree);
    DoFHandler<3> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    for (const auto *condition : boundaries)
      if (condition != nullptr &&
          condition->type == HeatBoundaryType::dirichlet)
        {
          HeatFunction3D boundary_value(condition->value);
          VectorTools::interpolate_boundary_values(dof_handler,
                                                   condition->boundary_id,
                                                   boundary_value,
                                                   constraints);
        }
    constraints.close();
    if (use_portable && constraints.has_inhomogeneities())
      throw std::invalid_argument("portable heat requires homogeneous Dirichlet data");

    std::unique_ptr<SparsityPattern> sparsity;
    std::unique_ptr<SparseMatrix<double>> matrix;
    if (problem.operator_representation ==
        LinearOperatorRepresentation::assembled)
      {
        DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
        DoFTools::make_sparsity_pattern(dof_handler,
                                        dynamic_sparsity,
                                        constraints,
                                        false);
        sparsity = std::make_unique<SparsityPattern>();
        sparsity->copy_from(dynamic_sparsity);
        matrix = std::make_unique<SparseMatrix<double>>(*sparsity);
      }
    else if (problem.operator_representation !=
               LinearOperatorRepresentation::matrix_free && !use_portable)
      throw std::invalid_argument("unsupported 3D heat operator representation");
    if (problem.operator_representation ==
          LinearOperatorRepresentation::matrix_free &&
        (problem.linear_solver == LinearSolverType::sparse_direct ||
         problem.linear_solver == LinearSolverType::cg_ssor))
      throw std::invalid_argument(
        "3D matrix-free heat requires CG or CG-Jacobi");
    Vector<double> solution(dof_handler.n_dofs());
    Vector<double> rhs(dof_handler.n_dofs());
    Vector<double> response_rhs(dof_handler.n_dofs());

    const QGauss<3> volume_quadrature(problem.polynomial_degree + 1);
    const QGauss<2> face_quadrature(problem.polynomial_degree + 1);
    FEValues<3> fe_values(finite_element,
                          volume_quadrature,
                          update_values | update_gradients |
                            update_quadrature_points | update_JxW_values);
    FEFaceValues<3> face_values(finite_element,
                                face_quadrature,
                                update_values | update_gradients |
                                  update_quadrature_points |
                                  update_normal_vectors | update_JxW_values);
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);
    Vector<double> cell_response_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> dof_indices(dofs_per_cell);
    HeatManufacturedResult result;
    double response_region_volume = 0.0;

    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        cell_response_rhs = 0.0;
        const double conductivity = problem.cell_conductivity.empty() ?
          problem.conductivity :
          problem.cell_conductivity[cell->active_cell_index()];
        for (const unsigned int q : fe_values.quadrature_point_indices())
          {
            const auto &point = fe_values.quadrature_point(q);
            const double source = problem.cell_sources.empty() ?
              problem.source(point) : problem.cell_sources[cell->active_cell_index()];
            result.source_integral += source * fe_values.JxW(q);
            for (const unsigned int i : fe_values.dof_indices())
              {
                cell_rhs[i] += fe_values.shape_value(i, q) * source *
                               fe_values.JxW(q);
                if (point_in_response_region(point) &&
                    !use_ks_temperature_response)
                  cell_response_rhs[i] += fe_values.shape_value(i, q) *
                                           fe_values.JxW(q);
                if (matrix)
                  for (const unsigned int j : fe_values.dof_indices())
                    cell_matrix(i, j) += conductivity *
                      (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                      fe_values.JxW(q);
              }
            if (point_in_response_region(point))
              response_region_volume += fe_values.JxW(q);
          }
        for (const unsigned int face : cell->face_indices())
          if (cell->face(face)->at_boundary())
            {
              const auto *condition =
                boundaries[cell->face(face)->boundary_id()];
              if (condition->type != HeatBoundaryType::flux)
                continue;
              HeatFunction3D flux(condition->value);
              face_values.reinit(cell, face);
              for (const unsigned int q : face_values.quadrature_point_indices())
                {
                  const double value =
                    flux.value(face_values.quadrature_point(q));
                  result.prescribed_boundary_flux += value * face_values.JxW(q);
                  for (const unsigned int i : face_values.dof_indices())
                    cell_rhs[i] += face_values.shape_value(i, q) * value *
                                   face_values.JxW(q);
                }
            }
        cell->get_dof_indices(dof_indices);
        if (matrix)
          constraints.distribute_local_to_global(cell_matrix,
                                                 cell_rhs,
                                                 dof_indices,
                                                 *matrix,
                                                 rhs);
        else
          constraints.distribute_local_to_global(cell_rhs,
                                                 dof_indices,
                                                 rhs);
        if (has_temperature_response && !use_ks_temperature_response)
          constraints.distribute_local_to_global(cell_response_rhs,
                                                 dof_indices,
                                                 response_rhs);
      }

    if (has_temperature_response && response_region_volume <= 0.0)
      throw std::invalid_argument(
        "3D temperature-response region contains no quadrature points");
    if (has_temperature_response && !use_ks_temperature_response)
      response_rhs /= response_region_volume;

    std::function<LinearSolveDiagnostics(const Vector<double> &, Vector<double> &)>
      solve_state;
    std::shared_ptr<PortableHeatQ1<3>> portable;
    if (matrix)
      {
        auto linear_solver =
          std::make_shared<LinearSystemSolver<SparseMatrix<double>, Vector<double>>>(
            *matrix, problem.linear_solver, problem.linear_solver_options);
        solve_state = [linear_solver](const Vector<double> &source,
                                      Vector<double> &destination) {
          return linear_solver->solve(source, destination);
        };
      }
    else if (use_portable)
      {
        portable = std::make_shared<PortableHeatQ1<3>>(dof_handler, constraints);
        std::vector<double> conductivity = problem.cell_conductivity;
        if (conductivity.empty())
          conductivity.assign(n_cells, problem.conductivity);
        portable->set_conductivity(conductivity);
        const auto solver = problem.linear_solver;
        const auto options = problem.linear_solver_options;
        const bool copy_solution = compute_boundary_flux || has_temperature_response;
        solve_state = [portable, solver, options, copy_solution](const Vector<double> &source,
                                                 Vector<double> &destination) {
          LinearSolveDiagnostics diagnostics;
          diagnostics.relative_residual = portable->solve(
            source, destination, options.relative_tolerance, options.maximum_iterations,
            solver == LinearSolverType::cg_jacobi, copy_solution);
          diagnostics.iterations = portable->last_iterations();
          return diagnostics;
        };
      }
    else
      {
        auto matrix_free_operator =
          std::make_shared<HeatMatrixFreeOperator3D>(dof_handler,
                                                     constraints,
                                                     volume_quadrature,
                                                     problem.cell_conductivity,
                                                     problem.conductivity);
          if (problem.linear_solver == LinearSolverType::cg)
            {
              auto preconditioner =
                std::make_shared<IdentityPreconditioner<Vector<double>>>();
              auto linear_solver =
                std::make_shared<MatrixFreeCGSolver<
                  HeatMatrixFreeOperator3D,
                  Vector<double>,
                  IdentityPreconditioner<Vector<double>>>>(
                    *matrix_free_operator,
                    *preconditioner,
                    problem.linear_solver_options);
              solve_state = [linear_solver, matrix_free_operator, preconditioner](
                              const Vector<double> &source,
                              Vector<double> &destination) {
                return linear_solver->solve(source, destination);
              };
            }
          else
            {
              auto preconditioner =
                std::make_shared<DiagonalPreconditioner<Vector<double>>>(
                  matrix_free_operator->diagonal());
              auto linear_solver =
                std::make_shared<MatrixFreeCGSolver<
                  HeatMatrixFreeOperator3D,
                  Vector<double>,
                  DiagonalPreconditioner<Vector<double>>>>(
                    *matrix_free_operator,
                    *preconditioner,
                    problem.linear_solver_options);
              solve_state = [linear_solver, matrix_free_operator, preconditioner](
                              const Vector<double> &source,
                              Vector<double> &destination) {
                return linear_solver->solve(source, destination);
              };
            }
      }
    result.state_solve_diagnostics = solve_state(rhs, solution);
    const auto portable_energy = portable ? portable->unit_energies() :
      std::vector<double>();
    if (!portable || compute_boundary_flux || has_temperature_response)
      constraints.distribute(solution);
    result.dofs = dof_handler.n_dofs();
    result.compliance = portable ? portable->state_work() : rhs * solution;
    if (has_temperature_response)
      {
        if (use_ks_temperature_response)
          {
            const double ks_parameter =
              problem.mean_temperature_region.ks_parameter;
            double maximum_sampled_temperature =
              -std::numeric_limits<double>::infinity();
            double minimum_quadrature_weight =
              std::numeric_limits<double>::infinity();
            for (const auto &cell : dof_handler.active_cell_iterators())
              {
                fe_values.reinit(cell);
                std::vector<double> temperatures(fe_values.n_quadrature_points);
                fe_values.get_function_values(solution, temperatures);
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  if (point_in_response_region(fe_values.quadrature_point(q)))
                    {
                      maximum_sampled_temperature = std::max(
                        maximum_sampled_temperature, temperatures[q]);
                      minimum_quadrature_weight = std::min(
                        minimum_quadrature_weight, fe_values.JxW(q));
                    }
              }
            if (!(std::isfinite(maximum_sampled_temperature) &&
                  std::isfinite(minimum_quadrature_weight) &&
                  minimum_quadrature_weight > 0.0))
              throw std::runtime_error(
                "3D KS temperature response has no positive quadrature weights");
            double exponential_sum = 0.0;
            for (const auto &cell : dof_handler.active_cell_iterators())
              {
                fe_values.reinit(cell);
                std::vector<double> temperatures(fe_values.n_quadrature_points);
                fe_values.get_function_values(solution, temperatures);
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  if (point_in_response_region(fe_values.quadrature_point(q)))
                    exponential_sum += fe_values.JxW(q) * std::exp(
                      ks_parameter *
                      (temperatures[q] - maximum_sampled_temperature));
              }
            result.ks_maximum_temperature = maximum_sampled_temperature +
              std::log(exponential_sum / minimum_quadrature_weight) /
                ks_parameter;
            response_rhs = 0.0;
            for (const auto &cell : dof_handler.active_cell_iterators())
              {
                fe_values.reinit(cell);
                cell_response_rhs = 0.0;
                std::vector<double> temperatures(fe_values.n_quadrature_points);
                fe_values.get_function_values(solution, temperatures);
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  if (point_in_response_region(fe_values.quadrature_point(q)))
                    {
                      const double weight = fe_values.JxW(q) * std::exp(
                        ks_parameter *
                        (temperatures[q] - maximum_sampled_temperature)) /
                        exponential_sum;
                      for (const unsigned int i : fe_values.dof_indices())
                        cell_response_rhs[i] +=
                          fe_values.shape_value(i, q) * weight;
                    }
                cell->get_dof_indices(dof_indices);
                constraints.distribute_local_to_global(
                  cell_response_rhs, dof_indices, response_rhs);
              }
          }
        else
          {
            double temperature_integral = 0.0;
            for (const auto &cell : dof_handler.active_cell_iterators())
              {
                fe_values.reinit(cell);
                std::vector<double> temperatures(fe_values.n_quadrature_points);
                fe_values.get_function_values(solution, temperatures);
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  if (point_in_response_region(fe_values.quadrature_point(q)))
                    temperature_integral +=
                      temperatures[q] * fe_values.JxW(q);
              }
            result.mean_temperature =
              temperature_integral / response_region_volume;
          }
        Vector<double> adjoint(dof_handler.n_dofs());
        result.adjoint_solve_diagnostics = solve_state(response_rhs, adjoint);
        result.has_adjoint_solve = true;
        constraints.distribute(adjoint);
        result.cell_conductivity_sensitivities.assign(n_cells, 0.0);
        if (!problem.cell_sources.empty())
          result.cell_source_sensitivities.assign(n_cells, 0.0);
        for (const auto &cell : dof_handler.active_cell_iterators())
          {
            fe_values.reinit(cell);
            std::vector<Tensor<1, 3>> temperature_gradients(
              fe_values.n_quadrature_points);
            std::vector<Tensor<1, 3>> adjoint_gradients(
              fe_values.n_quadrature_points);
            fe_values.get_function_gradients(solution, temperature_gradients);
            fe_values.get_function_gradients(adjoint, adjoint_gradients);
            double sensitivity = 0.0;
            for (const unsigned int q : fe_values.quadrature_point_indices())
              sensitivity -= (adjoint_gradients[q] * temperature_gradients[q]) *
                             fe_values.JxW(q);
            result.cell_conductivity_sensitivities[cell->active_cell_index()] =
              sensitivity;
            if (!problem.cell_sources.empty())
              {
                std::vector<double> values(fe_values.n_quadrature_points);
                fe_values.get_function_values(adjoint, values);
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  result.cell_source_sensitivities[cell->active_cell_index()] +=
                    values[q] * fe_values.JxW(q);
              }
          }
      }
    result.cell_gradient_energy = portable ? portable_energy :
      std::vector<double>(n_cells, 0.0);
    std::vector<Tensor<1, 3>> temperature_gradients(fe_values.n_quadrature_points);

    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        if (!portable)
          {
            fe_values.get_function_gradients(solution, temperature_gradients);
            for (const unsigned int q : fe_values.quadrature_point_indices())
              result.cell_gradient_energy[cell->active_cell_index()] +=
                temperature_gradients[q].norm_square() * fe_values.JxW(q);
          }
        const double conductivity = problem.cell_conductivity.empty() ?
          problem.conductivity :
          problem.cell_conductivity[cell->active_cell_index()];
        if (compute_boundary_flux)
          for (const unsigned int face : cell->face_indices())
          if (cell->face(face)->at_boundary())
            {
              face_values.reinit(cell, face);
              std::vector<Tensor<1, 3>> gradients(face_values.n_quadrature_points);
              face_values.get_function_gradients(solution, gradients);
              for (const unsigned int q : face_values.quadrature_point_indices())
                result.computed_boundary_flux -= conductivity *
                  (gradients[q] * face_values.normal_vector(q)) *
                  face_values.JxW(q);
            }
      }
    result.heat_balance_error = result.source_integral +
                                result.prescribed_boundary_flux +
                                result.computed_boundary_flux;
    return result;
  }

  HeatManufacturedResult solve_heat_3d(const HeatProblem3D &problem)
  {
    return solve_heat_3d_impl(problem, true);
  }

  HeatSolidReanalysis3DResult solve_heat_solid_mask_3d(
    const unsigned int nx,
    const unsigned int ny,
    const unsigned int nz,
    const std::vector<unsigned char> &cell_mask_zyx,
    const double conductivity,
    const double volumetric_source,
    const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options,
    const HeatSourceRegions &source_regions,
    const HeatSinkPatch3D &sink_patch,
    const DomainGeometry3D &domain)
  {
    using namespace dealii;
    validate_heat_source_regions(source_regions, 3);
    const auto source_field = make_heat_source_field_3d(volumetric_source,
                                                        source_regions, domain);
    double generated_heat = 0.0;
    const std::size_t n_cells = static_cast<std::size_t>(nx) * ny * nz;
    if (nx == 0 || ny == 0 || nz == 0 || cell_mask_zyx.size() != n_cells ||
        !(std::isfinite(conductivity) && conductivity > 0.0) ||
        !(std::isfinite(volumetric_source) && volumetric_source > 0.0))
      throw std::invalid_argument("invalid 3D solid heat reanalysis inputs");
    if (std::any_of(cell_mask_zyx.begin(), cell_mask_zyx.end(),
                    [](const unsigned char value) { return value > 1; }))
      throw std::invalid_argument("3D solid heat mask must be binary");
    const auto index = [nx, ny](const unsigned int x,
                                const unsigned int y,
                                const unsigned int z) {
      return (static_cast<std::size_t>(z) * ny + y) * nx + x;
    };
    HeatProblem3D patch_validation;
    patch_validation.subdivisions_y = ny;
    patch_validation.subdivisions_z = nz;
    configure_sink_patch_3d(patch_validation, sink_patch);
    const auto selected_y = selected_axis_cells(ny, sink_patch.y_min,
                                                sink_patch.y_max);
    const auto selected_z = selected_axis_cells(nz, sink_patch.z_min,
                                                sink_patch.z_max);
    std::vector<std::array<unsigned int, 3>> sink_cells;
    unsigned int retained_cells = 0;
    for (const unsigned char retained : cell_mask_zyx)
      retained_cells += retained != 0;
    if (retained_cells == 0)
      throw std::invalid_argument("3D solid heat mask cannot be empty");
    for (unsigned int z = 0; z < nz; ++z)
      for (unsigned int y = 0; y < ny; ++y)
        if (selected_y[y] && selected_z[z])
          {
            if (!cell_mask_zyx[index(0, y, z)])
              throw std::invalid_argument(
                "3D solid heat mask must retain every configured sink cell");
            sink_cells.push_back({{0, y, z}});
          }

    std::vector<unsigned char> visited(n_cells, 0);
    std::queue<std::array<unsigned int, 3>> pending;
    for (const auto &cell : sink_cells)
      {
        const auto sink = index(cell[0], cell[1], cell[2]);
        visited[sink] = 1;
        pending.push(cell);
      }
    constexpr std::array<std::array<int, 3>, 6> neighbors{{
      {{-1, 0, 0}}, {{1, 0, 0}}, {{0, -1, 0}},
      {{0, 1, 0}}, {{0, 0, -1}}, {{0, 0, 1}}}};
    while (!pending.empty())
      {
        const auto cell = pending.front();
        pending.pop();
        for (const auto &offset : neighbors)
          {
            const int x = static_cast<int>(cell[0]) + offset[0];
            const int y = static_cast<int>(cell[1]) + offset[1];
            const int z = static_cast<int>(cell[2]) + offset[2];
            if (x < 0 || y < 0 || z < 0 || x >= static_cast<int>(nx) ||
                y >= static_cast<int>(ny) || z >= static_cast<int>(nz))
              continue;
            const auto next = index(static_cast<unsigned int>(x),
                                    static_cast<unsigned int>(y),
                                    static_cast<unsigned int>(z));
            if (cell_mask_zyx[next] && !visited[next])
              {
                visited[next] = 1;
                pending.push({{static_cast<unsigned int>(x),
                               static_cast<unsigned int>(y),
                               static_cast<unsigned int>(z)}});
              }
          }
      }
    for (std::size_t i = 0; i < n_cells; ++i)
      if (cell_mask_zyx[i] && !visited[i])
        throw std::invalid_argument(
          "3D solid heat mask contains material disconnected from the sink");

    Triangulation<3> full_grid;
    GridGenerator::subdivided_hyper_rectangle(
      full_grid, {nx, ny, nz}, box_corner(domain, 0.), box_corner(domain, 1.));
    std::set<Triangulation<3>::active_cell_iterator> cells_to_remove;
    for (const auto &cell : full_grid.active_cell_iterators())
      {
        const auto center = normalized_heat_point(cell->center(), domain);
        const unsigned int x = static_cast<unsigned int>(std::llround(
          center[0] * nx - 0.5));
        const unsigned int y = static_cast<unsigned int>(std::llround(
          center[1] * ny - 0.5));
        const unsigned int z = static_cast<unsigned int>(std::llround(
          center[2] * nz - 0.5));
        if (x >= nx || y >= ny || z >= nz)
          throw std::runtime_error("could not map 3D heat cell to source mask");
        if (!cell_mask_zyx[index(x, y, z)])
          cells_to_remove.insert(cell);
      }
    Triangulation<3> triangulation;
    GridGenerator::create_triangulation_with_removed_cells(
      full_grid, cells_to_remove, triangulation);
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            const auto center = normalized_heat_point(face->center(), domain);
            const bool x_min = std::abs(center[0]) < 1e-12;
            const unsigned int y = std::min(
              ny - 1, static_cast<unsigned int>(center[1] * ny));
            const unsigned int z = std::min(
              nz - 1, static_cast<unsigned int>(center[2] * nz));
            face->set_boundary_id(x_min && selected_y[y] && selected_z[z] ?
                                    6 : (x_min ? 0 : 1));
          }

    FE_Q<3> finite_element(1);
    DoFHandler<3> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    const Functions::ZeroFunction<3> zero_temperature;
    std::map<types::global_dof_index, double> boundary_values;
    VectorTools::interpolate_boundary_values(
      dof_handler, 6, zero_temperature, boundary_values);
    constraints.close();

    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> matrix(sparsity);
    Vector<double> rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());
    const QGauss<3> quadrature(2);
    FEValues<3> fe_values(finite_element, quadrature,
                          update_values | update_gradients | update_JxW_values |
                            update_quadrature_points);
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> dof_indices(dofs_per_cell);
    std::vector<double> source_values(quadrature.size());
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        for (const unsigned int q : fe_values.quadrature_point_indices())
          {
            source_values[q] = source_field(fe_values.quadrature_point(q));
            generated_heat += source_values[q] * fe_values.JxW(q);
          }
        for (const unsigned int i : fe_values.dof_indices())
          for (const unsigned int q : fe_values.quadrature_point_indices())
            cell_rhs[i] += fe_values.shape_value(i, q) * source_values[q] *
              fe_values.JxW(q);
        for (const unsigned int i : fe_values.dof_indices())
          for (const unsigned int j : fe_values.dof_indices())
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                cell_matrix(i, j) += conductivity *
                  (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                  fe_values.JxW(q);
              }
        cell->get_dof_indices(dof_indices);
        matrix.add(dof_indices, cell_matrix);
        rhs.add(dof_indices, cell_rhs);
      }
    SparseMatrix<double> unconstrained_matrix(sparsity);
    unconstrained_matrix.copy_from(matrix);
    const Vector<double> unconstrained_rhs(rhs);
    MatrixTools::apply_boundary_values(boundary_values, matrix, solution, rhs);
    const auto diagnostics = solve_linear_system(
      matrix, rhs, solution, solver_type, solver_options);
    (void)diagnostics;
    Vector<double> residual(dof_handler.n_dofs());
    unconstrained_matrix.vmult(residual, solution);
    residual -= unconstrained_rhs;
    double free_residual_squared = 0.0;
    double rhs_norm_squared = 0.0;
    double sink_reaction = 0.0;
    for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
      {
        rhs_norm_squared += unconstrained_rhs(dof) * unconstrained_rhs(dof);
        if (boundary_values.count(dof) == 0)
          free_residual_squared += residual(dof) * residual(dof);
        else
          sink_reaction += residual(dof);
      }
    const double sink_heat_rate = -sink_reaction;
    return {static_cast<unsigned int>(dof_handler.n_dofs()),
            retained_cells,
            unconstrained_rhs * solution,
            solution.linfty_norm(),
            generated_heat,
            sink_heat_rate,
            std::sqrt(free_residual_squared) /
              std::max(1.0, std::sqrt(rhs_norm_squared)),
            std::abs(generated_heat - sink_heat_rate) /
              std::max(1.0, std::abs(generated_heat))};
  }

  HeatResponseResult evaluate_heat_mean_temperature_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const double solid_conductivity,
    const double heat_source,
    const std::vector<double> &design_density,
    const double filter_radius,
    const HeatRegion3D &region,
    const bool use_cuda,
    const double minimum_conductivity_ratio,
    const MaterialInterpolation material_interpolation,
    const double penalty,
    const double ramp_parameter,
    const HeatSourceRegions &source_regions,
    const HeatSinkPatch3D &sink_patch,
    const DomainGeometry3D &domain)
  {
    const std::size_t n_cells = checked_heat_cell_count_3d(
      subdivisions_x, subdivisions_y, subdivisions_z);
    if (!domain.is_valid() || subdivisions_x == 0 || subdivisions_y == 0 ||
        subdivisions_z == 0 ||
        !(std::isfinite(solid_conductivity) && solid_conductivity > 0.0) ||
        !(std::isfinite(heat_source) && heat_source > 0.0) ||
        !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
        !(std::isfinite(minimum_conductivity_ratio) &&
          minimum_conductivity_ratio > 0.0 &&
          minimum_conductivity_ratio < 1.0) ||
        !(material_interpolation == MaterialInterpolation::simp ||
          material_interpolation == MaterialInterpolation::ramp) ||
        !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
        design_density.size() != n_cells || region.name.empty() ||
        !std::isfinite(region.x_min) || !std::isfinite(region.x_max) ||
        !std::isfinite(region.y_min) || !std::isfinite(region.y_max) ||
        !std::isfinite(region.z_min) || !std::isfinite(region.z_max) ||
        region.x_min < 0.0 || region.x_max > 1.0 ||
        region.y_min < 0.0 || region.y_max > 1.0 ||
        region.z_min < 0.0 || region.z_max > 1.0 ||
        region.x_min >= region.x_max || region.y_min >= region.y_max ||
        region.z_min >= region.z_max)
      throw std::invalid_argument(
        "invalid 3D mean-temperature response inputs");
    if (!Kokkos::is_initialized())
      throw std::logic_error(
        "Kokkos must be initialized before 3D heat evaluation");
    for (const double density : design_density)
      if (!std::isfinite(density) || density < 1e-3 || density > 1.0)
        throw std::invalid_argument(
          "3D heat design densities must be in [1e-3, 1]");
    constexpr double minimum_density = 1e-3;
    const double void_conductivity =
      solid_conductivity * minimum_conductivity_ratio;
    auto evaluate = [&](auto execution_space) {
      using ExecutionSpace = decltype(execution_space);
      using MemorySpace = typename ExecutionSpace::memory_space;
      DensityFilter3D<ExecutionSpace> filter(
        subdivisions_x,
        subdivisions_y,
        subdivisions_z,
        domain.extent[0] / subdivisions_x,
        domain.extent[1] / subdivisions_y,
        domain.extent[2] / subdivisions_z,
        filter_radius);
      Kokkos::View<double *, MemorySpace> design("mean_temperature_3d_design",
                                                  n_cells);
      Kokkos::View<double *, MemorySpace> physical(
        "mean_temperature_3d_physical", n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "mean_temperature_3d_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "mean_temperature_3d_design_sensitivity", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      for (std::size_t i = 0; i < n_cells; ++i)
        host_design(i) = design_density[i];
      Kokkos::deep_copy(design, host_design);
      filter.apply_density(design, physical, minimum_density, 1.0);
      const auto host_physical = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), physical);

      std::vector<double> physical_density(n_cells);
      std::vector<double> conductivity(n_cells);
      for (std::size_t i = 0; i < n_cells; ++i)
        {
          physical_density[i] = host_physical(i);
          conductivity[i] = material_stiffness(
            physical_density[i], solid_conductivity, void_conductivity,
            penalty, ramp_parameter, material_interpolation);
        }
      HeatProblem3D problem;
      problem.domain = domain;
      problem.subdivisions_x = subdivisions_x;
      problem.subdivisions_y = subdivisions_y;
      problem.subdivisions_z = subdivisions_z;
      problem.conductivity = solid_conductivity;
      problem.source = make_heat_source_field_3d(heat_source, source_regions, domain);
      problem.cell_conductivity = std::move(conductivity);
      problem.boundaries = sink_patch_boundaries_3d();
      configure_sink_patch_3d(problem, sink_patch);
      problem.mean_temperature_region = region;
      const auto state = solve_heat_3d(problem);
      auto host_physical_sensitivity =
        Kokkos::create_mirror_view(physical_sensitivity);
      for (std::size_t i = 0; i < n_cells; ++i)
        host_physical_sensitivity(i) =
          material_stiffness_derivative(physical_density[i],
                                        solid_conductivity,
                                        void_conductivity,
                                        penalty,
                                        ramp_parameter,
                                        material_interpolation) *
          state.cell_conductivity_sensitivities[i];
      Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
      filter.apply_transpose(physical_sensitivity, design_sensitivity);
      const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design_sensitivity);
      HeatResponseResult result;
      result.name = region.name;
      result.mean_temperature = state.mean_temperature;
      result.ks_maximum_temperature = state.ks_maximum_temperature;
      result.design_sensitivities.assign(host_design_sensitivity.data(),
                                         host_design_sensitivity.data() + n_cells);
      return result;
    };
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return evaluate(Kokkos::Cuda{});
#else
        throw std::invalid_argument(
          "CUDA 3D heat evaluation requested but Kokkos CUDA is unavailable");
#endif
      }
    return evaluate(Kokkos::Serial{});
  }

  HeatComplianceResult evaluate_heat_volume_to_sink_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const double solid_conductivity,
    const double heat_source,
    const std::vector<double> &design_density,
    const double filter_radius,
    const bool use_cuda,
    const double minimum_conductivity_ratio,
    const MaterialInterpolation material_interpolation,
    const double penalty,
    const double ramp_parameter,
    const HeatSourceRegions &source_regions,
    const HeatSinkPatch3D &sink_patch,
    const std::vector<HeatLoadCase> &load_cases,
    const HeatLoadCaseAggregation aggregation,
    const DomainGeometry3D &domain,
    const HeatBoundaryFluxes3D &boundary_fluxes)
  {
    const std::size_t n_cells = checked_heat_cell_count_3d(
      subdivisions_x, subdivisions_y, subdivisions_z);
    if (!domain.is_valid() || subdivisions_x == 0 || subdivisions_y == 0 ||
        subdivisions_z == 0 ||
        !(std::isfinite(solid_conductivity) && solid_conductivity > 0.0) ||
        !(std::isfinite(heat_source) && heat_source > 0.0) ||
        !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
        !(std::isfinite(minimum_conductivity_ratio) &&
          minimum_conductivity_ratio > 0.0 &&
          minimum_conductivity_ratio < 1.0) ||
        !(material_interpolation == MaterialInterpolation::simp ||
          material_interpolation == MaterialInterpolation::ramp) ||
        !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
        design_density.size() != n_cells)
      throw std::invalid_argument("invalid 3D heat compliance evaluation inputs");
    if (!Kokkos::is_initialized())
      throw std::logic_error(
        "Kokkos must be initialized before 3D heat evaluation");
    for (const double density : design_density)
      if (!std::isfinite(density) || density < 1e-3 || density > 1.0)
        throw std::invalid_argument(
          "3D heat design densities must be in [1e-3, 1]");
    if (!load_cases.empty())
      {
        if (!boundary_fluxes.empty())
          throw std::invalid_argument("declare fluxes on individual heat load cases");
        validate_heat_load_cases(load_cases, 3);
        validate_heat_load_case_aggregation(aggregation, load_cases);
        if (!source_regions.empty())
          throw std::invalid_argument(
            "use either heat load cases or top-level heat source regions");
        HeatComplianceResult combined;
        combined.compliance = aggregation ==
            HeatLoadCaseAggregation::weighted_sum ?
          0.0 : -std::numeric_limits<double>::infinity();
        combined.design_sensitivities.assign(design_density.size(), 0.0);
        for (const auto &load_case : load_cases)
          {
            HeatSinkPatch3D case_sink_patch = sink_patch;
            if (load_case.has_sink_patch)
              {
                case_sink_patch.y_min = load_case.sink_bounds[0];
                case_sink_patch.y_max = load_case.sink_bounds[1];
                case_sink_patch.z_min = load_case.sink_bounds[2];
                case_sink_patch.z_max = load_case.sink_bounds[3];
              }
            const auto response = evaluate_heat_volume_to_sink_3d(
              subdivisions_x, subdivisions_y, subdivisions_z,
              solid_conductivity, load_case.heat_source, design_density,
              filter_radius, use_cuda, minimum_conductivity_ratio,
              material_interpolation, penalty, ramp_parameter,
              load_case.source_regions, case_sink_patch, {}, aggregation, domain,
              load_case.boundary_fluxes);
            if (aggregation == HeatLoadCaseAggregation::weighted_sum)
              {
                combined.compliance += load_case.weight * response.compliance;
                for (std::size_t i = 0;
                     i < combined.design_sensitivities.size(); ++i)
                  combined.design_sensitivities[i] +=
                    load_case.weight * response.design_sensitivities[i];
              }
            else if (response.compliance > combined.compliance)
              {
                // First case wins exact ties, yielding a deterministic max
                // subgradient with no storage for inactive case gradients.
                combined.compliance = response.compliance;
                combined.design_sensitivities = response.design_sensitivities;
              }
          }
        return combined;
      }

    constexpr double minimum_density = 1e-3;
    const double void_conductivity =
      solid_conductivity * minimum_conductivity_ratio;
    auto evaluate = [&](auto execution_space) {
      using ExecutionSpace = decltype(execution_space);
      using MemorySpace = typename ExecutionSpace::memory_space;
      DensityFilter3D<ExecutionSpace> filter(
        subdivisions_x, subdivisions_y, subdivisions_z,
        domain.extent[0] / subdivisions_x, domain.extent[1] / subdivisions_y, domain.extent[2] / subdivisions_z,
        filter_radius);
      Kokkos::View<double *, MemorySpace> design(
        "heat_compliance_3d_design", n_cells);
      Kokkos::View<double *, MemorySpace> physical(
        "heat_compliance_3d_physical", n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "heat_compliance_3d_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "heat_compliance_3d_design_sensitivity", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      for (std::size_t i = 0; i < n_cells; ++i)
        host_design(i) = design_density[i];
      Kokkos::deep_copy(design, host_design);
      filter.apply_density(design, physical, minimum_density, 1.0);
      const auto host_physical = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), physical);

      std::vector<double> physical_density(n_cells);
      std::vector<double> conductivity(n_cells);
      for (std::size_t i = 0; i < n_cells; ++i)
        {
          physical_density[i] = host_physical(i);
          conductivity[i] = material_stiffness(
            physical_density[i], solid_conductivity, void_conductivity,
            penalty, ramp_parameter, material_interpolation);
        }
      HeatProblem3D problem;
      problem.domain = domain;
      problem.subdivisions_x = subdivisions_x;
      problem.subdivisions_y = subdivisions_y;
      problem.subdivisions_z = subdivisions_z;
      problem.conductivity = solid_conductivity;
      problem.source = make_heat_source_field_3d(heat_source, source_regions, domain);
      problem.cell_conductivity = std::move(conductivity);
      problem.boundaries = sink_patch_boundaries_3d(boundary_fluxes);
      configure_sink_patch_3d(problem, sink_patch);
      const auto state = solve_heat_3d(problem);
      auto host_physical_sensitivity =
        Kokkos::create_mirror_view(physical_sensitivity);
      for (std::size_t i = 0; i < n_cells; ++i)
        host_physical_sensitivity(i) =
          -material_stiffness_derivative(
            physical_density[i], solid_conductivity, void_conductivity,
            penalty, ramp_parameter, material_interpolation) *
            state.cell_gradient_energy[i];
      Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
      filter.apply_transpose(physical_sensitivity, design_sensitivity);
      const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design_sensitivity);
      HeatComplianceResult result;
      result.compliance = state.compliance;
      result.design_sensitivities.assign(host_design_sensitivity.data(),
                                         host_design_sensitivity.data() + n_cells);
      return result;
    };
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return evaluate(Kokkos::Cuda{});
#else
        throw std::invalid_argument(
          "CUDA 3D heat evaluation requested but Kokkos CUDA is unavailable");
#endif
      }
    return evaluate(Kokkos::Serial{});
  }

  namespace
  {
    struct HeatDomainRoleMapping3D
    {
      std::vector<DomainRegionRole> roles;
      std::vector<std::size_t> active_cells;
      std::vector<double> material_scales;
    };

    HeatDomainRoleMapping3D resolve_heat_domain_roles_3d(
      const unsigned int nx, const unsigned int ny, const unsigned int nz,
      const DomainRegions3D &regions, const DomainGeometry3D &domain)
    {
      HeatDomainRoleMapping3D mapping;
      if (regions.empty())
        return mapping;
      const std::size_t n_cells = static_cast<std::size_t>(nx) * ny * nz;
      mapping.roles.assign(n_cells, DomainRegionRole::design);
      mapping.material_scales.assign(n_cells, 1.0);
      std::vector<unsigned char> assigned(n_cells, 0);
      std::set<std::string> names;
      const std::array<unsigned int, 3> extent{{nx, ny, nz}};
      const auto aligned_index = [&extent, &domain](const double coordinate,
                                           const unsigned int axis) {
        if (!std::isfinite(coordinate) || coordinate < domain.origin[axis] - domain.tolerance() ||
            coordinate > domain.position(axis, 1.) + domain.tolerance())
          throw std::invalid_argument(
            "3D domain region bounds must lie inside the generated box");
        const double position = (coordinate - domain.origin[axis]) *
          extent[axis] / domain.extent[axis];
        const auto index = static_cast<long long>(std::llround(position));
        if (index < 0 || index > extent[axis] ||
            std::abs(position - static_cast<double>(index)) > 1e-9)
          throw std::invalid_argument(
            "3D domain region bounds must align with generated cell faces");
        return static_cast<unsigned int>(index);
      };
      for (const auto &region : regions)
        if (!std::isfinite(region.material_scale) || region.material_scale <= 0.0 ||
            (region.role == DomainRegionRole::nondesign_void && region.material_scale != 1.0))
          throw std::invalid_argument("invalid 3D heat region material scale");
      for (const auto &region : regions)
        {
          if (region.name.empty() || !names.insert(region.name).second)
            throw std::invalid_argument(
              "3D domain region names must be nonempty and unique");
          if (region.role != DomainRegionRole::design &&
              region.role != DomainRegionRole::nondesign_solid &&
              region.role != DomainRegionRole::nondesign_void)
            throw std::invalid_argument("unsupported 3D domain region role");
          std::array<unsigned int, 3> lower{}, upper{};
          for (unsigned int axis = 0; axis < 3; ++axis)
            {
              if (!std::isfinite(region.lower[axis]) ||
                  !std::isfinite(region.upper[axis]) ||
                  !(region.lower[axis] < region.upper[axis]))
                throw std::invalid_argument(
                  "3D domain region bounds must be finite increasing intervals");
              lower[axis] = aligned_index(region.lower[axis], axis);
              upper[axis] = aligned_index(region.upper[axis], axis);
              if (lower[axis] == upper[axis])
                throw std::invalid_argument(
                  "3D domain region must select at least one cell");
            }
          for (unsigned int k = lower[2]; k < upper[2]; ++k)
            for (unsigned int j = lower[1]; j < upper[1]; ++j)
              for (unsigned int i = lower[0]; i < upper[0]; ++i)
                {
                  const std::size_t cell =
                    (static_cast<std::size_t>(k) * ny + j) * nx + i;
                  if (assigned[cell])
                    throw std::invalid_argument(
                      "3D domain regions may not overlap selected cells");
                  assigned[cell] = 1;
                  mapping.roles[cell] = region.role;
                  mapping.material_scales[cell] = region.material_scale;
                }
        }
      for (std::size_t cell = 0; cell < n_cells; ++cell)
        if (mapping.roles[cell] == DomainRegionRole::design)
          mapping.active_cells.push_back(cell);
      if (mapping.active_cells.empty())
        throw std::invalid_argument(
          "3D domain regions must leave at least one design cell");
      return mapping;
    }

    template <typename ExecutionSpace>
    HeatOptimizationResult run_heat_optimization_3d(
      const unsigned int nx,
      const unsigned int ny,
      const unsigned int nz,
      const double solid_conductivity,
      const double heat_source,
      const double volume_fraction,
      const unsigned int iterations,
      const double filter_radius,
      const double move_limit,
      const LinearSolverType solver,
      const LinearSolverOptions &solver_options,
      const LinearOperatorRepresentation operator_representation,
      const OptimizerType optimizer_type,
      const HeatRegion3D &response_region,
      const bool sensitivity_filter,
      const double penalty,
      const double penalty_final,
      const unsigned int penalty_continuation_iterations,
      const MaterialInterpolation material_interpolation,
      const double ramp_parameter,
      const double ramp_parameter_final,
      const unsigned int ramp_parameter_continuation_iterations,
      const SmoothProjectionOptions &projection,
      const DensityRegularizationOptions &regularization,
      const double change_tolerance,
      const double minimum_density,
      const double minimum_conductivity_ratio,
      const HeatSourceRegions &source_regions,
      const HeatSinkPatch3D &sink_patch,
      const std::vector<HeatLoadCase> &load_cases,
      const HeatLoadCaseAggregation aggregation,
      const std::vector<HeatResponseConstraint> &response_constraints,
      const unsigned int polynomial_degree, const bool on_the_fly_filter,
      const DomainRegions3D &domain_regions,
      const std::vector<double> &initial_design, const DomainGeometry3D &domain,
      const HeatBoundaryFluxes3D &boundary_fluxes = {},
      const bool design_dependent_source = false)
    {
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 3D heat optimization domain");
      const auto model_setup_start = std::chrono::steady_clock::now();
      if (design_dependent_source &&
          (response_region.name.empty() || !source_regions.empty() ||
           !load_cases.empty() || !response_constraints.empty() ||
           !boundary_fluxes.empty() || material_interpolation != MaterialInterpolation::simp ||
           !(penalty >= 1.0 && penalty_final >= 1.0)))
        throw std::invalid_argument(
          "design-dependent heat requires a single 3D temperature objective, SIMP, "
          "and no additional sources, loads or response constraints");
      using MemorySpace = typename ExecutionSpace::memory_space;
      if (optimizer_type == OptimizerType::gcmma)
        throw std::invalid_argument(
          "GCMMA currently supports 2D elasticity cantilever compliance only");
      if (polynomial_degree < 1 || polynomial_degree > 2 ||
          (polynomial_degree > 1 &&
           operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
        throw std::invalid_argument(
          "Q2 3D heat does not support matrix_free_cpu");
      if (is_beso_optimizer(optimizer_type))
        throw std::invalid_argument("BESO variants currently support elasticity only");
      validate_optimizer_design_mapping(
        optimizer_type, filter_radius, sensitivity_filter, projection.enabled,
        regularization.type != DensityRegularizationType::none,
        minimum_density,
        (material_interpolation == MaterialInterpolation::simp &&
         penalty == 1.0 && penalty_final == 1.0) ||
          (material_interpolation == MaterialInterpolation::ramp &&
           ramp_parameter == 0.0 &&
           (ramp_parameter_final == 0.0 || ramp_parameter_final == -1.0)));
      if (!load_cases.empty() && !boundary_fluxes.empty())
        throw std::invalid_argument("declare fluxes on individual heat load cases");
      validate_heat_load_cases(load_cases, 3);
      validate_heat_load_case_aggregation(aggregation, load_cases);
      if (response_constraints.size() > 1 ||
          (!response_constraints.empty() &&
           (optimizer_type != OptimizerType::moving_asymptotes ||
            !response_region.name.empty() || !load_cases.empty() ||
            aggregation != HeatLoadCaseAggregation::weighted_sum)))
        throw std::invalid_argument(
          "3D heat response constraints currently require MMA, a thermal-compliance objective, and one load case");
      for (const auto &constraint : response_constraints)
        {
          if ((constraint.type != "mean_temperature" &&
               constraint.type != "ks_maximum_temperature") ||
              constraint.name.empty() ||
              (constraint.type == "ks_maximum_temperature" &&
               !(std::isfinite(constraint.ks_parameter) &&
                 constraint.ks_parameter > 0.0)) ||
              !(std::isfinite(constraint.upper_bound) &&
                std::isfinite(constraint.scale) && constraint.scale > 0.0))
            throw std::invalid_argument(
              "3D heat response constraint must be a named mean_temperature or ks_maximum_temperature upper bound with positive finite scale and a positive finite KS parameter when requested");
          for (unsigned int axis = 0; axis < 3; ++axis)
            if (!(std::isfinite(constraint.lower[axis]) &&
                  std::isfinite(constraint.upper[axis]) &&
                  constraint.lower[axis] >= 0.0 &&
                  constraint.lower[axis] < constraint.upper[axis] &&
                  constraint.upper[axis] <= 1.0))
              throw std::invalid_argument(
                "3D temperature-response constraint region must be ordered inside the unit domain");
        }
      if (nx == 0 || ny == 0 || nz == 0 ||
          !(std::isfinite(solid_conductivity) && solid_conductivity > 0.0) ||
          !(std::isfinite(heat_source) && heat_source > 0.0) ||
          !(std::isfinite(volume_fraction) && volume_fraction > 0.001 &&
            volume_fraction <= 1.0) ||
          !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
          !(std::isfinite(move_limit) && move_limit > 0.0))
        throw std::invalid_argument("invalid 3D heat optimization inputs");
      if (!(std::isfinite(change_tolerance) && change_tolerance >= 0.0))
        throw std::invalid_argument("change tolerance must be finite and nonnegative");
      if (!(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
            minimum_density < volume_fraction))
        throw std::invalid_argument("minimum density must be finite, nonnegative, and below volume fraction");
      if (!(std::isfinite(minimum_conductivity_ratio) &&
            minimum_conductivity_ratio > 0.0 &&
            minimum_conductivity_ratio < 1.0))
        throw std::invalid_argument("minimum conductivity ratio must be finite and in (0, 1)");
      const std::size_t n_cells = static_cast<std::size_t>(nx) * ny * nz;
      if (n_cells > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("3D heat optimization grid is too large");
      if (!domain_regions.empty() &&
          (projection.enabled ||
           regularization.type != DensityRegularizationType::none ||
           !response_region.name.empty() ||
           sensitivity_filter || is_beso_optimizer(optimizer_type) ||
           (optimizer_type != OptimizerType::optimality_criteria &&
            optimizer_type != OptimizerType::moving_asymptotes)))
        throw std::invalid_argument(
          "3D heat domain roles currently require OC or MMA without projection, regularization, a separate response objective, or sensitivity filtering");
      const auto role_mapping = resolve_heat_domain_roles_3d(
        nx, ny, nz, domain_regions, domain);
      const bool has_domain_regions = !domain_regions.empty();
      const std::size_t n_design = has_domain_regions ?
        role_mapping.active_cells.size() : n_cells;
      const auto active_cell = [&role_mapping, has_domain_regions](
        const std::size_t i) {
        return has_domain_regions ? role_mapping.active_cells[i] : i;
      };
      if (!(std::isfinite(penalty) && penalty > 0.0) ||
          !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
          !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
          !(std::isfinite(ramp_parameter_final) &&
            (ramp_parameter_final == -1.0 || ramp_parameter_final >= 0.0)))
        throw std::invalid_argument("3D heat SIMP penalty must be positive and finite");
      auto current_regularization = regularization;
      double current_penalty = penalty;
      const double ramp_target = ramp_parameter_final < 0.0 ?
        ramp_parameter : ramp_parameter_final;
      double current_ramp_parameter = ramp_parameter;
      double current_projection_beta = projection.beta;
      const double void_conductivity =
        solid_conductivity * minimum_conductivity_ratio;
      const double total_volume = domain.volume();
      const double cell_volume = total_volume / static_cast<double>(n_cells);
      DensityFilter3D<ExecutionSpace> filter(nx, ny, nz,
                                             domain.extent[0] / nx, domain.extent[1] / ny, domain.extent[2] / nz,
                                             filter_radius, on_the_fly_filter);
      Kokkos::View<double *, MemorySpace> design("heat_3d_design", n_design);
      Kokkos::View<double *, MemorySpace> updated("heat_3d_updated_design", n_design);
      Kokkos::View<double *, MemorySpace> volumes("heat_3d_cell_volumes", n_cells);
      Kokkos::View<double *, MemorySpace> design_volume_gradient(
        "heat_3d_design_volume_gradient", n_design);
      Kokkos::View<double *, MemorySpace> full_design_volume_gradient;
      Kokkos::View<double *, MemorySpace> filter_input;
      if (has_domain_regions)
        {
          full_design_volume_gradient = Kokkos::View<double *, MemorySpace>(
            "heat_3d_full_design_volume_gradient", n_cells);
          filter_input = Kokkos::View<double *, MemorySpace>(
            "heat_3d_role_filter_input", n_cells);
        }
      Kokkos::View<double *, MemorySpace> unprojected(
        "heat_3d_filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical;
      Kokkos::View<double *, MemorySpace> reported;
      Kokkos::View<double *, MemorySpace> volume_field;
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "heat_3d_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> physical_volume_gradient;
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "heat_3d_design_sensitivity", n_design);
      Kokkos::View<double *, MemorySpace> full_design_sensitivity;
      if (has_domain_regions)
        full_design_sensitivity = Kokkos::View<double *, MemorySpace>(
          "heat_3d_full_design_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> physical_constraint_sensitivity;
      Kokkos::View<double *, MemorySpace> design_constraint_sensitivity;
      if (!response_constraints.empty())
        {
          physical_constraint_sensitivity = Kokkos::View<double *, MemorySpace>(
            "heat_3d_physical_constraint_sensitivity", n_cells);
          design_constraint_sensitivity = Kokkos::View<double *, MemorySpace>(
            "heat_3d_design_constraint_sensitivity", n_cells);
        }
      if (projection.enabled)
        {
          physical = Kokkos::View<double *, MemorySpace>(
            "heat_3d_physical_density", n_cells);
          reported = Kokkos::View<double *, MemorySpace>(
            "heat_3d_reported_density", n_cells);
          volume_field = Kokkos::View<double *, MemorySpace>(
            "heat_3d_volume_density", n_cells);
          if (!sensitivity_filter)
            physical_volume_gradient = Kokkos::View<double *, MemorySpace>(
              "heat_3d_physical_volume_gradient", n_cells);
        }
      else
        {
          physical = unprojected;
          reported = unprojected;
          volume_field = unprojected;
        }
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_volumes = Kokkos::create_mirror_view(volumes);
      if (!initial_design.empty() && initial_design.size() != n_design)
        throw std::invalid_argument(
          "initial heat design count does not match active design cells");
      for (std::size_t i = 0; i < n_design; ++i)
        {
          const double value = initial_design.empty() ?
            (optimizer_type == OptimizerType::bidirectional_evolution ?
               1.0 : volume_fraction) : initial_design[i];
          if (!std::isfinite(value) || value < minimum_density || value > 1.0)
            throw std::invalid_argument(
              "initial heat design values must be finite and within [minimum_density, 1]");
          host_design(i) = value;
        }
      for (std::size_t i = 0; i < n_cells; ++i)
        {
          host_volumes(i) = !has_domain_regions ||
            role_mapping.roles[i] == DomainRegionRole::design ? cell_volume : 0.0;
        }
      Kokkos::deep_copy(design, host_design);
      Kokkos::deep_copy(volumes, host_volumes);
      if (projection.enabled && sensitivity_filter)
        throw std::invalid_argument(
          "smooth projection requires density filtering, not sensitivity filtering");
      const auto thresholds = projection_thresholds(projection);
      std::vector<double> current_volume_density;
      std::vector<HeatLinearSolveRecord> linear_solve_history;
      unsigned int linear_solve_evaluation = 0;
      unsigned int linear_solve_optimization_iteration = 0;
      std::string linear_solve_phase = "initial_design";
      LinearSolveDiagnostics current_state_solve_diagnostics;
      LinearSolveDiagnostics current_adjoint_solve_diagnostics;
      bool current_has_adjoint_solve = false;
      std::vector<HeatLoadCaseResponse> current_load_case_responses;
      std::vector<double> current_response_constraint_residuals;
      std::vector<double> current_response_constraint_gradient;
      unsigned int optimization_dofs = 0;
      auto gather_active = [&](const auto &full_view, auto &active_view) {
        const auto host_full = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), full_view);
        auto host_active = Kokkos::create_mirror_view(active_view);
        for (std::size_t i = 0; i < n_design; ++i)
          host_active(i) = host_full(active_cell(i));
        Kokkos::deep_copy(active_view, host_active);
      };
      auto update_volume_gradient = [&]() {
        if (sensitivity_filter)
          {
            if (has_domain_regions)
              gather_active(volumes, design_volume_gradient);
            else
              Kokkos::deep_copy(design_volume_gradient, volumes);
          }
        else if (projection.enabled)
          {
            Kokkos::deep_copy(physical_volume_gradient, volumes);
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_volume_gradient, current_projection_beta,
              thresholds.dilated);
            filter.apply_transpose(physical_volume_gradient,
                                   design_volume_gradient);
          }
        else if (has_domain_regions)
          {
            filter.apply_transpose(volumes, full_design_volume_gradient);
            gather_active(full_design_volume_gradient,
                          design_volume_gradient);
          }
        else
          filter.apply_transpose(volumes, design_volume_gradient);
      };

      auto evaluate = [&]() {
        if (has_domain_regions)
          {
            const auto host_active_design = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), design);
            auto host_full_design = Kokkos::create_mirror_view(filter_input);
            for (std::size_t i = 0; i < n_cells; ++i)
              host_full_design(i) = role_mapping.roles[i] ==
                  DomainRegionRole::nondesign_solid ? 1.0 :
                (role_mapping.roles[i] == DomainRegionRole::nondesign_void ?
                   minimum_density : 0.0);
            for (std::size_t i = 0; i < n_design; ++i)
              host_full_design(active_cell(i)) = host_active_design(i);
            Kokkos::deep_copy(filter_input, host_full_design);
          }
        const auto &filter_design = has_domain_regions ? filter_input : design;
        if (sensitivity_filter)
          Kokkos::deep_copy(unprojected, filter_design);
        else
          filter.apply_density(filter_design, unprojected, minimum_density, 1.0);
        if (projection.enabled)
          {
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, physical, current_projection_beta,
              thresholds.eroded);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, reported, current_projection_beta,
              thresholds.intermediate);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, volume_field, current_projection_beta,
              thresholds.dilated);
          }
        const auto host_physical = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), physical);
        auto host_reported = host_physical;
        auto host_volume = host_physical;
        if (projection.enabled)
          {
            host_reported = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), reported);
            host_volume = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), volume_field);
          }
        std::vector<double> physical_density(n_cells);
        std::vector<double> reported_density(n_cells);
        std::vector<double> volume_density(n_cells);
        std::vector<double> conductivity(n_cells);
        for (std::size_t i = 0; i < n_cells; ++i)
          {
            physical_density[i] = host_physical(i);
            reported_density[i] = reported_projection_field(
              projection.output_field, host_physical, host_reported, host_volume)(i);
            volume_density[i] = host_volume(i);
            if (has_domain_regions && role_mapping.roles[i] !=
                DomainRegionRole::design)
              {
                const double fixed_density = role_mapping.roles[i] ==
                    DomainRegionRole::nondesign_solid ? 1.0 : minimum_density;
                physical_density[i] = fixed_density;
                reported_density[i] = fixed_density;
                volume_density[i] = fixed_density;
              }
            conductivity[i] = (role_mapping.material_scales.empty() ? 1.0 :
              role_mapping.material_scales[i]) * material_stiffness(
              physical_density[i], solid_conductivity, void_conductivity,
              current_penalty, current_ramp_parameter, material_interpolation);
          }
        const unsigned int evaluation_index = linear_solve_evaluation++;
        std::vector<HeatLoadCase> active_cases = load_cases;
        if (active_cases.empty())
          active_cases.push_back({"default", 1.0, heat_source, source_regions});
        current_load_case_responses.clear();
        current_load_case_responses.reserve(load_cases.empty() ? 0 : load_cases.size());
        std::vector<double> aggregate_physical_sensitivity(n_cells, 0.0);
        std::vector<double> response_constraint_physical_sensitivity(
          n_cells, 0.0);
        std::vector<double> response_constraint_residuals;
        if (!response_constraints.empty())
          response_constraint_residuals.resize(response_constraints.size());
        double aggregate_response = aggregation ==
            HeatLoadCaseAggregation::weighted_sum ?
          0.0 : -std::numeric_limits<double>::infinity();
        for (const auto &load_case : active_cases)
          {
            HeatSinkPatch3D case_sink_patch = sink_patch;
            if (load_case.has_sink_patch)
              {
                case_sink_patch.y_min = load_case.sink_bounds[0];
                case_sink_patch.y_max = load_case.sink_bounds[1];
                case_sink_patch.z_min = load_case.sink_bounds[2];
                case_sink_patch.z_max = load_case.sink_bounds[3];
              }
            HeatProblem3D problem;
            problem.domain = domain;
            problem.subdivisions_x = nx;
            problem.subdivisions_y = ny;
            problem.subdivisions_z = nz;
            problem.polynomial_degree = polynomial_degree;
            problem.conductivity = solid_conductivity;
            problem.source = make_heat_source_field_3d(
              load_case.heat_source, load_case.source_regions, domain);
            problem.cell_conductivity = conductivity;
            if (design_dependent_source)
              {
                problem.cell_sources.resize(n_cells);
                for (std::size_t i = 0; i < n_cells; ++i)
                  problem.cell_sources[i] =
                    heat_source * (1.0 - std::pow(physical_density[i], current_penalty));
              }
            problem.boundaries = sink_patch_boundaries_3d(
              load_cases.empty() ? boundary_fluxes : load_case.boundary_fluxes);
            configure_sink_patch_3d(problem, case_sink_patch);
            if (!response_region.name.empty())
              problem.mean_temperature_region = response_region;
            else if (!response_constraints.empty())
              {
                const auto &constraint = response_constraints.front();
                problem.mean_temperature_region = {
                  constraint.name,
                  constraint.lower[0], constraint.upper[0],
                  constraint.lower[1], constraint.upper[1],
                  constraint.lower[2], constraint.upper[2]};
                problem.mean_temperature_region.response_type =
                  constraint.type;
                problem.mean_temperature_region.ks_parameter =
                  constraint.ks_parameter;
              }
            problem.linear_solver = solver;
            problem.operator_representation = operator_representation;
            problem.linear_solver_options = solver_options;
            const auto state = solve_heat_3d_impl(problem,
              operator_representation != LinearOperatorRepresentation::matrix_free_portable);
            if ((!boundary_fluxes.empty() || !load_case.boundary_fluxes.empty()) &&
                !(state.source_integral + state.prescribed_boundary_flux > 0.))
              throw std::invalid_argument("3D heat cases require positive net heat input");
            optimization_dofs = state.dofs;
            current_state_solve_diagnostics = state.state_solve_diagnostics;
            current_adjoint_solve_diagnostics = state.adjoint_solve_diagnostics;
            current_has_adjoint_solve = state.has_adjoint_solve;
            linear_solve_history.push_back({evaluation_index,
                                            linear_solve_optimization_iteration,
                                            linear_solve_phase,
                                            "state_for_response",
                                            state.state_solve_diagnostics});
            if (state.has_adjoint_solve)
              linear_solve_history.push_back({evaluation_index,
                                              linear_solve_optimization_iteration,
                                              linear_solve_phase,
                                              "adjoint_for_temperature_response",
                                              state.adjoint_solve_diagnostics});
            const double response = response_region.name.empty() ?
              state.compliance :
              (response_region.response_type == "ks_maximum_temperature" ?
                 state.ks_maximum_temperature : state.mean_temperature);
            if (!response_constraints.empty())
              {
                const auto &constraint = response_constraints.front();
                const double constraint_response =
                  constraint.type == "ks_maximum_temperature" ?
                    state.ks_maximum_temperature : state.mean_temperature;
                response_constraint_residuals[0] =
                  (constraint_response - constraint.upper_bound) /
                  constraint.scale;
                for (std::size_t i = 0; i < n_cells; ++i)
                  {
                    const double conductivity_derivative =
                      (role_mapping.material_scales.empty() ? 1.0 :
                     role_mapping.material_scales[i]) * material_stiffness_derivative(
                        physical_density[i], solid_conductivity,
                        void_conductivity, current_penalty,
                        current_ramp_parameter, material_interpolation);
                    response_constraint_physical_sensitivity[i] =
                      conductivity_derivative *
                      state.cell_conductivity_sensitivities[i] /
                      constraint.scale;
                  }
              }
            const bool selected_worst_case =
              aggregation == HeatLoadCaseAggregation::worst_case &&
              response > aggregate_response;
            if (aggregation == HeatLoadCaseAggregation::weighted_sum)
              aggregate_response += load_case.weight * response;
            else if (selected_worst_case)
              aggregate_response = response;
            if (!load_cases.empty())
              current_load_case_responses.push_back(
                {load_case.name, load_case.weight, response});
            for (std::size_t i = 0; i < n_cells; ++i)
              {
                const double conductivity_derivative =
                  (role_mapping.material_scales.empty() ? 1.0 :
                   role_mapping.material_scales[i]) * material_stiffness_derivative(
                    physical_density[i], solid_conductivity,
                    void_conductivity, current_penalty, current_ramp_parameter,
                    material_interpolation);
                double sensitivity = response_region.name.empty() ?
                  -conductivity_derivative * state.cell_gradient_energy[i] :
                  conductivity_derivative *
                    state.cell_conductivity_sensitivities[i];
                if (design_dependent_source)
                  sensitivity -= heat_source * current_penalty *
                    std::pow(physical_density[i], current_penalty - 1.0) *
                    state.cell_source_sensitivities[i];
                if (aggregation == HeatLoadCaseAggregation::weighted_sum)
                  aggregate_physical_sensitivity[i] +=
                    load_case.weight * sensitivity;
                else if (selected_worst_case)
                  aggregate_physical_sensitivity[i] = sensitivity;
              }
          }
        auto host_physical_sensitivity =
          Kokkos::create_mirror_view(physical_sensitivity);
        for (std::size_t i = 0; i < n_cells; ++i)
          host_physical_sensitivity(i) = aggregate_physical_sensitivity[i];
        Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
        if (projection.enabled)
          apply_smooth_heaviside_derivative<ExecutionSpace>(
            unprojected, physical_sensitivity, current_projection_beta,
            thresholds.eroded);
        if (has_domain_regions)
          {
            auto host_sensitivity = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), physical_sensitivity);
            for (std::size_t i = 0; i < n_cells; ++i)
              if (role_mapping.roles[i] != DomainRegionRole::design)
                host_sensitivity(i) = 0.0;
            Kokkos::deep_copy(physical_sensitivity, host_sensitivity);
          }
        auto &full_sensitivity = has_domain_regions ?
          full_design_sensitivity : design_sensitivity;
        if (sensitivity_filter)
          filter.apply_sensitivity(
            has_domain_regions ? filter_input : design,
            physical_sensitivity, full_sensitivity,
            std::max(minimum_density,
                     std::numeric_limits<double>::epsilon()));
        else
          filter.apply_transpose(physical_sensitivity, full_sensitivity);
        if (has_domain_regions)
          gather_active(full_design_sensitivity, design_sensitivity);
        const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), design_sensitivity);
        if (!response_constraints.empty())
          {
            auto host_constraint_sensitivity =
              Kokkos::create_mirror_view(physical_constraint_sensitivity);
            for (std::size_t i = 0; i < n_cells; ++i)
              host_constraint_sensitivity(i) =
                response_constraint_physical_sensitivity[i];
            Kokkos::deep_copy(physical_constraint_sensitivity,
                              host_constraint_sensitivity);
            if (projection.enabled)
              apply_smooth_heaviside_derivative<ExecutionSpace>(
                unprojected, physical_constraint_sensitivity,
                current_projection_beta, thresholds.eroded);
            if (sensitivity_filter)
              filter.apply_sensitivity(
                design, physical_constraint_sensitivity,
                design_constraint_sensitivity,
                std::max(minimum_density,
                         std::numeric_limits<double>::epsilon()));
            else
              filter.apply_transpose(physical_constraint_sensitivity,
                                     design_constraint_sensitivity);
            const auto host_design_constraint_sensitivity =
              Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_constraint_sensitivity);
            if (has_domain_regions)
              {
                current_response_constraint_gradient.resize(n_design);
                for (std::size_t i = 0; i < n_design; ++i)
                  current_response_constraint_gradient[i] =
                    host_design_constraint_sensitivity(active_cell(i));
              }
            else
              current_response_constraint_gradient.assign(
                host_design_constraint_sensitivity.data(),
                host_design_constraint_sensitivity.data() + n_cells);
          }
        current_response_constraint_residuals =
          std::move(response_constraint_residuals);
        double regularization_value = 0.0;
        Kokkos::View<double *, MemorySpace> regularization_sensitivity(
          "heat_3d_regularization_sensitivity", n_cells);
        if (regularization.type != DensityRegularizationType::none)
          regularization_value =
            evaluate_density_regularization_design_gradient<ExecutionSpace>(
              filter, unprojected, reported, physical_sensitivity,
              regularization_sensitivity, nx, ny, nz, domain.extent[0] / nx, domain.extent[1] / ny,
              domain.extent[2] / nz, cell_volume, current_regularization, sensitivity_filter,
              projection.enabled, current_projection_beta,
              thresholds.intermediate);
        const auto host_regularization_sensitivity =
          Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), regularization_sensitivity);
        const double objective = aggregate_response + regularization_value;
        current_volume_density = std::move(volume_density);
        std::vector<double> design_gradient(n_design);
        for (std::size_t i = 0; i < n_design; ++i)
          design_gradient[i] = host_design_sensitivity(i) +
            host_regularization_sensitivity(active_cell(i));
        return std::make_pair(std::move(reported_density),
                              std::make_pair(objective,
                                             std::move(design_gradient)));
      };

      double projection_volume_correction_seconds = 0.0;
      double gradient_evaluation_seconds = 0.0;
      double optimizer_update_seconds = 0.0;
      const double model_setup_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - model_setup_start).count();
      auto evaluate_timed_design = [&]() {
        const auto gradient_start = std::chrono::steady_clock::now();
        auto evaluated = evaluate();
        gradient_evaluation_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - gradient_start).count();
        return evaluated;
      };
      auto time_projection_correction = [&](auto &&...arguments) {
        ExecutionSpace().fence();
        const auto correction_start = std::chrono::steady_clock::now();
        correct_projected_design_volume<ExecutionSpace>(arguments...);
        ExecutionSpace().fence();
        projection_volume_correction_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - correction_start).count();
      };
      auto time_optimizer_update = [&](auto update) {
        ExecutionSpace().fence();
        const auto update_start = std::chrono::steady_clock::now();
        update();
        ExecutionSpace().fence();
        optimizer_update_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - update_start).count();
      };
      if (projection.enabled)
        time_projection_correction(
          filter, design, design, unprojected, physical, volumes,
          volume_fraction * total_volume, 1.0, minimum_density, 1.0,
          current_projection_beta, thresholds.dilated);
      auto current = evaluate_timed_design();
      update_volume_gradient();
      HeatOptimizationResult result;
      result.optimization_dofs = optimization_dofs;
      result.filter_neighbor_count = filter.neighbor_count();
      result.initial_objective = current.second.first;
      result.initial_load_case_responses = current_load_case_responses;
      result.initial_response_constraint_residuals =
        current_response_constraint_residuals;
      result.history.reserve(iterations + 1);
      auto volume_fraction_of = [&](const std::vector<double> &density) {
        double volume = 0.0;
        for (std::size_t i = 0; i < n_design; ++i)
          volume += density[active_cell(i)] * cell_volume;
        return volume / (static_cast<double>(n_design) * cell_volume);
      };
      const double normalized_volume_constraint_scale =
        normalized_active_volume_constraint_scale(
          n_design, cell_volume, volume_fraction);
      result.history.push_back({0, current.second.first,
                                volume_fraction_of(current_volume_density), 0.0,
                                material_interpolation_name(material_interpolation),
                                material_parameter_value(material_interpolation,
                                                         current_penalty,
                                                         current_ramp_parameter),
                                projection.enabled ? current_projection_beta : 0.0,
                                gray_fraction(current.first),
                                current_state_solve_diagnostics,
                                current_adjoint_solve_diagnostics,
                                current_has_adjoint_solve});
      OptimalityCriteria<ExecutionSpace> optimality_criteria;
      MovingAsymptotes<ExecutionSpace> moving_asymptotes;
      BidirectionalEvolution<ExecutionSpace> bidirectional_evolution;
      ConstrainedMovingAsymptotes<ExecutionSpace>
        constrained_moving_asymptotes;
      const auto optimization_loop_start = std::chrono::steady_clock::now();
      unsigned int completed_iterations = 0;
      result.stop_reason = iterations == 0 ? "fixed_density_reference" :
                                             "iteration_limit";
      for (unsigned int iteration = 0; iteration < iterations; ++iteration)
        {
          if (projection.enabled)
            {
              const double previous_beta = current_projection_beta;
              current_projection_beta = projection_continuation_beta(
                projection.beta, projection.beta_final,
                projection.continuation_iterations, iteration + 1);
              if (current_projection_beta != previous_beta)
                {
                  linear_solve_optimization_iteration = iteration + 1;
                  linear_solve_phase = "pre_update_projected_design";
                  current = evaluate_timed_design();
                }
            }
          update_volume_gradient();
          double optimizer_target_volume = projection.enabled ?
            projection_linearized_volume_target<ExecutionSpace>(
              design, design_volume_gradient,
              volume_fraction_of(current_volume_density) * total_volume,
              volume_fraction * total_volume) :
            volume_fraction * total_volume;
          if (has_domain_regions && !projection.enabled &&
              (optimizer_type == OptimizerType::optimality_criteria ||
               optimizer_type == OptimizerType::moving_asymptotes))
            {
              const double design_domain_volume =
                static_cast<double>(n_design) * cell_volume;
              const auto host_active_design =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design);
              const auto host_active_volume_gradient =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design_volume_gradient);
              double linearized_design_volume = 0.0;
              for (std::size_t i = 0; i < n_design; ++i)
                linearized_design_volume += host_active_design(i) *
                  host_active_volume_gradient(i);
              const double fixed_volume_offset =
                volume_fraction_of(current_volume_density) *
                  design_domain_volume - linearized_design_volume;
              optimizer_target_volume = volume_fraction * design_domain_volume -
                fixed_volume_offset;
            }
          auto host_sensitivity = Kokkos::create_mirror_view(design_sensitivity);
          for (std::size_t i = 0; i < n_design; ++i)
            host_sensitivity(i) = current.second.second[i];
          Kokkos::deep_copy(design_sensitivity, host_sensitivity);
          if (response_constraints.empty())
            time_optimizer_update([&]() { update_design(optimizer_type,
                          optimality_criteria,
                          moving_asymptotes,
                          bidirectional_evolution,
                          design,
                          design_sensitivity,
                          design_volume_gradient,
                          updated,
                          optimizer_target_volume,
                          move_limit,
                          minimum_density,
                          1.0); });
          else
            {
              using ConstraintGradientView =
                typename ConstrainedMovingAsymptotes<ExecutionSpace>::
                  ConstraintGradientView;
              ConstraintGradientView constraint_gradients(
                "heat_3d_mma_constraint_gradients", 2, n_design);
              auto host_constraint_gradients =
                Kokkos::create_mirror_view(constraint_gradients);
              const auto host_volume_gradient =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design_volume_gradient);
              for (std::size_t i = 0; i < n_design; ++i)
                {
                  host_constraint_gradients(0, i) =
                    host_volume_gradient(i) /
                    normalized_volume_constraint_scale;
                  host_constraint_gradients(1, i) =
                    current_response_constraint_gradient[i];
                }
              Kokkos::deep_copy(constraint_gradients,
                                host_constraint_gradients);
              time_optimizer_update([&]() { update_design_with_constraints(
                optimizer_type, constrained_moving_asymptotes, design,
                design_sensitivity, constraint_gradients,
                {volume_fraction_of(current_volume_density) /
                   volume_fraction - 1.0,
                 current_response_constraint_residuals.front()},
                updated, move_limit, minimum_density, 1.0); });
            }
          if (projection.enabled)
            time_projection_correction(
              filter, design, updated, unprojected, physical, volumes,
              volume_fraction * total_volume, move_limit, minimum_density, 1.0,
              current_projection_beta, thresholds.dilated);
          double maximum_change = 0.0;
          Kokkos::parallel_reduce(
            "heat_3d_max_design_change",
            Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
            KOKKOS_LAMBDA(const std::size_t i, double &maximum) {
              maximum = fmax(maximum, fabs(updated(i) - design(i)));
            },
            Kokkos::Max<double>(maximum_change));
          ExecutionSpace().fence();
          Kokkos::deep_copy(design, updated);
          current_penalty = simp_continuation_penalty(
            penalty, penalty_final, penalty_continuation_iterations,
            iteration + 1);
          current_ramp_parameter = ramp_continuation_parameter(
            ramp_parameter, ramp_target, ramp_parameter_continuation_iterations,
            iteration + 1);
          current_regularization = regularization_at_iteration(regularization, iteration + 1);
          linear_solve_optimization_iteration = iteration + 1;
          linear_solve_phase = "updated_design";
          current = evaluate_timed_design();
          result.history.push_back({iteration + 1,
                                    current.second.first,
                                    volume_fraction_of(current_volume_density),
                                    maximum_change,
                                    material_interpolation_name(material_interpolation),
                                    material_parameter_value(material_interpolation,
                                                             current_penalty,
                                                             current_ramp_parameter),
                                    projection.enabled ? current_projection_beta : 0.0,
                                    gray_fraction(current.first),
                                    current_state_solve_diagnostics,
                                    current_adjoint_solve_diagnostics,
                                    current_has_adjoint_solve});
          completed_iterations = iteration + 1;
          if (change_tolerance > 0.0 && maximum_change <= change_tolerance)
            {
              result.stop_reason = "change_tolerance";
              break;
            }
        }
      ExecutionSpace().fence();
      result.optimization_loop_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      optimization_loop_start).count();
      record_regularization_weights(result.history, regularization);
      result.linear_solve_history = std::move(linear_solve_history);
      result.final_objective = current.second.first;
      result.final_volume_fraction = volume_fraction_of(current_volume_density);
      result.iterations = completed_iterations;
      result.final_density = std::move(current.first);
      {
        const auto final_design = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), design);
        result.final_design.resize(n_design);
        for (std::size_t i = 0; i < n_design; ++i)
          result.final_design[i] = final_design(i);
      }
      result.final_load_case_responses = current_load_case_responses;
      result.final_response_constraint_residuals =
        current_response_constraint_residuals;
      if (optimizer_type == OptimizerType::moving_asymptotes &&
          response_constraints.size() == 1)
        {
          // Use the final true PDE/adjoint gradients. Constrained MMA's
          // reciprocal subproblem multipliers are not NLP multipliers.
          update_volume_gradient();
          const auto host_design = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), design);
          const auto host_volume_gradient =
            Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), design_volume_gradient);
          std::vector<double> volume_gradient(n_design);
          std::vector<double> response_gradient(n_design);
          for (std::size_t i = 0; i < n_design; ++i)
            {
              const std::size_t cell = active_cell(i);
              volume_gradient[i] =
                host_volume_gradient(i) /
                normalized_volume_constraint_scale;
              response_gradient[i] = current_response_constraint_gradient[i];
            }
          result.original_inequality_kkt =
            estimate_original_inequality_kkt(
              current.second.second,
              {{volume_fraction_of(current_volume_density) /
                  volume_fraction - 1.0,
                std::move(volume_gradient)},
               {current_response_constraint_residuals.front(),
                std::move(response_gradient)}},
              result.final_design, minimum_density, 1.0);
          result.has_original_inequality_kkt = true;
        }
      result.model_setup_seconds = model_setup_seconds;
      result.projection_volume_correction_seconds = projection_volume_correction_seconds;
      result.gradient_evaluation_seconds = gradient_evaluation_seconds;
      result.optimizer_update_seconds = optimizer_update_seconds;
      return result;
    }
  }

  HeatOptimizationResult optimize_heat_volume_to_sink_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const double solid_conductivity,
    const double heat_source,
    const double volume_fraction,
    const unsigned int iterations,
    const double filter_radius,
    const double move_limit,
    const bool use_cuda,
    const LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const LinearOperatorRepresentation operator_representation,
    const OptimizerType optimizer_type,
    const bool sensitivity_filter,
    const double penalty,
    const double penalty_final,
    const unsigned int penalty_continuation_iterations,
    const MaterialInterpolation material_interpolation,
    const double ramp_parameter,
    const double ramp_parameter_final,
    const unsigned int ramp_parameter_continuation_iterations,
    const SmoothProjectionOptions &projection,
    const DensityRegularizationOptions &regularization,
    const double change_tolerance,
    const double minimum_density,
    const double minimum_conductivity_ratio,
    const HeatSourceRegions &source_regions,
    const HeatSinkPatch3D &sink_patch,
    const std::vector<HeatLoadCase> &load_cases,
    const HeatLoadCaseAggregation aggregation,
    const std::vector<HeatResponseConstraint> &constraints,
    const unsigned int polynomial_degree, const bool on_the_fly_filter,
    const DomainRegions3D &domain_regions,
    const std::vector<double> &initial_design,
    const DomainGeometry3D &domain,
    const HeatBoundaryFluxes3D &boundary_fluxes)
  {
    if (polynomial_degree < 1 || polynomial_degree > 2 ||
        (polynomial_degree > 1 &&
         operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
      throw std::invalid_argument(
        "Q2 3D heat does not support matrix_free_cpu");
    validate_heat_load_cases(load_cases, 3);
    validate_heat_load_case_aggregation(aggregation, load_cases);
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_heat_optimization_3d<Kokkos::Cuda>(subdivisions_x,
                                                       subdivisions_y,
                                                       subdivisions_z,
                                                       solid_conductivity,
                                                       heat_source,
                                                       volume_fraction,
                                                       iterations,
                                                       filter_radius,
                                                       move_limit,
                                                       solver,
                                                       solver_options,
                                                       operator_representation,
                                                       optimizer_type,
                                                       HeatRegion3D{},
                                                       sensitivity_filter,
                                                       penalty,
                                                       penalty_final,
                                                       penalty_continuation_iterations,
                                                       material_interpolation,
                                                       ramp_parameter,
                                                       ramp_parameter_final,
                                                       ramp_parameter_continuation_iterations,
                                                       projection,
                                                       regularization,
                                                       change_tolerance,
                                                       minimum_density,
                                                       minimum_conductivity_ratio,
                                                       source_regions,
                                                       sink_patch,
                                                       load_cases,
                                                       aggregation,
                                                       constraints,
                                                       polynomial_degree, on_the_fly_filter,
                                                       domain_regions,
                                                       initial_design, domain, boundary_fluxes);
#else
        throw std::invalid_argument("CUDA backend requested but Kokkos CUDA is unavailable");
#endif
      }
    return run_heat_optimization_3d<Kokkos::Serial>(subdivisions_x,
                                                     subdivisions_y,
                                                     subdivisions_z,
                                                     solid_conductivity,
                                                     heat_source,
                                                     volume_fraction,
                                                     iterations,
                                                     filter_radius,
                                                     move_limit,
                                                     solver,
                                                     solver_options,
                                                     operator_representation,
                                                     optimizer_type,
                                                     HeatRegion3D{},
                                                     sensitivity_filter,
                                                     penalty,
                                                     penalty_final,
                                                     penalty_continuation_iterations,
                                                     material_interpolation,
                                                     ramp_parameter,
                                                     ramp_parameter_final,
                                                     ramp_parameter_continuation_iterations,
                                                     projection,
                                                     regularization,
                                                     change_tolerance,
                                                     minimum_density,
                                                     minimum_conductivity_ratio,
                                                     source_regions,
                                                     sink_patch,
                                                     load_cases,
                                                     aggregation,
                                                     constraints,
                                                     polynomial_degree, on_the_fly_filter,
                                                     domain_regions,
                                                     initial_design, domain, boundary_fluxes);
  }

  HeatOptimizationResult optimize_heat_mean_temperature_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const double solid_conductivity,
    const double heat_source,
    const double volume_fraction,
    const unsigned int iterations,
    const double filter_radius,
    const double move_limit,
    const HeatRegion3D &region,
    const bool use_cuda,
    const LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const LinearOperatorRepresentation operator_representation,
    const OptimizerType optimizer_type,
    const bool sensitivity_filter,
    const double penalty,
    const double penalty_final,
    const unsigned int penalty_continuation_iterations,
    const MaterialInterpolation material_interpolation,
    const double ramp_parameter,
    const double ramp_parameter_final,
    const unsigned int ramp_parameter_continuation_iterations,
    const SmoothProjectionOptions &projection,
    const DensityRegularizationOptions &regularization,
    const double change_tolerance,
    const double minimum_density,
    const double minimum_conductivity_ratio,
    const HeatSourceRegions &source_regions,
    const HeatSinkPatch3D &sink_patch, const bool on_the_fly_filter,
    const DomainGeometry3D &domain, const bool design_dependent_source)
  {
    if (region.name.empty())
      throw std::invalid_argument(
        "3D mean-temperature optimization requires a named response region");
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_heat_optimization_3d<Kokkos::Cuda>(
          subdivisions_x, subdivisions_y, subdivisions_z, solid_conductivity,
          heat_source, volume_fraction, iterations, filter_radius, move_limit,
          solver, solver_options, operator_representation, optimizer_type,
          region, sensitivity_filter, penalty, penalty_final,
          penalty_continuation_iterations, material_interpolation,
          ramp_parameter, ramp_parameter_final,
          ramp_parameter_continuation_iterations, projection,
          regularization, change_tolerance, minimum_density,
          minimum_conductivity_ratio, source_regions, sink_patch, {},
          HeatLoadCaseAggregation::weighted_sum, {}, 1, on_the_fly_filter, {}, {},
          domain, {}, design_dependent_source);
#else
        throw std::invalid_argument(
          "CUDA backend requested but Kokkos CUDA is unavailable");
#endif
      }
    return run_heat_optimization_3d<Kokkos::Serial>(
      subdivisions_x, subdivisions_y, subdivisions_z, solid_conductivity,
      heat_source, volume_fraction, iterations, filter_radius, move_limit,
      solver, solver_options, operator_representation, optimizer_type, region,
      sensitivity_filter, penalty, penalty_final,
      penalty_continuation_iterations, material_interpolation,
      ramp_parameter, ramp_parameter_final,
      ramp_parameter_continuation_iterations, projection,
      regularization, change_tolerance, minimum_density,
      minimum_conductivity_ratio, source_regions, sink_patch, {},
      HeatLoadCaseAggregation::weighted_sum, {}, 1, on_the_fly_filter, {}, {},
      domain, {}, design_dependent_source);
  }

  void write_heat_density_vtu_3d(const unsigned int subdivisions_x,
                                 const unsigned int subdivisions_y,
                                 const unsigned int subdivisions_z,
                                 const std::vector<double> &physical_density,
                                 const std::string &file_path,
    const DomainGeometry3D &domain)
  {
    using namespace dealii;
    const std::size_t n_cells = static_cast<std::size_t>(subdivisions_x) *
      subdivisions_y * subdivisions_z;
    if (!domain.is_valid() || subdivisions_x == 0 || subdivisions_y == 0 ||
        subdivisions_z == 0 ||
        file_path.empty() || physical_density.size() != n_cells)
      throw std::invalid_argument("3D heat density output size mismatch");
    for (const double density : physical_density)
      if (!std::isfinite(density) || density < 0.0 || density > 1.0)
        throw std::invalid_argument("physical 3D heat densities must be in [0, 1]");
    Triangulation<3> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation,
      {subdivisions_x, subdivisions_y, subdivisions_z},
      box_corner(domain, 0.), box_corner(domain, 1.));
    FE_Q<3> finite_element(1);
    DoFHandler<3> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    Vector<double> cell_density(triangulation.n_active_cells());
    for (const auto &cell : dof_handler.active_cell_iterators())
      cell_density(cell->active_cell_index()) =
        physical_density[cell->active_cell_index()];
    DataOut<3> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(cell_density, "density", DataOut<3>::type_cell_data);
    data_out.build_patches();
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error("cannot open 3D heat density output file");
    data_out.write_vtu(output);
  }
}
