#include "Heat.hpp"
#include "PortableHeatQ1.hpp"

#include "../Design/DensityFilter.hpp"
#include "DesignMetrics.hpp"
#include "Material.hpp"
#include "../Optimizers/OptimizerUpdate.hpp"
#include "../Optimizers/ConstrainedMovingAsymptotes.hpp"
#include "../Optimizers/ProjectedKKT.hpp"
#include "../Optimizers/SpectralVolumeStep.hpp"
#include "../Optimizers/QuasiNewtonVolumeStep.hpp"
#include "../Solvers/LinearSolver.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/diagonal_matrix.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/matrix_free/fe_evaluation.h>
#include <deal.II/matrix_free/matrix_free.h>
#include <deal.II/matrix_free/tools.h>
#include <deal.II/multigrid/mg_constrained_dofs.h>
#include <deal.II/multigrid/mg_coarse.h>
#include <deal.II/multigrid/mg_matrix.h>
#include <deal.II/multigrid/mg_smoother.h>
#include <deal.II/multigrid/mg_transfer.h>
#include <deal.II/multigrid/multigrid.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/vector_tools.h>

#include <array>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace topd2
{
  static HeatManufacturedResult solve_heat_impl(const HeatProblem &problem,
                                                bool compute_boundary_flux);

  namespace
  {
    using namespace dealii;

    class CallbackFunction : public Function<2>
    {
    public:
      explicit CallbackFunction(const HeatScalarField &callback)
        : callback(callback)
      {}

      double value(const Point<2> &point,
                   const unsigned int = 0) const override
      {
        return callback(point);
      }

    private:
      const HeatScalarField &callback;
    };

    unsigned int gmsh_refinement_level(
      const Triangulation<2> &triangulation,
      const unsigned int effective_subdivisions_x,
      const unsigned int effective_subdivisions_y)
    {
      std::vector<double> x_coordinates;
      std::vector<double> y_coordinates;
      for (const auto &cell : triangulation.active_cell_iterators())
        for (unsigned int vertex = 0;
             vertex < GeometryInfo<2>::vertices_per_cell; ++vertex)
          {
            x_coordinates.push_back(cell->vertex(vertex)[0]);
            y_coordinates.push_back(cell->vertex(vertex)[1]);
          }
      const auto unique_coordinates = [](std::vector<double> &coordinates) {
        std::sort(coordinates.begin(), coordinates.end());
        const double extent = coordinates.empty() ? 0.0 :
          coordinates.back() - coordinates.front();
        const double tolerance = 1e-10 * std::max(1.0, extent);
        coordinates.erase(
          std::unique(coordinates.begin(), coordinates.end(),
                      [tolerance](const double a, const double b) {
                        return std::abs(a - b) <= tolerance;
                      }),
          coordinates.end());
      };
      unique_coordinates(x_coordinates);
      unique_coordinates(y_coordinates);
      if (x_coordinates.size() < 2 || y_coordinates.size() < 2)
        throw std::invalid_argument(
          "Gmsh refinement requires a nonempty structured quadrilateral grid");
      const unsigned int base_x = x_coordinates.size() - 1;
      const unsigned int base_y = y_coordinates.size() - 1;
      if (triangulation.n_active_cells() >
          static_cast<std::size_t>(base_x) * base_y ||
          effective_subdivisions_x % base_x != 0 ||
          effective_subdivisions_y % base_y != 0)
        throw std::invalid_argument(
          "Gmsh refinement subdivisions do not match the imported grid");
      const unsigned int scale_x = effective_subdivisions_x / base_x;
      const unsigned int scale_y = effective_subdivisions_y / base_y;
      if (scale_x != scale_y || scale_x == 0 ||
          (scale_x & (scale_x - 1)) != 0)
        throw std::invalid_argument(
          "Gmsh refinement requires the same power-of-two scale in x and y");
      for (std::size_t i = 1; i < x_coordinates.size(); ++i)
        if (std::abs((x_coordinates[i] - x_coordinates[i - 1]) -
                     (x_coordinates[1] - x_coordinates[0])) >
            1e-10 * std::max(1.0, x_coordinates.back() - x_coordinates.front()))
          throw std::invalid_argument(
            "Gmsh refinement currently requires uniform x spacing");
      for (std::size_t i = 1; i < y_coordinates.size(); ++i)
        if (std::abs((y_coordinates[i] - y_coordinates[i - 1]) -
                     (y_coordinates[1] - y_coordinates[0])) >
            1e-10 * std::max(1.0, y_coordinates.back() - y_coordinates.front()))
          throw std::invalid_argument(
            "Gmsh refinement currently requires uniform y spacing");
      unsigned int level = 0;
      for (unsigned int scale = scale_x; scale > 1; scale >>= 1)
        ++level;
      return level;
    }

    unsigned int boundary_id(const Point<2> &point,
                             const DomainGeometry2D &domain)
    {
      const double tolerance = domain.coordinate_tolerance();
      if (std::abs(point[0] - domain.origin_x) < tolerance)
        return 0;
      if (std::abs(point[0] - domain.x_max()) < tolerance)
        return 1;
      if (std::abs(point[1] - domain.origin_y) < tolerance)
        return 2;
      if (std::abs(point[1] - domain.y_max()) < tolerance)
        return 3;
      throw std::logic_error("2D heat boundary face is outside its domain box");
    }

    HeatProblem make_volume_to_sink_problem(
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y,
      const double heat_source,
      const std::vector<double> &cell_conductivity,
      const HeatSinkPatch2D &sink_patch,
      const HeatSourceRegions &source_regions,
      const DomainGeometry2D &domain,
      const HeatBoundaryFluxes2D &boundary_fluxes = {})
    {
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 2D heat domain geometry");
      validate_heat_sink_patch_2d(sink_patch);
      HeatProblem problem;
      problem.subdivisions_x = subdivisions_x;
      problem.subdivisions_y = subdivisions_y;
      problem.domain = domain;
      problem.source = make_heat_source_field_2d(heat_source, source_regions,
                                                 domain);
      problem.cell_conductivity = cell_conductivity;
      problem.boundaries = {
        {0, HeatBoundaryType::insulated, {}},
        {1, HeatBoundaryType::insulated, {}},
        {2, HeatBoundaryType::insulated, {}},
        {3, HeatBoundaryType::insulated, {}},
        {4, HeatBoundaryType::dirichlet, [](const Point<2> &) { return 0.0; }}};
      std::set<unsigned int> configured_flux_ids;
      for (const auto &[boundary_id, flux] : boundary_fluxes)
        {
          if (boundary_id >= 4 || !std::isfinite(flux) || flux == 0.0 ||
              !configured_flux_ids.insert(boundary_id).second)
            throw std::invalid_argument(
              "heat boundary fluxes require unique non-sink IDs in [0, 3] and finite nonzero values");
          problem.boundaries[boundary_id] = {
            boundary_id, HeatBoundaryType::flux,
            [flux](const Point<2> &) { return flux; }};
        }
      std::vector<std::array<double, 2>> physical_intervals;
      std::vector<double> fallback_centers;
      for (const auto &interval : heat_sink_intervals_2d(sink_patch))
        {
          const double lower = domain.y(interval[0]);
          const double upper = domain.y(interval[1]);
          physical_intervals.push_back(
            std::array<double, 2>{{lower, upper}});
          bool any_face_center_selected = false;
          for (unsigned int i = 0; i < subdivisions_y; ++i)
            {
              const double y = domain.y((i + 0.5) / subdivisions_y);
              any_face_center_selected |= y >= lower && y <= upper;
            }
          if (!any_face_center_selected)
            {
              const unsigned int nearest_face = std::min(
                subdivisions_y - 1,
                static_cast<unsigned int>(std::max(
                  0.0, std::floor(0.5 * (interval[0] + interval[1]) *
                                  subdivisions_y))));
              fallback_centers.push_back(domain.y(
                (nearest_face + 0.5) / subdivisions_y));
            }
        }
      problem.boundary_id_selector =
        [physical_intervals = std::move(physical_intervals),
         fallback_centers = std::move(fallback_centers)](
          const Point<2> &point, const unsigned int geometric_id) {
          if (geometric_id != 0)
            return geometric_id;
          const bool inside = std::any_of(
            physical_intervals.begin(), physical_intervals.end(),
            [&point](const auto &interval) {
              return point[1] >= interval[0] && point[1] <= interval[1];
            });
          const bool nearest_fallback = std::any_of(
            fallback_centers.begin(), fallback_centers.end(),
            [&point](const double center) {
              return std::abs(point[1] - center) <= 1e-12;
            });
          return inside || nearest_fallback ? 4u : geometric_id;
        };
      return problem;
    }

    std::vector<unsigned int> resolve_gmsh_structured_cell_order(
      const std::string &mesh_file,
      const std::vector<std::pair<unsigned int, unsigned int>> &boundary_remapping,
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y,
      const DomainGeometry2D &domain)
    {
      if (mesh_file.empty() || subdivisions_x == 0 || subdivisions_y == 0 ||
          !domain.is_valid())
        throw std::invalid_argument("invalid imported heat mesh mapping inputs");
      if (boundary_remapping.empty())
        throw std::invalid_argument(
          "imported heat optimization requires Gmsh boundary remapping");

      std::map<unsigned int, unsigned int> solver_boundary_ids;
      bool has_sink_group = false;
      for (const auto &[physical_id, solver_id] : boundary_remapping)
        {
          if (solver_id > 4 ||
              !solver_boundary_ids.emplace(physical_id, solver_id).second)
            throw std::invalid_argument(
              "Gmsh heat boundary remapping requires unique physical IDs and canonical IDs in [0, 4]");
          has_sink_group = has_sink_group || solver_id == 4;
        }
      if (!has_sink_group)
        throw std::invalid_argument(
          "imported heat optimization requires a physical sink group mapped to canonical boundary ID 4");

      Triangulation<2> triangulation;
      std::ifstream input(mesh_file);
      if (!input)
        throw std::invalid_argument("could not open Gmsh mesh file: " + mesh_file);
      GridIn<2> grid_in;
      grid_in.attach_triangulation(triangulation);
      grid_in.read_msh(input);
      const unsigned int refinement_level = gmsh_refinement_level(
        triangulation, subdivisions_x, subdivisions_y);
      if (refinement_level > 0)
        triangulation.refine_global(refinement_level);

      const std::size_t n_cells =
        static_cast<std::size_t>(subdivisions_x) * subdivisions_y;
      if (triangulation.n_active_cells() > n_cells)
        throw std::invalid_argument(
          "imported heat optimization has more cells than its structured grid");

      const double dx = domain.width / subdivisions_x;
      const double dy = domain.height / subdivisions_y;
      const double tolerance = std::max(
        domain.coordinate_tolerance(), 1e-10 * std::max(dx, dy));
      const auto near = [tolerance](const double a, const double b) {
        return std::abs(a - b) <= tolerance;
      };
      const unsigned int invalid_cell =
        std::numeric_limits<unsigned int>::max();
      std::vector<unsigned int> structured_to_active(n_cells, invalid_cell);
      std::vector<unsigned char> active_indices_seen(
        triangulation.n_active_cells(), 0);
      bool saw_sink_face = false;

      for (const auto &cell : triangulation.active_cell_iterators())
        {
          if (!cell->reference_cell().is_hyper_cube())
            throw std::invalid_argument(
              "imported heat optimization currently requires quadrilateral Gmsh cells");
          const auto center = cell->center();
          const double x_position =
            (center[0] - domain.origin_x) / dx - 0.5;
          const double y_position =
            (center[1] - domain.origin_y) / dy - 0.5;
          const auto x_index = static_cast<long long>(std::llround(x_position));
          const auto y_index = static_cast<long long>(std::llround(y_position));
          if (x_index < 0 || x_index >= subdivisions_x ||
              y_index < 0 || y_index >= subdivisions_y ||
              !near(center[0], domain.origin_x + (x_index + 0.5) * dx) ||
              !near(center[1], domain.origin_y + (y_index + 0.5) * dy))
            throw std::invalid_argument(
              "imported heat mesh cell centers do not match the configured uniform grid");

          const unsigned int structured_index =
            static_cast<unsigned int>(y_index) * subdivisions_x +
            static_cast<unsigned int>(x_index);
          const auto active_index = cell->active_cell_index();
          if (structured_to_active[structured_index] != invalid_cell ||
              active_index >= active_indices_seen.size() ||
              active_indices_seen[active_index])
            throw std::invalid_argument(
              "imported heat mesh does not provide unique structured cell coverage");
          structured_to_active[structured_index] = active_index;
          active_indices_seen[active_index] = 1;

          const double x0 = domain.origin_x + x_index * dx;
          const double x1 = x0 + dx;
          const double y0 = domain.origin_y + y_index * dy;
          const double y1 = y0 + dy;
          std::array<unsigned char, 4> corners{};
          for (unsigned int vertex = 0; vertex < GeometryInfo<2>::vertices_per_cell;
               ++vertex)
            {
              const auto &point = cell->vertex(vertex);
              const bool left = near(point[0], x0);
              const bool right = near(point[0], x1);
              const bool bottom = near(point[1], y0);
              const bool top = near(point[1], y1);
              unsigned int corner = 4;
              if (left && bottom)
                corner = 0;
              else if (right && bottom)
                corner = 1;
              else if (right && top)
                corner = 2;
              else if (left && top)
                corner = 3;
              if (corner == 4 || corners[corner])
                throw std::invalid_argument(
                  "imported heat optimization requires axis-aligned uniform quadrilaterals");
              corners[corner] = 1;
            }

          for (const auto &face : cell->face_iterators())
            if (face->at_boundary())
              {
                const auto found = solver_boundary_ids.find(face->boundary_id());
                if (found == solver_boundary_ids.end())
                  throw std::invalid_argument(
                    "Gmsh boundary face has no physical-tag remapping");
                saw_sink_face = saw_sink_face || found->second == 4;
              }
        }

      if (std::find(active_indices_seen.begin(), active_indices_seen.end(), 0) !=
          active_indices_seen.end())
        throw std::invalid_argument(
          "imported heat mesh does not map every active cell exactly once");
      if (!saw_sink_face)
        throw std::invalid_argument(
          "Gmsh sink boundary mapping selects no boundary faces");
      return structured_to_active;
    }

    struct HeatDesignEvaluation
    {
      unsigned int dofs = 0;
      double objective = 0.0;
      std::vector<double> sensitivities;
      std::vector<double> physical_density;
      std::vector<double> volume_density;
      LinearSolveDiagnostics state_solve_diagnostics;
      LinearSolveDiagnostics adjoint_solve_diagnostics;
      bool has_adjoint_solve = false;
      std::vector<HeatLoadCaseResponse> load_case_responses;
      std::vector<HeatLinearSolveRecord> load_case_solve_records;
      std::vector<double> response_constraint_residuals;
      std::vector<std::vector<double>> response_constraint_sensitivities;
    };

    struct HeatDomainRoleMapping
    {
      std::vector<HeatDomainRegionRole> roles;
      std::vector<unsigned int> active_cells;
      std::vector<double> material_scales;
    };

    HeatDomainRoleMapping resolve_heat_domain_roles(
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y,
      const DomainGeometry2D &domain,
      const HeatDomainRegions &regions,
      const std::vector<HeatDomainRegionRole> &explicit_cell_roles = {})
    {
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      HeatDomainRoleMapping mapping;
      if (!explicit_cell_roles.empty())
        {
          if (explicit_cell_roles.size() != n_cells)
            throw std::invalid_argument(
              "explicit heat cell role map does not match the structured mesh cell count");
          mapping.roles = explicit_cell_roles;
          for (unsigned int cell = 0; cell < n_cells; ++cell)
            {
              const auto role = mapping.roles[cell];
              if (role != HeatDomainRegionRole::design &&
                  role != HeatDomainRegionRole::nondesign_solid &&
                  role != HeatDomainRegionRole::nondesign_void)
                throw std::invalid_argument(
                  "explicit heat cell role map contains an unsupported role");
              if (role == HeatDomainRegionRole::design)
                mapping.active_cells.push_back(cell);
            }
          if (mapping.active_cells.empty())
            throw std::invalid_argument(
              "explicit heat cell role map must leave at least one design cell");
          if (!regions.empty())
            {
              const auto material_regions = resolve_heat_domain_roles(
                subdivisions_x, subdivisions_y, domain, regions);
              mapping.material_scales = material_regions.material_scales;
              for (unsigned int cell = 0; cell < n_cells; ++cell)
                if (mapping.material_scales[cell] != 1.0 &&
                    mapping.roles[cell] == HeatDomainRegionRole::nondesign_void)
                  throw std::invalid_argument(
                    "heat material assignment cannot select a keep-out cell");
            }
          return mapping;
        }
      if (regions.empty())
        return mapping;

      mapping.roles.assign(n_cells, HeatDomainRegionRole::design);
      mapping.material_scales.assign(n_cells, 1.0);
      std::vector<unsigned char> assigned(n_cells, 0);
      std::set<std::string> names;
      const double dx = domain.width / subdivisions_x;
      const double dy = domain.height / subdivisions_y;
      const double tolerance = domain.coordinate_tolerance();
      const auto aligned_index = [tolerance](const double coordinate,
                                             const double origin,
                                             const double spacing,
                                             const unsigned int extent) {
        const double position = (coordinate - origin) / spacing;
        if (!std::isfinite(position) || position < -1e-10 ||
            position > static_cast<double>(extent) + 1e-10)
          throw std::invalid_argument(
            "heat domain region bounds must lie inside the generated mesh");
        const auto index = static_cast<long long>(std::llround(position));
        if (index < 0 || index > static_cast<long long>(extent) ||
            std::abs(coordinate -
                     (origin + static_cast<double>(index) * spacing)) >
              tolerance)
          throw std::invalid_argument(
            "heat domain region bounds must align with generated cell faces");
        return static_cast<unsigned int>(index);
      };

      for (const auto &region : regions)
        {
          if (region.name.empty() || !names.insert(region.name).second)
            throw std::invalid_argument(
              "heat domain region names must be nonempty and unique");
          if (!std::isfinite(region.material_scale) || region.material_scale <= 0.0 ||
              (region.role == HeatDomainRegionRole::nondesign_void &&
               region.material_scale != 1.0))
            throw std::invalid_argument("invalid heat region material scale");
          if (region.role != HeatDomainRegionRole::design &&
              region.role != HeatDomainRegionRole::nondesign_solid &&
              region.role != HeatDomainRegionRole::nondesign_void)
            throw std::invalid_argument("unsupported heat domain region role");
          for (unsigned int axis = 0; axis < 2; ++axis)
            if (!std::isfinite(region.lower[axis]) ||
                !std::isfinite(region.upper[axis]) ||
                !(region.lower[axis] < region.upper[axis]))
              throw std::invalid_argument(
                "heat domain region bounds must be finite increasing intervals");

          const unsigned int x0 = aligned_index(
            region.lower[0], domain.origin_x, dx, subdivisions_x);
          const unsigned int x1 = aligned_index(
            region.upper[0], domain.origin_x, dx, subdivisions_x);
          const unsigned int y0 = aligned_index(
            region.lower[1], domain.origin_y, dy, subdivisions_y);
          const unsigned int y1 = aligned_index(
            region.upper[1], domain.origin_y, dy, subdivisions_y);
          if (x0 == x1 || y0 == y1)
            throw std::invalid_argument(
              "heat domain region must select at least one cell");
          for (unsigned int y = y0; y < y1; ++y)
            for (unsigned int x = x0; x < x1; ++x)
              {
                const unsigned int cell = y * subdivisions_x + x;
                if (assigned[cell])
                  throw std::invalid_argument(
                    "heat domain regions may not overlap selected cells");
                assigned[cell] = 1;
                mapping.roles[cell] = region.role;
                mapping.material_scales[cell] = region.material_scale;
              }
        }
      for (unsigned int cell = 0; cell < n_cells; ++cell)
        if (mapping.roles[cell] == HeatDomainRegionRole::design)
          mapping.active_cells.push_back(cell);
      if (mapping.active_cells.empty())
        throw std::invalid_argument(
          "heat domain regions must leave at least one design cell");
      return mapping;
    }

    template <typename ExecutionSpace>
    HeatDesignEvaluation evaluate_heat_design(
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y,
      const double solid_conductivity,
      const double minimum_conductivity_ratio,
      const double heat_source,
      const std::vector<double> &design_density,
      const DensityFilter<ExecutionSpace> &filter,
      const MaterialInterpolation material_interpolation =
        MaterialInterpolation::simp,
      const double penalty = 3.0,
      const double ramp_parameter = 3.0,
      const HeatRegion &mean_temperature_region = {},
      const LinearSolverType solver_type = LinearSolverType::sparse_direct,
      const LinearSolverOptions &solver_options = {},
      const LinearOperatorRepresentation operator_representation =
        LinearOperatorRepresentation::assembled,
      const bool sensitivity_filter = false,
      const SmoothProjectionOptions &projection = {},
      const double projection_beta = 1.0,
      const DensityRegularizationOptions &regularization = {},
      const HeatSinkPatch2D &sink_patch = {},
      const double minimum_density = 1e-3,
      const HeatSourceRegions &source_regions = {},
      const std::vector<HeatLoadCase> &load_cases = {},
      const HeatLoadCaseAggregation aggregation =
        HeatLoadCaseAggregation::weighted_sum,
      const std::vector<HeatResponseConstraint> &constraints = {},
      const bool binary_evolution = false,
      const unsigned int polynomial_degree = 1,
      const DomainGeometry2D &domain = {},
      const std::vector<HeatDomainRegionRole> &domain_roles = {},
      const std::vector<unsigned int> &structured_to_active_cell = {},
      const std::string &gmsh_mesh_file = {},
      const std::vector<std::pair<unsigned int, unsigned int>> &
          gmsh_boundary_id_remapping = {},
        const HeatBoundaryFluxes2D &gmsh_boundary_fluxes = {},
      const std::vector<double> &material_scales = {})
    {
      using MemorySpace = typename ExecutionSpace::memory_space;
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 2D heat domain geometry");
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      if (!material_scales.empty() && material_scales.size() != n_cells)
        throw std::invalid_argument("heat material map does not match cell count");
      if (!domain_roles.empty() && domain_roles.size() != n_cells)
        throw std::invalid_argument(
          "heat domain role map does not match generated cell count");
      const bool imported_mesh = !gmsh_mesh_file.empty();
      if (imported_mesh != !gmsh_boundary_id_remapping.empty() ||
          (imported_mesh && structured_to_active_cell.size() != n_cells) ||
          (!imported_mesh && !structured_to_active_cell.empty()))
        throw std::invalid_argument(
          "incomplete imported heat mesh mapping for design evaluation");
      const double domain_area = domain.width * domain.height;
      const double cell_area = domain_area / n_cells;
      const double dx = domain.width / subdivisions_x;
      const double dy = domain.height / subdivisions_y;
      const double void_conductivity =
        solid_conductivity * minimum_conductivity_ratio;

      Kokkos::View<double *, MemorySpace> design("heat_design", n_cells);
      Kokkos::View<double *, MemorySpace> filtered("heat_filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical("heat_physical_density", n_cells);
      Kokkos::View<double *, MemorySpace> reported("heat_reported_density", n_cells);
      Kokkos::View<double *, MemorySpace> volume_field("heat_volume_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "heat_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "heat_design_sensitivity", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      for (unsigned int i = 0; i < n_cells; ++i)
        host_design(i) = design_density[i];
      Kokkos::deep_copy(design, host_design);
      if (sensitivity_filter)
        Kokkos::deep_copy(filtered, design);
      else
        filter.apply_density(design, filtered, minimum_density, 1.0);
      const auto thresholds = projection_thresholds(projection);
      if (projection.enabled)
        {
          apply_smooth_heaviside_projection<ExecutionSpace>(
            filtered, physical, projection_beta, thresholds.eroded);
          apply_smooth_heaviside_projection<ExecutionSpace>(
            filtered, reported, projection_beta, thresholds.intermediate);
          apply_smooth_heaviside_projection<ExecutionSpace>(
            filtered, volume_field, projection_beta, thresholds.dilated);
        }
      else
        {
          Kokkos::deep_copy(physical, filtered);
          Kokkos::deep_copy(reported, filtered);
          Kokkos::deep_copy(volume_field, filtered);
        }
      if (!domain_roles.empty())
        {
          auto host_physical_values = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), physical);
          auto host_reported_values = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), reported);
          auto host_volume_values = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), volume_field);
          for (unsigned int i = 0; i < n_cells; ++i)
            if (domain_roles[i] != HeatDomainRegionRole::design)
              {
                const double fixed_density =
                  domain_roles[i] == HeatDomainRegionRole::nondesign_solid ?
                    1.0 : minimum_density;
                host_physical_values(i) = fixed_density;
                host_reported_values(i) = fixed_density;
                host_volume_values(i) = fixed_density;
              }
          Kokkos::deep_copy(physical, host_physical_values);
          Kokkos::deep_copy(reported, host_reported_values);
          Kokkos::deep_copy(volume_field, host_volume_values);
        }
      const auto host_physical = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), physical);

      std::vector<double> physical_density(n_cells);
      std::vector<double> cell_conductivity(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          physical_density[i] = host_physical(i);
          const double scale = material_scales.empty() ? 1.0 : material_scales[i];
          cell_conductivity[i] = scale * material_stiffness(
            physical_density[i], solid_conductivity, void_conductivity,
            penalty, ramp_parameter, material_interpolation);
        }
      std::vector<double> solver_cell_conductivity = cell_conductivity;
      if (imported_mesh)
        {
          const auto invalid_cell = std::numeric_limits<unsigned int>::max();
          const auto solver_cell_count = static_cast<std::size_t>(std::count_if(
            structured_to_active_cell.begin(), structured_to_active_cell.end(),
            [invalid_cell](const unsigned int cell) {
              return cell != invalid_cell;
            }));
          solver_cell_conductivity.assign(solver_cell_count, 0.0);
          for (unsigned int structured_cell = 0;
               structured_cell < n_cells; ++structured_cell)
            if (structured_to_active_cell[structured_cell] != invalid_cell)
              solver_cell_conductivity[
                structured_to_active_cell[structured_cell]] =
                  cell_conductivity[structured_cell];
        }

      validate_heat_load_cases(load_cases, 2);
      validate_heat_load_case_aggregation(aggregation, load_cases);
      std::vector<HeatLoadCase> active_cases = load_cases;
      if (active_cases.empty())
        active_cases.push_back({"default", 1.0, heat_source, source_regions});
      std::vector<double> aggregate_physical_sensitivity(n_cells, 0.0);
      std::vector<HeatLoadCaseResponse> case_responses;
      std::vector<HeatLinearSolveRecord> case_solve_records;
      double aggregate_response = aggregation ==
          HeatLoadCaseAggregation::weighted_sum ?
        0.0 : -std::numeric_limits<double>::infinity();
      LinearSolveDiagnostics representative_state_solve;
      LinearSolveDiagnostics representative_adjoint_solve;
      bool representative_has_adjoint = false;
      double representative_temperature_response = 0.0;
      std::vector<double> representative_mean_temperature_sensitivities;
      HeatDesignEvaluation evaluation;
      for (const auto &load_case : active_cases)
        {
          HeatSinkPatch2D case_sink_patch = sink_patch;
          if (load_case.has_sink_patch)
            {
              case_sink_patch.intervals.clear();
              case_sink_patch.center_y =
                0.5 * (load_case.sink_bounds[0] + load_case.sink_bounds[1]);
              case_sink_patch.width_y =
                load_case.sink_bounds[1] - load_case.sink_bounds[0];
            }
          auto problem = make_volume_to_sink_problem(
            subdivisions_x, subdivisions_y, load_case.heat_source,
            solver_cell_conductivity, case_sink_patch, load_case.source_regions,
            domain, load_case.boundary_fluxes.empty() ? gmsh_boundary_fluxes :
                                                       load_case.boundary_fluxes);
          if (imported_mesh)
            {
              if (!load_case.boundary_fluxes.empty())
                throw std::invalid_argument(
                  "per-load-case fluxes require a generated heat mesh");
              if (load_case.has_sink_patch)
                throw std::invalid_argument(
                  "imported heat optimization uses its Gmsh sink group; per-load-case sink patches are unsupported");
              problem.gmsh_mesh_file = gmsh_mesh_file;
              problem.gmsh_boundary_id_remapping =
                gmsh_boundary_id_remapping;
              problem.boundary_id_selector = {};
            }
          if (!constraints.empty())
            {
              problem.mean_temperature_region = {
              constraints.front().name,
              domain.x(constraints.front().lower[0]),
              domain.x(constraints.front().upper[0]),
              domain.y(constraints.front().lower[1]),
              domain.y(constraints.front().upper[1])};
              problem.mean_temperature_region.response_type =
                constraints.front().type;
              problem.mean_temperature_region.ks_parameter =
                constraints.front().ks_parameter;
            }
          else
            {
              problem.mean_temperature_region = {
              mean_temperature_region.name,
              domain.x(mean_temperature_region.x_min),
              domain.x(mean_temperature_region.x_max),
              domain.y(mean_temperature_region.y_min),
              domain.y(mean_temperature_region.y_max)};
              problem.mean_temperature_region.response_type =
                mean_temperature_region.response_type;
              problem.mean_temperature_region.ks_parameter =
                mean_temperature_region.ks_parameter;
            }
          problem.linear_solver = solver_type;
          problem.operator_representation = operator_representation;
          problem.linear_solver_options = solver_options;
          problem.polynomial_degree = polynomial_degree;
          const auto state = solve_heat_impl(problem,
            operator_representation != LinearOperatorRepresentation::matrix_free_portable);
          const double integrated_heat_input =
            state.source_integral + state.prescribed_boundary_flux;
          if (!std::isfinite(integrated_heat_input) ||
              integrated_heat_input <= 0.0)
            throw std::invalid_argument(
              "each heat optimization load case must inject positive net heat");
          evaluation.dofs = state.dofs;
          const double response = mean_temperature_region.name.empty() ?
            state.compliance :
            (problem.mean_temperature_region.response_type ==
               "ks_maximum_temperature" ? state.ks_maximum_temperature :
                                          state.mean_temperature);
          const bool selected_worst_case =
            aggregation == HeatLoadCaseAggregation::worst_case &&
            response > aggregate_response;
          if (aggregation == HeatLoadCaseAggregation::weighted_sum)
            aggregate_response += load_case.weight * response;
          else if (selected_worst_case)
            aggregate_response = response;
          representative_state_solve = state.state_solve_diagnostics;
          representative_adjoint_solve = state.adjoint_solve_diagnostics;
          representative_has_adjoint = state.has_adjoint_solve;
          representative_temperature_response = constraints.empty() ?
            state.mean_temperature :
            (constraints.front().type == "ks_maximum_temperature" ?
               state.ks_maximum_temperature : state.mean_temperature);
          representative_mean_temperature_sensitivities.assign(n_cells, 0.0);
          for (unsigned int structured_cell = 0;
               structured_cell < n_cells; ++structured_cell)
            {
              const unsigned int solver_cell = imported_mesh ?
                structured_to_active_cell[structured_cell] : structured_cell;
              if (imported_mesh && solver_cell ==
                    std::numeric_limits<unsigned int>::max())
                continue;
              if (state.cell_conductivity_sensitivities.size() ==
                  solver_cell_conductivity.size())
                representative_mean_temperature_sensitivities[structured_cell] =
                  state.cell_conductivity_sensitivities[solver_cell];
            }
          case_responses.push_back(
            {load_case.name, load_case.weight, response});
          case_solve_records.push_back(
            {0, 0, "", "state_for_response", state.state_solve_diagnostics});
          if (state.has_adjoint_solve)
            case_solve_records.push_back(
            {0, 0, "", "adjoint_for_temperature_response",
               state.adjoint_solve_diagnostics});
          for (unsigned int i = 0; i < n_cells; ++i)
            {
              const unsigned int solver_cell = imported_mesh ?
                structured_to_active_cell[i] : i;
              if (imported_mesh && solver_cell ==
                    std::numeric_limits<unsigned int>::max())
                continue;
              const double conductivity_derivative =
                (material_scales.empty() ? 1.0 : material_scales[i]) *
                material_stiffness_derivative(
                  physical_density[i], solid_conductivity, void_conductivity,
                  penalty, ramp_parameter, material_interpolation);
              const double physical_sensitivity =
                mean_temperature_region.name.empty() ?
                  -conductivity_derivative *
                    state.cell_gradient_energy[solver_cell] :
                  conductivity_derivative *
                    representative_mean_temperature_sensitivities[i];
              if (aggregation == HeatLoadCaseAggregation::weighted_sum)
                aggregate_physical_sensitivity[i] +=
                  load_case.weight * physical_sensitivity;
              else if (selected_worst_case)
                aggregate_physical_sensitivity[i] = physical_sensitivity;
            }
        }
      if (!domain_roles.empty())
        for (unsigned int i = 0; i < n_cells; ++i)
          if (domain_roles[i] != HeatDomainRegionRole::design)
            aggregate_physical_sensitivity[i] = 0.0;
      auto host_physical_sensitivity =
        Kokkos::create_mirror_view(physical_sensitivity);
      for (unsigned int i = 0; i < n_cells; ++i)
        host_physical_sensitivity(i) = aggregate_physical_sensitivity[i];
      Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
      if (projection.enabled)
        apply_smooth_heaviside_derivative<ExecutionSpace>(
          filtered, physical_sensitivity, projection_beta,
          thresholds.eroded);
      if (sensitivity_filter && binary_evolution)
        filter.apply(physical_sensitivity, design_sensitivity);
      else if (sensitivity_filter)
        filter.apply_sensitivity(
          design, physical_sensitivity, design_sensitivity,
          std::max(minimum_density, std::numeric_limits<double>::epsilon()));
      else
        filter.apply_transpose(physical_sensitivity, design_sensitivity);
      const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design_sensitivity);
      double regularization_value = 0.0;
      Kokkos::View<double *, MemorySpace> regularization_sensitivity(
        "heat_regularization_sensitivity", n_cells);
      if (regularization.type != DensityRegularizationType::none)
        {
          regularization_value =
            evaluate_density_regularization_design_gradient<ExecutionSpace>(
              filter, filtered, reported, physical_sensitivity,
              regularization_sensitivity, subdivisions_x, subdivisions_y, 1,
              dx, dy, 1.0,
              cell_area, regularization, sensitivity_filter,
              projection.enabled, projection_beta, thresholds.intermediate);
        }
      const auto host_regularization_sensitivity =
        Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), regularization_sensitivity);

      evaluation.objective = aggregate_response + regularization_value;
      evaluation.state_solve_diagnostics = representative_state_solve;
      evaluation.adjoint_solve_diagnostics = representative_adjoint_solve;
      evaluation.has_adjoint_solve = representative_has_adjoint;
      evaluation.load_case_responses = load_cases.empty() ?
        std::vector<HeatLoadCaseResponse>{} : std::move(case_responses);
      evaluation.load_case_solve_records = std::move(case_solve_records);
      if (!constraints.empty())
        {
          const auto &constraint = constraints.front();
          const double inverse_scale = 1.0 / constraint.scale;
          evaluation.response_constraint_residuals.push_back(
            (representative_temperature_response - constraint.upper_bound) *
            inverse_scale);
          evaluation.response_constraint_sensitivities.emplace_back(n_cells);
          Kokkos::View<double *, MemorySpace> physical_constraint_sensitivity(
            "heat_physical_constraint_sensitivity", n_cells);
          auto host_constraint_sensitivity =
            Kokkos::create_mirror_view(physical_constraint_sensitivity);
          for (unsigned int i = 0; i < n_cells; ++i)
            host_constraint_sensitivity(i) =
              (material_scales.empty() ? 1.0 : material_scales[i]) *
              material_stiffness_derivative(
                physical_density[i], solid_conductivity, void_conductivity,
                penalty, ramp_parameter, material_interpolation) *
              representative_mean_temperature_sensitivities[i] *
              inverse_scale;
          if (!domain_roles.empty())
            for (unsigned int i = 0; i < n_cells; ++i)
              if (domain_roles[i] != HeatDomainRegionRole::design)
                host_constraint_sensitivity(i) = 0.0;
          Kokkos::deep_copy(physical_constraint_sensitivity,
                            host_constraint_sensitivity);
          if (projection.enabled)
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              filtered, physical_constraint_sensitivity, projection_beta,
              thresholds.eroded);
          Kokkos::View<double *, MemorySpace> design_constraint_sensitivity(
            "heat_design_constraint_sensitivity", n_cells);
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
          for (unsigned int i = 0; i < n_cells; ++i)
            evaluation.response_constraint_sensitivities.front()[i] =
              host_design_constraint_sensitivity(i);
        }
      evaluation.sensitivities.resize(n_cells);
      const auto host_reported = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), reported);
      const auto host_volume = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), volume_field);
      evaluation.physical_density.resize(n_cells);
      evaluation.volume_density.resize(n_cells);
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          evaluation.sensitivities[i] = host_design_sensitivity(i) +
            host_regularization_sensitivity(i);
          if (!domain_roles.empty() &&
              domain_roles[i] != HeatDomainRegionRole::design)
            evaluation.sensitivities[i] = 0.0;
          evaluation.physical_density[i] = reported_projection_field(
              projection.output_field, host_physical, host_reported, host_volume)(i);
          evaluation.volume_density[i] = host_volume(i);
        }
      return evaluation;
    }

    template <typename ExecutionSpace>
    HeatOptimizationResult run_heat_optimization(
      const unsigned int subdivisions_x,
      const unsigned int subdivisions_y,
      const double solid_conductivity,
      const double heat_source,
      const double volume_fraction,
      const unsigned int iterations,
      const double filter_radius,
      const double move_limit,
      const HeatRegion &mean_temperature_region,
      const LinearSolverType solver_type,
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
      const HeatSinkPatch2D &sink_patch,
      const double change_tolerance,
      const double minimum_density,
      const double minimum_conductivity_ratio,
      const HeatSourceRegions &source_regions,
      const std::vector<HeatLoadCase> &load_cases,
      const HeatLoadCaseAggregation aggregation,
      const std::vector<HeatResponseConstraint> &constraints = {},
      const unsigned int polynomial_degree = 1,
      const DomainGeometry2D &domain = {}, const bool on_the_fly_filter = false,
      const HeatDomainRegions &domain_regions = {},
      const std::vector<HeatDomainRegionRole> &explicit_cell_roles = {},
      const std::string &gmsh_mesh_file = {},
      const std::vector<std::pair<unsigned int, unsigned int>> &
        gmsh_boundary_id_remapping = {},
      const HeatBoundaryFluxes2D &gmsh_boundary_fluxes = {},
      const std::vector<double> &initial_design = {},
      const bool oc_line_search = false, const bool spectral_gradient = false,
                                 const bool spectral_density_metric = false,
                                 const bool spectral_quasi_newton = false)
    {
      const auto model_setup_start = std::chrono::steady_clock::now();
      using MemorySpace = typename ExecutionSpace::memory_space;
      if ((spectral_quasi_newton && (!spectral_gradient || spectral_density_metric)) ||
          (spectral_density_metric && !spectral_gradient) ||
          (spectral_gradient && !oc_line_search))
        throw std::invalid_argument("spectral gradient requires OC line search");
      if (oc_line_search &&
          (optimizer_type != OptimizerType::optimality_criteria ||
           sensitivity_filter || !constraints.empty() ||
           !mean_temperature_region.name.empty() || !domain_regions.empty() ||
           (regularization.type != DensityRegularizationType::none &&
            !(spectral_quasi_newton && projection.enabled &&
              regularization.type == DensityRegularizationType::phase_field &&
              regularization.continuation_iterations == 0)) ||
           penalty_continuation_iterations != 0 ||
           ramp_parameter_continuation_iterations != 0 ||
           projection.continuation_iterations != 0))
        throw std::invalid_argument(
          "OC line search requires fixed density-filtered heat compliance without regions or response constraints");
      if (optimizer_type == OptimizerType::gcmma &&
          (!mean_temperature_region.name.empty() ||
           !constraints.empty() || sensitivity_filter || projection.enabled ||
           regularization.type != DensityRegularizationType::none ||
           (material_interpolation == MaterialInterpolation::simp &&
            (penalty < 1.0 || penalty_final < 1.0))))
        throw std::invalid_argument(
          "heat GCMMA currently requires 2D thermal compliance with one volume bound, identity or two-field density mapping, differentiable SIMP/RAMP, no response constraints, projection, or regularization");
      if (is_beso_optimizer(optimizer_type))
        throw std::invalid_argument("BESO variants currently support elasticity only");
      if (polynomial_degree < 1 || polynomial_degree > 2)
        throw std::invalid_argument("heat polynomial degree must be 1 or 2");
      if (polynomial_degree > 1 &&
          operator_representation == LinearOperatorRepresentation::matrix_free_cpu)
        throw std::invalid_argument(
          "Q2 heat does not support the native matrix_free_cpu operator");
      validate_optimizer_design_mapping(
        optimizer_type, filter_radius, sensitivity_filter, projection.enabled,
        regularization.type != DensityRegularizationType::none,
        minimum_density,
        (material_interpolation == MaterialInterpolation::simp &&
         penalty == 1.0 && penalty_final == 1.0) ||
          (material_interpolation == MaterialInterpolation::ramp &&
           ramp_parameter == 0.0 &&
           (ramp_parameter_final == 0.0 || ramp_parameter_final == -1.0)));
      validate_heat_load_cases(load_cases, 2);
      validate_heat_load_case_aggregation(aggregation, load_cases);
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 2D heat domain geometry");
      if ((!domain_regions.empty() || !explicit_cell_roles.empty()) &&
          (projection.enabled ||
           regularization.type != DensityRegularizationType::none))
        throw std::invalid_argument(
          "heat domain roles currently require projection and regularization to be disabled");
      const bool imported_mesh = !gmsh_mesh_file.empty();
      if (imported_mesh != !gmsh_boundary_id_remapping.empty())
        throw std::invalid_argument(
          "imported heat optimization requires both a Gmsh mesh file and boundary remapping");
      if (heat_source < 0.0 ||
          (heat_source == 0.0 && gmsh_boundary_fluxes.empty()))
        throw std::invalid_argument(
          "heat optimization requires positive volumetric heating or a Gmsh boundary heat flux");
      std::set<unsigned int> configured_flux_ids;
      for (const auto &[boundary_id, flux] : gmsh_boundary_fluxes)
        if (boundary_id >= 4 || !std::isfinite(flux) || flux == 0.0 ||
            !configured_flux_ids.insert(boundary_id).second ||
            (!imported_mesh && boundary_id == 0) ||
            (imported_mesh && std::none_of(gmsh_boundary_id_remapping.begin(),
                         gmsh_boundary_id_remapping.end(),
                         [boundary_id](const auto &remapping) {
                           return remapping.second == boundary_id;
                         })))
          throw std::invalid_argument(
            "heat fluxes must target unique non-sink boundary IDs");
      if (imported_mesh && !domain_regions.empty() && explicit_cell_roles.empty())
        throw std::invalid_argument(
          "imported heat material regions require an explicit cell role map");
      if (imported_mesh &&
          (sink_patch.center_y != 0.5 || sink_patch.width_y != 1.0 ||
           !sink_patch.intervals.empty()))
        throw std::invalid_argument(
          "imported heat optimization selects its sink with Gmsh boundary ID 4, not sink_patch");
      if (imported_mesh)
        for (const auto &load_case : load_cases)
          if (load_case.has_sink_patch)
            throw std::invalid_argument(
              "imported heat optimization uses its Gmsh sink group; per-load-case sink patches are unsupported");
      if (!constraints.empty())
        {
          if (constraints.size() != 1 || !load_cases.empty() ||
              optimizer_type != OptimizerType::moving_asymptotes ||
              !mean_temperature_region.name.empty())
            throw std::invalid_argument(
              "heat response constraints require one constraint, MMA, a single load case, and a thermal-compliance objective");
          const auto &constraint = constraints.front();
          if ((constraint.type != "mean_temperature" &&
               constraint.type != "ks_maximum_temperature") ||
              constraint.name.empty() ||
              (constraint.type == "ks_maximum_temperature" &&
               !(std::isfinite(constraint.ks_parameter) &&
                 constraint.ks_parameter > 0.0)) ||
              !(std::isfinite(constraint.upper_bound) &&
                std::isfinite(constraint.scale) && constraint.scale > 0.0) ||
              !(std::isfinite(constraint.lower[0]) &&
                std::isfinite(constraint.upper[0]) &&
                std::isfinite(constraint.lower[1]) &&
                std::isfinite(constraint.upper[1]) &&
                0.0 <= constraint.lower[0] &&
                constraint.lower[0] < constraint.upper[0] &&
                constraint.upper[0] <= 1.0 &&
                0.0 <= constraint.lower[1] &&
                constraint.lower[1] < constraint.upper[1] &&
                constraint.upper[1] <= 1.0))
            throw std::invalid_argument(
              "invalid 2D heat temperature-response constraint definition");
        }
      if (!(std::isfinite(penalty) && penalty > 0.0) ||
          !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
          !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
          !(std::isfinite(ramp_parameter_final) &&
            (ramp_parameter_final == -1.0 || ramp_parameter_final >= 0.0)))
        throw std::invalid_argument("SIMP penalties must be positive and finite");
      validate_heat_sink_patch_2d(sink_patch);
      if (!(std::isfinite(change_tolerance) && change_tolerance >= 0.0))
        throw std::invalid_argument("change tolerance must be finite and nonnegative");
      if (!(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
            minimum_density < volume_fraction))
        throw std::invalid_argument("minimum density must be finite, nonnegative, and below volume fraction");
      if (!(std::isfinite(minimum_conductivity_ratio) &&
            minimum_conductivity_ratio > 0.0 &&
            minimum_conductivity_ratio < 1.0))
        throw std::invalid_argument("minimum conductivity ratio must be finite and in (0, 1)");
      auto current_regularization = regularization;
      double current_penalty = penalty;
      const double ramp_target = ramp_parameter_final < 0.0 ?
        ramp_parameter : ramp_parameter_final;
      double current_ramp_parameter = ramp_parameter;
      const unsigned int n_cells = subdivisions_x * subdivisions_y;
      const double domain_area = domain.width * domain.height;
      const double cell_area = domain_area / n_cells;
      const double dx = domain.width / subdivisions_x;
      const double dy = domain.height / subdivisions_y;
      const auto role_mapping = resolve_heat_domain_roles(
        subdivisions_x, subdivisions_y, domain, domain_regions,
        explicit_cell_roles);
      const auto structured_to_active_cell = imported_mesh ?
        resolve_gmsh_structured_cell_order(
          gmsh_mesh_file, gmsh_boundary_id_remapping, subdivisions_x,
          subdivisions_y, domain) : std::vector<unsigned int>{};
      if (imported_mesh)
        {
          if (role_mapping.roles.empty())
            throw std::invalid_argument(
              "imported heat optimization requires an explicit structured cell-role map");
          for (unsigned int cell = 0; cell < n_cells; ++cell)
            if (structured_to_active_cell[cell] ==
                  std::numeric_limits<unsigned int>::max() &&
                role_mapping.roles[cell] !=
                  HeatDomainRegionRole::nondesign_void)
              throw std::invalid_argument(
                "every missing Gmsh heat cell must be marked nondesign_void");
        }
      const unsigned int n_design = role_mapping.roles.empty() ?
        n_cells : role_mapping.active_cells.size();
      const double design_area = n_design * cell_area;
      const bool has_domain_regions = !role_mapping.roles.empty();
      const auto active_cell = [&role_mapping](const unsigned int i) {
        return role_mapping.roles.empty() ? i : role_mapping.active_cells[i];
      };
      DensityFilter<ExecutionSpace> filter(subdivisions_x,
                                          subdivisions_y,
                                          dx,
                                          dy,
                                          filter_radius, on_the_fly_filter);

      Kokkos::View<double *, MemorySpace> design("heat_optimization_design", n_design);
      Kokkos::View<double *, MemorySpace> updated_design(
        "heat_optimization_updated_design", n_design);
      Kokkos::View<double *, MemorySpace> cell_volume("heat_cell_volume", n_cells);
      Kokkos::View<double *, MemorySpace> unprojected("heat_filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical;
      Kokkos::View<double *, MemorySpace> physical_volume_gradient;
      if (projection.enabled)
        {
          physical = Kokkos::View<double *, MemorySpace>(
            "heat_physical_density", n_cells);
          if (!sensitivity_filter)
            physical_volume_gradient = Kokkos::View<double *, MemorySpace>(
              "heat_physical_volume_gradient", n_cells);
        }
      Kokkos::View<double *, MemorySpace> full_design_volume_gradient;
      if (has_domain_regions)
        full_design_volume_gradient = Kokkos::View<double *, MemorySpace>(
          "heat_full_design_volume_gradient", n_cells);
      Kokkos::View<double *, MemorySpace> design_volume_gradient(
        "heat_design_volume_gradient", n_design);
      if (projection.enabled && sensitivity_filter)
        throw std::invalid_argument(
          "smooth projection requires density filtering, not sensitivity filtering");
      double current_projection_beta = projection.beta;
      const auto thresholds = projection_thresholds(projection);
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_cell_volume = Kokkos::create_mirror_view(cell_volume);
      if (!initial_design.empty() && initial_design.size() != n_design)
        throw std::invalid_argument(
          "initial heat design count does not match active design cells");
      for (unsigned int i = 0; i < n_design; ++i)
        {
          const double value = initial_design.empty() ?
            (optimizer_type == OptimizerType::bidirectional_evolution ?
               1.0 : volume_fraction) : initial_design[i];
          if (!std::isfinite(value) || value < minimum_density || value > 1.0)
            throw std::invalid_argument(
              "initial heat design values must be finite and within [minimum_density, 1]");
          host_design(i) = value;
        }
      for (unsigned int i = 0; i < n_cells; ++i)
        {
          host_cell_volume(i) =
            role_mapping.roles.empty() ||
                role_mapping.roles[i] == HeatDomainRegionRole::design ?
              cell_area : 0.0;
        }
      Kokkos::deep_copy(design, host_design);
      Kokkos::deep_copy(cell_volume, host_cell_volume);
      auto update_volume_gradient = [&]() {
        if (sensitivity_filter)
          {
            if (has_domain_regions)
              Kokkos::deep_copy(full_design_volume_gradient, cell_volume);
            else
              Kokkos::deep_copy(design_volume_gradient, cell_volume);
          }
        else if (projection.enabled)
          {
            Kokkos::deep_copy(physical_volume_gradient, cell_volume);
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_volume_gradient, current_projection_beta,
              thresholds.dilated);
            if (has_domain_regions)
              filter.apply_transpose(physical_volume_gradient,
                                     full_design_volume_gradient);
            else
              filter.apply_transpose(physical_volume_gradient,
                                     design_volume_gradient);
          }
        else
          {
            if (has_domain_regions)
              filter.apply_transpose(cell_volume,
                                     full_design_volume_gradient);
            else
              filter.apply_transpose(cell_volume, design_volume_gradient);
          }
        if (!has_domain_regions)
          return;
        const auto host_full_gradient =
          Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), full_design_volume_gradient);
        auto host_active_gradient =
          Kokkos::create_mirror_view(design_volume_gradient);
        for (unsigned int i = 0; i < n_design; ++i)
          host_active_gradient(i) =
            host_full_gradient(active_cell(i));
        Kokkos::deep_copy(design_volume_gradient, host_active_gradient);
      };

      std::vector<HeatLinearSolveRecord> linear_solve_history;
      unsigned int linear_solve_evaluation = 0;
      unsigned int linear_solve_optimization_iteration = 0;
      std::string linear_solve_phase = "initial_design";
      auto record_solve_traces = [&](const HeatDesignEvaluation &evaluation) {
        const unsigned int evaluation_index = linear_solve_evaluation++;
        for (const auto &record : evaluation.load_case_solve_records)
          linear_solve_history.push_back({evaluation_index,
                                          linear_solve_optimization_iteration,
                                          linear_solve_phase,
                                          record.solve_role,
                                          record.diagnostics});
      };
      auto expand_active_design = [&](const std::vector<double> &active) {
        if (!has_domain_regions)
          return active;
        std::vector<double> full(n_cells, minimum_density);
        for (unsigned int i = 0; i < n_cells; ++i)
          if (role_mapping.roles[i] ==
              HeatDomainRegionRole::nondesign_solid)
            full[i] = 1.0;
        for (unsigned int i = 0; i < n_design; ++i)
          full[active_cell(i)] = active[i];
        return full;
      };
      // GCMMA trials and reported designs share the exact same source,
      // sink, flux, material and aggregation definitions.
      auto evaluate_full_design = [&](const std::vector<double> &current_design) {
        auto evaluation = evaluate_heat_design<ExecutionSpace>(subdivisions_x,
                                                    subdivisions_y,
                                                    solid_conductivity,
                                                    minimum_conductivity_ratio,
                                                    heat_source,
                                                    current_design,
                                                    filter,
                                                    material_interpolation,
                                                    current_penalty,
                                                    current_ramp_parameter,
                                                    mean_temperature_region,
                                                    solver_type,
                                                    solver_options,
                                                    operator_representation,
                                                    sensitivity_filter,
                                                    projection,
                                                    current_projection_beta,
                                                    current_regularization,
                                                    sink_patch,
                                                    minimum_density,
                                                    source_regions,
                                                    load_cases,
                                                    aggregation,
                                                    constraints,
                                                    optimizer_type ==
                                                      OptimizerType::bidirectional_evolution,
                                                    polynomial_degree,
                                                    domain,
                                                    role_mapping.roles,
                                                    structured_to_active_cell,
                                                    gmsh_mesh_file,
                                                    gmsh_boundary_id_remapping,
                                                    gmsh_boundary_fluxes,
                                                    role_mapping.material_scales);
        record_solve_traces(evaluation);
        return evaluation;
      };
      auto evaluate_current_design = [&]() {
        const auto host_current_design = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), design);
        std::vector<double> active_design(n_design);
        for (unsigned int i = 0; i < n_design; ++i)
          active_design[i] = host_current_design(i);
        const auto current_design = expand_active_design(active_design);
        if (!has_domain_regions)
          {
            if (sensitivity_filter)
              Kokkos::deep_copy(unprojected, design);
            else
              filter.apply_density(design, unprojected, minimum_density, 1.0);
          }
        return evaluate_full_design(current_design);
      };

      double projection_volume_correction_seconds = 0.0;
      double gradient_evaluation_seconds = 0.0;
      double optimizer_update_seconds = 0.0;
      const double model_setup_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - model_setup_start).count();
      auto evaluate_timed_design = [&]() {
        const auto gradient_start = std::chrono::steady_clock::now();
        auto evaluated = evaluate_current_design();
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
          filter, design, design, unprojected, physical, cell_volume,
          volume_fraction * domain_area, domain_area, minimum_density, 1.0,
          current_projection_beta, thresholds.dilated);
      auto current = evaluate_timed_design();
      update_volume_gradient();
      HeatOptimizationResult result;
      result.optimization_dofs = current.dofs;
      result.filter_neighbor_count = filter.neighbor_count();
      result.initial_objective = current.objective;
      result.initial_response_constraint_residuals =
        current.response_constraint_residuals;
      result.initial_load_case_responses = current.load_case_responses;
      result.history.reserve(iterations + 1);
      auto current_volume_fraction = [&]() {
        double volume = 0.0;
        for (unsigned int i = 0; i < n_design; ++i)
          volume += current.volume_density[active_cell(i)] * cell_area;
        return volume / design_area;
      };
      result.history.push_back({0,
                                current.objective,
                                current_volume_fraction(),
                                0.0,
                                material_interpolation_name(material_interpolation),
                                material_parameter_value(material_interpolation,
                                                         current_penalty,
                                                         current_ramp_parameter),
                                projection.enabled ? current_projection_beta : 0.0,
                                gray_fraction(current.physical_density),
                                current.state_solve_diagnostics,
                                current.adjoint_solve_diagnostics,
                                current.has_adjoint_solve});

      OptimalityCriteria<ExecutionSpace> optimality_criteria;
      MovingAsymptotes<ExecutionSpace> moving_asymptotes;
      BidirectionalEvolution<ExecutionSpace> bidirectional_evolution;
      ConstrainedMovingAsymptotes<ExecutionSpace>
        constrained_moving_asymptotes;
      GCMMA<ExecutionSpace> gcmma;
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "heat_optimization_design_sensitivity", n_design);
      const auto optimization_loop_start = std::chrono::steady_clock::now();
      unsigned int completed_iterations = 0;
      result.stop_reason = iterations == 0 ? "fixed_density_reference" :
                                             "iteration_limit";
      SpectralVolumeStep spectral_step;
      QuasiNewtonVolumeStep quasi_newton_step;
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
              current_volume_fraction() * design_area,
              volume_fraction * design_area) :
            volume_fraction * design_area;
          if (has_domain_regions && !projection.enabled &&
              (optimizer_type == OptimizerType::optimality_criteria ||
               optimizer_type == OptimizerType::moving_asymptotes ||
               optimizer_type == OptimizerType::gcmma))
            {
              const auto host_active_design =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design);
              const auto host_active_volume_gradient =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design_volume_gradient);
              double linearized_design_volume = 0.0;
              for (unsigned int i = 0; i < n_design; ++i)
                linearized_design_volume += host_active_design(i) *
                  host_active_volume_gradient(i);
              const double fixed_volume_offset =
                current_volume_fraction() * design_area -
                linearized_design_volume;
              optimizer_target_volume -= fixed_volume_offset;
            }
          auto host_sensitivity = Kokkos::create_mirror_view(design_sensitivity);
          for (unsigned int i = 0; i < n_design; ++i)
            host_sensitivity(i) = current.sensitivities[
              active_cell(i)];
          Kokkos::deep_copy(design_sensitivity, host_sensitivity);
          const auto host_design_volume_gradient =
            Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), design_volume_gradient);
          if (optimizer_type == OptimizerType::gcmma)
            {
              linear_solve_optimization_iteration = iteration + 1;
              linear_solve_phase = "gcmma_conservative_candidate";
              const typename GCMMA<ExecutionSpace>::ObjectiveEvaluator
                evaluate_candidate = [&](const std::vector<double> &candidate) {
                  return evaluate_full_design(expand_active_design(candidate)).objective;
                };
              time_optimizer_update([&]() { update_design_with_gcmma(
                gcmma, design, design_sensitivity, design_volume_gradient,
                updated_design, current.objective, optimizer_target_volume,
                move_limit, minimum_density, 1.0, evaluate_candidate); });
            }
          else if (constraints.empty())
            time_optimizer_update([&]() { update_design(optimizer_type,
                         optimality_criteria,
                         moving_asymptotes,
                         bidirectional_evolution,
                         design,
                         design_sensitivity,
                         design_volume_gradient,
                         updated_design,
                         optimizer_target_volume,
                         move_limit,
                         minimum_density,
                         1.0); });
          else
            {
              using ConstraintGradientView =
                typename ConstrainedMovingAsymptotes<ExecutionSpace>::ConstraintGradientView;
              ConstraintGradientView constraint_gradients(
                "heat_constraint_gradients", 2, n_design);
              auto host_constraint_gradients =
                Kokkos::create_mirror_view(constraint_gradients);
              for (unsigned int i = 0; i < n_design; ++i)
                {
                  host_constraint_gradients(0, i) =
                    host_design_volume_gradient(i);
                  host_constraint_gradients(1, i) =
                    current.response_constraint_sensitivities.front()[
                      active_cell(i)];
                }
              Kokkos::deep_copy(constraint_gradients,
                                host_constraint_gradients);
              std::vector<double> residuals{
                current_volume_fraction() * design_area -
                  optimizer_target_volume,
                current.response_constraint_residuals.front()};
              time_optimizer_update([&]() { update_design_with_constraints(
                optimizer_type, constrained_moving_asymptotes, design,
                design_sensitivity, constraint_gradients, residuals,
                updated_design, move_limit, minimum_density, 1.0); });
            }
          if (projection.enabled)
            time_projection_correction(
              filter, design, updated_design, unprojected, physical,
              cell_volume, volume_fraction * domain_area, move_limit,
              minimum_density, 1.0,
              current_projection_beta, thresholds.dilated);

          if (spectral_gradient)
            {
              const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
              const auto g = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_sensitivity);
              const auto v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_volume_gradient);
              std::vector<double> xv(n_design), gv(n_design), vv(n_design);
              for (unsigned int i = 0; i < n_design; ++i)
                { xv[i] = x(i); gv[i] = g(i); vv[i] = v(i); }
              const double slack = (projection.enabled ? volume_fraction * design_area : optimizer_target_volume) -
                                   current_volume_fraction() * domain_area;
              const auto proposal_values = spectral_quasi_newton ?
                quasi_newton_step.propose(xv, gv, vv, slack, minimum_density, move_limit) :
                spectral_step.propose(xv, gv, vv, slack, minimum_density, move_limit,
                                      spectral_density_metric);
              auto proposal_host = Kokkos::create_mirror_view(updated_design);
              for (unsigned int i = 0; i < n_design; ++i) proposal_host(i) = proposal_values[i];
              Kokkos::deep_copy(updated_design, proposal_host);
            }
          std::optional<decltype(current)> spectral_accepted;
          if (oc_line_search)
            {
              Kokkos::View<double *, MemorySpace> proposal("heat_oc_proposal", n_design);
              Kokkos::deep_copy(proposal, updated_design);
              bool accepted = false;
              for (unsigned int backtrack = 0; backtrack < 20; ++backtrack)
                {
                  const double step = std::ldexp(1.0, -static_cast<int>(backtrack));
                  const auto original = design;
                  const auto trial = updated_design;
                  Kokkos::parallel_for(
                    "heat_oc_line_search_trial", Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
                    KOKKOS_LAMBDA(const unsigned int i) {
                      trial(i) = fmin(1., fmax(minimum_density, original(i) + step * (proposal(i) - original(i))));
                    });
                  if (projection.enabled)
                    time_projection_correction(
                      filter, design, updated_design, unprojected, physical,
                      cell_volume, volume_fraction * domain_area, move_limit,
                      minimum_density, 1.0, current_projection_beta, thresholds.dilated);
                  const auto host_trial = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), updated_design);
                  const auto host_original = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), design);
                  const auto host_gradient = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), design_sensitivity);
                  double slope = 0.0;
                  std::vector<double> candidate(n_design);
                  for (unsigned int i = 0; i < n_design; ++i)
                    {
                      candidate[i] = host_trial(i);
                      slope += host_gradient(i) * (host_trial(i) - host_original(i));
                    }
                  if (slope >= 0.0)
                    continue;
                  linear_solve_optimization_iteration = iteration + 1;
                  linear_solve_phase = "oc_line_search_candidate";
                  auto evaluated = evaluate_full_design(expand_active_design(candidate));
                  if (evaluated.objective <= current.objective + 1e-4 * slope)
                    {
                      if (spectral_gradient && !projection.enabled) spectral_accepted = std::move(evaluated);
                      accepted = true;
                      break;
                    }
                }
              if (!accepted)
                {
                  result.stop_reason = "line_search_limit";
                  break;
                }
            }

          double max_design_change = 0.0;
          Kokkos::parallel_reduce(
            "heat_oc_max_design_change",
            Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
            KOKKOS_LAMBDA(const unsigned int i, double &maximum) {
              maximum = fmax(maximum, fabs(updated_design(i) - design(i)));
            },
            Kokkos::Max<double>(max_design_change));
          ExecutionSpace().fence();
          Kokkos::deep_copy(design, updated_design);
          current_penalty = simp_continuation_penalty(
            penalty, penalty_final, penalty_continuation_iterations,
            iteration + 1);
          current_ramp_parameter = ramp_continuation_parameter(
            ramp_parameter, ramp_target, ramp_parameter_continuation_iterations,
            iteration + 1);
          current_regularization = regularization_at_iteration(regularization, iteration + 1);
          linear_solve_optimization_iteration = iteration + 1;
          linear_solve_phase = "updated_design";
          if (spectral_accepted)
            current = std::move(*spectral_accepted);
          else
            current = evaluate_timed_design();
          result.history.push_back({iteration + 1,
                                    current.objective,
                                    current_volume_fraction(),
                                    max_design_change,
                                    material_interpolation_name(material_interpolation),
                                    material_parameter_value(material_interpolation,
                                                             current_penalty,
                                                             current_ramp_parameter),
                                    projection.enabled ? current_projection_beta : 0.0,
                                    gray_fraction(current.physical_density),
                                    current.state_solve_diagnostics,
                                    current.adjoint_solve_diagnostics,
                                    current.has_adjoint_solve});
          if (((spectral_gradient && std::getenv("TOPD2_SPECTRAL_PROGRESS")) ||
               std::getenv("TOPD2_OPTIMIZATION_PROGRESS")) &&
              (iteration + 1) % 25 == 0)
            std::cerr << (spectral_gradient ? "spectral_progress update=" : "optimization_progress update=") << iteration + 1
                      << " objective=" << current.objective
                      << " volume=" << current_volume_fraction()
                      << " change=" << max_design_change << std::endl;
          completed_iterations = iteration + 1;
          bool stationarity_passed = true;
          if (oc_line_search && change_tolerance > 0.0 &&
              max_design_change <= change_tolerance)
            {
              update_volume_gradient();
              const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
              const auto v = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_volume_gradient);
              std::vector<double> values(n_design), gradient(n_design), volume_gradient(n_design);
              double scale = 0.0;
              for (unsigned int i = 0; i < n_design; ++i)
                {
                  values[i] = x(i);
                  gradient[i] = current.sensitivities[active_cell(i)];
                  scale = std::max(scale, std::abs(gradient[i]));
                  volume_gradient[i] = v(i) / design_area;
                }
              if (scale > 0.0)
                for (double &entry : gradient)
                  entry /= scale;
              const auto kkt = fit_projected_kkt(gradient,
                {{current_volume_fraction() - volume_fraction, volume_gradient}},
                values, minimum_density, 1.0);
              stationarity_passed = kkt.stationarity <= change_tolerance &&
                kkt.complementarity <= change_tolerance &&
                current_volume_fraction() <= volume_fraction + 1e-8;
            }
          if (change_tolerance > 0.0 && max_design_change <= change_tolerance &&
              stationarity_passed)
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

      result.final_objective = current.objective;
      result.final_volume_fraction = current_volume_fraction();
      result.iterations = completed_iterations;
      result.final_density = std::move(current.physical_density);
      {
        const auto final_design = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), design);
        result.final_design.resize(n_design);
        for (unsigned int i = 0; i < n_design; ++i)
          result.final_design[i] = final_design(i);
      }
      result.final_load_case_responses = current.load_case_responses;
      result.final_response_constraint_residuals =
        current.response_constraint_residuals;
      if (optimizer_type == OptimizerType::moving_asymptotes &&
          constraints.size() == 1)
        {
          // Evaluate stationarity from the final true PDE/adjoint gradients.
          // The reciprocal MMA subproblem multipliers are intentionally not
          // reused as original-problem multipliers.
          update_volume_gradient();
          const auto host_design = Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), design);
          const auto host_volume_gradient =
            Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), design_volume_gradient);
          std::vector<double> objective_gradient(n_design);
          std::vector<double> final_design(n_design);
          std::vector<double> volume_gradient(n_design);
          std::vector<double> response_gradient(n_design);
          for (unsigned int i = 0; i < n_design; ++i)
            {
              const unsigned int cell = active_cell(i);
              objective_gradient[i] = current.sensitivities[cell];
              final_design[i] = host_design(i);
              volume_gradient[i] = host_volume_gradient(i) / design_area;
              response_gradient[i] =
                current.response_constraint_sensitivities.front()[cell];
            }
          result.original_inequality_kkt =
            estimate_original_inequality_kkt(
              objective_gradient,
              {{current_volume_fraction() - volume_fraction,
                std::move(volume_gradient)},
               {current.response_constraint_residuals.front(),
                std::move(response_gradient)}},
              final_design, minimum_density, 1.0);
          result.has_original_inequality_kkt = true;
        }
      result.model_setup_seconds = model_setup_seconds;
      result.projection_volume_correction_seconds = projection_volume_correction_seconds;
      result.gradient_evaluation_seconds = gradient_evaluation_seconds;
      result.optimizer_update_seconds = optimizer_update_seconds;
      return result;
    }

    class HeatMatrixFreeOperator
    {
    public:
      HeatMatrixFreeOperator(const DoFHandler<2> &dof_handler,
                             const AffineConstraints<double> &constraints,
                             const QGauss<2> &quadrature,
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
                  "matrix-free heat currently supports homogeneous Dirichlet constraints only");
              diagonal_[i] = 1.0;
            }

        FEValues<2> fe_values(dof_handler_.get_fe(),
                              quadrature_,
                              update_gradients | update_JxW_values);
        std::vector<types::global_dof_index> dof_indices(
          dof_handler_.get_fe().n_dofs_per_cell());
        for (const auto &cell : dof_handler_.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            const double local_conductivity =
              cell_conductivity_.empty() ? conductivity_ :
                cell_conductivity_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              if (!constraints_.is_constrained(dof_indices[i]))
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  diagonal_[dof_indices[i]] +=
                    local_conductivity * fe_values.shape_grad(i, q) *
                    fe_values.shape_grad(i, q) * fe_values.JxW(q);
          }
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (destination.size() != dof_handler_.n_dofs() ||
            source.size() != dof_handler_.n_dofs())
          throw std::invalid_argument("matrix-free heat vector size mismatch");
        destination = 0.0;
        FEValues<2> fe_values(dof_handler_.get_fe(),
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
            const double local_conductivity =
              cell_conductivity_.empty() ? conductivity_ :
                cell_conductivity_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              local_source[i] = constraints_.is_constrained(dof_indices[i]) ?
                0.0 : source[dof_indices[i]];
            local_destination = 0.0;
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                Tensor<1, 2> temperature_gradient;
                for (const unsigned int j : fe_values.dof_indices())
                  temperature_gradient += local_source[j] *
                    fe_values.shape_grad(j, q);
                for (const unsigned int i : fe_values.dof_indices())
                  local_destination[i] += local_conductivity *
                    (fe_values.shape_grad(i, q) * temperature_gradient) *
                    fe_values.JxW(q);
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
      const DoFHandler<2> &dof_handler_;
      const AffineConstraints<double> &constraints_;
      const QGauss<2> &quadrature_;
      const std::vector<double> &cell_conductivity_;
      double conductivity_;
      Vector<double> diagonal_;
    };

    class HeatMatrixFreeLevelOperator
    {
    public:
      using Integrator = FEEvaluation<2, 1, 2, 1, double>;

      void initialize(const DoFHandler<2> &dof_handler,
                      const AffineConstraints<double> &constraints,
                      const QGauss<2> &quadrature,
                      const std::vector<double> &cell_conductivity,
                      const unsigned int level)
      {
        dof_handler_ = &dof_handler;
        constraints_ = &constraints;
        cell_conductivity_ = &cell_conductivity;
        if (cell_conductivity.size() !=
            dof_handler.get_triangulation().n_cells(level))
          throw std::invalid_argument(
            "MG conductivity field does not match level cell count");

        typename MatrixFree<2, double>::AdditionalData additional_data(
          MatrixFree<2, double>::AdditionalData::none,
          0,
          update_gradients | update_JxW_values);
        additional_data.mg_level = level;
        matrix_free_data_.reinit(mapping_,
                                 dof_handler,
                                 constraints,
                                 quadrature,
                                 additional_data);
        diagonal_.reinit(dof_handler.n_dofs(level));
        MatrixFreeTools::compute_diagonal(
          matrix_free_data_,
          diagonal_,
          &HeatMatrixFreeLevelOperator::local_diagonal,
          this);
        for (types::global_dof_index i = 0; i < diagonal_.size(); ++i)
          if (constraints.is_constrained(i))
            diagonal_[i] = 1.0;
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (dof_handler_ == nullptr || destination.size() != diagonal_.size() ||
            source.size() != diagonal_.size())
          throw std::invalid_argument("invalid MatrixFree heat MG vector size");
        matrix_free_data_.cell_loop(
          &HeatMatrixFreeLevelOperator::local_apply,
          this,
          destination,
          source,
          true);
        for (types::global_dof_index i = 0; i < diagonal_.size(); ++i)
          if (constraints_->is_constrained(i))
            destination[i] = source[i];
      }

      types::global_dof_index m() const { return diagonal_.size(); }
      types::global_dof_index n() const { return diagonal_.size(); }
      double el(const unsigned int row, const unsigned int column) const
      {
        return row == column ? diagonal_[row] : 0.0;
      }
      const Vector<double> &diagonal() const { return diagonal_; }

    private:
      void apply_local_operator(Integrator &phi) const
      {
        using VectorizedNumber = VectorizedArray<double>;
        const unsigned int batch = phi.get_current_cell_index();
        VectorizedNumber conductivity = 0.0;
        const unsigned int active_lanes =
          matrix_free_data_.n_active_entries_per_cell_batch(batch);
        for (unsigned int lane = 0; lane < active_lanes; ++lane)
          {
            const auto cell = matrix_free_data_.get_cell_iterator(batch, lane);
            conductivity[lane] = (*cell_conductivity_)[cell->index()];
          }

        phi.evaluate(EvaluationFlags::gradients);
        for (unsigned int q = 0; q < phi.n_q_points; ++q)
          phi.submit_gradient(phi.get_gradient(q) * conductivity, q);
        phi.integrate(EvaluationFlags::gradients);
      }

      void local_apply(
        const MatrixFree<2, double> &,
        Vector<double> &destination,
        const Vector<double> &source,
        const std::pair<unsigned int, unsigned int> &cell_range) const
      {
        Integrator phi(matrix_free_data_);
        for (unsigned int cell = cell_range.first;
             cell < cell_range.second;
             ++cell)
          {
            phi.reinit(cell);
            phi.read_dof_values(source);
            apply_local_operator(phi);
            phi.distribute_local_to_global(destination);
          }
      }

      void local_diagonal(Integrator &phi) const
      {
        apply_local_operator(phi);
      }

      const DoFHandler<2> *dof_handler_ = nullptr;
      const AffineConstraints<double> *constraints_ = nullptr;
      const std::vector<double> *cell_conductivity_ = nullptr;
      MappingQ1<2> mapping_;
      MatrixFree<2, double> matrix_free_data_;
      Vector<double> diagonal_;
    };

    class HeatMGLevelOperator : public EnableObserverPointer
    {
    public:
      void initialize(const HeatMatrixFreeLevelOperator &matrix_free_operator)
      {
        level_matrix_free_operator_ = &matrix_free_operator;
        diagonal_ = matrix_free_operator.diagonal();
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (level_matrix_free_operator_ == nullptr)
          throw std::logic_error("uninitialized heat MG level operator");
        level_matrix_free_operator_->vmult(destination, source);
      }
      void Tvmult(Vector<double> &destination,
                  const Vector<double> &source) const
      {
        vmult(destination, source);
      }
      types::global_dof_index m() const { return diagonal_.size(); }
      types::global_dof_index n() const { return diagonal_.size(); }
      double el(const unsigned int row, const unsigned int column) const
      {
        return row == column ? diagonal_[row] : 0.0;
      }
      const Vector<double> &diagonal() const { return diagonal_; }

    private:
      const HeatMatrixFreeLevelOperator *level_matrix_free_operator_ = nullptr;
      Vector<double> diagonal_;
    };

    class HeatGeometricMGPreconditioner
    {
    public:
      HeatGeometricMGPreconditioner(
        const DoFHandler<2> &dof_handler,
        const QGauss<2> &quadrature,
        const std::vector<double> &active_cell_conductivity,
        const std::set<types::boundary_id> &dirichlet_boundary_ids)
        : dof_handler_(dof_handler)
      {
        const auto setup_start = std::chrono::steady_clock::now();
        const unsigned int max_level =
          dof_handler_.get_triangulation().n_global_levels() - 1;
        if (max_level == 0)
          throw std::invalid_argument(
            "geometric MG heat requires a refined mesh hierarchy");

        mg_constrained_dofs_.initialize(dof_handler_);
        mg_constrained_dofs_.make_zero_boundary_constraints(
          dof_handler_, dirichlet_boundary_ids);
        transfer_.initialize_constraints(mg_constrained_dofs_);

        level_constraints_.resize(max_level + 1);
        for (unsigned int level = 0; level <= max_level; ++level)
          {
            for (const types::global_dof_index dof_index :
                 mg_constrained_dofs_.get_boundary_indices(level))
              level_constraints_[level].constrain_dof_to_zero(dof_index);
            level_constraints_[level].close();
          }

        level_conductivity_.resize(0, max_level);
        MGLevelObject<std::vector<unsigned int>> level_cell_counts(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          {
            const unsigned int cells =
              dof_handler_.get_triangulation().n_cells(level);
            level_conductivity_[level].assign(cells, 0.0);
            level_cell_counts[level].assign(cells, 0);
          }
        for (const auto &active_cell : dof_handler_.active_cell_iterators())
          {
            const double conductivity =
              active_cell_conductivity[active_cell->active_cell_index()];
            DoFHandler<2>::cell_iterator ancestor = active_cell;
            for (int level = static_cast<int>(max_level); level >= 0; --level)
              {
                const unsigned int cell_index = ancestor->index();
                level_conductivity_[level][cell_index] += conductivity;
                ++level_cell_counts[level][cell_index];
                if (level > 0)
                  ancestor = ancestor->parent();
              }
          }
        for (unsigned int level = 0; level <= max_level; ++level)
          for (unsigned int cell = 0;
               cell < level_conductivity_[level].size(); ++cell)
            {
              const unsigned int count = level_cell_counts[level][cell];
              if (count == 0)
                throw std::logic_error(
                  "heat MG level cell has no active descendants");
              level_conductivity_[level][cell] /= count;
            }

        matrix_free_level_operators_.resize(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          matrix_free_level_operators_[level].initialize(
            dof_handler_, level_constraints_[level], quadrature,
            level_conductivity_[level], level);
        level_operators_.resize(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          level_operators_[level].initialize(matrix_free_level_operators_[level]);

        transfer_.build(dof_handler_);
        smoother_data_.resize(0, max_level);
        for (unsigned int level = 0; level <= max_level; ++level)
          {
            Vector<double> inverse_diagonal(level_operators_[level].diagonal());
            for (unsigned int i = 0; i < inverse_diagonal.size(); ++i)
              {
                if (!(std::isfinite(inverse_diagonal[i]) &&
                      inverse_diagonal[i] > 0.0))
                  throw std::invalid_argument(
                    "heat MG Jacobi diagonal must be positive and finite");
                inverse_diagonal[i] = 1.0 / inverse_diagonal[i];
              }
            smoother_data_[level].degree = 3;
            smoother_data_[level].smoothing_range = 15.0;
            smoother_data_[level].eig_cg_n_iterations = 8;
            smoother_data_[level].preconditioner =
              std::make_shared<DiagonalMatrix<Vector<double>>>(inverse_diagonal);
          }
        smoother_.initialize(level_operators_, smoother_data_);
        smoother_.set_symmetric(true);

        const unsigned int coarse_size = level_operators_[0].m();
        FullMatrix<double> coarse_matrix(coarse_size, coarse_size);
        Vector<double> coarse_basis(coarse_size);
        Vector<double> coarse_image(coarse_size);
        for (unsigned int column = 0; column < coarse_size; ++column)
          {
            coarse_basis = 0.0;
            coarse_basis[column] = 1.0;
            level_operators_[0].vmult(coarse_image, coarse_basis);
            for (unsigned int row = 0; row < coarse_size; ++row)
              coarse_matrix(row, column) = coarse_image[row];
          }
        coarse_solver_.initialize(coarse_matrix);

        mg_matrix_ = std::make_unique<mg::Matrix<Vector<double>>>(level_operators_);
        multigrid_ = std::make_unique<Multigrid<Vector<double>>>(
          *mg_matrix_, coarse_solver_, transfer_, smoother_, smoother_);
        preconditioner_ = std::make_unique<PreconditionMG<
          2, Vector<double>, MGTransferPrebuilt<Vector<double>>>>(
            dof_handler_, *multigrid_, transfer_);
        setup_seconds_ = std::chrono::duration<double>(
          std::chrono::steady_clock::now() - setup_start).count();
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        preconditioner_->vmult(destination, source);
      }
      double setup_seconds() const { return setup_seconds_; }

    private:
      using SmootherType =
        PreconditionChebyshev<HeatMGLevelOperator, Vector<double>>;
      using Smoother = mg::SmootherRelaxation<SmootherType, Vector<double>>;

      const DoFHandler<2> &dof_handler_;
      double setup_seconds_ = 0.0;
      MGConstrainedDoFs mg_constrained_dofs_;
      MGTransferPrebuilt<Vector<double>> transfer_;
      MGLevelObject<std::vector<double>> level_conductivity_;
      std::vector<AffineConstraints<double>> level_constraints_;
      MGLevelObject<HeatMatrixFreeLevelOperator> matrix_free_level_operators_;
      MGLevelObject<HeatMGLevelOperator> level_operators_;
      MGLevelObject<typename SmootherType::AdditionalData> smoother_data_;
      Smoother smoother_;
      MGCoarseGridHouseholder<double, Vector<double>> coarse_solver_;
      std::unique_ptr<mg::Matrix<Vector<double>>> mg_matrix_;
      std::unique_ptr<Multigrid<Vector<double>>> multigrid_;
      std::unique_ptr<PreconditionMG<
        2, Vector<double>, MGTransferPrebuilt<Vector<double>>>> preconditioner_;
    };

  }

  HeatSolidReanalysis2DResult solve_heat_solid_mask_2d(
    const unsigned int nx,
    const unsigned int ny,
    const std::vector<unsigned char> &cell_mask_yx,
    const std::vector<unsigned char> &sink_rows,
    const double conductivity,
    const double volumetric_source,
    const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options,
    const HeatSourceRegions &source_regions,
    const DomainGeometry2D &domain,
    const std::vector<unsigned int> &sink_patch_by_row)
  {
    using namespace dealii;
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 2D heat domain geometry");
    validate_heat_source_regions(source_regions, 2);
    const auto source_field = make_heat_source_field_2d(volumetric_source,
                                                        source_regions,
                                                        domain);
    double generated_heat = 0.0;
    const std::size_t n_cells = static_cast<std::size_t>(nx) * ny;
    if (nx == 0 || ny == 0 || cell_mask_yx.size() != n_cells ||
        sink_rows.size() != ny ||
        (!sink_patch_by_row.empty() && sink_patch_by_row.size() != ny) ||
        !(std::isfinite(conductivity) && conductivity > 0.0) ||
        !(std::isfinite(volumetric_source) && volumetric_source > 0.0))
      throw std::invalid_argument("invalid 2D solid heat reanalysis inputs");
    if (std::any_of(cell_mask_yx.begin(), cell_mask_yx.end(),
                    [](const unsigned char value) { return value > 1; }) ||
        std::any_of(sink_rows.begin(), sink_rows.end(),
                    [](const unsigned char value) { return value > 1; }))
      throw std::invalid_argument("2D solid heat mask must be binary");
    const auto index = [nx](const unsigned int x, const unsigned int y) {
      return static_cast<std::size_t>(y) * nx + x;
    };
    const unsigned int retained_cells = static_cast<unsigned int>(
      std::count(cell_mask_yx.begin(), cell_mask_yx.end(),
                 static_cast<unsigned char>(1)));
    if (retained_cells == 0)
      throw std::invalid_argument("2D solid heat mask cannot be empty");
    std::queue<std::array<unsigned int, 2>> pending;
    std::vector<unsigned char> visited(n_cells, 0);
    unsigned int sink_row_count = 0;
    for (unsigned int y = 0; y < ny; ++y)
      if (sink_rows[y])
        {
          if (!cell_mask_yx[index(0, y)])
            throw std::invalid_argument(
              "2D solid heat mask must preserve every sink boundary cell");
          visited[index(0, y)] = 1;
          pending.push({{0, y}});
          ++sink_row_count;
        }
    if (sink_row_count == 0)
      throw std::invalid_argument("2D solid heat sink must include boundary cells");
    if (!sink_patch_by_row.empty())
      for (unsigned int row = 0; row < ny; ++row)
        if (sink_rows[row] != (sink_patch_by_row[row] > 0))
          throw std::invalid_argument(
            "2D solid heat sink patch labels must match sink rows");
    constexpr std::array<std::array<int, 2>, 4> neighbors{{
      {{-1, 0}}, {{1, 0}}, {{0, -1}}, {{0, 1}}}};
    while (!pending.empty())
      {
        const auto cell = pending.front();
        pending.pop();
        for (const auto &offset : neighbors)
          {
            const int x = static_cast<int>(cell[0]) + offset[0];
            const int y = static_cast<int>(cell[1]) + offset[1];
            if (x < 0 || y < 0 || x >= static_cast<int>(nx) ||
                y >= static_cast<int>(ny))
              continue;
            const auto next = index(static_cast<unsigned int>(x),
                                    static_cast<unsigned int>(y));
            if (cell_mask_yx[next] && !visited[next])
              {
                visited[next] = 1;
                pending.push({{static_cast<unsigned int>(x),
                               static_cast<unsigned int>(y)}});
              }
          }
      }
    for (std::size_t i = 0; i < n_cells; ++i)
      if (cell_mask_yx[i] && !visited[i])
        throw std::invalid_argument(
          "2D solid heat mask contains material disconnected from the sink");

    Triangulation<2> full_grid;
    GridGenerator::subdivided_hyper_rectangle(
      full_grid, {nx, ny},
      Point<2>(domain.origin_x, domain.origin_y),
      Point<2>(domain.x_max(), domain.y_max()));
    std::set<Triangulation<2>::active_cell_iterator> cells_to_remove;
    for (const auto &cell : full_grid.active_cell_iterators())
      {
        const unsigned int x = static_cast<unsigned int>(std::llround(
          (cell->center()[0] - domain.origin_x) / domain.width * nx - 0.5));
        const unsigned int y = static_cast<unsigned int>(std::llround(
          (cell->center()[1] - domain.origin_y) / domain.height * ny - 0.5));
        if (x >= nx || y >= ny)
          throw std::runtime_error("could not map 2D heat cell to source mask");
        if (!cell_mask_yx[index(x, y)])
          cells_to_remove.insert(cell);
      }
    Triangulation<2> triangulation;
    GridGenerator::create_triangulation_with_removed_cells(
      full_grid, cells_to_remove, triangulation);
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            const bool sink_face = std::abs(
              face->center()[0] - domain.origin_x) <=
              domain.coordinate_tolerance();
            const unsigned int y = std::min(
              ny - 1,
              static_cast<unsigned int>(std::max(
                0.0, std::floor((face->center()[1] - domain.origin_y) /
                                domain.height * ny))));
            face->set_boundary_id(sink_face && sink_rows[y] ? 0 : 1);
          }

    FE_Q<2> finite_element(1);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    constraints.close();
    std::map<types::global_dof_index, double> boundary_values;
    const Functions::ZeroFunction<2> zero_temperature;
    VectorTools::interpolate_boundary_values(
      dof_handler, 0, zero_temperature, boundary_values);
    if (boundary_values.empty())
      throw std::invalid_argument("2D solid heat sink has no boundary degrees of freedom");

    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> matrix(sparsity);
    Vector<double> rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());
    const QGauss<2> quadrature(2);
    FEValues<2> fe_values(finite_element, quadrature,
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
              cell_matrix(i, j) += conductivity *
                (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                fe_values.JxW(q);
        cell->get_dof_indices(dof_indices);
        matrix.add(dof_indices, cell_matrix);
        rhs.add(dof_indices, cell_rhs);
      }
    SparseMatrix<double> unconstrained_matrix(sparsity);
    unconstrained_matrix.copy_from(matrix);
    const Vector<double> unconstrained_rhs(rhs);
    MatrixTools::apply_boundary_values(boundary_values, matrix, solution, rhs);
    (void)solve_linear_system(matrix, rhs, solution, solver_type, solver_options);
    Vector<double> residual(dof_handler.n_dofs());
    unconstrained_matrix.vmult(residual, solution);
    residual -= unconstrained_rhs;
    double free_residual_squared = 0.0;
    double rhs_norm_squared = 0.0;
    double sink_reaction = 0.0;
    const unsigned int sink_patch_count = sink_patch_by_row.empty() ? 1 :
      *std::max_element(sink_patch_by_row.begin(), sink_patch_by_row.end());
    std::vector<double> sink_heat_rates(sink_patch_count, 0.0);
    std::vector<Point<2>> support_points;
    MappingQ1<2> mapping;
    DoFTools::map_dofs_to_support_points(mapping, dof_handler, support_points);
    for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
      {
        rhs_norm_squared += unconstrained_rhs(dof) * unconstrained_rhs(dof);
        if (boundary_values.count(dof) == 0)
          free_residual_squared += residual(dof) * residual(dof);
        else
          {
            sink_reaction += residual(dof);
            unsigned int patch = 1;
            if (!sink_patch_by_row.empty())
              {
                const double y = support_points[dof][1];
                double nearest_distance = std::numeric_limits<double>::infinity();
                for (unsigned int row = 0; row < ny; ++row)
                  if (sink_patch_by_row[row] > 0)
                    {
                      const double center = domain.origin_y +
                        (row + 0.5) * domain.height / ny;
                      const double distance = std::abs(y - center);
                      if (distance < nearest_distance)
                        {
                          nearest_distance = distance;
                          patch = sink_patch_by_row[row];
                        }
                    }
              }
            if (patch == 0 || patch > sink_patch_count)
              throw std::runtime_error(
                "2D solid heat sink degree of freedom has no patch label");
            sink_heat_rates[patch - 1] -= residual(dof);
          }
      }
    const double sink_heat_rate = -sink_reaction;
    return {static_cast<unsigned int>(dof_handler.n_dofs()), retained_cells,
            unconstrained_rhs * solution, solution.linfty_norm(), generated_heat,
            sink_heat_rate,
            std::sqrt(free_residual_squared) /
              std::max(1.0, std::sqrt(rhs_norm_squared)),
            std::abs(generated_heat - sink_heat_rate) /
              std::max(1.0, std::abs(generated_heat)),
            std::move(sink_heat_rates)};
  }

  static HeatManufacturedResult solve_heat_impl(const HeatProblem &problem,
                                                const bool compute_boundary_flux)
  {
    using namespace dealii;
    const bool imported_mesh = !problem.gmsh_mesh_file.empty();
    const bool use_geometric_multigrid =
      problem.linear_solver_options.preconditioner ==
      LinearPreconditionerType::geometric_multigrid;
    if (!(std::isfinite(problem.conductivity) && problem.conductivity > 0.0))
      throw std::invalid_argument("heat conductivity must be positive and finite");
    if (!problem.source)
      throw std::invalid_argument("heat source field is required");
    if (!imported_mesh &&
        (problem.subdivisions_x == 0 || problem.subdivisions_y == 0))
      throw std::invalid_argument("heat mesh subdivisions must be positive");
    if (problem.polynomial_degree < 1 || problem.polynomial_degree > 2)
      throw std::invalid_argument("heat polynomial degree must be 1 or 2");
    if (use_geometric_multigrid)
      {
        const unsigned int ny = problem.subdivisions_y;
        if (problem.linear_solver != LinearSolverType::cg ||
            problem.operator_representation !=
              LinearOperatorRepresentation::matrix_free ||
            imported_mesh || problem.polynomial_degree != 1 || ny < 2 ||
            (ny & (ny - 1)) != 0 || problem.subdivisions_x != 2 * ny)
          throw std::invalid_argument(
            "geometric_multigrid requires CG with 2D generated Q1 matrix-free heat, nx=2*ny, and power-of-two ny >= 2");
      }
    if ((!imported_mesh || !problem.mean_temperature_region.name.empty()) &&
        !problem.domain.is_valid())
      throw std::invalid_argument("invalid 2D heat domain geometry");
    for (const double conductivity : problem.cell_conductivity)
      if (!(std::isfinite(conductivity) && conductivity > 0.0))
        throw std::invalid_argument("cell conductivities must be positive and finite");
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
          throw std::invalid_argument("unsupported heat temperature response type");
        if (use_ks_temperature_response &&
            !(std::isfinite(region.ks_parameter) && region.ks_parameter > 0.0))
          throw std::invalid_argument(
            "KS maximum-temperature response requires a positive finite ks_parameter");
        if (!(std::isfinite(region.x_min) && std::isfinite(region.x_max) &&
              std::isfinite(region.y_min) && std::isfinite(region.y_max) &&
              region.x_min >= problem.domain.origin_x &&
              region.x_max <= problem.domain.x_max() &&
              region.y_min >= problem.domain.origin_y &&
              region.y_max <= problem.domain.y_max() &&
              region.x_min < region.x_max && region.y_min < region.y_max))
          throw std::invalid_argument("temperature-response region bounds must be inside the domain");
      }
    const auto point_in_response_region = [&](const Point<2> &point) {
      return has_temperature_response &&
        point[0] >= problem.mean_temperature_region.x_min &&
        point[0] <= problem.mean_temperature_region.x_max &&
        point[1] >= problem.mean_temperature_region.y_min &&
        point[1] <= problem.mean_temperature_region.y_max;
    };

    std::array<const HeatBoundaryCondition *, 5> boundary_conditions{};
    bool has_dirichlet_boundary = false;
    for (const auto &condition : problem.boundaries)
      {
        if (condition.boundary_id >= boundary_conditions.size())
          throw std::invalid_argument("heat boundary id must be in [0, 4]");
        if (boundary_conditions[condition.boundary_id] != nullptr)
          throw std::invalid_argument("heat boundary ids must be unique");
        if (condition.type != HeatBoundaryType::insulated && !condition.value)
          throw std::invalid_argument("Dirichlet and flux boundaries require a value field");
        if (condition.type == HeatBoundaryType::dirichlet)
          has_dirichlet_boundary = true;
        boundary_conditions[condition.boundary_id] = &condition;
      }
    for (unsigned int id = 0; id < 4; ++id)
      if (boundary_conditions[id] == nullptr)
        throw std::invalid_argument("heat boundary ids 0 through 3 must all be specified");
    if (!has_dirichlet_boundary)
      throw std::invalid_argument("at least one heat boundary must prescribe temperature");

    Triangulation<2> triangulation;
    if (imported_mesh)
      {
        if (problem.boundary_id_selector)
          throw std::invalid_argument(
            "imported Gmsh meshes use physical-tag remapping, not the generated-mesh boundary selector");
        if (problem.gmsh_boundary_id_remapping.empty())
          throw std::invalid_argument(
            "imported Gmsh meshes require a physical boundary ID remapping");
        std::map<unsigned int, unsigned int> remapping;
        for (const auto &[physical_id, solver_id] :
             problem.gmsh_boundary_id_remapping)
          if (solver_id >= boundary_conditions.size() ||
              !remapping.emplace(physical_id, solver_id).second)
            throw std::invalid_argument(
              "Gmsh boundary remapping requires unique physical IDs and solver IDs in [0, 4]");
        std::ifstream input(problem.gmsh_mesh_file);
        if (!input)
          throw std::invalid_argument("could not open Gmsh mesh file: " +
                                      problem.gmsh_mesh_file);
        GridIn<2> grid_in;
        grid_in.attach_triangulation(triangulation);
        grid_in.read_msh(input);
        if (triangulation.n_active_cells() == 0)
          throw std::invalid_argument("Gmsh mesh contains no active cells");
        for (const auto &cell : triangulation.active_cell_iterators())
          {
            if (!cell->reference_cell().is_hyper_cube())
              throw std::invalid_argument(
                "fixed-density heat import currently requires quadrilateral cells");
            for (const auto &face : cell->face_iterators())
              if (face->at_boundary())
                {
                  const auto found = remapping.find(face->boundary_id());
                  if (found == remapping.end())
                    throw std::invalid_argument(
                      "Gmsh boundary face has no physical-tag remapping");
                  if (boundary_conditions[found->second] == nullptr)
                    throw std::invalid_argument(
                      "Gmsh boundary remapping selected an ID without a heat condition");
                  face->set_boundary_id(found->second);
                }
          }
        const unsigned int refinement_level = gmsh_refinement_level(
          triangulation, problem.subdivisions_x, problem.subdivisions_y);
        if (refinement_level > 0)
          triangulation.refine_global(refinement_level);
      }
    else
      {
        if (!problem.gmsh_boundary_id_remapping.empty())
          throw std::invalid_argument(
            "Gmsh boundary remapping requires an imported mesh file");
        if (use_geometric_multigrid)
          GridGenerator::subdivided_hyper_rectangle(
            triangulation,
            {2, 1},
            Point<2>(problem.domain.origin_x, problem.domain.origin_y),
            Point<2>(problem.domain.x_max(), problem.domain.y_max()));
        else
          GridGenerator::subdivided_hyper_rectangle(
            triangulation,
            {problem.subdivisions_x, problem.subdivisions_y},
            Point<2>(problem.domain.origin_x, problem.domain.origin_y),
            Point<2>(problem.domain.x_max(), problem.domain.y_max()));
        const auto assign_boundary_ids = [&]() {
          for (const auto &cell : triangulation.cell_iterators())
            for (const auto &face : cell->face_iterators())
              if (face->at_boundary())
                {
                  const auto geometric_id =
                    boundary_id(face->center(), problem.domain);
                  const auto selected_id = problem.boundary_id_selector ?
                    problem.boundary_id_selector(face->center(), geometric_id) :
                    geometric_id;
                  if (selected_id >= boundary_conditions.size())
                    throw std::invalid_argument(
                      "heat boundary selector returned an ID outside [0, 4]");
                  if (boundary_conditions[selected_id] == nullptr)
                    throw std::invalid_argument(
                      "heat boundary selector returned an ID without a condition");
                  face->set_boundary_id(selected_id);
                }
        };
        assign_boundary_ids();
        if (use_geometric_multigrid)
          {
            unsigned int refinement_level = 0;
            for (unsigned int ny = problem.subdivisions_y; ny > 1; ny >>= 1)
              ++refinement_level;
            triangulation.refine_global(refinement_level);
            // Refinement copies parent boundary IDs to each child. Recompute
            // split boundary tags on every level so finite sink patches remain
            // localized on the active mesh and are represented on MG levels.
            assign_boundary_ids();
            std::set<types::boundary_id> dirichlet_ids;
            for (const auto *condition : boundary_conditions)
              if (condition != nullptr &&
                  condition->type == HeatBoundaryType::dirichlet)
                dirichlet_ids.insert(condition->boundary_id);
            const double boundary_tolerance =
              1e-12 * std::max({1.0, problem.domain.width,
                                problem.domain.height});
            const auto segment = [](const auto &face) {
              const auto &first = face->vertex(0);
              const auto &second = face->vertex(1);
              const bool vertical =
                std::abs(first[0] - second[0]) <= 1e-14;
              return std::array<double, 4>{{
                vertical ? 0.0 : 1.0,
                vertical ? first[0] : first[1],
                vertical ? std::min(first[1], second[1]) :
                           std::min(first[0], second[0]),
                vertical ? std::max(first[1], second[1]) :
                           std::max(first[0], second[0])}};
            };
            std::vector<std::array<double, 4>> active_dirichlet_segments;
            for (const auto &cell : triangulation.active_cell_iterators())
              for (const auto &face : cell->face_iterators())
                if (face->at_boundary() &&
                    dirichlet_ids.count(face->boundary_id()) != 0)
                  active_dirichlet_segments.push_back(segment(face));
            const auto overlaps_dirichlet = [&](const auto &face) {
              const auto coarse_segment = segment(face);
              return std::any_of(
                active_dirichlet_segments.begin(),
                active_dirichlet_segments.end(),
                [&](const auto &fine_segment) {
                  return coarse_segment[0] == fine_segment[0] &&
                    std::abs(coarse_segment[1] - fine_segment[1]) <=
                      boundary_tolerance &&
                    std::min(coarse_segment[3], fine_segment[3]) -
                        std::max(coarse_segment[2], fine_segment[2]) >
                      boundary_tolerance;
                });
            };
            const types::boundary_id dirichlet_id = *dirichlet_ids.begin();
            for (const auto &cell : triangulation.cell_iterators())
              if (!cell->is_active())
                for (const auto &face : cell->face_iterators())
                  if (face->at_boundary() && overlaps_dirichlet(face))
                    face->set_boundary_id(dirichlet_id);
          }
      }
    const std::size_t n_cells = triangulation.n_active_cells();
    if (!problem.cell_conductivity.empty() &&
        problem.cell_conductivity.size() != n_cells)
      throw std::invalid_argument(
        "cell conductivity size does not match active heat mesh cells");
    std::vector<double> active_cell_conductivity = problem.cell_conductivity;
    std::vector<unsigned int> structured_to_active_cell;
    if (use_geometric_multigrid)
      {
        structured_to_active_cell.assign(n_cells,
                                          std::numeric_limits<unsigned int>::max());
        if (active_cell_conductivity.empty())
          active_cell_conductivity.assign(n_cells, problem.conductivity);
        else
          active_cell_conductivity.assign(n_cells, 0.0);
        for (const auto &cell : triangulation.active_cell_iterators())
          {
            const auto index_in_axis = [](const double coordinate,
                                          const double origin,
                                          const double extent,
                                          const unsigned int count) {
              const double scaled = (coordinate - origin) / extent * count;
              return std::min(count - 1,
                              static_cast<unsigned int>(std::max(0.0,
                                std::floor(scaled))));
            };
            const unsigned int x = index_in_axis(
              cell->center()[0], problem.domain.origin_x,
              problem.domain.width, problem.subdivisions_x);
            const unsigned int y = index_in_axis(
              cell->center()[1], problem.domain.origin_y,
              problem.domain.height, problem.subdivisions_y);
            const unsigned int structured_cell =
              y * problem.subdivisions_x + x;
            const unsigned int active_cell = cell->active_cell_index();
            if (structured_to_active_cell[structured_cell] !=
                std::numeric_limits<unsigned int>::max())
              throw std::logic_error(
                "geometric MG mesh has duplicate structured cell coordinates");
            structured_to_active_cell[structured_cell] = active_cell;
            if (!problem.cell_conductivity.empty())
              active_cell_conductivity[active_cell] =
                problem.cell_conductivity[structured_cell];
          }
        if (std::find(structured_to_active_cell.begin(),
                      structured_to_active_cell.end(),
                      std::numeric_limits<unsigned int>::max()) !=
            structured_to_active_cell.end())
          throw std::logic_error(
            "geometric MG mesh does not cover the structured heat grid");
      }

    if (problem.polynomial_degree > 1 &&
        problem.operator_representation == LinearOperatorRepresentation::matrix_free_cpu)
      throw std::invalid_argument("Q2 heat does not support matrix_free_cpu");
    FE_Q<2> finite_element(problem.polynomial_degree);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    if (use_geometric_multigrid)
      dof_handler.distribute_mg_dofs();

    AffineConstraints<double> constraints;
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    for (const auto *condition : boundary_conditions)
      if (condition != nullptr &&
          condition->type == HeatBoundaryType::dirichlet)
        {
          CallbackFunction boundary_value(condition->value);
          VectorTools::interpolate_boundary_values(dof_handler,
                                                   condition->boundary_id,
                                                   boundary_value,
                                                   constraints);
        }
    constraints.close();

    std::unique_ptr<SparseMatrix<double>> system_matrix;
    std::unique_ptr<SparsityPattern> sparsity;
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
        system_matrix = std::make_unique<SparseMatrix<double>>(*sparsity);
      }
    else if (problem.operator_representation !=
               LinearOperatorRepresentation::matrix_free &&
             problem.operator_representation !=
               LinearOperatorRepresentation::matrix_free_portable)
      throw std::invalid_argument("unsupported heat operator representation");
    const bool use_portable = problem.operator_representation ==
      LinearOperatorRepresentation::matrix_free_portable;
    if (use_portable &&
        (problem.polynomial_degree != 1 ||
         (problem.linear_solver != LinearSolverType::cg &&
          problem.linear_solver != LinearSolverType::cg_jacobi) ||
         problem.linear_solver_options.preconditioner !=
           LinearPreconditionerType::automatic ||
         constraints.has_inhomogeneities()))
      throw std::invalid_argument(
        "portable heat requires Q1, CG or CGJacobi, automatic preconditioning, and homogeneous Dirichlet data");
    if (use_portable && !Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized for portable heat");
    if (problem.operator_representation ==
          LinearOperatorRepresentation::matrix_free &&
        (problem.linear_solver == LinearSolverType::sparse_direct ||
         problem.linear_solver == LinearSolverType::cg_ssor ||
         problem.linear_solver == LinearSolverType::cg_mg))
      throw std::invalid_argument(
        "matrix-free heat currently supports CG or CG-Jacobi; CGSSOR and CGMG require another operator path");
    if (problem.linear_solver_options.preconditioner !=
          LinearPreconditionerType::automatic &&
        (!use_geometric_multigrid &&
         (problem.linear_solver != LinearSolverType::cg ||
          problem.operator_representation !=
            LinearOperatorRepresentation::matrix_free)))
      throw std::invalid_argument(
        "explicit heat preconditioners currently require CG and matrix_free");
    Vector<double>       solution(dof_handler.n_dofs());
    Vector<double>       right_hand_side(dof_handler.n_dofs());
    Vector<double>       response_right_hand_side(dof_handler.n_dofs());

    QGauss<2> volume_quadrature(problem.polynomial_degree + 1);
    QGauss<1> face_quadrature(problem.polynomial_degree + 1);
    FEValues<2> fe_values(finite_element,
                          volume_quadrature,
                          update_values | update_gradients |
                            update_quadrature_points | update_JxW_values);
    FEFaceValues<2> fe_face_values(finite_element,
                                   face_quadrature,
                                   update_values | update_gradients |
                                     update_quadrature_points |
                                     update_normal_vectors | update_JxW_values);
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double>     cell_rhs(dofs_per_cell);
    Vector<double>     cell_response_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);
    HeatManufacturedResult result;
    double response_region_volume = 0.0;

    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        const double cell_conductivity = active_cell_conductivity.empty() ?
          problem.conductivity :
          active_cell_conductivity[cell->active_cell_index()];
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        cell_response_rhs = 0.0;
        for (const unsigned int q : fe_values.quadrature_point_indices())
          {
            const auto &point = fe_values.quadrature_point(q);
            result.source_integral +=
              problem.source(point) * fe_values.JxW(q);
            for (const unsigned int i : fe_values.dof_indices())
            {
              cell_rhs(i) += fe_values.shape_value(i, q) *
                             problem.source(point) *
                             fe_values.JxW(q);
              if (point_in_response_region(point) &&
                  !use_ks_temperature_response)
                cell_response_rhs(i) += fe_values.shape_value(i, q) *
                                        fe_values.JxW(q);
              if (system_matrix)
                for (const unsigned int j : fe_values.dof_indices())
                  cell_matrix(i, j) += cell_conductivity *
                                       fe_values.shape_grad(i, q) *
                                       fe_values.shape_grad(j, q) *
                                       fe_values.JxW(q);
            }
            if (point_in_response_region(point))
              response_region_volume += fe_values.JxW(q);
          }

        for (const unsigned int face : cell->face_indices())
          if (cell->face(face)->at_boundary())
            {
              const auto *condition =
                boundary_conditions[cell->face(face)->boundary_id()];
              if (condition->type == HeatBoundaryType::flux)
                {
                  CallbackFunction flux(condition->value);
                  fe_face_values.reinit(cell, face);
                  for (const unsigned int q :
                       fe_face_values.quadrature_point_indices())
                    {
                      const double prescribed_flux =
                        flux.value(fe_face_values.quadrature_point(q));
                      result.prescribed_boundary_flux +=
                        prescribed_flux * fe_face_values.JxW(q);
                      for (const unsigned int i : fe_face_values.dof_indices())
                        cell_rhs(i) += fe_face_values.shape_value(i, q) *
                                       prescribed_flux * fe_face_values.JxW(q);
                    }
                }
            }

        cell->get_dof_indices(local_dof_indices);
        if (system_matrix)
          constraints.distribute_local_to_global(cell_matrix,
                                                 cell_rhs,
                                                 local_dof_indices,
                                                 *system_matrix,
                                                 right_hand_side);
        else
          constraints.distribute_local_to_global(cell_rhs,
                                                 local_dof_indices,
                                                 right_hand_side);
        if (has_temperature_response && !use_ks_temperature_response)
          constraints.distribute_local_to_global(cell_response_rhs,
                                                 local_dof_indices,
                                                 response_right_hand_side);
      }

    if (has_temperature_response && response_region_volume <= 0.0)
      throw std::invalid_argument("temperature-response region contains no quadrature points");
    if (has_temperature_response && !use_ks_temperature_response)
      response_right_hand_side /= response_region_volume;

    std::function<LinearSolveDiagnostics(const Vector<double> &, Vector<double> &)>
      solve_state;
    std::shared_ptr<PortableHeatQ1<2>> portable;
    if (system_matrix)
      {
        auto linear_solver =
          std::make_shared<LinearSystemSolver<SparseMatrix<double>, Vector<double>>>(
            *system_matrix,
            problem.linear_solver,
            problem.linear_solver_options);
        solve_state = [linear_solver](const Vector<double> &right_hand_side,
                                      Vector<double> &solution) {
          return linear_solver->solve(right_hand_side, solution);
        };
      }
    else if (use_portable)
      {
        portable = std::make_shared<PortableHeatQ1<2>>(dof_handler, constraints);
        std::vector<double> conductivity = active_cell_conductivity;
        if (conductivity.empty())
          conductivity.assign(triangulation.n_active_cells(), problem.conductivity);
        portable->set_conductivity(conductivity);
        const auto solver = problem.linear_solver;
        const auto options = problem.linear_solver_options;
        const bool copy_solution = compute_boundary_flux || has_temperature_response ||
          problem.return_state_solution || static_cast<bool>(problem.exact_temperature);
        solve_state = [portable, solver, options, copy_solution](const Vector<double> &rhs,
                                                 Vector<double> &solution) {
          LinearSolveDiagnostics diagnostics;
          diagnostics.relative_residual = portable->solve(
            rhs, solution, options.relative_tolerance, options.maximum_iterations,
            solver == LinearSolverType::cg_jacobi, copy_solution);
          diagnostics.iterations = portable->last_iterations();
          return diagnostics;
        };
      }
    else
      {
        auto matrix_free_operator = std::make_shared<HeatMatrixFreeOperator>(
          dof_handler,
          constraints,
          volume_quadrature,
          active_cell_conductivity,
          problem.conductivity);
        if (use_geometric_multigrid)
          {
            std::set<types::boundary_id> dirichlet_boundary_ids;
            for (const auto *condition : boundary_conditions)
              if (condition != nullptr &&
                  condition->type == HeatBoundaryType::dirichlet)
                dirichlet_boundary_ids.insert(condition->boundary_id);
            auto preconditioner =
              std::make_shared<HeatGeometricMGPreconditioner>(
                dof_handler,
                volume_quadrature,
                active_cell_conductivity,
                dirichlet_boundary_ids);
            auto linear_solver =
              std::make_shared<MatrixFreeCGSolver<HeatMatrixFreeOperator,
                                                  Vector<double>,
                                                  HeatGeometricMGPreconditioner>>(
                *matrix_free_operator,
                *preconditioner,
                problem.linear_solver_options);
            solve_state = [linear_solver, matrix_free_operator, preconditioner](
                            const Vector<double> &right_hand_side,
                            Vector<double> &solution) {
              return linear_solver->solve(right_hand_side, solution);
            };
          }
        else if (problem.linear_solver == LinearSolverType::cg &&
                 (problem.linear_solver_options.preconditioner ==
                    LinearPreconditionerType::automatic ||
                  problem.linear_solver_options.preconditioner ==
                    LinearPreconditionerType::none))
          {
            auto preconditioner =
              std::make_shared<IdentityPreconditioner<Vector<double>>>();
            auto linear_solver =
              std::make_shared<MatrixFreeCGSolver<HeatMatrixFreeOperator,
                                                  Vector<double>,
                                                  IdentityPreconditioner<Vector<double>>>>(
                *matrix_free_operator,
                *preconditioner,
                problem.linear_solver_options);
            solve_state = [linear_solver, matrix_free_operator, preconditioner](
                            const Vector<double> &right_hand_side,
                            Vector<double> &solution) {
              return linear_solver->solve(right_hand_side, solution);
            };
          }
        else
          {
            auto preconditioner =
              std::make_shared<DiagonalPreconditioner<Vector<double>>>(
                matrix_free_operator->diagonal());
            auto linear_solver =
              std::make_shared<MatrixFreeCGSolver<HeatMatrixFreeOperator,
                                                  Vector<double>,
                                                  DiagonalPreconditioner<Vector<double>>>>(
                *matrix_free_operator,
                *preconditioner,
                problem.linear_solver_options);
            solve_state = [linear_solver, matrix_free_operator, preconditioner](
                            const Vector<double> &right_hand_side,
                            Vector<double> &solution) {
              return linear_solver->solve(right_hand_side, solution);
            };
          }
      }
    result.state_solve_diagnostics = solve_state(right_hand_side, solution);
    const auto portable_energy = portable ? portable->unit_energies() :
      std::vector<double>();
    if (!portable || compute_boundary_flux || has_temperature_response ||
        problem.return_state_solution || problem.exact_temperature)
      constraints.distribute(solution);

    result.dofs = dof_handler.n_dofs();
    if (problem.return_state_solution)
      {
        result.state_solution.resize(solution.size());
        for (unsigned int i = 0; i < solution.size(); ++i)
          result.state_solution[i] = solution[i];
      }
    result.compliance = portable ? portable->state_work() : right_hand_side * solution;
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
                "KS temperature response has no positive quadrature weights");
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
            response_right_hand_side = 0.0;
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
                        cell_response_rhs(i) +=
                          fe_values.shape_value(i, q) * weight;
                    }
                cell->get_dof_indices(local_dof_indices);
                constraints.distribute_local_to_global(
                  cell_response_rhs, local_dof_indices,
                  response_right_hand_side);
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
        result.adjoint_solve_diagnostics =
          solve_state(response_right_hand_side, adjoint);
        result.has_adjoint_solve = true;
        constraints.distribute(adjoint);
        result.cell_conductivity_sensitivities.assign(
          triangulation.n_active_cells(), 0.0);
        for (const auto &cell : dof_handler.active_cell_iterators())
          {
            fe_values.reinit(cell);
            std::vector<Tensor<1, 2>> temperature_gradients(
              fe_values.n_quadrature_points);
            std::vector<Tensor<1, 2>> adjoint_gradients(
              fe_values.n_quadrature_points);
            fe_values.get_function_gradients(solution, temperature_gradients);
            fe_values.get_function_gradients(adjoint, adjoint_gradients);
            double sensitivity = 0.0;
            for (const unsigned int q : fe_values.quadrature_point_indices())
              sensitivity -= (adjoint_gradients[q] * temperature_gradients[q]) *
                             fe_values.JxW(q);
            result.cell_conductivity_sensitivities[cell->active_cell_index()] =
              sensitivity;
          }
      }
    result.cell_gradient_energy.assign(triangulation.n_active_cells(), 0.0);
    if (portable)
      result.cell_gradient_energy = portable_energy;
    else for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        std::vector<Tensor<1, 2>> temperature_gradients(
          fe_values.n_quadrature_points);
        fe_values.get_function_gradients(solution, temperature_gradients);
        double gradient_energy = 0.0;
        for (const unsigned int q : fe_values.quadrature_point_indices())
          gradient_energy += temperature_gradients[q] * temperature_gradients[q] *
                             fe_values.JxW(q);
        result.cell_gradient_energy[cell->active_cell_index()] = gradient_energy;
      }
    if (use_geometric_multigrid)
      {
        const auto reorder_to_structured = [&](std::vector<double> &field) {
          if (field.size() != n_cells)
            return;
          std::vector<double> structured_field(n_cells);
          for (unsigned int structured_cell = 0;
               structured_cell < n_cells;
               ++structured_cell)
            structured_field[structured_cell] =
              field[structured_to_active_cell[structured_cell]];
          field = std::move(structured_field);
        };
        reorder_to_structured(result.cell_gradient_energy);
        reorder_to_structured(result.cell_conductivity_sensitivities);
      }
    if (compute_boundary_flux)
      for (const auto &cell : dof_handler.active_cell_iterators())
      {
        const double cell_conductivity = active_cell_conductivity.empty() ?
          problem.conductivity :
          active_cell_conductivity[cell->active_cell_index()];
        for (const unsigned int face : cell->face_indices())
          if (cell->face(face)->at_boundary())
            {
              fe_face_values.reinit(cell, face);
              std::vector<Tensor<1, 2>> temperature_gradients(
                fe_face_values.n_quadrature_points);
              fe_face_values.get_function_gradients(solution,
                                                    temperature_gradients);
              for (const unsigned int q :
                   fe_face_values.quadrature_point_indices())
                result.computed_boundary_flux +=
                  cell_conductivity *
                  (temperature_gradients[q] * fe_face_values.normal_vector(q)) *
                  fe_face_values.JxW(q);
            }
      }
    result.heat_balance_error = result.source_integral +
                                 result.computed_boundary_flux;
    if (problem.exact_temperature)
      {
        CallbackFunction exact_temperature(problem.exact_temperature);
        Vector<double> cellwise_error(triangulation.n_active_cells());
        VectorTools::integrate_difference(dof_handler,
                                          solution,
                                          exact_temperature,
                                          cellwise_error,
                                          QGauss<2>(4),
                                          VectorTools::L2_norm);
        result.l2_error = VectorTools::compute_global_error(triangulation,
                                                            cellwise_error,
                                                            VectorTools::L2_norm);
      }
    return result;
  }

  HeatManufacturedResult solve_heat(const HeatProblem &problem)
  {
    return solve_heat_impl(problem, true);
  }

  HeatManufacturedResult
  solve_heat_manufactured_solution(const unsigned int subdivisions)
  {
    HeatProblem problem;
    problem.subdivisions_x = subdivisions;
    problem.subdivisions_y = subdivisions;
    problem.source = [](const dealii::Point<2> &point) {
      return 2.0 * dealii::numbers::PI * dealii::numbers::PI *
             std::sin(dealii::numbers::PI * point[0]) *
             std::sin(dealii::numbers::PI * point[1]);
    };
    problem.exact_temperature = [](const dealii::Point<2> &point) {
      return std::sin(dealii::numbers::PI * point[0]) *
             std::sin(dealii::numbers::PI * point[1]);
    };
    for (unsigned int id = 0; id < 4; ++id)
      problem.boundaries.push_back(
        {id, HeatBoundaryType::dirichlet, problem.exact_temperature});
    return solve_heat(problem);
  }

  HeatOptimizationResult optimize_heat_volume_to_sink(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double solid_conductivity,
    const double heat_source,
    const double volume_fraction,
    const unsigned int iterations,
    const double filter_radius,
    const double move_limit,
    const bool use_cuda,
    const LinearSolverType solver_type,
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
      const HeatSinkPatch2D &sink_patch,
      const double change_tolerance,
      const double minimum_density,
      const double minimum_conductivity_ratio,
      const HeatSourceRegions &source_regions,
      const std::vector<HeatLoadCase> &load_cases,
    const HeatLoadCaseAggregation aggregation,
    const std::vector<HeatResponseConstraint> &constraints,
    const unsigned int polynomial_degree,
    const DomainGeometry2D &domain, const bool on_the_fly_filter,
    const HeatDomainRegions &domain_regions,
    const std::vector<HeatDomainRegionRole> &explicit_cell_roles,
    const std::string &gmsh_mesh_file,
    const std::vector<std::pair<unsigned int, unsigned int>> &
      gmsh_boundary_id_remapping,
    const HeatBoundaryFluxes2D &gmsh_boundary_fluxes,
    const std::vector<double> &initial_design, const bool oc_line_search, const bool spectral_gradient, const bool spectral_density_metric, const bool spectral_quasi_newton)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        !(std::isfinite(solid_conductivity) && solid_conductivity > 0.0) ||
        !(std::isfinite(heat_source) && heat_source >= 0.0) ||
        (heat_source == 0.0 && gmsh_boundary_fluxes.empty()) ||
        !(std::isfinite(volume_fraction) && volume_fraction > 1e-3 &&
          volume_fraction <= 1.0) ||
        !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
        !(std::isfinite(move_limit) && move_limit > 0.0 && move_limit <= 1.0) ||
        !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
        !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
        !(std::isfinite(change_tolerance) && change_tolerance >= 0.0) ||
        !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density < volume_fraction) ||
        !domain.is_valid() ||
        !(std::isfinite(minimum_conductivity_ratio) &&
          minimum_conductivity_ratio > 0.0 && minimum_conductivity_ratio < 1.0) ||
        polynomial_degree < 1 || polynomial_degree > 2 ||
        (polynomial_degree > 1 &&
         operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
      throw std::invalid_argument("invalid heat optimization parameters");
    validate_heat_sink_patch_2d(sink_patch);
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before heat optimization");
    validate_heat_load_cases(load_cases, 2);
    validate_heat_load_case_aggregation(aggregation, load_cases);

    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_heat_optimization<Kokkos::Cuda>(subdivisions_x,
                                                   subdivisions_y,
                                                   solid_conductivity,
                                                   heat_source,
                                                   volume_fraction,
                                                   iterations,
                                                   filter_radius,
                                                   move_limit,
                                                   {},
                                                   solver_type,
                                                   solver_options,
                                                   operator_representation,
                                                   optimizer_type,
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
                                                   sink_patch,
                                                   change_tolerance,
                                                   minimum_density,
                                                   minimum_conductivity_ratio,
                                                   source_regions,
                                                   load_cases,
                                                   aggregation,
                                                   constraints,
                                                   polynomial_degree,
                                                   domain, on_the_fly_filter,
                                                   domain_regions,
                                                   explicit_cell_roles,
                                                   gmsh_mesh_file,
                                                   gmsh_boundary_id_remapping,
                                                   gmsh_boundary_fluxes,
                                                   initial_design, oc_line_search, spectral_gradient, spectral_density_metric, spectral_quasi_newton);
#else
        throw std::invalid_argument("CUDA heat optimization requested but unavailable");
#endif
      }
    return run_heat_optimization<Kokkos::Serial>(subdivisions_x,
                                                 subdivisions_y,
                                                 solid_conductivity,
                                                 heat_source,
                                                 volume_fraction,
                                                 iterations,
                                                 filter_radius,
                                                 move_limit,
                                                 {},
                                                 solver_type,
                                                 solver_options,
                                                 operator_representation,
                                                 optimizer_type,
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
                                                 sink_patch,
                                                 change_tolerance,
                                                 minimum_density,
                                                 minimum_conductivity_ratio,
                                                 source_regions,
                                                 load_cases,
                                                 aggregation,
                                                 constraints,
                                                 polynomial_degree,
                                                 domain, on_the_fly_filter,
                                                 domain_regions,
                                                 explicit_cell_roles,
                                                 gmsh_mesh_file,
                                                 gmsh_boundary_id_remapping,
                                                 gmsh_boundary_fluxes,
                                                 initial_design, oc_line_search, spectral_gradient, spectral_density_metric, spectral_quasi_newton);
  }

  HeatOptimizationResult optimize_heat_mean_temperature(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double solid_conductivity,
    const double heat_source,
    const double volume_fraction,
    const unsigned int iterations,
    const double filter_radius,
    const double move_limit,
    const HeatRegion &region,
    const bool use_cuda,
    const LinearSolverType solver_type,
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
      const HeatSinkPatch2D &sink_patch,
      const DomainGeometry2D &domain, const bool on_the_fly_filter)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
        !(std::isfinite(solid_conductivity) && solid_conductivity > 0.0) ||
        !(std::isfinite(heat_source) && heat_source > 0.0) ||
        !(std::isfinite(volume_fraction) && volume_fraction > 1e-3 &&
          volume_fraction <= 1.0) ||
        !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
        !(std::isfinite(move_limit) && move_limit > 0.0 && move_limit <= 1.0) ||
        !(std::isfinite(penalty) && penalty > 0.0) ||
        !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
        !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
        !(std::isfinite(change_tolerance) && change_tolerance >= 0.0) ||
        !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density < volume_fraction) ||
        !(std::isfinite(minimum_conductivity_ratio) &&
          minimum_conductivity_ratio > 0.0 && minimum_conductivity_ratio < 1.0) ||
        !domain.is_valid() ||
        region.name.empty() || !std::isfinite(region.x_min) ||
        !std::isfinite(region.x_max) || !std::isfinite(region.y_min) ||
        !std::isfinite(region.y_max) || region.x_min < 0.0 ||
        region.x_max > 1.0 || region.y_min < 0.0 || region.y_max > 1.0 ||
        region.x_min >= region.x_max || region.y_min >= region.y_max)
      throw std::invalid_argument("invalid mean-temperature optimization parameters");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before heat optimization");

    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_heat_optimization<Kokkos::Cuda>(subdivisions_x,
                                                   subdivisions_y,
                                                   solid_conductivity,
                                                   heat_source,
                                                   volume_fraction,
                                                   iterations,
                                                   filter_radius,
                                                   move_limit,
                                                   region,
                                                   solver_type,
                                                   solver_options,
                                                   operator_representation,
                                                   optimizer_type,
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
                                                   sink_patch,
                                                   change_tolerance,
                                                   minimum_density,
                                                   minimum_conductivity_ratio,
                                                   source_regions,
                                                   {},
                                                   HeatLoadCaseAggregation::weighted_sum,
                                                   {}, 1, domain, on_the_fly_filter);
#else
        throw std::invalid_argument("CUDA heat optimization requested but unavailable");
#endif
      }
    return run_heat_optimization<Kokkos::Serial>(subdivisions_x,
                                                 subdivisions_y,
                                                 solid_conductivity,
                                                 heat_source,
                                                 volume_fraction,
                                                 iterations,
                                                 filter_radius,
                                                 move_limit,
                                                 region,
                                                 solver_type,
                                                 solver_options,
                                                 operator_representation,
                                                 optimizer_type,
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
                                                 sink_patch,
                                                 change_tolerance,
                                                 minimum_density,
                                                 minimum_conductivity_ratio,
                                                 source_regions,
                                                 {},
                                                 HeatLoadCaseAggregation::weighted_sum,
                                                 {}, 1, domain, on_the_fly_filter);
  }

  HeatComplianceResult evaluate_heat_volume_to_sink(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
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
    const HeatSinkPatch2D &sink_patch,
    const std::vector<HeatLoadCase> &load_cases,
    const HeatLoadCaseAggregation aggregation,
      const DomainGeometry2D &domain,
    const HeatDomainRegions &domain_regions,
    const double minimum_density,
    const HeatBoundaryFluxes2D &boundary_fluxes)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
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
        !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
          minimum_density < 1.0) ||
        design_density.size() !=
          static_cast<std::size_t>(subdivisions_x) * subdivisions_y)
      throw std::invalid_argument("invalid heat compliance evaluation inputs");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before heat evaluation");
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 2D heat domain geometry");
    const auto role_mapping = resolve_heat_domain_roles(
      subdivisions_x, subdivisions_y, domain, domain_regions);
    if (!load_cases.empty())
      {
        validate_heat_load_cases(load_cases, 2);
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
            HeatSinkPatch2D case_sink_patch = sink_patch;
            if (load_case.has_sink_patch)
              {
                case_sink_patch.intervals.clear();
                case_sink_patch.center_y =
                  0.5 * (load_case.sink_bounds[0] + load_case.sink_bounds[1]);
                case_sink_patch.width_y =
                  load_case.sink_bounds[1] - load_case.sink_bounds[0];
              }
            const auto response = evaluate_heat_volume_to_sink(
              subdivisions_x, subdivisions_y, solid_conductivity,
              load_case.heat_source, design_density, filter_radius, use_cuda,
              minimum_conductivity_ratio, material_interpolation, penalty,
              ramp_parameter, load_case.source_regions, case_sink_patch, {},
              HeatLoadCaseAggregation::weighted_sum, domain, domain_regions,
              minimum_density, load_case.boundary_fluxes);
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
      std::vector<double> effective_density;
      const std::vector<double> *evaluation_density = &design_density;
      if (!domain_regions.empty())
        {
          effective_density = design_density;
          evaluation_density = &effective_density;
        }
    for (unsigned int i = 0; i < design_density.size(); ++i)
      if (role_mapping.roles.empty() ||
          role_mapping.roles[i] == HeatDomainRegionRole::design)
        {
          if (!std::isfinite(design_density[i]) ||
              design_density[i] < minimum_density || design_density[i] > 1.0)
            throw std::invalid_argument(
              "heat design densities must be within the configured density bounds");
        }
      else
        effective_density[i] =
          role_mapping.roles[i] == HeatDomainRegionRole::nondesign_solid ?
            1.0 : minimum_density;

    const double dx = domain.width / subdivisions_x;
    const double dy = domain.height / subdivisions_y;
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        DensityFilter<Kokkos::Cuda> filter(subdivisions_x,
                                           subdivisions_y,
                                           dx,
                                           dy,
                                           filter_radius);
        const auto evaluation = evaluate_heat_design<Kokkos::Cuda>(
          subdivisions_x, subdivisions_y, solid_conductivity,
          minimum_conductivity_ratio, heat_source, *evaluation_density, filter,
          material_interpolation, penalty, ramp_parameter, {},
          LinearSolverType::sparse_direct, {},
          LinearOperatorRepresentation::assembled, false, {}, 1.0, {}, sink_patch,
          1e-3, source_regions, {},
          HeatLoadCaseAggregation::weighted_sum, {}, false, 1, domain,
          role_mapping.roles, {}, {}, {}, boundary_fluxes, role_mapping.material_scales);
        return {evaluation.objective, evaluation.sensitivities};
#else
        throw std::invalid_argument("CUDA heat evaluation requested but unavailable");
#endif
      }
    DensityFilter<Kokkos::Serial> filter(subdivisions_x,
                                         subdivisions_y,
                                         dx,
                                         dy,
                                         filter_radius);
    const auto evaluation = evaluate_heat_design<Kokkos::Serial>(
      subdivisions_x, subdivisions_y, solid_conductivity,
      minimum_conductivity_ratio, heat_source, *evaluation_density, filter,
      material_interpolation, penalty, ramp_parameter, {},
      LinearSolverType::sparse_direct, {},
      LinearOperatorRepresentation::assembled, false, {}, 1.0, {}, sink_patch,
      1e-3, source_regions, {},
      HeatLoadCaseAggregation::weighted_sum, {}, false, 1, domain,
      role_mapping.roles, {}, {}, {}, boundary_fluxes, role_mapping.material_scales);
    return {evaluation.objective, evaluation.sensitivities};
  }

  HeatResponseResult evaluate_heat_mean_temperature(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const double solid_conductivity,
    const double heat_source,
    const std::vector<double> &design_density,
    const double filter_radius,
    const HeatRegion &region,
    const bool use_cuda,
    const double minimum_conductivity_ratio,
    const MaterialInterpolation material_interpolation,
    const double penalty,
    const double ramp_parameter,
    const HeatSourceRegions &source_regions,
    const HeatSinkPatch2D &sink_patch,
    const DomainGeometry2D &domain)
  {
    if (subdivisions_x == 0 || subdivisions_y == 0 ||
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
        design_density.size() !=
          static_cast<std::size_t>(subdivisions_x) * subdivisions_y ||
        region.name.empty() || !std::isfinite(region.x_min) ||
        !std::isfinite(region.x_max) || !std::isfinite(region.y_min) ||
        !std::isfinite(region.y_max) || region.x_min < 0.0 ||
        region.x_max > 1.0 || region.y_min < 0.0 || region.y_max > 1.0 ||
        region.x_min >= region.x_max || region.y_min >= region.y_max)
      throw std::invalid_argument("invalid mean-temperature response inputs");
    if (!Kokkos::is_initialized())
      throw std::logic_error("Kokkos must be initialized before heat evaluation");
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 2D heat domain geometry");
    for (const double density : design_density)
      if (!std::isfinite(density) || density < 1e-3 || density > 1.0)
        throw std::invalid_argument("heat design densities must be in [1e-3, 1]");

    const double dx = domain.width / subdivisions_x;
    const double dy = domain.height / subdivisions_y;
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        DensityFilter<Kokkos::Cuda> filter(subdivisions_x,
                                           subdivisions_y,
                                           dx,
                                           dy,
                                           filter_radius);
        const auto evaluation = evaluate_heat_design<Kokkos::Cuda>(
          subdivisions_x, subdivisions_y, solid_conductivity,
          minimum_conductivity_ratio, heat_source, design_density, filter,
          material_interpolation, penalty, ramp_parameter, region,
          LinearSolverType::sparse_direct, {},
          LinearOperatorRepresentation::assembled, false, {}, 1.0, {}, sink_patch,
          1e-3, source_regions, {},
          HeatLoadCaseAggregation::weighted_sum, {}, false, 1, domain);
        HeatResponseResult result;
        result.name = region.name;
        if (region.response_type == "ks_maximum_temperature")
          result.ks_maximum_temperature = evaluation.objective;
        else
          result.mean_temperature = evaluation.objective;
        result.design_sensitivities = evaluation.sensitivities;
        return result;
#else
        throw std::invalid_argument("CUDA mean-temperature evaluation requested but unavailable");
#endif
      }
    DensityFilter<Kokkos::Serial> filter(subdivisions_x,
                                         subdivisions_y,
                                         dx,
                                         dy,
                                         filter_radius);
    const auto evaluation = evaluate_heat_design<Kokkos::Serial>(
      subdivisions_x, subdivisions_y, solid_conductivity,
      minimum_conductivity_ratio, heat_source, design_density, filter,
      material_interpolation, penalty, ramp_parameter, region,
      LinearSolverType::sparse_direct, {},
      LinearOperatorRepresentation::assembled, false, {}, 1.0, {}, sink_patch,
      1e-3, source_regions, {},
      HeatLoadCaseAggregation::weighted_sum, {}, false, 1, domain);
    HeatResponseResult result;
    result.name = region.name;
    if (region.response_type == "ks_maximum_temperature")
      result.ks_maximum_temperature = evaluation.objective;
    else
      result.mean_temperature = evaluation.objective;
    result.design_sensitivities = evaluation.sensitivities;
    return result;
  }

  void write_heat_optimization_history_csv(const HeatOptimizationResult &result,
                                           const std::string &file_path)
  {
    if (file_path.empty() || result.history.empty())
      throw std::invalid_argument("CSV output path and heat optimization history are required");
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error("could not open heat history CSV: " + file_path);
    output << "iteration,objective,volume_fraction,max_design_change,material_interpolation,material_parameter,projection_beta,gray_fraction,regularization_weight\n";
    output << std::setprecision(17);
    for (const auto &record : result.history)
      output << record.iteration << ',' << record.objective << ','
             << record.volume_fraction << ',' << record.max_design_change << ','
             << record.material_interpolation << ',' << record.material_parameter
             << ',' << record.projection_beta << ',' << record.gray_fraction
             << ',' << record.regularization_weight << '\n';
    if (!output)
      throw std::runtime_error("failed while writing heat history CSV: " + file_path);
  }

  void write_heat_linear_solve_history_csv(const HeatOptimizationResult &result,
                                            const std::string &file_path)
  {
    if (file_path.empty() || result.linear_solve_history.empty())
      throw std::invalid_argument(
        "CSV output path and heat linear solve history are required");
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error(
        "could not open heat linear solve history CSV: " + file_path);
    output << "evaluation,optimization_iteration,phase,solve_role,iterations,relative_true_residual,preconditioner_setup_seconds,preconditioner_apply_seconds\n";
    output << std::setprecision(17);
    for (const auto &record : result.linear_solve_history)
      output << record.evaluation << ',' << record.optimization_iteration << ','
             << record.phase << ',' << record.solve_role << ','
             << record.diagnostics.iterations << ','
             << record.diagnostics.relative_residual << ','
             << record.diagnostics.preconditioner_setup_seconds << ','
             << record.diagnostics.preconditioner_apply_seconds << '\n';
    if (!output)
      throw std::runtime_error(
        "failed while writing heat linear solve history CSV: " + file_path);
  }

  void write_heat_density_vtu(const unsigned int subdivisions_x,
                              const unsigned int subdivisions_y,
                              const std::vector<double> &physical_density,
                              const std::string &file_path,
                              const DomainGeometry2D &domain)
  {
    using namespace dealii;
    if (subdivisions_x == 0 || subdivisions_y == 0 || file_path.empty() ||
        !domain.is_valid() ||
        physical_density.size() !=
          static_cast<std::size_t>(subdivisions_x) * subdivisions_y)
      throw std::invalid_argument("invalid heat density VTU output inputs");
    for (const double density : physical_density)
      if (!std::isfinite(density) || density < 0.0 || density > 1.0)
        throw std::invalid_argument("physical heat densities must be in [0, 1]");

    Triangulation<2> triangulation;
    GridGenerator::subdivided_hyper_rectangle(triangulation,
                                               {subdivisions_x, subdivisions_y},
                                               Point<2>(domain.origin_x,
                                                       domain.origin_y),
                                               Point<2>(domain.x_max(),
                                                       domain.y_max()));
    FE_Q<2> finite_element(1);
    DoFHandler<2> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    Vector<double> cell_density(triangulation.n_active_cells());
    for (const auto &cell : dof_handler.active_cell_iterators())
      cell_density(cell->active_cell_index()) =
        physical_density[cell->active_cell_index()];

    DataOut<2> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(cell_density,
                             "density",
                             DataOut<2>::type_cell_data);
    data_out.build_patches();
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error("could not open heat density VTU file: " + file_path);
    data_out.write_vtu(output);
    if (!output)
      throw std::runtime_error("failed while writing heat density VTU file: " + file_path);
  }
}
