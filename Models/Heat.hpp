#pragma once

#include <deal.II/base/point.h>

#include "../Solvers/LinearSolver.hpp"
#include "../Optimizers/OptimizerType.hpp"
#include "../Optimizers/OriginalInequalityKKT.hpp"
#include "../Design/DensityProjection.hpp"
#include "../Design/DensityRegularization.hpp"
#include "Material.hpp"
#include "DomainGeometry.hpp"
#include "DomainGeometry3D.hpp"
#include "../Design/DomainRegions.hpp"

#include <array>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cmath>
#include <functional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace topd2
{
  using HeatScalarField = std::function<double(const dealii::Point<2> &)>;
  using HeatScalarField3D = std::function<double(const dealii::Point<3> &)>;

  struct HeatSourceRegion
  {
    std::string name;
    std::array<double, 3> lower{{0.0, 0.0, 0.0}};
    std::array<double, 3> upper{{1.0, 1.0, 1.0}};
    double additional_intensity = 0.0;
    bool is_sampled_grid = false;
    unsigned int sampled_nx = 0;
    unsigned int sampled_ny = 0;
    unsigned int sampled_nz = 1;
    std::vector<double> sampled_values;
  };

  using HeatSourceRegions = std::vector<HeatSourceRegion>;

  using HeatDomainRegionRole = DomainRegionRole;
  using HeatDomainRegion = DomainRegion2D;
  using HeatDomainRegions = DomainRegions2D;
  using HeatDomainRegion3D = DomainRegion3D;
  using HeatDomainRegions3D = DomainRegions3D;

  struct HeatLoadCase
  {
    std::string name;
    double weight = 1.0;
    double heat_source = 1.0;
    HeatSourceRegions source_regions;
    bool has_sink_patch = false;
    std::array<double, 4> sink_bounds{{0.0, 1.0, 0.0, 1.0}};
    std::vector<std::pair<unsigned int, double>> boundary_fluxes;
  };

  struct HeatLoadCaseResponse
  {
    std::string name;
    double weight = 1.0;
    double response = 0.0;
  };

  enum class HeatLoadCaseAggregation
  {
    weighted_sum,
    worst_case
  };

  inline void validate_heat_load_case_aggregation(
    const HeatLoadCaseAggregation aggregation,
    const std::vector<HeatLoadCase> &cases)
  {
    if (aggregation != HeatLoadCaseAggregation::weighted_sum &&
        aggregation != HeatLoadCaseAggregation::worst_case)
      throw std::invalid_argument("unsupported heat load-case aggregation");
    if (aggregation == HeatLoadCaseAggregation::worst_case && cases.size() < 2)
      throw std::invalid_argument(
        "worst_case aggregation requires at least two heat load cases");
  }

  inline void validate_heat_source_regions(const HeatSourceRegions &regions,
                                           const unsigned int dimension)
  {
    if (dimension != 2 && dimension != 3)
      throw std::invalid_argument("heat source regions require dimension 2 or 3");
    std::set<std::string> names;
    unsigned int sampled_grids = 0;
    for (const auto &region : regions)
      {
        if (region.is_sampled_grid)
          {
            ++sampled_grids;
            const std::size_t count = static_cast<std::size_t>(
              region.sampled_nx) * region.sampled_ny * region.sampled_nz;
            if (region.name != "__sampled_grid" ||
                region.sampled_nx < 2 ||
                region.sampled_ny < 2 || count > 4096 ||
                (dimension == 2 && region.sampled_nz != 1) ||
                (dimension == 3 && region.sampled_nz < 2) ||
                count != region.sampled_values.size() ||
                std::any_of(region.sampled_values.begin(),
                            region.sampled_values.end(),
                            [](const double value) {
                              return !std::isfinite(value) || value < 0.0;
                            }))
              throw std::invalid_argument("invalid sampled heat source grid");
            continue;
          }
        if (region.name.empty() || !names.insert(region.name).second ||
            !(std::isfinite(region.additional_intensity) &&
              region.additional_intensity > 0.0))
          throw std::invalid_argument(
            "heat source regions need unique names and positive finite intensity");
        for (unsigned int axis = 0; axis < dimension; ++axis)
          if (!(std::isfinite(region.lower[axis]) &&
                std::isfinite(region.upper[axis]) &&
                region.lower[axis] >= 0.0 && region.upper[axis] <= 1.0 &&
                region.lower[axis] < region.upper[axis]))
            throw std::invalid_argument(
              "heat source region bounds must be ordered inside the unit domain");
      }
    if (sampled_grids > 1 ||
        (sampled_grids != 0 && names.count("__sampled_grid") != 0))
      throw std::invalid_argument("duplicate sampled heat source grid");
  }

  inline HeatScalarField make_heat_source_field_2d(
    const double background,
    const HeatSourceRegions &regions,
    const DomainGeometry2D &domain = {})
  {
    validate_heat_source_regions(regions, 2);
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 2D heat domain geometry");
    return [background, regions, domain](const dealii::Point<2> &point) {
      double value = background;
      const double tolerance = domain.coordinate_tolerance();
      for (const auto &region : regions)
        if (region.is_sampled_grid)
          {
            double x = (point[0] - domain.origin_x) / domain.width;
            double y = (point[1] - domain.origin_y) / domain.height;
            if (x < -tolerance / domain.width || x > 1.0 + tolerance / domain.width ||
                y < -tolerance / domain.height || y > 1.0 + tolerance / domain.height)
              throw std::out_of_range("sampled heat source queried outside its domain");
            x = std::max(0.0, std::min(1.0, x));
            y = std::max(0.0, std::min(1.0, y));
            const double gx = x * (region.sampled_nx - 1);
            const double gy = y * (region.sampled_ny - 1);
            const unsigned int ix = std::min(
              static_cast<unsigned int>(gx), region.sampled_nx - 2);
            const unsigned int iy = std::min(
              static_cast<unsigned int>(gy), region.sampled_ny - 2);
            const double tx = gx - ix;
            const double ty = gy - iy;
            const auto at = [&region](const unsigned int i, const unsigned int j) {
              return region.sampled_values[
                static_cast<std::size_t>(j) * region.sampled_nx + i];
            };
            value += (1.0 - ty) * ((1.0 - tx) * at(ix, iy) + tx * at(ix + 1, iy)) +
                     ty * ((1.0 - tx) * at(ix, iy + 1) + tx * at(ix + 1, iy + 1));
          }
      for (const auto &region : regions)
        if (!region.is_sampled_grid && point[0] >= domain.x(region.lower[0]) &&
            point[0] <= domain.x(region.upper[0]) &&
            point[1] >= domain.y(region.lower[1]) &&
            point[1] <= domain.y(region.upper[1]))
          value += region.additional_intensity;
      return value;
    };
  }

  inline constexpr DomainGeometry3D unit_heat_box{
    {{0., 0., 0.}}, {{1., 1., 1.}}};

  inline dealii::Point<3> normalized_heat_point(
    const dealii::Point<3> &physical, const DomainGeometry3D &domain)
  {
    dealii::Point<3> point;
    for (unsigned int axis = 0; axis < 3; ++axis)
      point[axis] = (physical[axis] - domain.origin[axis]) / domain.extent[axis];
    return point;
  }

  inline HeatScalarField3D make_heat_source_field_3d(
    const double background,
    const HeatSourceRegions &regions,
    const DomainGeometry3D &domain = unit_heat_box)
  {
    validate_heat_source_regions(regions, 3);
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 3D heat source domain");
    return [background, regions, domain](const dealii::Point<3> &physical) {
      const auto point = normalized_heat_point(physical, domain);
      double value = background;
      for (const auto &region : regions)
        if (region.is_sampled_grid)
          {
            std::array<double, 3> coordinate{{point[0], point[1], point[2]}};
            std::array<unsigned int, 3> lower{};
            std::array<double, 3> fraction{};
            const std::array<unsigned int, 3> samples{{
              region.sampled_nx, region.sampled_ny, region.sampled_nz}};
            for (unsigned int axis = 0; axis < 3; ++axis)
              {
                if (coordinate[axis] < -1e-12 || coordinate[axis] > 1.0 + 1e-12)
                  throw std::out_of_range(
                    "sampled heat source queried outside its generated box");
                const double grid_coordinate =
                  std::max(0.0, std::min(1.0, coordinate[axis])) *
                  (samples[axis] - 1);
                lower[axis] = std::min(
                  static_cast<unsigned int>(grid_coordinate), samples[axis] - 2);
                fraction[axis] = grid_coordinate - lower[axis];
              }
            const auto at = [&region](const unsigned int i,
                                      const unsigned int j,
                                      const unsigned int k) {
              return region.sampled_values[
                (static_cast<std::size_t>(k) * region.sampled_ny + j) *
                  region.sampled_nx + i];
            };
            for (unsigned int dk = 0; dk < 2; ++dk)
              for (unsigned int dj = 0; dj < 2; ++dj)
                for (unsigned int di = 0; di < 2; ++di)
                  value += (di ? fraction[0] : 1.0 - fraction[0]) *
                    (dj ? fraction[1] : 1.0 - fraction[1]) *
                    (dk ? fraction[2] : 1.0 - fraction[2]) *
                    at(lower[0] + di, lower[1] + dj, lower[2] + dk);
          }
        else if (point[0] >= region.lower[0] && point[0] <= region.upper[0] &&
            point[1] >= region.lower[1] && point[1] <= region.upper[1] &&
            point[2] >= region.lower[2] && point[2] <= region.upper[2])
          value += region.additional_intensity;
      return value;
    };
  }

  inline void validate_heat_load_cases(const std::vector<HeatLoadCase> &cases,
                                      const unsigned int dimension)
  {
    if (cases.empty())
      return;
    if ((dimension != 2 && dimension != 3) || cases.size() < 2)
      throw std::invalid_argument(
        "heat load cases require at least two cases and dimension 2 or 3");
    std::set<std::string> names;
    double total_weight = 0.0;
    for (const auto &item : cases)
      {
        if (item.name.empty() || !names.insert(item.name).second ||
            !(std::isfinite(item.weight) && item.weight > 0.0) ||
            !(std::isfinite(item.heat_source) && item.heat_source > 0.0))
          throw std::invalid_argument(
            "heat load cases need unique names and positive finite weights and sources");
        validate_heat_source_regions(item.source_regions, dimension);
        std::set<unsigned int> flux_ids;
        for (const auto &[id, flux] : item.boundary_fluxes)
          if (id < 1 || id >= 2*dimension ||
              !std::isfinite(flux) || flux == 0.0 || !flux_ids.insert(id).second)
            throw std::invalid_argument(
              "heat load-case fluxes require unique non-sink faces and finite nonzero values");
        if (item.has_sink_patch)
          {
            if (!(std::isfinite(item.sink_bounds[0]) &&
                  std::isfinite(item.sink_bounds[1]) &&
                  item.sink_bounds[0] >= 0.0 && item.sink_bounds[1] <= 1.0 &&
                  item.sink_bounds[0] < item.sink_bounds[1]))
              throw std::invalid_argument(
                "heat load-case sink y bounds must be ordered inside [0, 1]");
            if (dimension == 3 &&
                !(std::isfinite(item.sink_bounds[2]) &&
                  std::isfinite(item.sink_bounds[3]) &&
                  item.sink_bounds[2] >= 0.0 && item.sink_bounds[3] <= 1.0 &&
                  item.sink_bounds[2] < item.sink_bounds[3]))
              throw std::invalid_argument(
                "heat load-case sink z bounds must be ordered inside [0, 1]");
          }
        total_weight += item.weight;
      }
    if (!std::isfinite(total_weight) || std::abs(total_weight - 1.0) > 1e-10)
      throw std::invalid_argument("heat load case weights must sum to one");
  }

  enum class HeatBoundaryType
  {
    dirichlet,
    flux,
    insulated
  };

  struct HeatBoundaryCondition
  {
    unsigned int    boundary_id = 0;
    HeatBoundaryType type = HeatBoundaryType::insulated;
    HeatScalarField value;
  };

  using HeatBoundaryFluxes2D = std::vector<std::pair<unsigned int, double>>;

  using HeatBoundaryFluxes3D = std::vector<std::pair<unsigned int, double>>;

  struct HeatBoundaryCondition3D
  {
    unsigned int boundary_id = 0;
    HeatBoundaryType type = HeatBoundaryType::insulated;
    HeatScalarField3D value;
  };

  struct HeatSinkPatch2D
  {
    double center_y = 0.5;
    double width_y = 1.0;
    // When nonempty, these normalized intervals replace center_y/width_y.
    // This retains the existing single-patch API while allowing simultaneous
    // disjoint sinks on the x_min face.
    std::vector<std::array<double, 2>> intervals;
  };

  inline std::vector<std::array<double, 2>> heat_sink_intervals_2d(
    const HeatSinkPatch2D &sink)
  {
    if (!sink.intervals.empty())
      return sink.intervals;
    return std::vector<std::array<double, 2>>{{
      {sink.center_y - 0.5 * sink.width_y,
       sink.center_y + 0.5 * sink.width_y}}};
  }

  inline void validate_heat_sink_patch_2d(const HeatSinkPatch2D &sink)
  {
    const auto intervals = heat_sink_intervals_2d(sink);
    if (sink.intervals.empty() &&
        (!std::isfinite(sink.center_y) || !std::isfinite(sink.width_y) ||
         !(sink.width_y > 0.0 && sink.width_y <= 1.0) ||
         sink.center_y < 0.5 * sink.width_y ||
         sink.center_y > 1.0 - 0.5 * sink.width_y))
      throw std::invalid_argument(
        "heat sink interval must be finite and contained in the left edge");
    if (intervals.empty())
      throw std::invalid_argument("heat sink list must not be empty");
    double previous_upper = -1.0;
    for (const auto &interval : intervals)
      {
        const double lower = interval[0];
        const double upper = interval[1];
        if (!(std::isfinite(lower) && std::isfinite(upper) &&
              0.0 <= lower && lower < upper && upper <= 1.0))
          throw std::invalid_argument(
            "heat sink intervals must be ordered inside [0, 1]");
        if (lower < previous_upper)
          throw std::invalid_argument(
            "heat sink intervals must not overlap");
        previous_upper = upper;
      }
  }

  struct HeatSinkPatch3D
  {
    double y_min = 0.0;
    double y_max = 1.0;
    double z_min = 0.0;
    double z_max = 1.0;
  };

  struct HeatRegion
  {
    std::string name;
    double      x_min = 0.0;
    double      x_max = 1.0;
    double      y_min = 0.0;
    double      y_max = 1.0;
    std::string response_type = "mean_temperature";
    double      ks_parameter = 0.0;
  };

  struct HeatRegion3D
  {
    std::string name;
    double x_min = 0.0;
    double x_max = 1.0;
    double y_min = 0.0;
    double y_max = 1.0;
    double z_min = 0.0;
    double z_max = 1.0;
    std::string response_type = "mean_temperature";
    double ks_parameter = 0.0;
  };

  // A differentiable upper-bound response inequality for heat optimization.
  // The currently supported response is a named-region mean temperature.
  // Its normalized residual is (response - upper_bound) / scale <= 0.
  struct HeatResponseConstraint
  {
    std::string type = "mean_temperature";
    std::string name;
    std::array<double, 3> lower{{0.0, 0.0, 0.0}};
    std::array<double, 3> upper{{1.0, 1.0, 1.0}};
    double upper_bound = 0.0;
    double scale = 1.0;
    double ks_parameter = 0.0;
  };

  struct HeatProblem
  {
    // Optional external Gmsh mesh. The stream reader supports the deal.II
    // build's ASCII MSH subset; physical boundary IDs are remapped to the
    // solver's canonical 0..3 IDs before assembly.
    std::string gmsh_mesh_file;
    std::vector<std::pair<unsigned int, unsigned int>>
      gmsh_boundary_id_remapping;
    unsigned int subdivisions_x = 1;
    unsigned int subdivisions_y = 1;
    DomainGeometry2D domain;
    unsigned int polynomial_degree = 1;
    double       conductivity = 1.0;
    HeatScalarField source;
    HeatScalarField exact_temperature;
    std::vector<double> cell_conductivity;
    std::vector<HeatBoundaryCondition> boundaries;
    // Optional override used to assign boundary IDs from a boundary face's
    // center and its geometric side ID. This supports split boundary segments.
    std::function<unsigned int(const dealii::Point<2> &, unsigned int)>
      boundary_id_selector;
    HeatRegion mean_temperature_region;
    LinearSolverType linear_solver = LinearSolverType::sparse_direct;
    LinearOperatorRepresentation operator_representation =
      LinearOperatorRepresentation::assembled;
    LinearSolverOptions linear_solver_options;
    // Retain the solved temperature vector only for explicit diagnostics such
    // as full-space residual verification. Optimization evaluations leave it
    // disabled to avoid storing a field for every design evaluation.
    bool return_state_solution = false;
  };

  struct HeatProblem3D
  {
    unsigned int subdivisions_x = 1;
    unsigned int subdivisions_y = 1;
    unsigned int subdivisions_z = 1;
    unsigned int polynomial_degree = 1;
    double conductivity = 1.0;
    HeatScalarField3D source;
    std::vector<double> cell_conductivity;
    // Optional constant source per active cell, in active-cell index order.
    std::vector<double> cell_sources;
    std::vector<HeatBoundaryCondition3D> boundaries;
    std::function<unsigned int(const dealii::Point<3> &, unsigned int)>
      boundary_id_selector;
    HeatRegion3D mean_temperature_region;
    LinearSolverType linear_solver = LinearSolverType::sparse_direct;
    LinearOperatorRepresentation operator_representation =
      LinearOperatorRepresentation::assembled;
    LinearSolverOptions linear_solver_options;
    DomainGeometry3D domain = unit_heat_box;
  };

  struct HeatManufacturedResult
  {
    unsigned int dofs = 0;
    double       l2_error = 0.0;
    double       source_integral = 0.0;
    double       prescribed_boundary_flux = 0.0;
    double       computed_boundary_flux = 0.0;
    double       heat_balance_error = 0.0;
    double       compliance = 0.0;
    // Populated by solve_heat only when HeatProblem::return_state_solution is
    // true. The vector uses deal.II's global DoF ordering.
    std::vector<double> state_solution;
    std::vector<double> cell_gradient_energy;
    double       mean_temperature = 0.0;
    double       ks_maximum_temperature = 0.0;
    std::vector<double> cell_conductivity_sensitivities;
    // Derivative of the selected temperature response with respect to cell source.
    std::vector<double> cell_source_sensitivities;
    // Algebraic residual diagnostics for the constrained systems actually
    // solved. These are distinct from any free-equilibrium residual checks.
    LinearSolveDiagnostics state_solve_diagnostics;
    LinearSolveDiagnostics adjoint_solve_diagnostics;
    bool has_adjoint_solve = false;
  };

  struct HeatOptimizationRecord
  {
    unsigned int iteration = 0;
    double       objective = 0.0;
    double       volume_fraction = 0.0;
    double       max_design_change = 0.0;
    std::string  material_interpolation = "SIMP";
    double       material_parameter = 3.0;
    double       projection_beta = 0.0;
    double       gray_fraction = 0.0;
    LinearSolveDiagnostics state_solve_diagnostics;
    LinearSolveDiagnostics adjoint_solve_diagnostics;
    bool has_adjoint_solve = false;
    double regularization_weight = 0.0;
  };

  struct HeatLinearSolveRecord
  {
    unsigned int evaluation = 0;
    unsigned int optimization_iteration = 0;
    std::string phase;
    std::string solve_role;
    LinearSolveDiagnostics diagnostics;
  };

  struct HeatOptimizationResult
  {
    unsigned int optimization_dofs = 0;
    std::size_t filter_neighbor_count = 0;
    double       initial_objective = 0.0;
    double       final_objective = 0.0;
    double       final_volume_fraction = 0.0;
    unsigned int iterations = 0;
    std::string  stop_reason = "iteration_limit";
    std::vector<HeatOptimizationRecord> history;
    std::vector<double> final_density;
    // Raw optimizer variables before filtering/projection; suitable for a
    // density warm start when the mesh and active-cell ordering match.
    std::vector<double> final_design;
    double optimization_loop_seconds = 0.0;
    // Inclusive model/evaluation phases: setup is pre-first-evaluation;
    // gradient evaluation includes the required state/adjoint evaluation.
    double model_setup_seconds = 0.0;
    double projection_volume_correction_seconds = 0.0;
    double gradient_evaluation_seconds = 0.0;
    double optimizer_update_seconds = 0.0;
    std::vector<HeatLinearSolveRecord> linear_solve_history;
    std::vector<HeatLoadCaseResponse> initial_load_case_responses;
    std::vector<HeatLoadCaseResponse> final_load_case_responses;
    std::vector<double> initial_response_constraint_residuals;
    std::vector<double> final_response_constraint_residuals;
    bool has_original_inequality_kkt = false;
    OriginalInequalityKKTDiagnostics original_inequality_kkt;
    std::string optimization_formulation = "NAND";
    double sand_pde_residual_inf = 0.0;
    double sand_state_reanalysis_gap_inf = 0.0;
    double sand_projected_stationarity = 0.0;
    unsigned int sand_restoration_calls = 0;
    double sand_maximum_restoration_norm = 0.0;
    double sand_maximum_restoration_residual_before = 0.0;
    double sand_maximum_restoration_residual_after = 0.0;
    unsigned int sand_line_search_backtracks = 0;
    unsigned int sand_trust_region_capped_steps = 0;
    double sand_last_line_search_alpha = 0.0;
    double sand_last_line_search_objective_change = 0.0;
    double sand_last_line_search_directional_derivative = 0.0;
    double sand_last_line_search_feasibility_l1 = 0.0;
    double sand_last_qp_step_norm = 0.0;
    double sand_last_qp_model_directional_derivative = 0.0;
    double sand_first_line_search_objective_change = 0.0;
    double sand_first_line_search_directional_derivative = 0.0;
    double sand_first_line_search_feasibility_l1 = 0.0;
    double sand_first_line_search_actual_step_norm = 0.0;
    bool sand_first_line_search_trial_evaluated = false;
    bool sand_last_line_search_trial_evaluated = false;
    bool sand_kkt_converged = false;
    unsigned int sand_variables = 0;
    unsigned int sand_equalities = 0;
    unsigned int sand_qp_solves = 0;
    unsigned int sand_maximum_kkt_dimension = 0;
    double sand_equality_jacobian_seconds = 0.0;
    double sand_qp_solve_seconds = 0.0;
    double sand_feasibility_restoration_seconds = 0.0;
    std::uint64_t sand_estimated_dense_numeric_bytes = 0;
  };

  struct HeatComplianceResult
  {
    double compliance = 0.0;
    std::vector<double> design_sensitivities;
  };

  struct HeatResponseResult
  {
    std::string name;
    double mean_temperature = 0.0;
    double ks_maximum_temperature = 0.0;
    std::vector<double> design_sensitivities;
  };

  struct HeatSolidReanalysis3DResult
  {
    unsigned int dofs = 0;
    unsigned int retained_cells = 0;
    double thermal_compliance = 0.0;
    double maximum_temperature = 0.0;
    double generated_heat = 0.0;
    double sink_heat_rate = 0.0;
    double relative_free_residual = 0.0;
    double relative_heat_imbalance = 0.0;
  };

  struct HeatSolidReanalysis2DResult
  {
    unsigned int dofs = 0;
    unsigned int retained_cells = 0;
    double thermal_compliance = 0.0;
    double maximum_temperature = 0.0;
    double generated_heat = 0.0;
    double sink_heat_rate = 0.0;
    double relative_free_residual = 0.0;
    double relative_heat_imbalance = 0.0;
    // Integrated outward heat flux, in the configured sink interval order.
    std::vector<double> sink_heat_rates;
  };

  HeatManufacturedResult solve_heat(const HeatProblem &problem);
  HeatManufacturedResult solve_heat_3d(const HeatProblem3D &problem);
  HeatSolidReanalysis2DResult solve_heat_solid_mask_2d(
    unsigned int nx,
    unsigned int ny,
    const std::vector<unsigned char> &cell_mask_yx,
    const std::vector<unsigned char> &sink_rows,
    double conductivity,
    double volumetric_source,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &options = {},
    const HeatSourceRegions &source_regions = {},
    const DomainGeometry2D &domain = {},
    const std::vector<unsigned int> &sink_patch_by_row = {});
  HeatSolidReanalysis3DResult solve_heat_solid_mask_3d(
    unsigned int nx,
    unsigned int ny,
    unsigned int nz,
    const std::vector<unsigned char> &cell_mask_zyx,
    double conductivity,
    double volumetric_source,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &options = {},
    const HeatSourceRegions &source_regions = {},
    const HeatSinkPatch3D &sink_patch = {},
    const DomainGeometry3D &domain = unit_heat_box);
  HeatManufacturedResult solve_heat_manufactured_solution(unsigned int subdivisions);
  HeatOptimizationResult optimize_heat_volume_to_sink(unsigned int subdivisions_x,
                                                       unsigned int subdivisions_y,
                                                       double solid_conductivity,
                                                       double heat_source,
                                                       double volume_fraction,
                                                       unsigned int iterations,
                                                       double filter_radius,
                                                       double move_limit,
                                                       bool use_cuda = false,
                                                       LinearSolverType solver = LinearSolverType::sparse_direct,
                                                       const LinearSolverOptions &solver_options = {},
                                                       LinearOperatorRepresentation operator_representation = LinearOperatorRepresentation::assembled,
                                                       OptimizerType optimizer = OptimizerType::optimality_criteria,
                                                       bool sensitivity_filter = false,
                                                       double penalty = 3.0,
                                                       double penalty_final = 3.0,
                                                       unsigned int penalty_continuation_iterations = 0,
                                                       MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
                                                       double ramp_parameter = 3.0,
                                                       double ramp_parameter_final = -1.0,
                                                       unsigned int ramp_parameter_continuation_iterations = 0,
                                                       const SmoothProjectionOptions &projection = {},
                                                       const DensityRegularizationOptions &regularization = {},
                                                       const HeatSinkPatch2D &sink_patch = {},
                                                       double change_tolerance = 0.0,
                                                       double minimum_density = 1e-3,
                                                       double minimum_conductivity_ratio = 1e-3,
                                                       const HeatSourceRegions &source_regions = {},
                                                       const std::vector<HeatLoadCase> &load_cases = {},
                                                       HeatLoadCaseAggregation aggregation = HeatLoadCaseAggregation::weighted_sum,
                                                       const std::vector<HeatResponseConstraint> &constraints = {},
                                                       unsigned int polynomial_degree = 1,
                                                       const DomainGeometry2D &domain = {}, bool on_the_fly_filter = false,
                                                       const HeatDomainRegions &domain_regions = {},
                                                       const std::vector<HeatDomainRegionRole> &explicit_cell_roles = {},
                                                       const std::string &gmsh_mesh_file = {},
                                                       const std::vector<std::pair<unsigned int, unsigned int>> &gmsh_boundary_id_remapping = {},
                                                       const HeatBoundaryFluxes2D &gmsh_boundary_fluxes = {},
                                                       const std::vector<double> &initial_design = {},
                                                       bool oc_line_search = false,
                                 bool spectral_gradient = false,
                                 bool spectral_density_metric = false,
                                 bool spectral_quasi_newton = false);
  HeatOptimizationResult optimize_heat_volume_to_sink_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    double solid_conductivity,
    double heat_source,
    double volume_fraction,
    unsigned int iterations,
    double filter_radius,
    double move_limit,
    bool use_cuda = false,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    LinearOperatorRepresentation operator_representation =
      LinearOperatorRepresentation::assembled,
    OptimizerType optimizer = OptimizerType::optimality_criteria,
    bool sensitivity_filter = false,
    double penalty = 3.0,
    double penalty_final = 3.0,
    unsigned int penalty_continuation_iterations = 0,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double ramp_parameter = 3.0,
    double ramp_parameter_final = -1.0,
    unsigned int ramp_parameter_continuation_iterations = 0,
    const SmoothProjectionOptions &projection = {},
    const DensityRegularizationOptions &regularization = {},
    double change_tolerance = 0.0,
    double minimum_density = 1e-3,
    double minimum_conductivity_ratio = 1e-3,
    const HeatSourceRegions &source_regions = {},
                                                       const HeatSinkPatch3D &sink_patch = {},
    const std::vector<HeatLoadCase> &load_cases = {},
    HeatLoadCaseAggregation aggregation = HeatLoadCaseAggregation::weighted_sum,
    const std::vector<HeatResponseConstraint> &constraints = {},
    unsigned int polynomial_degree = 1, bool on_the_fly_filter = false,
    const DomainRegions3D &domain_regions = {},
    const std::vector<double> &initial_design = {},
    const DomainGeometry3D &domain = unit_heat_box,
    const HeatBoundaryFluxes3D &boundary_fluxes = {});
  HeatOptimizationResult optimize_heat_mean_temperature_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    double solid_conductivity,
    double heat_source,
    double volume_fraction,
    unsigned int iterations,
    double filter_radius,
    double move_limit,
    const HeatRegion3D &region,
    bool use_cuda = false,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    LinearOperatorRepresentation operator_representation =
      LinearOperatorRepresentation::assembled,
    OptimizerType optimizer = OptimizerType::optimality_criteria,
    bool sensitivity_filter = false,
    double penalty = 3.0,
    double penalty_final = 3.0,
    unsigned int penalty_continuation_iterations = 0,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double ramp_parameter = 3.0,
    double ramp_parameter_final = -1.0,
    unsigned int ramp_parameter_continuation_iterations = 0,
    const SmoothProjectionOptions &projection = {},
    const DensityRegularizationOptions &regularization = {},
    double change_tolerance = 0.0,
    double minimum_density = 1e-3,
    double minimum_conductivity_ratio = 1e-3,
    const HeatSourceRegions &source_regions = {},
    const HeatSinkPatch3D &sink_patch = {}, bool on_the_fly_filter = false,
    const DomainGeometry3D &domain = unit_heat_box,
    bool design_dependent_source = false);
  HeatOptimizationResult optimize_heat_mean_temperature(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double solid_conductivity,
    double heat_source,
    double volume_fraction,
    unsigned int iterations,
    double filter_radius,
    double move_limit,
    const HeatRegion &region,
    bool use_cuda = false,
    LinearSolverType solver = LinearSolverType::sparse_direct,
    const LinearSolverOptions &solver_options = {},
    LinearOperatorRepresentation operator_representation = LinearOperatorRepresentation::assembled,
    OptimizerType optimizer = OptimizerType::optimality_criteria,
    bool sensitivity_filter = false,
    double penalty = 3.0,
    double penalty_final = 3.0,
    unsigned int penalty_continuation_iterations = 0,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double ramp_parameter = 3.0,
    double ramp_parameter_final = -1.0,
    unsigned int ramp_parameter_continuation_iterations = 0,
    const SmoothProjectionOptions &projection = {},
    const DensityRegularizationOptions &regularization = {},
    double change_tolerance = 0.0,
    double minimum_density = 1e-3,
    double minimum_conductivity_ratio = 1e-3,
    const HeatSourceRegions &source_regions = {},
    const HeatSinkPatch2D &sink_patch = {},
    const DomainGeometry2D &domain = {}, bool on_the_fly_filter = false);
  HeatComplianceResult evaluate_heat_volume_to_sink(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double solid_conductivity,
    double heat_source,
    const std::vector<double> &design_density,
    double filter_radius,
    bool use_cuda = false,
    double minimum_conductivity_ratio = 1e-3,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double penalty = 3.0,
    double ramp_parameter = 3.0,
    const HeatSourceRegions &source_regions = {},
    const HeatSinkPatch2D &sink_patch = {},
    const std::vector<HeatLoadCase> &load_cases = {},
    HeatLoadCaseAggregation aggregation = HeatLoadCaseAggregation::weighted_sum,
    const DomainGeometry2D &domain = {},
    const HeatDomainRegions &domain_regions = {},
    double minimum_density = 1e-3,
    const HeatBoundaryFluxes2D &boundary_fluxes = {});
  HeatResponseResult evaluate_heat_mean_temperature(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    double solid_conductivity,
    double heat_source,
    const std::vector<double> &design_density,
    double filter_radius,
    const HeatRegion &region,
    bool use_cuda = false,
    double minimum_conductivity_ratio = 1e-3,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double penalty = 3.0,
    double ramp_parameter = 3.0,
    const HeatSourceRegions &source_regions = {},
    const HeatSinkPatch2D &sink_patch = {},
    const DomainGeometry2D &domain = {});
  HeatComplianceResult evaluate_heat_volume_to_sink_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    double solid_conductivity,
    double heat_source,
    const std::vector<double> &design_density,
    double filter_radius,
    bool use_cuda = false,
    double minimum_conductivity_ratio = 1e-3,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double penalty = 3.0,
    double ramp_parameter = 3.0,
    const HeatSourceRegions &source_regions = {},
    const HeatSinkPatch3D &sink_patch = {},
    const std::vector<HeatLoadCase> &load_cases = {},
    HeatLoadCaseAggregation aggregation = HeatLoadCaseAggregation::weighted_sum,
    const DomainGeometry3D &domain = unit_heat_box,
    const HeatBoundaryFluxes3D &boundary_fluxes = {});
  HeatResponseResult evaluate_heat_mean_temperature_3d(
    unsigned int subdivisions_x,
    unsigned int subdivisions_y,
    unsigned int subdivisions_z,
    double solid_conductivity,
    double heat_source,
    const std::vector<double> &design_density,
    double filter_radius,
    const HeatRegion3D &region,
    bool use_cuda = false,
    double minimum_conductivity_ratio = 1e-3,
    MaterialInterpolation material_interpolation = MaterialInterpolation::simp,
    double penalty = 3.0,
    double ramp_parameter = 3.0,
    const HeatSourceRegions &source_regions = {},
    const HeatSinkPatch3D &sink_patch = {},
    const DomainGeometry3D &domain = unit_heat_box);
  void write_heat_optimization_history_csv(const HeatOptimizationResult &result,
                                           const std::string &file_path);
  void write_heat_linear_solve_history_csv(const HeatOptimizationResult &result,
                                            const std::string &file_path);
  void write_heat_density_vtu(unsigned int subdivisions_x,
                              unsigned int subdivisions_y,
                              const std::vector<double> &physical_density,
                              const std::string &file_path,
                              const DomainGeometry2D &domain = {});
  void write_heat_density_vtu_3d(unsigned int subdivisions_x,
                                 unsigned int subdivisions_y,
                                 unsigned int subdivisions_z,
                                 const std::vector<double> &physical_density,
                                 const std::string &file_path,
    const DomainGeometry3D &domain = unit_heat_box);
}
