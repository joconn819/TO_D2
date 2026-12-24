#include "../Models/ImplicitHeat2D.hpp"
#include "../Models/ImplicitHeatSAND2D.hpp"
#include "../Design/DensityFilterFromPoints.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::initialize(argc, argv);
  struct KokkosFinalizer
  {
    ~KokkosFinalizer()
    {
      if (Kokkos::is_initialized())
        Kokkos::finalize();
    }
  } kokkos_finalizer;
  using topd2::models::ImplicitHeatCircleOptions2D;
  using topd2::models::solve_implicit_heat_circle_2d;

  ImplicitHeatCircleOptions2D coarse_options;
  coarse_options.subdivisions = 16;
  const auto coarse = solve_implicit_heat_circle_2d(coarse_options);

  auto intermediate_options = coarse_options;
  intermediate_options.center = {0.0, 0.0};
  const auto intermediate =
    solve_implicit_heat_circle_2d(intermediate_options);

  auto severe_cut_options = coarse_options;
  severe_cut_options.center = {0.037, 0.037};
  severe_cut_options.radius = 0.72;
  const auto severe_cut = solve_implicit_heat_circle_2d(severe_cut_options);

  auto fine_options = coarse_options;
  fine_options.subdivisions = 32;
  const auto fine = solve_implicit_heat_circle_2d(fine_options);

  constexpr std::size_t ellipse_nx = 33;
  constexpr std::size_t ellipse_ny = 29;
  constexpr double x_min = -1.2;
  constexpr double x_max = 1.3;
  constexpr double y_min = -1.1;
  constexpr double y_max = 1.1;
  constexpr double ellipse_center_x = 0.12;
  constexpr double ellipse_center_y = -0.08;
  constexpr double ellipse_a = 0.72;
  constexpr double ellipse_b = 0.43;
  std::vector<double> ellipse_samples;
  ellipse_samples.reserve(ellipse_nx * ellipse_ny);
  for (std::size_t j = 0; j < ellipse_ny; ++j)
    for (std::size_t i = 0; i < ellipse_nx; ++i)
      {
        const double x = x_min + (x_max - x_min) * i / (ellipse_nx - 1);
        const double y = y_min + (y_max - y_min) * j / (ellipse_ny - 1);
        const double dx = (x - ellipse_center_x) / ellipse_a;
        const double dy = (y - ellipse_center_y) / ellipse_b;
        ellipse_samples.push_back(std::hypot(dx, dy) - 1.0);
      }
  const topd2::geometry::SampledLevelSet2D ellipse_level_set(
    x_min, x_max, y_min, y_max, ellipse_nx, ellipse_ny,
    std::move(ellipse_samples));
  topd2::models::ImplicitHeatSampledOptions2D sampled_options;
  sampled_options.solution_offset = 0.2;
  const auto ellipse =
    topd2::models::solve_implicit_heat_sampled_2d(ellipse_level_set,
                                                   sampled_options);

  topd2::models::ImplicitHeatDensityOptions2D density_options;
  density_options.minimum_density = 0.05;
  density_options.minimum_conductivity_ratio = 0.02;
  density_options.simp_exponent = 3.0;
  std::vector<double> active_density(ellipse.active_cells, 0.65);
  const auto density_state =
    topd2::models::solve_implicit_heat_density_2d(
      ellipse_level_set, active_density, density_options);
  std::size_t interior_design_index = active_density.size();
  std::size_t cut_design_index = active_density.size();
  for (std::size_t active = 0;
       active < density_state.active_background_cell_indices.size();
       ++active)
    {
      const std::size_t background =
        density_state.active_background_cell_indices[active];
      const std::size_t i = background % ellipse_level_set.cells_x();
      const std::size_t j = background / ellipse_level_set.cells_x();
      if (ellipse_level_set.classify_cell(i, j) ==
          topd2::geometry::CellLocation2D::inside &&
          interior_design_index == active_density.size())
        interior_design_index = active;
      if (ellipse_level_set.classify_cell(i, j) ==
          topd2::geometry::CellLocation2D::cut &&
          cut_design_index == active_density.size())
        cut_design_index = active;
    }
  const auto density_fd_error = [&](const std::size_t active) {
    constexpr double step = 1e-5;
    auto plus_density = active_density;
    auto minus_density = active_density;
    plus_density[active] += step;
    minus_density[active] -= step;
    const auto plus = topd2::models::solve_implicit_heat_density_2d(
      ellipse_level_set, plus_density, density_options);
    const auto minus = topd2::models::solve_implicit_heat_density_2d(
      ellipse_level_set, minus_density, density_options);
    const double finite_difference =
      (plus.thermal_compliance - minus.thermal_compliance) / (2.0 * step);
    const double analytic =
      density_state.compliance_density_gradient[active];
    const double compliance_error =
      std::abs(analytic - finite_difference) /
      std::max(1.0, std::abs(finite_difference));
    const double volume_difference =
      (plus.design_volume_fraction - minus.design_volume_fraction) /
      (2.0 * step);
    const double volume_error = std::abs(
      density_state.cell_volume_gradient[active] - volume_difference);
    return std::array<double, 2>{{compliance_error, volume_error}};
  };
  const auto interior_fd_errors =
    interior_design_index < active_density.size() ?
      density_fd_error(interior_design_index) : std::array<double, 2>{{1.0, 1.0}};
  const auto cut_fd_errors =
    cut_design_index < active_density.size() ?
      density_fd_error(cut_design_index) : std::array<double, 2>{{1.0, 1.0}};
  const auto sparse_entry = [](const auto &rows,
                               const std::size_t row,
                               const std::size_t column) {
    for (const auto &[candidate, value] : rows[row])
      if (candidate == column)
        return value;
    return 0.0;
  };
  constexpr double stiffness_step = 1e-5;
  auto cut_plus_density = active_density;
  auto cut_minus_density = active_density;
  cut_plus_density[cut_design_index] += stiffness_step;
  cut_minus_density[cut_design_index] -= stiffness_step;
  const auto cut_plus_system =
    topd2::models::assemble_implicit_heat_density_system_2d(
      ellipse_level_set, cut_plus_density, density_options);
  const auto cut_minus_system =
    topd2::models::assemble_implicit_heat_density_system_2d(
      ellipse_level_set, cut_minus_density, density_options);
  const auto &cut_stiffness_derivative =
    density_state.cell_stiffness_derivatives[cut_design_index];
  const std::size_t local_dofs =
    cut_stiffness_derivative.dof_indices.size();
  double cut_state_jacobian_fd_error = 0.0;
  for (std::size_t i = 0; i < local_dofs; ++i)
    for (std::size_t j = 0; j < local_dofs; ++j)
      {
        const std::size_t row = cut_stiffness_derivative.dof_indices[i];
        const std::size_t column = cut_stiffness_derivative.dof_indices[j];
        const double finite_difference =
          (sparse_entry(cut_plus_system.state_jacobian_rows, row, column) -
           sparse_entry(cut_minus_system.state_jacobian_rows, row, column)) /
          (2.0 * stiffness_step);
        const double analytic = cut_stiffness_derivative.entries[
          i * local_dofs + j];
        cut_state_jacobian_fd_error = std::max(
          cut_state_jacobian_fd_error,
          std::abs(analytic - finite_difference) /
            std::max(1.0, std::abs(finite_difference)));
      }
  double state_residual_error = 0.0;
  for (std::size_t row = 0; row < density_state.state_solution.size(); ++row)
    {
      double value = -density_state.load_vector[row];
      for (const auto &[column, coefficient] :
           density_state.state_jacobian_rows[row])
        value += coefficient * density_state.state_solution[column];
      state_residual_error = std::max(state_residual_error, std::abs(value));
    }
  const double volume_gradient_error =
    density_state.cell_volume_gradient.empty() ? 1.0 :
      std::abs(std::accumulate(density_state.cell_volume_gradient.begin(),
                               density_state.cell_volume_gradient.end(), 0.0) -
               1.0);

  using FilterExecutionSpace = Kokkos::DefaultHostExecutionSpace;
  using CutFilter =
    topd2::DensityFilterFromPoints<FilterExecutionSpace, 2>;
  using FilterView = Kokkos::View<
    double *, typename FilterExecutionSpace::memory_space>;
  std::vector<CutFilter::Point> active_centers;
  active_centers.reserve(density_state.active_background_cell_indices.size());
  const double cell_dx = (ellipse_level_set.x_max() - ellipse_level_set.x_min()) /
    static_cast<double>(ellipse_level_set.cells_x());
  const double cell_dy = (ellipse_level_set.y_max() - ellipse_level_set.y_min()) /
    static_cast<double>(ellipse_level_set.cells_y());
  for (const std::size_t background :
       density_state.active_background_cell_indices)
    {
      const std::size_t i = background % ellipse_level_set.cells_x();
      const std::size_t j = background / ellipse_level_set.cells_x();
      const CutFilter::Point center{{
        ellipse_level_set.x_min() + (static_cast<double>(i) + 0.5) * cell_dx,
        ellipse_level_set.y_min() + (static_cast<double>(j) + 0.5) * cell_dy}};
      active_centers.push_back(center);
    }
  CutFilter cut_filter(active_centers, density_state.cell_inside_areas, 0.16);
  FilterView design_view("cut_design_density", active_density.size());
  FilterView physical_view("cut_physical_density", active_density.size());
  FilterView physical_gradient_view("cut_physical_gradient", active_density.size());
  FilterView design_gradient_view("cut_design_gradient", active_density.size());
  const auto filter_design = [&](const std::vector<double> &design) {
    for (std::size_t i = 0; i < design.size(); ++i)
      design_view(i) = design[i];
    cut_filter.apply(design_view, physical_view);
    std::vector<double> physical(design.size());
    for (std::size_t i = 0; i < physical.size(); ++i)
      physical[i] = physical_view(i);
    return physical;
  };
  const auto filtered_state = topd2::models::solve_implicit_heat_density_2d(
    ellipse_level_set, filter_design(active_density), density_options);
  for (std::size_t i = 0; i < active_density.size(); ++i)
    physical_gradient_view(i) = filtered_state.compliance_density_gradient[i];
  cut_filter.apply_transpose(physical_gradient_view, design_gradient_view);
  std::vector<double> compliance_design_gradient(active_density.size());
  for (std::size_t i = 0; i < active_density.size(); ++i)
    compliance_design_gradient[i] = design_gradient_view(i);
  for (std::size_t i = 0; i < active_density.size(); ++i)
    physical_gradient_view(i) = filtered_state.cell_volume_gradient[i];
  cut_filter.apply_transpose(physical_gradient_view, design_gradient_view);
  std::vector<double> volume_design_gradient(active_density.size());
  for (std::size_t i = 0; i < active_density.size(); ++i)
    volume_design_gradient[i] = design_gradient_view(i);
  const auto filtered_density_fd_error = [&](const std::size_t active) {
    constexpr double step = 1e-5;
    auto plus_design = active_density;
    auto minus_design = active_density;
    plus_design[active] += step;
    minus_design[active] -= step;
    const auto plus = topd2::models::solve_implicit_heat_density_2d(
      ellipse_level_set, filter_design(plus_design), density_options);
    const auto minus = topd2::models::solve_implicit_heat_density_2d(
      ellipse_level_set, filter_design(minus_design), density_options);
    const double compliance_difference =
      (plus.thermal_compliance - minus.thermal_compliance) / (2.0 * step);
    const double volume_difference =
      (plus.design_volume_fraction - minus.design_volume_fraction) / (2.0 * step);
    return std::array<double, 2>{{
      std::abs(compliance_design_gradient[active] - compliance_difference) /
        std::max(1.0, std::abs(compliance_difference)),
      std::abs(volume_design_gradient[active] - volume_difference)}};
  };
  const auto filtered_interior_fd_errors =
    filtered_density_fd_error(interior_design_index);
  const auto filtered_cut_fd_errors =
    filtered_density_fd_error(cut_design_index);
  const double filtered_volume_gradient_sum_error = std::abs(
    std::accumulate(volume_design_gradient.begin(),
                    volume_design_gradient.end(), 0.0) - 1.0);
  topd2::models::ImplicitHeatSANDOptions2D cut_sand_options;
  cut_sand_options.density = density_options;
  cut_sand_options.density_filter_radius = 0.16;
  cut_sand_options.maximum_volume_fraction = 0.4;
  cut_sand_options.maximum_iterations = 2;
  for (const bool nodal : {false, true})
    {
      auto invalid_sand = cut_sand_options;
      invalid_sand.density.dirichlet_box_boundary_tags = {topd2::models::implicit_heat_box_x_min_tag_2d};
      if (nodal)
        invalid_sand.density.dirichlet_box_boundary_nodal_values = {
          {topd2::models::implicit_heat_box_x_min_tag_2d,
           std::vector<double>(ellipse_nx * ellipse_ny, 1.)}};
      else
        invalid_sand.density.dirichlet_box_boundary_values = {
          {topd2::models::implicit_heat_box_x_min_tag_2d, 1.}};
      bool rejected = false;
      try { (void)topd2::models::optimize_implicit_heat_sand_2d(ellipse_level_set, invalid_sand); }
      catch (const std::invalid_argument &) { rejected = true; }
      if (!rejected) throw std::runtime_error("nonhomogeneous cut heat SAND data accepted");
    }
  const auto cut_sand = topd2::models::optimize_implicit_heat_sand_2d(
    ellipse_level_set, cut_sand_options);

  constexpr std::size_t clipped_n = 33;
  constexpr double clipped_box_half_width = 1.2;
  std::vector<double> clipped_circle_samples;
  clipped_circle_samples.reserve(clipped_n * clipped_n);
  for (std::size_t j = 0; j < clipped_n; ++j)
    for (std::size_t i = 0; i < clipped_n; ++i)
      {
        const double x = -clipped_box_half_width +
          2.0 * clipped_box_half_width * i / (clipped_n - 1);
        const double y = -clipped_box_half_width +
          2.0 * clipped_box_half_width * j / (clipped_n - 1);
        clipped_circle_samples.push_back(std::hypot(x + 0.437, y) - 0.91);
      }
  const topd2::geometry::SampledLevelSet2D clipped_circle(
    -clipped_box_half_width, clipped_box_half_width,
    -clipped_box_half_width, clipped_box_half_width,
    clipped_n, clipped_n, std::move(clipped_circle_samples));
  auto clipped_options = sampled_options;
  clipped_options.dirichlet_box_boundary_tags = {
    topd2::models::implicit_heat_box_x_min_tag_2d};
  const auto clipped =
    topd2::models::solve_implicit_heat_sampled_2d(clipped_circle,
                                                   clipped_options);
  auto natural_clipped_options = sampled_options;
  const auto natural_clipped =
    topd2::models::solve_implicit_heat_sampled_2d(
      clipped_circle, natural_clipped_options);
  topd2::models::ImplicitHeatDensityOptions2D clipped_density_options;
  clipped_density_options.minimum_density = 0.05;
  clipped_density_options.minimum_conductivity_ratio = 0.02;
  clipped_density_options.simp_exponent = 3.0;
  clipped_density_options.dirichlet_box_boundary_tags = {
    topd2::models::implicit_heat_box_x_min_tag_2d};
  std::vector<double> clipped_density(clipped.active_cells, 0.65);
  const auto clipped_cold =
    topd2::models::solve_implicit_heat_density_2d(
      clipped_circle, clipped_density, clipped_density_options);
  auto clipped_hot_options = clipped_density_options;
  std::vector<double> clipped_temperature_map(clipped_n * clipped_n);
  for (std::size_t j = 0; j < clipped_n; ++j)
    {
      const double y = -clipped_box_half_width +
        2.0 * clipped_box_half_width * j / (clipped_n - 1);
      for (std::size_t i = 0; i < clipped_n; ++i)
        clipped_temperature_map[j * clipped_n + i] = 1.0 + 0.5 * y;
    }
  clipped_hot_options.dirichlet_box_boundary_nodal_values = {{
    topd2::models::implicit_heat_box_x_min_tag_2d,
    std::move(clipped_temperature_map)}};
  clipped_hot_options.source_nodal_values.resize(clipped_n * clipped_n);
  for (std::size_t j = 0; j < clipped_n; ++j)
    for (std::size_t i = 0; i < clipped_n; ++i)
      clipped_hot_options.source_nodal_values[j * clipped_n + i] =
        i < clipped_n / 2 ? 0.25 : 4.0;
  const auto clipped_hot =
    topd2::models::solve_implicit_heat_density_2d(
      clipped_circle, clipped_density, clipped_hot_options);
  std::size_t clipped_boundary_design_index = clipped_density.size();
  for (std::size_t active = 0;
       active < clipped_cold.active_background_cell_indices.size(); ++active)
    if (clipped_cold.active_background_cell_indices[active] %
          clipped_circle.cells_x() == 0)
      {
        clipped_boundary_design_index = active;
        break;
      }
  double hot_boundary_gradient_error = 1.0;
  double hot_boundary_gradient_analytic = 0.0;
  double hot_boundary_gradient_fd = 0.0;
  if (clipped_boundary_design_index < clipped_density.size())
    {
      constexpr double step = 1e-5;
      auto plus = clipped_density;
      auto minus = clipped_density;
      plus[clipped_boundary_design_index] += step;
      minus[clipped_boundary_design_index] -= step;
      const auto plus_state = topd2::models::solve_implicit_heat_density_2d(
        clipped_circle, plus, clipped_hot_options);
      const auto minus_state = topd2::models::solve_implicit_heat_density_2d(
        clipped_circle, minus, clipped_hot_options);
      const double finite_difference =
        (plus_state.thermal_compliance - minus_state.thermal_compliance) /
        (2.0 * step);
      hot_boundary_gradient_analytic = clipped_hot.compliance_density_gradient[
        clipped_boundary_design_index];
      hot_boundary_gradient_fd = finite_difference;
      hot_boundary_gradient_error = std::abs(
        hot_boundary_gradient_analytic - finite_difference) /
        std::max(1.0, std::abs(finite_difference));
    }

  constexpr std::array<unsigned int, 4> sweep_subdivisions{{16, 24, 32, 48}};
  constexpr std::array<topd2::geometry::Point2D, 3> ellipse_centers{{
    {0.0, 0.0}, {0.025, 0.025}, {0.037, 0.037}}};
  std::size_t sampled_sweep_cases = 0;
  double smallest_sampled_cut_fraction = 1.0;
  unsigned int largest_sampled_cg_count = 0;
  for (const unsigned int subdivisions : sweep_subdivisions)
    for (const auto center : ellipse_centers)
      {
        const std::size_t nx = subdivisions + 1;
        const std::size_t ny = subdivisions + 1;
        std::vector<double> values;
        values.reserve(nx * ny);
        for (std::size_t j = 0; j < ny; ++j)
          for (std::size_t i = 0; i < nx; ++i)
            {
              const double x = -1.2 + 2.4 * i / subdivisions;
              const double y = -1.2 + 2.4 * j / subdivisions;
              const double dx = (x - center.x) / ellipse_a;
              const double dy = (y - center.y) / ellipse_b;
              values.push_back(std::hypot(dx, dy) - 1.0);
            }
        const topd2::geometry::SampledLevelSet2D sampled_ellipse(
          -1.2, 1.2, -1.2, 1.2, nx, ny, std::move(values));
        const auto sweep_result =
          topd2::models::solve_implicit_heat_sampled_2d(sampled_ellipse,
                                                         sampled_options);
        smallest_sampled_cut_fraction = std::min(
          smallest_sampled_cut_fraction,
          sweep_result.minimum_intersected_volume_fraction);
        largest_sampled_cg_count =
          std::max(largest_sampled_cg_count, sweep_result.cg_iterations);
        ++sampled_sweep_cases;
        std::cout << "sampled ellipse sweep: " << subdivisions << "x"
                  << subdivisions << " center=" << center.x << ","
                  << center.y << " DoFs=" << sweep_result.degrees_of_freedom
                  << " min_cut="
                  << sweep_result.minimum_intersected_volume_fraction
                  << " CG=" << sweep_result.cg_iterations
                  << " residual=" << sweep_result.relative_algebraic_residual
                  << " balance=" << sweep_result.relative_heat_balance << '\n';
        if (sweep_result.empty_intersected_cell_count != 0 ||
            !(sweep_result.minimum_intersected_volume_fraction > 0.0) ||
            sweep_result.relative_algebraic_residual > 1e-9 ||
            sweep_result.relative_heat_balance > 1e-8 ||
            sweep_result.cg_iterations > 50)
          {
            std::cerr << "sampled ellipse cut-fraction/mesh sweep failed at "
                      << subdivisions << " subdivisions and center ("
                      << center.x << ", " << center.y << ")\n";
            return 1;
          }
      }

  const double analytic_area =
    std::acos(-1.0) * coarse_options.radius * coarse_options.radius;
  if (coarse.active_cells == 0 || coarse.intersected_cells == 0 ||
      coarse.degrees_of_freedom == 0 ||
      coarse.implicit_boundary_tag != 1 ||
      coarse.interface_components != 1 ||
      coarse.closed_interface_components != 1 ||
      coarse.nonmanifold_interface_vertices != 0 ||
      coarse.empty_intersected_cell_count != 0 ||
      !(coarse.minimum_intersected_volume_fraction > 0.0 &&
        coarse.minimum_intersected_volume_fraction < 0.02) ||
      std::abs(coarse.inside_area - analytic_area) / analytic_area > 0.04)
    {
      std::cerr << "coarse implicit heat geometry or active-DoF setup failed\n";
      return 1;
    }

  if (coarse.relative_algebraic_residual > 1e-9 ||
      fine.relative_algebraic_residual > 1e-9 ||
      coarse.relative_heat_balance > 1e-8 ||
      fine.relative_heat_balance > 1e-8 ||
      intermediate.relative_heat_balance > 1e-8 ||
      severe_cut.relative_heat_balance > 1e-8 ||
      intermediate.relative_algebraic_residual > 1e-9 ||
      severe_cut.relative_algebraic_residual > 1e-9)
    {
      std::cerr << "implicit heat algebraic residual or balance failed\n";
      return 1;
    }

  if (ellipse.implicit_boundary_tag != sampled_options.dirichlet_boundary_tag ||
      ellipse.interface_components != 1 ||
      ellipse.closed_interface_components != 1 ||
      ellipse.nonmanifold_interface_vertices != 0 ||
      ellipse.empty_intersected_cell_count != 0 ||
      ellipse.relative_algebraic_residual > 1e-9 ||
      ellipse.relative_heat_balance > 1e-8 || ellipse.l2_error > 0.04)
    {
      std::cerr << "sampled ellipse heat solve or tagged Nitsche balance failed\n";
      return 1;
    }

  if (interior_design_index >= active_density.size() ||
      cut_design_index >= active_density.size() ||
      density_state.compliance_density_gradient.size() != active_density.size() ||
      density_state.cell_volume_gradient.size() != active_density.size() ||
      !(density_state.thermal_compliance > 0.0) ||
      std::abs(density_state.design_volume_fraction - 0.65) > 1e-12 ||
      volume_gradient_error > 1e-12 ||
      interior_fd_errors[0] > 2e-4 || cut_fd_errors[0] > 2e-4 ||
      interior_fd_errors[1] > 1e-8 || cut_fd_errors[1] > 1e-8 ||
      filtered_interior_fd_errors[0] > 2e-4 ||
      filtered_cut_fd_errors[0] > 2e-4 ||
      filtered_interior_fd_errors[1] > 1e-8 ||
      filtered_cut_fd_errors[1] > 1e-8 ||
      filtered_volume_gradient_sum_error > 1e-12 ||
      cut_state_jacobian_fd_error > 2e-7 || state_residual_error > 1e-9 ||
      !cut_plus_system.state_solution.empty() ||
      cut_plus_system.state_jacobian_rows.size() !=
        density_state.state_jacobian_rows.size() ||
      cut_sand.final_design_density.size() != active_density.size() ||
      cut_sand.final_analysis.state_solution.size() !=
        cut_sand.final_temperature.size() ||
      cut_sand.final_volume_fraction >
        cut_sand_options.maximum_volume_fraction + 1e-7 ||
      cut_sand.final_pde_residual_inf > 1e-8 ||
      cut_sand.optimizer.qp_solves == 0 ||
      !(cut_sand.final_analysis.thermal_compliance <
        cut_sand.initial_analysis.thermal_compliance - 1e-6))
    {
      std::cerr << "cut-domain SIMP compliance or volume derivative failed: "
                << interior_fd_errors[0] << "/" << cut_fd_errors[0] << "/"
                << interior_fd_errors[1] << "/" << cut_fd_errors[1] << "/"
                << volume_gradient_error << "; filtered "
                << filtered_interior_fd_errors[0] << "/"
                << filtered_cut_fd_errors[0] << "/"
                << filtered_interior_fd_errors[1] << "/"
                << filtered_cut_fd_errors[1] << "/"
                << filtered_volume_gradient_sum_error << "; matrix "
                << cut_state_jacobian_fd_error << "/"
                << state_residual_error << "; SAND "
                << cut_sand.final_volume_fraction << "/"
                << cut_sand.final_pde_residual_inf << "/"
                << cut_sand.optimizer.stop_reason << '\n';
      return 1;
    }

  if (!(clipped.exterior_dirichlet_measure > 0.8 &&
        clipped.exterior_dirichlet_measure < 1.2) ||
      clipped.empty_intersected_cell_count != 0 ||
      clipped.relative_algebraic_residual > 1e-9 ||
      clipped.relative_heat_balance > 1e-8 ||
      natural_clipped.exterior_dirichlet_measure != 0.0 ||
      std::abs(natural_clipped.l2_error - clipped.l2_error) < 1e-4 ||
      clipped_boundary_design_index == clipped_density.size() ||
      std::abs(clipped_hot.thermal_compliance -
               clipped_cold.thermal_compliance) < 1e-3 ||
      std::abs(clipped_hot.exterior_dirichlet_measure -
               clipped_cold.exterior_dirichlet_measure) > 1e-12 ||
      clipped_hot.relative_algebraic_residual > 1e-10 ||
      hot_boundary_gradient_error > 2e-4)
    {
      std::cerr << "clipped box-face Dirichlet assembly or heat balance failed: "
                << "measure=" << clipped_hot.exterior_dirichlet_measure
                << " cold_compliance=" << clipped_cold.thermal_compliance
                << " hot_compliance=" << clipped_hot.thermal_compliance
                << " hot_residual=" << clipped_hot.relative_algebraic_residual
                << " gradient_analytic=" << hot_boundary_gradient_analytic
                << " gradient_fd=" << hot_boundary_gradient_fd
                << " gradient_error=" << hot_boundary_gradient_error << '\n';
      return 1;
    }

  bool rejected_unknown_tag = false;
  try
    {
      auto invalid_options = sampled_options;
      invalid_options.dirichlet_boundary_tag = 7;
      (void)topd2::models::solve_implicit_heat_sampled_2d(
        ellipse_level_set, invalid_options);
    }
  catch (const std::invalid_argument &)
    {
      rejected_unknown_tag = true;
    }
  if (!rejected_unknown_tag)
    {
      std::cerr << "sampled heat accepted an unknown embedded boundary tag\n";
      return 1;
    }
  bool rejected_unknown_box_tag = false;
  try
    {
      auto invalid_options = sampled_options;
      invalid_options.dirichlet_box_boundary_tags = {99};
      (void)topd2::models::solve_implicit_heat_sampled_2d(
        ellipse_level_set, invalid_options);
    }
  catch (const std::invalid_argument &)
    {
      rejected_unknown_box_tag = true;
    }
  if (!rejected_unknown_box_tag)
    {
      std::cerr << "sampled heat accepted an unknown exterior boundary tag\n";
      return 1;
    }

  if (!(fine.l2_error < coarse.l2_error) ||
      fine.degrees_of_freedom <= coarse.degrees_of_freedom ||
      fine.active_cells <= coarse.active_cells ||
      fine.empty_intersected_cell_count != 0 ||
      !(fine.minimum_intersected_volume_fraction > 0.0 &&
        fine.minimum_intersected_volume_fraction < 0.02) ||
      std::abs(fine.inside_area - analytic_area) >=
        std::abs(coarse.inside_area - analytic_area) ||
      fine.interface_components != 1 ||
      fine.closed_interface_components != 1 ||
      fine.nonmanifold_interface_vertices != 0)
    {
      std::cerr << "refined implicit heat mesh did not improve its diagnostics\n";
      return 1;
    }

  if (!(intermediate.minimum_intersected_volume_fraction >
        severe_cut.minimum_intersected_volume_fraction) ||
      !(severe_cut.minimum_intersected_volume_fraction >
        coarse.minimum_intersected_volume_fraction) ||
      intermediate.empty_intersected_cell_count != 0 ||
      severe_cut.empty_intersected_cell_count != 0)
    {
      std::cerr << "fixed-grid cut-position sweep did not produce the expected "
                   "range of nonempty cut fractions\n";
      return 1;
    }

  std::cout << "implicit heat circle passed: coarse/fine DoFs "
            << coarse.degrees_of_freedom << "/" << fine.degrees_of_freedom
            << ", fixed-grid min cut fractions "
            << intermediate.minimum_intersected_volume_fraction << "/"
            << severe_cut.minimum_intersected_volume_fraction << "/"
            << coarse.minimum_intersected_volume_fraction
            << ", CG iterations " << intermediate.cg_iterations << "/"
            << severe_cut.cg_iterations << "/" << coarse.cg_iterations
            << ", L2 errors " << coarse.l2_error << "/" << fine.l2_error
            << ", heat balance " << coarse.relative_heat_balance << "/"
            << fine.relative_heat_balance << ", sampled ellipse DoFs "
            << ellipse.degrees_of_freedom << ", L2 " << ellipse.l2_error
            << ", balance " << ellipse.relative_heat_balance
            << ", cut SIMP active cells/compliance " << active_density.size()
            << "/" << density_state.thermal_compliance
            << ", compliance FD errors " << interior_fd_errors[0] << "/"
            << cut_fd_errors[0] << ", volume FD errors "
            << interior_fd_errors[1] << "/" << cut_fd_errors[1]
            << ", summed volume gradient error " << volume_gradient_error
            << ", filtered compliance FD errors "
            << filtered_interior_fd_errors[0] << "/"
            << filtered_cut_fd_errors[0] << ", filtered volume FD errors "
            << filtered_interior_fd_errors[1] << "/"
            << filtered_cut_fd_errors[1] << ", filtered volume gradient sum "
            << filtered_volume_gradient_sum_error
            << ", cut stiffness Jacobian FD error "
            << cut_state_jacobian_fd_error << ", state residual "
            << state_residual_error << ", cut SAND objective "
            << cut_sand.initial_analysis.thermal_compliance << "/"
            << cut_sand.final_analysis.thermal_compliance << ", volume "
            << cut_sand.final_volume_fraction << ", PDE residual "
            << cut_sand.final_pde_residual_inf << ", SAND stop "
            << cut_sand.optimizer.stop_reason
            << ", clipped boundary measure "
            << clipped.exterior_dirichlet_measure << ", clipped balance "
            << clipped.relative_heat_balance << ", clipped L2 "
            << clipped.l2_error << ", natural L2 "
            << natural_clipped.l2_error
            << ", sampled sweep cases/min cut/max CG "
            << sampled_sweep_cases << "/" << smallest_sampled_cut_fraction
            << "/" << largest_sampled_cg_count << '\n';
  return 0;
}
