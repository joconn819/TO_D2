#include "ImplicitHeatSAND2D.hpp"

#include "../Design/DensityFilterFromPoints.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Optimizers/SparseUMFPACKKKT.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>

namespace topd2::models
{
  namespace
  {
    using Vector = optimizers::DenseVector;
    using SparseRows = optimizers::SparseRows;
    using HostExecutionSpace = Kokkos::DefaultHostExecutionSpace;
    using PointFilter =
      topd2::DensityFilterFromPoints<HostExecutionSpace, 2>;
    using HostView = Kokkos::View<
      double *, typename HostExecutionSpace::memory_space>;

    class CutPointFilter
    {
    public:
      CutPointFilter(const geometry::SampledLevelSet2D &level_set,
                     const ImplicitHeatCircleResult2D &geometry,
                     const double radius)
        : filter(make_centers(level_set, geometry), geometry.cell_inside_areas,
                 radius)
        , input("cut_heat_filter_input", geometry.active_cells)
        , output("cut_heat_filter_output", geometry.active_cells)
      {}

      Vector apply(const Vector &design) const
      {
        if (design.size() != input.extent(0))
          throw std::invalid_argument("cut heat filter design size mismatch");
        for (std::size_t i = 0; i < design.size(); ++i)
          input(i) = design[i];
        filter.apply(input, output);
        Vector physical(design.size());
        for (std::size_t i = 0; i < design.size(); ++i)
          physical[i] = output(i);
        return physical;
      }

      Vector apply_transpose(const Vector &physical_gradient) const
      {
        if (physical_gradient.size() != input.extent(0))
          throw std::invalid_argument("cut heat filter gradient size mismatch");
        for (std::size_t i = 0; i < physical_gradient.size(); ++i)
          input(i) = physical_gradient[i];
        filter.apply_transpose(input, output);
        Vector design_gradient(physical_gradient.size());
        for (std::size_t i = 0; i < design_gradient.size(); ++i)
          design_gradient[i] = output(i);
        return design_gradient;
      }

      std::size_t neighbor_count() const { return filter.neighbor_count(); }

    private:
      static std::vector<PointFilter::Point> make_centers(
        const geometry::SampledLevelSet2D &level_set,
        const ImplicitHeatCircleResult2D &geometry)
      {
        std::vector<PointFilter::Point> centers;
        centers.reserve(geometry.active_background_cell_indices.size());
        const double dx = (level_set.x_max() - level_set.x_min()) /
                          static_cast<double>(level_set.cells_x());
        const double dy = (level_set.y_max() - level_set.y_min()) /
                          static_cast<double>(level_set.cells_y());
        for (const std::size_t background :
             geometry.active_background_cell_indices)
          {
            const std::size_t i = background % level_set.cells_x();
            const std::size_t j = background / level_set.cells_x();
            centers.push_back(PointFilter::Point{{
              level_set.x_min() + (static_cast<double>(i) + 0.5) * dx,
              level_set.y_min() + (static_cast<double>(j) + 0.5) * dy}});
          }
        return centers;
      }

      PointFilter filter;
      mutable HostView input;
      mutable HostView output;
    };

    Vector multiply(const SparseRows &matrix, const Vector &x)
    {
      if (matrix.size() != x.size())
        throw std::invalid_argument("cut heat state matrix size mismatch");
      Vector result(matrix.size(), 0.0);
      for (std::size_t row = 0; row < matrix.size(); ++row)
        for (const auto &[column, value] : matrix[row])
          result[row] += value * x[column];
      return result;
    }

    Vector state_of(const Vector &x, const std::size_t cells,
                    const double scale)
    {
      if (x.size() < cells)
        throw std::invalid_argument("cut heat SAND vector is too short");
      Vector state(x.begin() + cells, x.end());
      for (double &value : state)
        value *= scale;
      return state;
    }

    Vector design_of(const Vector &x, const std::size_t cells)
    {
      if (x.size() < cells)
        throw std::invalid_argument("cut heat SAND vector is too short");
      return Vector(x.begin(), x.begin() + cells);
    }

    double dot(const Vector &left, const Vector &right)
    {
      if (left.size() != right.size())
        throw std::invalid_argument("cut heat SAND dot size mismatch");
      return std::inner_product(left.begin(), left.end(), right.begin(), 0.0);
    }
  }

  ImplicitHeatSANDResult2D optimize_implicit_heat_sand_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatSANDOptions2D &options)
  {
    if (!Kokkos::is_initialized())
      throw std::runtime_error(
        "Kokkos must be initialized before cut heat density filtering");
    if (!(std::isfinite(options.density_filter_radius) &&
          options.density_filter_radius >= 0.0 &&
          std::isfinite(options.maximum_volume_fraction) &&
          options.maximum_volume_fraction > options.density.minimum_density &&
          options.maximum_volume_fraction <= 1.0 &&
          options.maximum_iterations > 0))
      throw std::invalid_argument("invalid cut heat SAND options");

    // The full-space derivative currently assumes a density-independent
    // load. Nonzero Nitsche data introduce a density-dependent load.
    for (const auto &[tag, value] : options.density.dirichlet_box_boundary_values)
      if (value != 0.)
        throw std::invalid_argument("cut heat SAND requires homogeneous Dirichlet data");
    for (const auto &[tag, values] : options.density.dirichlet_box_boundary_nodal_values)
      for (const double value : values)
        if (value != 0.)
          throw std::invalid_argument("cut heat SAND requires homogeneous Dirichlet data");

    ImplicitHeatSANDResult2D result;
    const std::size_t cells =
      topd2::geometry::make_cut_cell_domain_2d(level_set, 12)
        .active_background_cell_indices.size();
    if (cells == 0 || cells > 512)
      throw std::invalid_argument(
        "cut heat SAND supports between 1 and 512 active cells");
    const Vector initial_design(cells, options.maximum_volume_fraction);
    const auto seed_physical = initial_design;
    result.initial_analysis = solve_implicit_heat_density_2d(
      level_set, seed_physical, options.density);
    CutPointFilter filter(level_set, result.initial_analysis,
                          options.density_filter_radius);
    const std::size_t dofs = result.initial_analysis.degrees_of_freedom;
    const std::size_t variables = cells + dofs;
    if (result.initial_analysis.state_solution.size() != dofs)
      throw std::runtime_error("cut heat SAND seed solve returned no state");
    result.temperature_variable_scale = std::max(
      1.0, result.initial_analysis.thermal_compliance /
        std::max(result.initial_analysis.generated_heat, 1e-12));

    struct AssemblyCache
    {
      Vector physical_density;
      ImplicitHeatCircleResult2D system;
      bool valid = false;
    };
    auto cache = std::make_shared<AssemblyCache>();
    const auto assembly_for_design =
      [&, cache](const Vector &design) -> const ImplicitHeatCircleResult2D & {
      const Vector physical = filter.apply(design);
      if (!cache->valid || physical != cache->physical_density)
        {
          cache->system = assemble_implicit_heat_density_system_2d(
            level_set, physical, options.density);
          if (cache->system.state_jacobian_rows.size() != dofs ||
              cache->system.load_vector.size() != dofs ||
              cache->system.cell_stiffness_derivatives.size() != cells)
            throw std::runtime_error(
              "cut heat SAND assembly returned incomplete operator data");
          cache->physical_density = physical;
          cache->valid = true;
        }
      return cache->system;
    };

    Vector initial(variables, 0.0);
    std::copy(initial_design.begin(), initial_design.end(), initial.begin());
    for (std::size_t i = 0; i < dofs; ++i)
      initial[cells + i] = result.initial_analysis.state_solution[i] /
                           result.temperature_variable_scale;

    optimizers::DenseEqualitySQPCallbacks callbacks;
    callbacks.objective = [&](const Vector &x) {
      const auto &system = assembly_for_design(design_of(x, cells));
      return dot(system.load_vector, state_of(
        x, cells, result.temperature_variable_scale));
    };
    callbacks.objective_gradient = [&](const Vector &x) {
      const auto &system = assembly_for_design(design_of(x, cells));
      Vector gradient(variables, 0.0);
      for (std::size_t i = 0; i < dofs; ++i)
        gradient[cells + i] =
          result.temperature_variable_scale * system.load_vector[i];
      return gradient;
    };
    callbacks.equalities = [&](const Vector &x) {
      const auto &system = assembly_for_design(design_of(x, cells));
      Vector residual = multiply(system.state_jacobian_rows,
        state_of(x, cells, result.temperature_variable_scale));
      for (std::size_t i = 0; i < dofs; ++i)
        residual[i] -= system.load_vector[i];
      return residual;
    };
    callbacks.equality_jacobian = [&](const Vector &x) {
      const Vector design = design_of(x, cells);
      const auto &system = assembly_for_design(design);
      const Vector state = state_of(x, cells, result.temperature_variable_scale);
      optimizers::DenseMatrix jacobian(
        dofs, Vector(variables, 0.0));
      for (std::size_t row = 0; row < dofs; ++row)
        for (const auto &[column, value] : system.state_jacobian_rows[row])
          jacobian[row][cells + column] =
            result.temperature_variable_scale * value;
      for (std::size_t design_column = 0;
           design_column < cells; ++design_column)
        {
          Vector basis(cells, 0.0);
          basis[design_column] = 1.0;
          const Vector physical_direction = filter.apply(basis);
          for (std::size_t cell = 0; cell < cells; ++cell)
            if (physical_direction[cell] != 0.0)
              {
                const auto &block =
                  system.cell_stiffness_derivatives[cell];
                const std::size_t local_size = block.dof_indices.size();
                for (std::size_t i = 0; i < local_size; ++i)
                  {
                    double value = 0.0;
                    for (std::size_t j = 0; j < local_size; ++j)
                      value += block.entries[i * local_size + j] *
                               state[block.dof_indices[j]];
                    jacobian[block.dof_indices[i]][design_column] +=
                      physical_direction[cell] * value;
                  }
              }
        }
      return jacobian;
    };
    callbacks.inequalities = [&](const Vector &x) {
      return Vector{assembly_for_design(design_of(x, cells))
        .design_volume_fraction - options.maximum_volume_fraction};
    };
    callbacks.inequality_jacobian = [&](const Vector &x) {
      const auto &system = assembly_for_design(design_of(x, cells));
      const Vector design_volume_gradient =
        filter.apply_transpose(system.cell_volume_gradient);
      Vector row(variables, 0.0);
      std::copy(design_volume_gradient.begin(), design_volume_gradient.end(),
                row.begin());
      return optimizers::DenseMatrix{std::move(row)};
    };
    callbacks.restore_feasibility = [&](const Vector &current,
                                        const Vector &trial) {
      Vector restored = trial;
      const auto current_design = design_of(current, cells);
      auto trial_design = design_of(restored, cells);
      const auto volume_of_design = [&](const Vector &design) {
        const auto &system = assembly_for_design(design);
        return system.design_volume_fraction;
      };
      const double current_volume = volume_of_design(current_design);
      const double trial_volume = volume_of_design(trial_design);
      if (current_volume <= options.maximum_volume_fraction &&
          trial_volume > options.maximum_volume_fraction +
            options.feasibility_tolerance)
        {
          const double fraction = std::clamp(
            (options.maximum_volume_fraction - current_volume) /
              (trial_volume - current_volume), 0.0, 1.0);
          for (std::size_t i = 0; i < cells; ++i)
            restored[i] = current[i] + fraction * (trial[i] - current[i]);
          trial_design = design_of(restored, cells);
        }
      const auto &system = assembly_for_design(trial_design);
      const Vector physical_state = state_of(
        restored, cells, result.temperature_variable_scale);
      Vector residual = multiply(system.state_jacobian_rows, physical_state);
      for (std::size_t i = 0; i < dofs; ++i)
        residual[i] = -residual[i] + system.load_vector[i];
      const Vector correction = optimizers::sparse_umfpack_solve(
        dofs, system.state_jacobian_rows, residual);
      for (std::size_t i = 0; i < dofs; ++i)
        restored[cells + i] += correction[i] /
                               result.temperature_variable_scale;
      return restored;
    };

    optimizers::DenseEqualitySQPOptions sqp;
    sqp.max_iterations = options.maximum_iterations;
    sqp.max_active_set_steps = static_cast<unsigned int>(cells + 1);
    sqp.maximum_step_norm = 0.05;
    sqp.feasibility_tolerance = options.feasibility_tolerance;
    sqp.stationarity_tolerance = options.stationarity_tolerance;
    sqp.nonlinear_feasibility_allowance = 0.0;
    sqp.equality_scales.assign(dofs, 1.0);
    const auto initial_jacobian = callbacks.equality_jacobian(initial);
    for (std::size_t row = 0; row < dofs; ++row)
      {
        double scale = 0.0;
        for (const double value : initial_jacobian[row])
          scale = std::max(scale, std::abs(value));
        sqp.equality_scales[row] = std::max(scale, 1e-12);
      }
    sqp.inequality_scales = {1.0};
    Vector lower(variables, -std::numeric_limits<double>::infinity());
    Vector upper(variables, std::numeric_limits<double>::infinity());
    std::fill(lower.begin(), lower.begin() + cells,
              options.density.minimum_density);
    std::fill(upper.begin(), upper.begin() + cells, 1.0);
    const auto optimized = optimizers::minimize_dense_sand_sqp(
      std::move(initial), lower, upper, callbacks, sqp);
    result.optimizer = optimized.diagnostics;
    result.final_design_density = design_of(optimized.x, cells);
    result.final_physical_density = filter.apply(result.final_design_density);
    result.final_temperature = state_of(
      optimized.x, cells, result.temperature_variable_scale);
    result.final_analysis = solve_implicit_heat_density_2d(
      level_set, result.final_physical_density, options.density);
    const Vector final_residual = multiply(
      result.final_analysis.state_jacobian_rows, result.final_temperature);
    for (std::size_t i = 0; i < dofs; ++i)
      result.final_pde_residual_inf = std::max(
        result.final_pde_residual_inf,
        std::abs(final_residual[i] -
                 result.final_analysis.load_vector[i]));
    result.final_volume_fraction =
      result.final_analysis.design_volume_fraction;
    (void)filter.neighbor_count();
    return result;
  }
}
