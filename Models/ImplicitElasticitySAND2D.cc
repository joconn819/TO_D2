#include "ImplicitElasticitySAND2D.hpp"

#include "../Design/DensityFilterFromPoints.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Optimizers/SparseUMFPACKKKT.hpp"

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace topd2::models
{
  namespace
  {
    using Vector = optimizers::DenseVector;
    using Rows = optimizers::SparseRows;
    using Host = Kokkos::DefaultHostExecutionSpace;
    using Filter = DensityFilterFromPoints<Host, 2>;
    using View = Kokkos::View<double *, typename Host::memory_space>;

    class CutFilter
    {
    public:
      CutFilter(const geometry::SampledLevelSet2D &field,
                const ImplicitElasticityOperator2D &op, double radius)
        : filter(centers(field, op), op.cell_inside_areas, radius),
          input("elastic_sand_input", op.cell_inside_areas.size()),
          output("elastic_sand_output", op.cell_inside_areas.size()) {}

      Vector apply(const Vector &values, bool transpose = false) const
      {
        if (values.size() != input.extent(0))
          throw std::invalid_argument("cut elasticity filter size mismatch");
        for (std::size_t i = 0; i < values.size(); ++i) input(i) = values[i];
        if (transpose) filter.apply_transpose(input, output);
        else filter.apply(input, output);
        Vector result(values.size());
        for (std::size_t i = 0; i < values.size(); ++i) result[i] = output(i);
        return result;
      }

    private:
      static std::vector<Filter::Point> centers(
        const geometry::SampledLevelSet2D &field, const ImplicitElasticityOperator2D &op)
      {
        const double dx = (field.x_max()-field.x_min())/field.cells_x();
        const double dy = (field.y_max()-field.y_min())/field.cells_y();
        std::vector<Filter::Point> points;
        for (const auto index : op.active_background_cell_indices)
          points.push_back({{field.x_min()+(index%field.cells_x()+0.5)*dx,
                             field.y_min()+(index/field.cells_x()+0.5)*dy}});
        return points;
      }
      Filter filter;
      mutable View input, output;
    };

    double dot(const Vector &a, const Vector &b)
    {
      if (a.size() != b.size()) throw std::invalid_argument("cut elasticity vector size mismatch");
      return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
    }

    Vector multiply(const Rows &rows, const Vector &x)
    {
      if (rows.size() != x.size()) throw std::invalid_argument("cut elasticity matrix size mismatch");
      Vector y(rows.size(), 0.);
      for (std::size_t i = 0; i < rows.size(); ++i)
        for (const auto &[j, value] : rows[i]) y[i] += value*x[j];
      return y;
    }

    Vector design_of(const Vector &x, std::size_t cells)
    {
      return Vector(x.begin(), x.begin()+cells);
    }

    Vector state_of(const Vector &x, std::size_t cells, double scale)
    {
      Vector u(x.begin()+cells, x.end());
      for (double &value : u) value *= scale;
      return u;
    }
  }

  ImplicitElasticitySANDResult2D optimize_implicit_elasticity_sand_2d(
    const geometry::SampledLevelSet2D &field, const ImplicitElasticitySANDOptions2D &options)
  {
    if (!Kokkos::is_initialized() || !options.material.free_interface_compliance ||
        !std::isfinite(options.density_filter_radius) || options.density_filter_radius < 0 ||
        !std::isfinite(options.minimum_density) || options.minimum_density <= 0 ||
        options.minimum_density >= options.maximum_volume_fraction ||
        !std::isfinite(options.maximum_volume_fraction) ||
        options.maximum_volume_fraction > 1 || options.maximum_iterations == 0 ||
        !std::isfinite(options.feasibility_tolerance) || options.feasibility_tolerance <= 0 ||
        !std::isfinite(options.stationarity_tolerance) || options.stationarity_tolerance <= 0)
      throw std::invalid_argument("invalid cut elasticity SAND options");
    const std::size_t cells = geometry::make_cut_cell_domain_2d(field, 12)
      .active_background_cell_indices.size();
    if (cells == 0 || cells > 128)
      throw std::invalid_argument("cut elasticity SAND supports 1 to 128 active cells");

    auto material = options.material;
    material.active_density.assign(cells, options.maximum_volume_fraction);
    const auto seed = assemble_implicit_elasticity_operator_2d(field, material, true);
    const std::size_t dofs = seed.rows.size(), variables = cells+dofs;
    if (dofs > 512 || seed.state.size() != dofs)
      throw std::invalid_argument("cut elasticity SAND supports at most 512 state DoFs");
    CutFilter filter(field, seed, options.density_filter_radius);
    ImplicitElasticitySANDResult2D result;
    result.initial_compliance = dot(seed.load, seed.state);
    for (const double value : seed.state)
      result.displacement_variable_scale = std::max(result.displacement_variable_scale, std::abs(value));

    struct Cache
    {
      Vector physical;
      ImplicitElasticityOperator2D system;
      bool valid = false;
    } cache;
    const auto assembly = [&](const Vector &design) -> const ImplicitElasticityOperator2D & {
      const auto physical = filter.apply(design);
      if (!cache.valid || physical != cache.physical)
        {
          material.active_density = physical;
          cache.system = assemble_implicit_elasticity_operator_2d(field, material);
          if (cache.system.rows.size() != dofs ||
              cache.system.cell_stiffness_derivatives.size() != cells)
            throw std::runtime_error("incomplete cut elasticity operator");
          cache.physical = physical;
          cache.valid = true;
        }
      return cache.system;
    };
    Vector initial(variables, 0.);
    std::fill(initial.begin(), initial.begin()+cells, options.maximum_volume_fraction);
    for (std::size_t i = 0; i < dofs; ++i)
      initial[cells+i] = seed.state[i]/result.displacement_variable_scale;

    optimizers::DenseEqualitySQPCallbacks callbacks;
    callbacks.objective = [&](const Vector &x) {
      const auto &system = assembly(design_of(x, cells));
      return dot(system.load, state_of(x, cells, result.displacement_variable_scale));
    };
    callbacks.objective_gradient = [&](const Vector &x) {
      const auto &system = assembly(design_of(x, cells));
      Vector gradient(variables, 0.);
      for (std::size_t i = 0; i < dofs; ++i)
        gradient[cells+i] = result.displacement_variable_scale*system.load[i];
      return gradient;
    };
    callbacks.equalities = [&](const Vector &x) {
      const auto &system = assembly(design_of(x, cells));
      auto residual = multiply(system.rows, state_of(x, cells, result.displacement_variable_scale));
      for (std::size_t i = 0; i < dofs; ++i) residual[i] -= system.load[i];
      return residual;
    };
    callbacks.equality_jacobian = [&](const Vector &x) {
      const auto &system = assembly(design_of(x, cells));
      const auto state = state_of(x, cells, result.displacement_variable_scale);
      optimizers::DenseMatrix jac(dofs, Vector(variables, 0.));
      for (std::size_t i = 0; i < dofs; ++i)
        for (const auto &[j, value] : system.rows[i])
          jac[i][cells+j] = result.displacement_variable_scale*value;
      for (std::size_t col = 0; col < cells; ++col)
        {
          Vector basis(cells, 0.);
          basis[col] = 1.;
          const auto direction = filter.apply(basis);
          for (std::size_t cell = 0; cell < cells; ++cell)
            if (direction[cell] != 0.)
              {
                const auto &block = system.cell_stiffness_derivatives[cell];
                const auto n = block.dof_indices.size();
                for (std::size_t i = 0; i < n; ++i)
                  for (std::size_t j = 0; j < n; ++j)
                    jac[block.dof_indices[i]][col] += direction[cell] *
                      block.entries[i*n+j]*state[block.dof_indices[j]];
              }
        }
      return jac;
    };
    callbacks.inequalities = [&](const Vector &x) {
      return Vector{assembly(design_of(x, cells)).design_volume_fraction-options.maximum_volume_fraction};
    };
    callbacks.inequality_jacobian = [&](const Vector &x) {
      const auto &system = assembly(design_of(x, cells));
      const auto gradient = filter.apply(system.cell_volume_gradient, true);
      Vector row(variables, 0.);
      std::copy(gradient.begin(), gradient.end(), row.begin());
      return optimizers::DenseMatrix{std::move(row)};
    };
    callbacks.restore_feasibility = [&](const Vector &current, const Vector &trial) {
      Vector restored = trial;
      const double a = assembly(design_of(current, cells)).design_volume_fraction;
      const double b = assembly(design_of(trial, cells)).design_volume_fraction;
      if (a <= options.maximum_volume_fraction && b > options.maximum_volume_fraction)
        {
          const double fraction = std::clamp((options.maximum_volume_fraction-a)/(b-a), 0., 1.);
          for (std::size_t i = 0; i < cells; ++i)
            restored[i] = current[i]+fraction*(trial[i]-current[i]);
        }
      const auto &system = assembly(design_of(restored, cells));
      auto residual = multiply(system.rows, state_of(restored, cells, result.displacement_variable_scale));
      for (std::size_t i = 0; i < dofs; ++i) residual[i] = system.load[i]-residual[i];
      const auto correction = optimizers::sparse_umfpack_solve(dofs, system.rows, residual);
      for (std::size_t i = 0; i < dofs; ++i)
        restored[cells+i] += correction[i]/result.displacement_variable_scale;
      return restored;
    };

    optimizers::DenseEqualitySQPOptions sqp;
    sqp.max_iterations = options.maximum_iterations;
    sqp.max_active_set_steps = static_cast<unsigned int>(cells+1);
    sqp.maximum_step_norm = 0.05;
    sqp.feasibility_tolerance = options.feasibility_tolerance;
    sqp.stationarity_tolerance = options.stationarity_tolerance;
    sqp.nonlinear_feasibility_allowance = 0.;
    sqp.equality_scales.assign(dofs, 1.);
    const auto jac = callbacks.equality_jacobian(initial);
    for (std::size_t i = 0; i < dofs; ++i)
      {
        double scale = 0.;
        for (const double value : jac[i]) scale = std::max(scale, std::abs(value));
        sqp.equality_scales[i] = std::max(scale, 1e-12);
      }
    sqp.inequality_scales = {1.};
    Vector lower(variables, -std::numeric_limits<double>::infinity());
    Vector upper(variables, std::numeric_limits<double>::infinity());
    std::fill(lower.begin(), lower.begin()+cells, options.minimum_density);
    std::fill(upper.begin(), upper.begin()+cells, 1.);
    const auto optimized = optimizers::minimize_dense_sand_sqp(
      std::move(initial), lower, upper, callbacks, sqp);
    result.optimizer = optimized.diagnostics;
    result.final_design_density = design_of(optimized.x, cells);
    result.final_physical_density = filter.apply(result.final_design_density);
    result.final_displacement = state_of(optimized.x, cells, result.displacement_variable_scale);
    const auto &system = assembly(result.final_design_density);
    result.final_compliance = dot(system.load, result.final_displacement);
    result.final_volume_fraction = system.design_volume_fraction;
    auto residual = multiply(system.rows, result.final_displacement);
    for (std::size_t i = 0; i < dofs; ++i)
      result.final_pde_residual_inf = std::max(result.final_pde_residual_inf,
                                               std::abs(residual[i]-system.load[i]));
    return result;
  }
}
