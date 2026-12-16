#include "ImplicitHeatNested2D.hpp"

#include "../Design/DensityFilterFromPoints.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Optimizers/MovingAsymptotes.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace topd2::models
{
  namespace
  {
    template <typename ExecutionSpace>
    class CutPointFilter
    {
      using View = Kokkos::View<double *, typename ExecutionSpace::memory_space>;
      using Filter = topd2::DensityFilterFromPoints<ExecutionSpace, 2>;
    public:
      CutPointFilter(const geometry::SampledLevelSet2D &level_set,
                     const ImplicitHeatCircleResult2D &geometry,
                     const double radius)
        : filter(make_centers(level_set, geometry), geometry.cell_inside_areas,
                 radius)
        , input("nested_cut_heat_filter_input", geometry.active_cells)
        , output("nested_cut_heat_filter_output", geometry.active_cells)
      {}

      std::vector<double> apply(const std::vector<double> &values) const
      {
        copy_to_view(values, input);
        filter.apply(input, output);
        return extract(output, values.size());
      }

      std::vector<double> apply_transpose(
        const std::vector<double> &gradient) const
      {
        copy_to_view(gradient, input);
        filter.apply_transpose(input, output);
        return extract(output, gradient.size());
      }

    private:
      static std::vector<typename Filter::Point> make_centers(
        const geometry::SampledLevelSet2D &level_set,
        const ImplicitHeatCircleResult2D &geometry)
      {
        std::vector<typename Filter::Point> centers;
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
            centers.push_back(typename Filter::Point{{
              level_set.x_min() + (static_cast<double>(i) + 0.5) * dx,
              level_set.y_min() + (static_cast<double>(j) + 0.5) * dy}});
          }
        return centers;
      }

      static void copy_to_view(const std::vector<double> &values, const View &view)
      {
        if (values.size() != view.extent(0))
          throw std::invalid_argument("nested cut-heat filter size mismatch");
        auto host = Kokkos::create_mirror_view(view);
        for (std::size_t i = 0; i < values.size(); ++i) host(i) = values[i];
        Kokkos::deep_copy(view, host);
      }

      static std::vector<double> extract(const View &view,
                                         const std::size_t size)
      {
        std::vector<double> values(size);
        const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), view);
        for (std::size_t i = 0; i < size; ++i) values[i] = host(i);
        return values;
      }

      Filter filter;
      mutable View input;
      mutable View output;
    };

    double dot(const std::vector<double> &left,
               const std::vector<double> &right)
    {
      if (left.size() != right.size())
        throw std::invalid_argument("nested cut-heat dot size mismatch");
      double result = 0.0;
      for (std::size_t i = 0; i < left.size(); ++i)
        result += left[i] * right[i];
      return result;
    }

    template <typename View>
    void copy_to_view(const std::vector<double> &values, const View &view)
    {
      if (values.size() != view.extent(0))
        throw std::invalid_argument("nested cut-heat view size mismatch");
      auto host = Kokkos::create_mirror_view(view);
      for (std::size_t i = 0; i < values.size(); ++i) host(i) = values[i];
      Kokkos::deep_copy(view, host);
    }

    template <typename View>
    std::vector<double> copy_from_view(const View &view)
    {
      std::vector<double> values(view.extent(0));
      const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), view);
      for (std::size_t i = 0; i < values.size(); ++i) values[i] = host(i);
      return values;
    }
  }

  template <typename ExecutionSpace>
  ImplicitHeatNestedResult2D optimize_implicit_heat_nested_impl(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatNestedOptions2D &options)
  {
    using View = Kokkos::View<double *, typename ExecutionSpace::memory_space>;
    if (!Kokkos::is_initialized())
      throw std::runtime_error(
        "Kokkos must be initialized before nested cut-heat optimization");
    if (!(std::isfinite(options.density_filter_radius) &&
          options.density_filter_radius >= 0.0 &&
          std::isfinite(options.maximum_volume_fraction) &&
          options.maximum_volume_fraction > options.density.minimum_density &&
          options.maximum_volume_fraction <= 1.0 &&
          std::isfinite(options.move_limit) && options.move_limit > 0.0 &&
          options.move_limit <= 1.0 &&
          std::isfinite(options.design_change_tolerance) &&
          options.design_change_tolerance >= 0.0 &&
          options.stable_updates > 0 && options.maximum_iterations > 0))
      throw std::invalid_argument("invalid nested cut-heat options");

    ImplicitHeatNestedResult2D result;
    const auto descriptor =
      topd2::geometry::make_cut_cell_domain_2d(level_set, 12);
    const std::size_t cells = descriptor.active_background_cell_indices.size();
    if (cells == 0 || cells > 16384)
      throw std::invalid_argument(
        "nested cut heat supports between 1 and 16384 active cells");
    std::vector<double> initial_design = options.initial_design_density;
    if (initial_design.empty())
      initial_design.assign(cells, options.maximum_volume_fraction);
    if (initial_design.size() != cells ||
        std::any_of(initial_design.begin(), initial_design.end(),
          [&options](const double value) {
            return !std::isfinite(value) ||
              value < options.density.minimum_density || value > 1.0;
          }))
      throw std::invalid_argument(
        "nested cut-heat initial design must contain one finite bounded value per active cell");

    const auto geometry_analysis = solve_implicit_heat_density_2d(
      level_set, initial_design, options.density);
    if (geometry_analysis.active_background_cell_indices !=
        descriptor.active_background_cell_indices ||
        geometry_analysis.cell_inside_areas.size() != cells ||
        geometry_analysis.compliance_density_gradient.size() != cells ||
        geometry_analysis.cell_volume_gradient.size() != cells)
      throw std::runtime_error(
        "nested cut-heat seed analysis returned inconsistent cell data");

    const CutPointFilter<ExecutionSpace> filter(level_set, geometry_analysis,
                                options.density_filter_radius);
    std::vector<double> initial_physical_density = filter.apply(initial_design);
    for (double &density : initial_physical_density)
      {
        if (density < options.density.minimum_density &&
            options.density.minimum_density - density <= 1e-12)
          density = options.density.minimum_density;
        if (density > 1.0 && density - 1.0 <= 1e-12)
          density = 1.0;
      }
    result.initial_analysis = solve_implicit_heat_density_2d(
      level_set, initial_physical_density, options.density);
    if (result.initial_analysis.active_background_cell_indices !=
          descriptor.active_background_cell_indices ||
        result.initial_analysis.cell_inside_areas !=
          geometry_analysis.cell_inside_areas)
      throw std::runtime_error(
        "nested cut-heat filtered seed analysis changed its active cell map");
    View design("nested_cut_heat_design", cells);
    View objective_gradient("nested_cut_heat_objective_gradient", cells);
    View volume_gradient("nested_cut_heat_volume_gradient", cells);
    View updated("nested_cut_heat_updated_design", cells);
    copy_to_view(initial_design, design);
    topd2::MovingAsymptotes<ExecutionSpace> mma;
    std::vector<double> current_design = initial_design;
    for (unsigned int iteration = 0;
         iteration < options.maximum_iterations; ++iteration)
      {
        std::vector<double> physical_density = filter.apply(current_design);
        // Row weights are normalized in floating point; remove only roundoff
        // excursions so the PDE density validator sees the declared bounds.
        for (double &density : physical_density)
          {
            if (density < options.density.minimum_density &&
                options.density.minimum_density - density <= 1e-12)
              density = options.density.minimum_density;
            if (density > 1.0 && density - 1.0 <= 1e-12)
              density = 1.0;
          }
        const auto analysis = iteration == 0 ? result.initial_analysis :
          solve_implicit_heat_density_2d(
            level_set, physical_density, options.density);
        const std::vector<double> design_gradient =
          filter.apply_transpose(analysis.compliance_density_gradient);
        const std::vector<double> design_volume_gradient =
          filter.apply_transpose(analysis.cell_volume_gradient);
        if (analysis.active_background_cell_indices !=
              result.initial_analysis.active_background_cell_indices ||
            analysis.cell_inside_areas !=
              result.initial_analysis.cell_inside_areas ||
            design_gradient.size() != cells ||
            design_volume_gradient.size() != cells)
          throw std::runtime_error(
            "nested cut-heat state changed its active cell map");

        // This identity must hold because density filtering and cut-volume
        // assembly are linear in the design; MMA uses it as its current
        // constraint value when building the separable subproblem.
        const double linearized_volume =
          dot(design_volume_gradient, current_design);
        const double volume_error = std::abs(
          linearized_volume - analysis.design_volume_fraction);
        if (volume_error > 2e-10 *
              std::max(1.0, std::abs(analysis.design_volume_fraction)))
          throw std::runtime_error(
            "nested cut-heat filter volume chain rule is inconsistent");

        copy_to_view(design_gradient, objective_gradient);
        copy_to_view(design_volume_gradient, volume_gradient);
        mma.update(design, objective_gradient, volume_gradient, updated,
                   options.maximum_volume_fraction,
                   options.move_limit,
                   options.density.minimum_density, 1.0);
        const std::vector<double> candidate = copy_from_view(updated);
        double maximum_change = 0.0;
        for (std::size_t i = 0; i < cells; ++i)
          maximum_change = std::max(
            maximum_change, std::abs(candidate[i] - current_design[i]));

        result.history.push_back({iteration,
                                  analysis.thermal_compliance,
                                  analysis.design_volume_fraction,
                                  maximum_change,
                                  analysis.cg_iterations,
                                  analysis.relative_algebraic_residual,
                                  analysis.relative_heat_balance});
        current_design = candidate;
        copy_to_view(current_design, design);
        if (maximum_change <= options.design_change_tolerance)
          ++result.stable_update_count;
        else
          result.stable_update_count = 0;
        if (result.stable_update_count >= options.stable_updates)
          {
            result.stop_reason = "design_change_tolerance";
            break;
          }
      }

    if (result.stop_reason.empty())
      result.stop_reason = "maximum_iterations";
    result.final_design_density = current_design;
    result.final_physical_density = filter.apply(current_design);
    for (double &density : result.final_physical_density)
      {
        if (density < options.density.minimum_density &&
            options.density.minimum_density - density <= 1e-12)
          density = options.density.minimum_density;
        if (density > 1.0 && density - 1.0 <= 1e-12)
          density = 1.0;
      }
    result.final_analysis = solve_implicit_heat_density_2d(
      level_set, result.final_physical_density, options.density);
    return result;
  }

  ImplicitHeatNestedResult2D optimize_implicit_heat_nested_2d(
    const geometry::SampledLevelSet2D &level_set,
    const ImplicitHeatNestedOptions2D &options)
  {
    if (options.cuda_design_backend)
      {
#ifdef KOKKOS_ENABLE_CUDA
        return optimize_implicit_heat_nested_impl<Kokkos::Cuda>(level_set, options);
#else
        throw std::invalid_argument("CUDA cut-heat design backend is unavailable");
#endif
      }
    return optimize_implicit_heat_nested_impl<Kokkos::DefaultHostExecutionSpace>(
      level_set, options);
  }
}
