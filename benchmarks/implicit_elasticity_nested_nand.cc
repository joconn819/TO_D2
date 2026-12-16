#include "../Design/DensityFilterFromPoints.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Models/ImplicitElasticity2D.hpp"
#include "../Optimizers/MovingAsymptotes.hpp"

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
  template <typename View>
  void copy_in(const View &view, const std::vector<double> &values)
  {
    auto host = Kokkos::create_mirror_view(view);
    for (std::size_t i = 0; i < values.size(); ++i) host(i) = values[i];
    Kokkos::deep_copy(view, host);
  }

  template <typename View>
  std::vector<double> copy_out(const View &view)
  {
    const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), view);
    std::vector<double> values(view.extent(0));
    for (std::size_t i = 0; i < values.size(); ++i) values[i] = host(i);
    return values;
  }

  template <typename Execution>
  void run(const std::filesystem::path &output)
    {
      std::filesystem::create_directories(output);
      using namespace topd2::geometry;
      using View = Kokkos::View<double *, typename Execution::memory_space>;
      using Filter = topd2::DensityFilterFromPoints<Execution, 2>;
      constexpr std::size_t nx = 33, ny = 17;
      constexpr double h = 1.0/(ny-1);
      std::vector<double> phi;
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          phi.push_back(0.213-std::hypot(i*h-1, j*h-0.5));
      const SampledLevelSet2D field(0,2,0,1,nx,ny,std::move(phi));
      const auto domain = make_cut_cell_domain_2d(field, 12);
      const auto &active = domain.active_background_cell_indices;
      const std::size_t n = active.size();
      topd2::models::ImplicitElasticityReferenceOptions2D options;
      options.free_interface_compliance = true;
      options.ghost_penalty = 0.5;
      options.minimum_stiffness_ratio = 0.02;
      options.active_density.assign(n, 0.4);
      auto seed = topd2::models::solve_implicit_elasticity_sampled_2d(field, options);
      std::vector<typename Filter::Point> centers;
      for (const auto cell : active)
        centers.push_back(typename Filter::Point{{(cell % (nx-1)+0.5)*h, (cell / (nx-1)+0.5)*h}});
      Filter filter(centers, seed.cell_inside_areas, 0.15);
      View design("design",n), physical("physical",n), gradient("gradient",n),
           volume("volume",n), mapped_gradient("mapped_gradient",n),
           mapped_volume("mapped_volume",n), updated("updated",n);
      std::vector<double> design_values(n, 0.4);
      copy_in(design, design_values);
      const auto analyze = [&]() {
        filter.apply(design, physical);
        const auto physical_values = copy_out(physical);
        for (std::size_t i = 0; i < n; ++i)
          options.active_density[i] = std::clamp(physical_values[i], 0.0, 1.0);
        return topd2::models::solve_implicit_elasticity_sampled_2d(field, options);
      };
      auto state = analyze();
      const double initial = state.compliance;
      copy_in(gradient, state.compliance_density_gradient);
      filter.apply_transpose(gradient, mapped_gradient);
      const auto initial_gradient = copy_out(mapped_gradient);
      double max_fd_error = 0;
      for (const bool cut : {false, true})
        {
          std::size_t selected = n;
          for (std::size_t i = 0; i < n; ++i)
            if ((seed.cell_inside_areas[i] < h*h*(1-1e-8)) == cut &&
                (selected == n || std::abs(initial_gradient[i]) > std::abs(initial_gradient[selected])))
              selected = i;
          if (selected == n) throw std::runtime_error("missing derivative fixture cell");
          constexpr double epsilon = 1e-5;
          design_values[selected] += epsilon;
          copy_in(design, design_values);
          const double plus = analyze().compliance;
          design_values[selected] -= 2*epsilon;
          copy_in(design, design_values);
          const double minus = analyze().compliance;
          design_values[selected] += epsilon;
          copy_in(design, design_values);
          const double fd = (plus-minus)/(2*epsilon);
          const double error = std::abs(fd-initial_gradient[selected])/std::max(std::abs(fd),1e-12);
          max_fd_error = std::max(max_fd_error,error);
          std::cout << "cut=" << cut << " cell=" << selected << " fd=" << fd
                    << " adjoint=" << initial_gradient[selected] << " relative_error=" << error << '\n';
        }
      if (max_fd_error > 1e-4) throw std::runtime_error("cut elasticity derivative failed");
      topd2::MovingAsymptotes<Execution> mma;
      std::ofstream history(output/"history.csv");
      history << std::setprecision(17) << "iteration,compliance,volume,change,residual\n";
      for (unsigned int iteration = 0; iteration < 30; ++iteration)
        {
          state = analyze();
          copy_in(gradient, state.compliance_density_gradient);
          copy_in(volume, state.cell_volume_gradient);
          filter.apply_transpose(gradient, mapped_gradient);
          filter.apply_transpose(volume, mapped_volume);
          mma.update(design, mapped_gradient, mapped_volume, updated, 0.4, 0.05, 0.05, 1.0);
          const auto next = copy_out(updated);
          double change = 0;
          for (std::size_t i = 0; i < n; ++i)
            {
              change = std::max(change,std::abs(next[i]-design_values[i]));
              design_values[i] = next[i];
            }
          copy_in(design, design_values);
          history << iteration << ',' << state.compliance << ',' << state.design_volume_fraction
                  << ',' << change << ',' << state.relative_algebraic_residual << '\n';
          if (state.design_volume_fraction > 0.400001 || state.relative_algebraic_residual > 1e-8)
            throw std::runtime_error("cut elasticity state or volume gate failed");
        }
      state = analyze();
      std::ofstream density(output/"density.csv");
      const auto physical_values = copy_out(physical);
      density << std::setprecision(17) << "background_cell,area,design,physical\n";
      for (std::size_t i = 0; i < n; ++i)
        density << active[i] << ',' << state.cell_inside_areas[i] << ',' << design_values[i]
                << ',' << physical_values[i] << '\n';
      std::cout << std::setprecision(12) << "cells=" << n << " initial=" << initial
                << " final=" << state.compliance << " volume=" << state.design_volume_fraction
                << " residual=" << state.relative_algebraic_residual
                << " max_fd_error=" << max_fd_error << " updates=30 stop=iteration_limit\n";
      if (state.compliance >= initial || state.design_volume_fraction > 0.400001 ||
          state.relative_algebraic_residual > 1e-8)
        throw std::runtime_error("final cut elasticity gate failed");
    }
}

int main(int argc, char **argv)
{
  Kokkos::initialize();
  int status = 0;
  try
    {
      if (argc < 2 || argc > 3) throw std::invalid_argument("expected output directory and optional --cuda");
      if (argc == 3)
        {
          if (std::string(argv[2]) != "--cuda") throw std::invalid_argument("expected --cuda");
#ifdef KOKKOS_ENABLE_CUDA
          run<Kokkos::Cuda>(argv[1]);
#else
          throw std::invalid_argument("CUDA design backend is unavailable");
#endif
        }
      else run<Kokkos::DefaultHostExecutionSpace>(argv[1]);
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      status = 1;
    }
  Kokkos::finalize();
  return status;
}
