#include "../Models/ImplicitElasticitySAND2D.hpp"
#include "conformal_cut_elasticity.hpp"
#include <Kokkos_Core.hpp>
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Design/DensityFilterFromPoints.hpp"
#include "../Optimizers/MovingAsymptotes.hpp"
#include <algorithm>
#include <cmath>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>

int main(int argc, char **argv)
{
  Kokkos::initialize();
  int status = 0;
  try
    {
      if (argc < 2 || argc > 3) throw std::invalid_argument("expected output directory and optional x-cell count");
      const std::filesystem::path output(argv[1]);
      std::filesystem::create_directories(output);
      const std::size_t nx = argc == 3 ? std::stoul(argv[2])+1 : 13;
      if (nx != 13 && nx != 17) throw std::invalid_argument("supported x-cell counts are 12 and 16");
      const std::size_t ny = (nx-1)/2+1;
      const double spacing = 2./(nx-1);
      std::vector<double> phi;
      for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          phi.push_back(0.213-std::hypot(i*spacing-1., j*spacing-0.5));
      const topd2::geometry::SampledLevelSet2D field(0,2,0,1,nx,ny,std::move(phi));
      const auto domain = topd2::geometry::make_cut_cell_domain_2d(field,12);
      topd2::models::ImplicitElasticitySANDOptions2D options;
      options.material.free_interface_compliance = true;
      options.material.ghost_penalty = 0.5;
      options.material.minimum_stiffness_ratio = 0.02;
      options.maximum_iterations = 4;
      auto material = options.material;
      const std::size_t cells = domain.active_background_cell_indices.size();
      material.active_density.resize(cells);
      for (std::size_t i = 0; i < cells; ++i)
        material.active_density[i] = 0.35+0.1*std::sin(0.7*i);
      const auto base = topd2::models::assemble_implicit_elasticity_operator_2d(field,material,true);
      std::vector<double> direction(cells);
      for (std::size_t i = 0; i < cells; ++i) direction[i] = std::cos(0.9*i);
      const auto energy = [&](const auto &op) {
        double value = 0.;
        for (std::size_t i = 0; i < base.state.size(); ++i)
          for (const auto &[j, entry] : op.rows[i])
            value += base.state[i]*entry*base.state[j];
        return value;
      };
      constexpr double epsilon = 1e-4;
      auto plus = material, minus = material;
      for (std::size_t i = 0; i < cells; ++i)
        {
          plus.active_density[i] += epsilon*direction[i];
          minus.active_density[i] -= epsilon*direction[i];
        }
      const auto a = topd2::models::assemble_implicit_elasticity_operator_2d(field,plus);
      const auto b = topd2::models::assemble_implicit_elasticity_operator_2d(field,minus);
      const double fd = (energy(a)-energy(b))/(2*epsilon);
      double analytic = 0.;
      for (std::size_t cell = 0; cell < cells; ++cell)
        {
          const auto &block = base.cell_stiffness_derivatives[cell];
          const auto n = block.dof_indices.size();
          for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
              analytic += direction[cell]*base.state[block.dof_indices[i]]*
                block.entries[i*n+j]*base.state[block.dof_indices[j]];
        }
      const double derivative_error = std::abs(fd-analytic)/std::max(1.,std::abs(analytic));
      std::cerr << "operator fd=" << fd << " analytic=" << analytic << " error=" << derivative_error << "\n";
      if (derivative_error > 1e-5) throw std::runtime_error("operator derivative failed");
      // Match the SAND geometry, physical filter, material and initial design.
      using Host = Kokkos::DefaultHostExecutionSpace;
      using Filter = topd2::DensityFilterFromPoints<Host, 2>;
      using View = Kokkos::View<double *, typename Host::memory_space>;
      std::vector<Filter::Point> centers;
      for (const auto index : domain.active_background_cell_indices)
        centers.push_back({{(index%(nx-1)+0.5)*spacing, (index/(nx-1)+0.5)*spacing}});
      material.active_density.assign(cells, 0.4);
      auto nand_state = topd2::models::solve_implicit_elasticity_sampled_2d(field,material);
      Filter filter(centers,nand_state.cell_inside_areas,options.density_filter_radius);
      View design("design",cells), physical("physical",cells), gradient("gradient",cells),
           volume("volume",cells), mapped_gradient("mapped_gradient",cells),
           mapped_volume("mapped_volume",cells), updated("updated",cells);
      for (std::size_t i = 0; i < cells; ++i) design(i) = 0.4;
      topd2::MovingAsymptotes<Host> mma;
      std::ofstream nand_history(output/"nand-history.csv");
      nand_history << std::setprecision(17) << "iteration,compliance,volume\n";
      const auto nand_start = std::chrono::steady_clock::now();
      for (unsigned int iteration = 0; iteration <= options.maximum_iterations; ++iteration)
        {
          filter.apply(design,physical);
          for (std::size_t i = 0; i < cells; ++i) material.active_density[i] = physical(i);
          nand_state = topd2::models::solve_implicit_elasticity_sampled_2d(field,material);
          nand_history << iteration << ',' << nand_state.compliance << ','
                       << nand_state.design_volume_fraction << '\n';
          if (iteration == options.maximum_iterations) break;
          for (std::size_t i = 0; i < cells; ++i)
            {
              gradient(i) = nand_state.compliance_density_gradient[i];
              volume(i) = nand_state.cell_volume_gradient[i];
            }
          filter.apply_transpose(gradient,mapped_gradient);
          filter.apply_transpose(volume,mapped_volume);
          mma.update(design,mapped_gradient,mapped_volume,updated,0.4,0.05,0.05,1.0);
          Kokkos::deep_copy(design,updated);
        }
      const double nand_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-nand_start).count();
      const auto sand_start = std::chrono::steady_clock::now();
      const auto sand = topd2::models::optimize_implicit_elasticity_sand_2d(field,options);
      const double sand_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-sand_start).count();
      material.active_density = sand.final_physical_density;
      const auto independent = topd2::models::assemble_implicit_elasticity_operator_2d(field,material,true);
      const double reanalysis = std::inner_product(independent.load.begin(),independent.load.end(),
                                                 independent.state.begin(),0.);
      const double gap = std::abs(reanalysis-sand.final_compliance)/std::max(1.,std::abs(reanalysis));
      if (nand_state.design_volume_fraction > 0.4000001 ||
          nand_state.compliance >= sand.initial_compliance ||
          sand.final_pde_residual_inf > 1e-7 || sand.final_volume_fraction > .4000001 ||
          gap > 1e-7 || sand.final_compliance >= sand.initial_compliance)
        throw std::runtime_error("cut elasticity SAND checks failed");
      std::vector<double> nand_density(cells);
      // The physical view retains the final NAND field.
      for (std::size_t i = 0; i < cells; ++i) nand_density[i] = physical(i);
      std::ofstream conformal(output/"conformal.csv");
      conformal << std::setprecision(17)
                << "level,cells,dofs,nand_compliance,sand_compliance,max_relative_residual\n";
      double previous_nand = 0., previous_sand = 0.;
      for (unsigned int level = 0; level <= 3; ++level)
        {
          const auto a = solve_conformal_cut_elasticity(
            field,domain.active_background_cell_indices,nand_density,level);
          const auto b = solve_conformal_cut_elasticity(
            field,domain.active_background_cell_indices,sand.final_physical_density,level);
          if (a.compliance+1e-8 < previous_nand || b.compliance+1e-8 < previous_sand)
            throw std::runtime_error("nested conformal compliance decreased");
          previous_nand = a.compliance;
          previous_sand = b.compliance;
          conformal << level << ',' << a.cells << ',' << a.dofs << ',' << a.compliance
                    << ',' << b.compliance << ',' << std::max(a.relative_free_residual,b.relative_free_residual) << '\n';
        }
      std::ofstream out(output/"summary.json");
      out << std::setprecision(17) << "{\n  \"active_cells\": " << cells
          << ",\n  \"x_cells\": " << nx-1
          << ",\n  \"nand_seconds\": " << nand_seconds
          << ",\n  \"sand_seconds\": " << sand_seconds
          << ",\n  \"sand_qp_solves\": " << sand.optimizer.qp_solves
          << ",\n  \"sand_state_restorations\": " << sand.optimizer.equality_restoration_calls
          << ",\n  \"dofs\": " << base.state.size()
          << ",\n  \"operator_derivative_relative_error\": " << derivative_error
          << ",\n  \"nand_compliance\": " << nand_state.compliance
          << ",\n  \"nand_volume\": " << nand_state.design_volume_fraction
          << ",\n  \"initial_compliance\": " << sand.initial_compliance
          << ",\n  \"final_compliance\": " << sand.final_compliance
          << ",\n  \"reanalysis_compliance\": " << reanalysis
          << ",\n  \"relative_reanalysis_gap\": " << gap
          << ",\n  \"pde_residual_inf\": " << sand.final_pde_residual_inf
          << ",\n  \"volume_fraction\": " << sand.final_volume_fraction
          << ",\n  \"projected_stationarity\": " << sand.optimizer.projected_stationarity
          << ",\n  \"iterations\": " << sand.optimizer.iterations
          << ",\n  \"stop_reason\": \"" << sand.optimizer.stop_reason << "\",\n"
          << "  \"converged\": " << (sand.optimizer.converged ? "true" : "false") << "\n}\n";
      std::ofstream density(output/"density.csv");
      density << std::setprecision(17) << "background_cell,design,physical\n";
      for (std::size_t i = 0; i < cells; ++i)
        density << base.active_background_cell_indices[i] << ',' << sand.final_design_density[i]
                << ',' << sand.final_physical_density[i] << '\n';
      std::ofstream history(output/"history.csv");
      history << std::setprecision(17) << "iteration,objective,stationarity\n";
      for (const auto &row : sand.optimizer.iteration_trace)
        history << row.iteration << ',' << row.objective << ',' << row.projected_stationarity << '\n';
      std::cout << "derivative_error=" << derivative_error << " initial=" << sand.initial_compliance
                << " final=" << sand.final_compliance << " residual=" << sand.final_pde_residual_inf
                << " stationarity=" << sand.optimizer.projected_stationarity << '\n';
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      status = 1;
    }
  Kokkos::finalize();
  return status;
}
