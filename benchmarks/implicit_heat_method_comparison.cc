#include "../Geometry/SampledLevelSet2D.hpp"
#include "../Models/ConformalSampledHeat2D.hpp"
#include "../Models/ImplicitHeatNested2D.hpp"
#include "../Models/ImplicitHeatSAND2D.hpp"

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc, char **argv)
{
  Kokkos::initialize();
  int status = 0;
  try
    {
      if (argc != 2) throw std::invalid_argument("expected output directory");
      const std::filesystem::path output(argv[1]);
      std::filesystem::create_directories(output);
      std::cout << std::setprecision(12);
      for (const auto dimensions : {std::pair<unsigned int,unsigned int>{17,15}, {25,22}})
        {
          const auto [nx, ny] = dimensions;
          std::vector<double> phi;
          for (unsigned int j = 0; j < ny; ++j)
            for (unsigned int i = 0; i < nx; ++i)
              {
                const double x = -1.2+2.5*i/(nx-1), y = -1.1+2.2*j/(ny-1);
                phi.push_back(std::hypot((x-0.12)/0.72, (y+0.08)/0.43)-1);
              }
          const topd2::geometry::SampledLevelSet2D field(-1.2,1.3,-1.1,1.1,nx,ny,std::move(phi));
          topd2::models::ImplicitHeatNestedOptions2D nand_options;
          nand_options.density.minimum_density = 0.05;
          nand_options.density.minimum_conductivity_ratio = 0.02;
          nand_options.density_filter_radius = 0.25;
          nand_options.maximum_iterations = 12;
          topd2::models::ImplicitHeatSANDOptions2D sand_options;
          sand_options.density = nand_options.density;
          sand_options.density_filter_radius = nand_options.density_filter_radius;
          sand_options.maximum_iterations = 12;
          const auto nand = topd2::models::optimize_implicit_heat_nested_2d(field, nand_options);
          const auto sand = topd2::models::optimize_implicit_heat_sand_2d(field, sand_options);
          double state_gap = 0;
          for (std::size_t i = 0; i < sand.final_temperature.size(); ++i)
            state_gap = std::max(state_gap, std::abs(
              sand.final_temperature[i]-sand.final_analysis.state_solution[i]));
          std::cout << "grid=" << nx << 'x' << ny << " cells=" << nand.final_analysis.active_cells
                    << " dofs=" << nand.final_analysis.degrees_of_freedom
                    << " initial=" << nand.initial_analysis.thermal_compliance
                    << " sand_initial=" << sand.initial_analysis.thermal_compliance
                    << " nand=" << nand.final_analysis.thermal_compliance
                    << " sand=" << sand.final_analysis.thermal_compliance
                    << " nand_volume=" << nand.final_analysis.design_volume_fraction
                    << " sand_volume=" << sand.final_volume_fraction
                    << " sand_pde=" << sand.final_pde_residual_inf
                    << " state_gap=" << state_gap
                    << " sand_stationarity=" << sand.optimizer.projected_stationarity
                    << " sand_kkt=" << sand.optimizer.maximum_kkt_dimension
                    << " sand_qp_seconds=" << sand.optimizer.qp_solve_seconds
                    << " sand_stop=" << sand.optimizer.stop_reason
                    << " nand_stop=" << nand.stop_reason << '\n';
          if (std::abs(nand.initial_analysis.thermal_compliance-sand.initial_analysis.thermal_compliance) > 1e-8 ||
              sand.final_volume_fraction > 0.400001 || nand.final_analysis.design_volume_fraction > 0.400001 ||
              sand.final_pde_residual_inf > 1e-7 || state_gap > 1e-5 ||
              sand.final_analysis.thermal_compliance >= sand.initial_analysis.thermal_compliance ||
              nand.final_analysis.thermal_compliance >= nand.initial_analysis.thermal_compliance)
            throw std::runtime_error("matched cut heat feasibility or response gate failed");
          const std::string prefix = std::to_string(nx)+"x"+std::to_string(ny);
          std::ofstream density(output/(prefix+"-density.csv"));
          density << std::setprecision(17) << "background_cell,area,nand_design,nand_physical,sand_design,sand_physical\n";
          for (std::size_t i = 0; i < nand.final_design_density.size(); ++i)
            density << nand.final_analysis.active_background_cell_indices[i] << ','
                    << nand.final_analysis.cell_inside_areas[i] << ','
                    << nand.final_design_density[i] << ',' << nand.final_physical_density[i] << ','
                    << sand.final_design_density[i] << ',' << sand.final_physical_density[i] << '\n';
          std::ofstream history(output/(prefix+"-history.csv"));
          history << std::setprecision(17) << "method,iteration,compliance,volume,stationarity\n";
          for (const auto &row : nand.history)
            history << "NAND," << row.iteration << ',' << row.compliance << ',' << row.volume_fraction << ",\n";
          for (const auto &row : sand.optimizer.iteration_trace)
            history << "SAND," << row.iteration << ',' << row.objective << ",," << row.projected_stationarity << '\n';
          for (unsigned int level : {2u,3u,4u,5u})
            {
              const auto a = topd2::models::solve_conformal_sampled_heat_2d(
                field, nand.final_physical_density, 0.05, 0.02, 3, level);
              const auto b = topd2::models::solve_conformal_sampled_heat_2d(
                field, sand.final_physical_density, 0.05, 0.02, 3, level);
              std::cout << "grid=" << prefix << " conformal_level=" << level
                        << " dofs=" << a.degrees_of_freedom
                        << " nand=" << a.compliance << " sand=" << b.compliance
                        << " nand_balance=" << a.relative_heat_balance
                        << " sand_balance=" << b.relative_heat_balance << '\n';
            }
        }
    }
  catch (const std::exception &error)
    {
      std::cerr << error.what() << '\n';
      status = 1;
    }
  Kokkos::finalize();
  return status;
}
