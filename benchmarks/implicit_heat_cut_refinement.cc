#include "../Geometry/CutCellDomain2D.hpp"
#include "../Geometry/SampledLevelSet2D.hpp"
#include "../Models/ImplicitHeat2D.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
  std::vector<std::vector<double>> read_csv_grid(const std::string &path)
  {
    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("cannot open CSV grid: " + path);
    std::vector<std::vector<double>> rows;
    std::string line;
    while (std::getline(input, line))
      {
        if (line.empty())
          throw std::runtime_error("CSV grid contains an empty row");
        std::vector<double> row;
        std::size_t begin = 0;
        while (begin <= line.size())
          {
            const std::size_t end = line.find(',', begin);
            const std::string token = line.substr(
              begin, end == std::string::npos ? std::string::npos : end - begin);
            std::size_t consumed = 0;
            const double value = std::stod(token, &consumed);
            if (consumed != token.size() || !std::isfinite(value))
              throw std::runtime_error("CSV grid contains a non-finite value");
            row.push_back(value);
            if (end == std::string::npos)
              break;
            begin = end + 1;
          }
        if (!rows.empty() && row.size() != rows.front().size())
          throw std::runtime_error("CSV grid rows have inconsistent widths");
        rows.push_back(std::move(row));
      }
    return rows;
  }

  std::vector<double> read_density(const std::string &path,
                                   std::vector<std::size_t> &background_cells)
  {
    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("cannot open active density CSV: " + path);
    std::string line;
    if (!std::getline(input, line) ||
        line != "active_index,background_cell,inside_area,design_density,physical_density")
      throw std::runtime_error("active density CSV has an unsupported header");
    std::vector<double> density;
    std::size_t expected = 0;
    while (std::getline(input, line))
      {
        std::vector<std::string> fields;
        std::size_t begin = 0;
        while (begin <= line.size())
          {
            const std::size_t end = line.find(',', begin);
            fields.push_back(line.substr(
              begin, end == std::string::npos ? std::string::npos : end - begin));
            if (end == std::string::npos)
              break;
            begin = end + 1;
          }
        if (fields.size() != 5 || std::stoull(fields[0]) != expected)
          throw std::runtime_error("active density CSV has malformed row ordering");
        background_cells.push_back(std::stoull(fields[1]));
        const double value = std::stod(fields[4]);
        if (!std::isfinite(value) || value < 0.0 || value > 1.0)
          throw std::runtime_error("physical density must be finite and in [0,1]");
        density.push_back(value);
        ++expected;
      }
    if (density.empty())
      throw std::runtime_error("active density CSV is empty");
    return density;
  }

  topd2::geometry::SampledLevelSet2D refine_level_set(
    const topd2::geometry::SampledLevelSet2D &coarse,
    const std::size_t scale)
  {
    const std::size_t nx = coarse.cells_x() * scale + 1;
    const std::size_t ny = coarse.cells_y() * scale + 1;
    std::vector<double> samples(nx * ny);
    const double dx = (coarse.x_max() - coarse.x_min()) /
                      static_cast<double>(nx - 1);
    const double dy = (coarse.y_max() - coarse.y_min()) /
                      static_cast<double>(ny - 1);
    for (std::size_t j = 0; j < ny; ++j)
      for (std::size_t i = 0; i < nx; ++i)
        samples[j * nx + i] = coarse.signed_distance(
          {coarse.x_min() + static_cast<double>(i) * dx,
           coarse.y_min() + static_cast<double>(j) * dy});
    return {coarse.x_min(), coarse.x_max(), coarse.y_min(), coarse.y_max(),
            nx, ny, std::move(samples)};
  }

  std::vector<double> prolong_density(
    const topd2::geometry::CutCellDomain2D &coarse_domain,
    const std::vector<double> &coarse_density,
    const topd2::geometry::CutCellDomain2D &fine_domain,
    const std::size_t scale)
  {
    std::vector<double> result;
    result.reserve(fine_domain.active_background_cell_indices.size());
    for (const std::size_t fine_background :
         fine_domain.active_background_cell_indices)
      {
        const std::size_t fine_i = fine_background % fine_domain.cells_x;
        const std::size_t fine_j = fine_background / fine_domain.cells_x;
        const std::size_t coarse_i = fine_i / scale;
        const std::size_t coarse_j = fine_j / scale;
        const std::size_t coarse_background =
          coarse_j * coarse_domain.cells_x + coarse_i;
        const std::size_t coarse_active =
          coarse_domain.active_index_by_background_cell[coarse_background];
        if (coarse_active == std::numeric_limits<std::size_t>::max())
          throw std::runtime_error(
            "active refined child maps to an inactive parent background cell");
        result.push_back(coarse_density[coarse_active]);
      }
    return result;
  }

  double rms(const std::vector<double> &left, const std::vector<double> &right)
  {
    if (left.size() != right.size() || left.empty())
      throw std::runtime_error("state sample vectors have inconsistent sizes");
    double sum = 0.0;
    for (std::size_t i = 0; i < left.size(); ++i)
      {
        if (!std::isfinite(left[i]) || !std::isfinite(right[i]))
          throw std::runtime_error("state sample is non-finite");
        const double difference = left[i] - right[i];
        sum += difference * difference;
      }
    return std::sqrt(sum / static_cast<double>(left.size()));
  }
}

int main(int argc, char **argv)
{
  try
    {
      if (argc != 3)
        throw std::invalid_argument(
          "usage: implicit_heat_cut_refinement ARCHIVE_DIR OUTPUT.csv");
      const std::string archive = argv[1];
      std::ifstream case_input(archive + "/case.json");
      if (!case_input)
        throw std::runtime_error("cannot open pilot case.json");
      boost::property_tree::ptree config;
      boost::property_tree::read_json(case_input, config);
      const auto &nodes = config.get_child("grid_nodes");
      if (nodes.size() != 2)
        throw std::runtime_error("pilot case must specify two grid dimensions");
      auto node = nodes.begin();
      const std::size_t nx = node++->second.get_value<std::size_t>();
      const std::size_t ny = node->second.get_value<std::size_t>();
      const auto &bounds = config.get_child("bounds");
      auto bound = bounds.begin();
      const double x_min = bound++->second.get_value<double>();
      const double x_max = bound++->second.get_value<double>();
      const double y_min = bound++->second.get_value<double>();
      const double y_max = bound->second.get_value<double>();
      const auto level_rows = read_csv_grid(archive + "/level-set.csv");
      if (level_rows.size() != ny)
        throw std::runtime_error("level-set row count does not match pilot case");
      std::vector<double> samples;
      for (const auto &row : level_rows)
        {
          if (row.size() != nx)
            throw std::runtime_error("level-set width does not match pilot case");
          samples.insert(samples.end(), row.begin(), row.end());
        }
      topd2::geometry::SampledLevelSet2D base_level_set(
        x_min, x_max, y_min, y_max, nx, ny, std::move(samples));
      std::vector<std::size_t> saved_background;
      const auto base_density = read_density(
        archive + "/final-active-density.csv", saved_background);
      const auto base_domain = topd2::geometry::make_cut_cell_domain_2d(
        base_level_set, 12);
      if (saved_background != base_domain.active_background_cell_indices ||
          base_density.size() != base_domain.active_background_cell_indices.size())
        throw std::runtime_error(
          "archived density map does not match the reconstructed base domain");

      topd2::models::ImplicitHeatDensityOptions2D options;
      options.minimum_density = config.get<double>("minimum_density");
      options.minimum_conductivity_ratio =
        config.get<double>("minimum_conductivity_ratio");
      options.simp_exponent = config.get<double>("simp_exponent");
      options.source = config.get<double>("source");
      options.nitsche_penalty = config.get<double>("nitsche_penalty");
      options.ghost_penalty = config.get<double>("ghost_penalty");

      constexpr double pi = 3.14159265358979323846;
      std::vector<dealii::Point<2>> sample_points;
      const auto &center = config.get_child("ellipse_center");
      auto center_entry = center.begin();
      const double cx = center_entry++->second.get_value<double>();
      const double cy = center_entry->second.get_value<double>();
      const auto &axes = config.get_child("ellipse_semiaxes");
      auto axis_entry = axes.begin();
      const double a = axis_entry++->second.get_value<double>();
      const double b = axis_entry->second.get_value<double>();
      for (unsigned int radial = 1; radial <= 8; ++radial)
        for (unsigned int angular = 0; angular < 16; ++angular)
          {
            const double radius = 0.1 * radial;
            const double theta = 2.0 * pi * angular / 16.0;
            sample_points.emplace_back(cx + a * radius * std::cos(theta),
                                       cy + b * radius * std::sin(theta));
          }

      std::ofstream output(argv[2]);
      if (!output)
        throw std::runtime_error("cannot open output CSV");
      output << std::setprecision(17)
             << "refinement_level,grid_nodes_x,grid_nodes_y,active_cells,"
                "intersected_cells,dofs,inside_area,design_volume_fraction,"
                "compliance,relative_residual,heat_balance,"
                "minimum_intersected_volume_fraction,state_rms_vs_base,"
                "state_rms_vs_previous,compliance_relative_vs_base,"
                "compliance_relative_vs_previous\n";

      std::vector<double> base_samples, previous_samples;
      double base_compliance = 0.0, previous_compliance = 0.0;
      for (const std::size_t level : {0u, 1u, 2u, 3u})
        {
          const std::size_t scale = std::size_t{1} << level;
          auto level_set = level == 0 ? base_level_set :
            refine_level_set(base_level_set, scale);
          const auto domain = level == 0 ? base_domain :
            topd2::geometry::make_cut_cell_domain_2d(level_set, 12);
          const auto density = level == 0 ? base_density :
            prolong_density(base_domain, base_density, domain, scale);
          const auto result = topd2::models::solve_implicit_heat_density_2d(
            level_set, density, options);
          const auto state_samples =
            topd2::models::sample_implicit_heat_density_state_2d(
              level_set, result, sample_points);
          if (level == 0)
            {
              base_samples = state_samples;
              base_compliance = result.thermal_compliance;
            }
          const double base_rms = rms(base_samples, state_samples);
          const double previous_rms = level == 0 ? 0.0 :
            rms(previous_samples, state_samples);
          const double base_compliance_gap =
            std::abs(result.thermal_compliance - base_compliance) /
            std::max(std::abs(base_compliance), 1e-30);
          const double previous_compliance_gap = level == 0 ? 0.0 :
            std::abs(result.thermal_compliance - previous_compliance) /
            std::max(std::abs(previous_compliance), 1e-30);
          output << level << ',' << level_set.nx() << ',' << level_set.ny() << ','
                 << result.active_cells << ',' << result.intersected_cells << ','
                 << result.degrees_of_freedom << ',' << result.inside_area << ','
                 << result.design_volume_fraction << ','
                 << result.thermal_compliance << ','
                 << result.relative_algebraic_residual << ','
                 << result.relative_heat_balance << ','
                 << result.minimum_intersected_volume_fraction << ','
                 << base_rms << ',' << previous_rms << ','
                 << base_compliance_gap << ',' << previous_compliance_gap << '\n';
          std::cout << "level=" << level << " grid=" << level_set.nx() << 'x'
                    << level_set.ny() << " active=" << result.active_cells
                    << " dofs=" << result.degrees_of_freedom
                    << " area=" << result.inside_area
                    << " volume=" << result.design_volume_fraction
                    << " compliance=" << result.thermal_compliance
                    << " residual=" << result.relative_algebraic_residual
                    << " heat_balance=" << result.relative_heat_balance
                    << " rms_vs_base=" << base_rms
                    << " rms_vs_previous=" << previous_rms << '\n';
          previous_samples = state_samples;
          previous_compliance = result.thermal_compliance;
        }
      if (!output)
        throw std::runtime_error("failed writing refinement comparison CSV");
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << "implicit_heat_cut_refinement: " << error.what() << '\n';
      return 1;
    }
}
