#include "../Geometry/SampledLevelSet2D.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Models/ConformalEllipseHeat2D.hpp"
#include "../Models/ImplicitHeat2D.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <deal.II/base/point.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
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
        if (line.empty() || line.back() == ',')
          throw std::runtime_error("CSV grid contains a blank row or trailing comma");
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

  std::vector<double> read_physical_density(
    const std::string &path,
    std::vector<std::size_t> &background_cells)
  {
    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("cannot open active density CSV: " + path);
    std::string line;
    if (!std::getline(input, line) ||
        line != "active_index,background_cell,inside_area,design_density,physical_density")
      throw std::runtime_error("active density CSV has an unsupported header");
    std::vector<double> values;
    std::size_t expected_active = 0;
    while (std::getline(input, line))
      {
        if (line.empty())
          throw std::runtime_error("active density CSV contains a blank row");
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
        if (fields.size() != 5 || std::stoull(fields[0]) != expected_active)
          throw std::runtime_error("active density CSV has malformed row ordering");
        background_cells.push_back(std::stoull(fields[1]));
        const double density = std::stod(fields[4]);
        if (!std::isfinite(density) || density < 0.0 || density > 1.0)
          throw std::runtime_error("physical density must be finite and in [0,1]");
        values.push_back(density);
        ++expected_active;
      }
    if (values.empty())
      throw std::runtime_error("active density CSV contains no rows");
    return values;
  }

  double state_rms(const std::vector<double> &left,
                   const std::vector<double> &right)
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
      if (argc < 2 || argc > 4)
        throw std::invalid_argument(
          "usage: implicit_heat_density_transfer ARCHIVE_DIR OUTPUT.csv [fine-only]");
      const std::string archive = argv[1];
      const std::string output_path = argv[2];
      const bool fine_only = argc == 4 && std::string(argv[3]) == "fine-only";
      if (argc == 4 && !fine_only)
        throw std::invalid_argument("third argument must be fine-only");

      namespace pt = boost::property_tree;
      pt::ptree case_data;
      pt::read_json(archive + "/case.json", case_data);
      const auto &nodes = case_data.get_child("grid_nodes");
      if (nodes.size() != 2)
        throw std::runtime_error("pilot case must specify two grid dimensions");
      auto node = nodes.begin();
      const std::size_t nx = node++->second.get_value<std::size_t>();
      const std::size_t ny = node->second.get_value<std::size_t>();
      const auto &bounds = case_data.get_child("bounds");
      if (bounds.size() != 4)
        throw std::runtime_error("pilot case must specify four bounds");
      auto bound = bounds.begin();
      const double x_min = bound++->second.get_value<double>();
      const double x_max = bound++->second.get_value<double>();
      const double y_min = bound++->second.get_value<double>();
      const double y_max = bound->second.get_value<double>();

      const auto level_rows = read_csv_grid(archive + "/level-set.csv");
      if (level_rows.size() != ny)
        throw std::runtime_error("level-set row count does not match pilot case");
      std::vector<double> level_values;
      level_values.reserve(nx * ny);
      for (const auto &row : level_rows)
        {
          if (row.size() != nx)
            throw std::runtime_error("level-set row width does not match pilot case");
          level_values.insert(level_values.end(), row.begin(), row.end());
        }
      topd2::geometry::SampledLevelSet2D level_set(
        x_min, x_max, y_min, y_max, nx, ny, std::move(level_values));
      std::vector<std::size_t> saved_background_cells;
      const auto physical_density = read_physical_density(
        archive + "/final-active-density.csv", saved_background_cells);
      const auto cut_domain = topd2::geometry::make_cut_cell_domain_2d(
        level_set, 12);
      if (saved_background_cells != cut_domain.active_background_cell_indices)
        throw std::runtime_error(
          "active density CSV background-cell map does not match its level set");

      topd2::models::ImplicitHeatDensityOptions2D density_options;
      density_options.minimum_density = case_data.get<double>("minimum_density");
      density_options.minimum_conductivity_ratio =
        case_data.get<double>("minimum_conductivity_ratio");
      density_options.simp_exponent = case_data.get<double>("simp_exponent");
      density_options.source = case_data.get<double>("source");
      density_options.nitsche_penalty = case_data.get<double>("nitsche_penalty");
      density_options.ghost_penalty = case_data.get<double>("ghost_penalty");
      const auto cut_state = topd2::models::solve_implicit_heat_density_2d(
        level_set, physical_density, density_options);

      std::vector<dealii::Point<2>> sample_points;
      constexpr double pi = 3.14159265358979323846;
      const auto &center = case_data.get_child("ellipse_center");
      auto center_entry = center.begin();
      const double cx = center_entry++->second.get_value<double>();
      const double cy = center_entry->second.get_value<double>();
      const auto &axes = case_data.get_child("ellipse_semiaxes");
      auto axes_entry = axes.begin();
      const double a = axes_entry++->second.get_value<double>();
      const double b = axes_entry->second.get_value<double>();
      for (unsigned int radial = 1; radial <= 8; ++radial)
        for (unsigned int angular = 0; angular < 16; ++angular)
          {
            const double r = 0.1 * radial;
            const double theta = 2.0 * pi * angular / 16.0;
            sample_points.emplace_back(cx + a * r * std::cos(theta),
                                       cy + b * r * std::sin(theta));
          }
      const auto cut_samples =
        topd2::models::sample_implicit_heat_density_state_2d(
          level_set, cut_state, sample_points);

      std::ofstream output(output_path);
      if (!output)
        throw std::runtime_error("cannot write transfer comparison: " + output_path);
      output << std::setprecision(17)
             << "transfer,radial_cells,angular_cells,degrees_of_freedom,"
                "compliance,density_volume_fraction,relative_algebraic_residual,"
                "relative_heat_balance,state_rms_vs_cut,compliance_relative_vs_cut,"
                "solve_seconds\n";
      std::cout << std::setprecision(12);
      const std::vector<std::pair<unsigned int, unsigned int>> resolutions =
        fine_only ? std::vector<std::pair<unsigned int, unsigned int>>{{128, 1024}} :
        std::vector<std::pair<unsigned int, unsigned int>>{
          {16, 128}, {32, 256}, {64, 512}, {128, 1024}};
      for (const auto &[radial, angular] : resolutions)
        for (const auto &[transfer, name] : {
               std::pair{topd2::models::ConformalDensityTransfer2D::nearest_active_center,
                         std::string("nearest_active_center")},
               std::pair{topd2::models::ConformalDensityTransfer2D::containing_background_cell,
                         std::string("containing_background_cell")}})
          {
            const auto solve_start = std::chrono::steady_clock::now();
            const auto result = topd2::models::solve_conformal_ellipse_heat_2d(
              radial, angular, sample_points, level_set, physical_density,
              density_options.minimum_conductivity_ratio,
              density_options.simp_exponent, density_options.minimum_density,
              transfer);
            const double solve_seconds = std::chrono::duration<double>(
              std::chrono::steady_clock::now() - solve_start).count();
            const double compliance_relative = std::abs(
              result.compliance - cut_state.thermal_compliance) /
              std::max(1.0, std::abs(cut_state.thermal_compliance));
            const double rms = state_rms(cut_samples, result.sampled_state);
            output << name << ',' << radial << ',' << angular << ','
                   << result.degrees_of_freedom << ',' << result.compliance << ','
                   << result.density_volume_fraction << ','
                   << result.relative_algebraic_residual << ','
                   << result.relative_heat_balance << ',' << rms << ','
                   << compliance_relative << ',' << solve_seconds << '\n';
            std::cout << "transfer=" << name << " mesh=" << radial << 'x'
                      << angular << " dofs=" << result.degrees_of_freedom
                      << " compliance=" << result.compliance
                      << " volume=" << result.density_volume_fraction
                      << " residual=" << result.relative_algebraic_residual
                      << " heat_balance=" << result.relative_heat_balance
                      << " state_rms=" << rms
                      << " compliance_relative=" << compliance_relative
                      << " solve_seconds=" << solve_seconds << '\n';
          }
      if (!output)
        throw std::runtime_error("failed writing transfer comparison CSV");
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << "implicit_heat_density_transfer: " << error.what() << '\n';
      return 1;
    }
}
