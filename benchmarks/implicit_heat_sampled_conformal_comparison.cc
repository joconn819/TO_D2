#include "../Geometry/CutCellDomain2D.hpp"
#include "../Geometry/SampledLevelSet2D.hpp"
#include "../Models/ConformalSampledHeat2D.hpp"
#include "../Models/ImplicitHeat2D.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <deal.II/base/point.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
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
  namespace fs = std::filesystem;
  namespace pt = boost::property_tree;

  struct ArchivedField
  {
    topd2::geometry::SampledLevelSet2D level_set;
    std::vector<double> active_density;
    std::vector<std::size_t> background_cells;
    double minimum_density;
    double minimum_conductivity_ratio;
    double simp_exponent;
    double source;
    double nitsche_penalty;
    double ghost_penalty;

    ArchivedField(topd2::geometry::SampledLevelSet2D geometry,
                  std::vector<double> density,
                  std::vector<std::size_t> cells,
                  double rho_min, double kappa_min, double exponent,
                  double heat_source, double nitsche, double ghost)
      : level_set(std::move(geometry)), active_density(std::move(density)),
        background_cells(std::move(cells)), minimum_density(rho_min),
        minimum_conductivity_ratio(kappa_min), simp_exponent(exponent),
        source(heat_source), nitsche_penalty(nitsche), ghost_penalty(ghost)
    {}
  };

  std::vector<std::vector<double>> read_grid(const fs::path &path)
  {
    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("cannot open CSV grid: " + path.string());
    std::vector<std::vector<double>> rows;
    std::string line;
    while (std::getline(input, line))
      {
        if (line.empty())
          throw std::runtime_error("CSV grid contains a blank row");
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
              throw std::runtime_error("CSV grid contains invalid numeric data");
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

  std::vector<double> read_density(const fs::path &path,
                                   std::vector<std::size_t> &background)
  {
    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("cannot open physical density CSV: " + path.string());
    std::string line;
    if (!std::getline(input, line) ||
        (line != "active_index,background_cell,inside_area,physical_density" &&
         line != "active_index,background_cell,inside_area,design_density,physical_density"))
      throw std::runtime_error("unsupported physical density CSV header");
    const bool has_design = line.find("design_density") != std::string::npos;
    const std::size_t expected_fields = has_design ? 5 : 4;
    std::vector<double> density;
    std::size_t expected_index = 0;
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
        if (fields.size() != expected_fields ||
            std::stoull(fields[0]) != expected_index)
          throw std::runtime_error("malformed or unordered active density row");
        background.push_back(std::stoull(fields[1]));
        const double value = std::stod(fields.back());
        if (!(std::isfinite(value) && value >= 0.0 && value <= 1.0))
          throw std::runtime_error("physical density must lie in [0,1]");
        density.push_back(value);
        ++expected_index;
      }
    if (density.empty())
      throw std::runtime_error("physical density CSV is empty");
    return density;
  }

  ArchivedField load_archive(const fs::path &directory)
  {
    fs::path resolved_path, density_path;
    for (const auto &entry : fs::directory_iterator(directory))
      {
        const auto name = entry.path().filename().string();
        const auto has_suffix = [&name](const std::string &suffix) {
          return name.size() >= suffix.size() &&
                 name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0;
        };
        if (has_suffix(".resolved.json"))
          resolved_path = entry.path();
        else if (has_suffix(".physical-density.csv"))
          density_path = entry.path();
      }
    if (resolved_path.empty() || density_path.empty())
      throw std::runtime_error(
        "archive needs one resolved JSON and physical-density CSV: " +
        directory.string());
    pt::ptree root;
    pt::read_json(resolved_path.string(), root);
    const auto &mesh = root.get_child("mesh");
    const auto &bounds = mesh.get_child("bounds");
    if (bounds.size() != 4)
      throw std::runtime_error("resolved case mesh bounds are malformed");
    auto bound = bounds.begin();
    const double x_min = bound++->second.get_value<double>();
    const double x_max = bound++->second.get_value<double>();
    const double y_min = bound++->second.get_value<double>();
    const double y_max = bound->second.get_value<double>();
    const std::size_t nx = mesh.get<std::size_t>("nx");
    const std::size_t ny = mesh.get<std::size_t>("ny");
    const auto rows = read_grid(directory / mesh.get<std::string>("samples_file"));
    if (rows.size() != ny)
      throw std::runtime_error("level-set row count does not match resolved case");
    std::vector<double> level_values;
    level_values.reserve(nx * ny);
    for (const auto &row : rows)
      {
        if (row.size() != nx)
          throw std::runtime_error("level-set width does not match resolved case");
        level_values.insert(level_values.end(), row.begin(), row.end());
      }
    topd2::geometry::SampledLevelSet2D level_set(
      x_min, x_max, y_min, y_max, nx, ny, std::move(level_values));
    std::vector<std::size_t> background;
    auto density = read_density(density_path, background);
    const auto domain = topd2::geometry::make_cut_cell_domain_2d(level_set, 12);
    if (domain.active_background_cell_indices != background)
      throw std::runtime_error("density background-cell map differs from level set");
    const auto &heat = root.get_child("implicit_heat_reference");
    return ArchivedField(
      std::move(level_set), std::move(density), std::move(background),
      heat.get<double>("minimum_density"),
      heat.get<double>("minimum_conductivity_ratio"),
      heat.get<double>("simp_exponent"), heat.get<double>("source"),
      heat.get<double>("nitsche_penalty"), heat.get<double>("ghost_penalty"));
  }

  std::vector<dealii::Point<2>> common_points(
    const topd2::geometry::CutCellDomain2D &domain)
  {
    std::vector<dealii::Point<2>> polygon;
    if (domain.interface_segments.size() < 16)
      throw std::runtime_error("sampled boundary has too few contour segments");
    std::vector<std::vector<std::size_t>> incident(domain.interface_vertices.size());
    for (std::size_t s = 0; s < domain.interface_segments.size(); ++s)
      for (auto v : domain.interface_segments[s].vertex_indices)
        incident[v].push_back(s);
    std::size_t current = domain.interface_segments.front().vertex_indices[0];
    std::size_t previous = domain.interface_segments.size();
    const std::size_t start = current;
    do
      {
        const auto &segments = incident.at(current);
        const auto segment = segments[0] == previous ? segments[1] : segments[0];
        polygon.emplace_back(domain.interface_vertices[current].x,
                             domain.interface_vertices[current].y);
        const auto endpoints = domain.interface_segments[segment].vertex_indices;
        current = endpoints[0] == current ? endpoints[1] : endpoints[0];
        previous = segment;
      }
    while (current != start && polygon.size() <= domain.interface_segments.size());
    if (polygon.size() != domain.interface_segments.size())
      throw std::runtime_error("cannot order sampled contour for common points");
    dealii::Point<2> center;
    for (const auto &point : polygon)
      center += point;
    center /= static_cast<double>(polygon.size());
    std::vector<dealii::Point<2>> points;
    points.reserve(128);
    for (unsigned int ring = 1; ring <= 8; ++ring)
      for (unsigned int spoke = 0; spoke < 16; ++spoke)
        {
          const auto &boundary = polygon[spoke * polygon.size() / 16];
          const double radius = 0.1 * ring;
          points.emplace_back(center[0] + radius * (boundary[0] - center[0]),
                              center[1] + radius * (boundary[1] - center[1]));
        }
    return points;
  }

  double rms_difference(const std::vector<double> &a,
                        const std::vector<double> &b)
  {
    if (a.size() != b.size() || a.empty())
      throw std::runtime_error("sampled states have inconsistent sizes");
    double total = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
      {
        const double difference = a[i] - b[i];
        total += difference * difference;
      }
    return std::sqrt(total / static_cast<double>(a.size()));
  }

}

int main(int argc, char **argv)
{
  try
    {
      if (argc != 4)
        throw std::invalid_argument(
          "usage: implicit_heat_sampled_conformal_comparison UNIFORM_ARCHIVE TRANSFERRED_ARCHIVE OUTPUT.csv");
      const ArchivedField uniform = load_archive(argv[1]);
      const ArchivedField transferred = load_archive(argv[2]);
      if (uniform.level_set.nx() != transferred.level_set.nx() ||
          uniform.level_set.ny() != transferred.level_set.ny() ||
          uniform.background_cells != transferred.background_cells)
        throw std::runtime_error("comparison archives do not share a geometry grid");
      for (std::size_t j = 0; j < uniform.level_set.ny(); ++j)
        for (std::size_t i = 0; i < uniform.level_set.nx(); ++i)
          if (uniform.level_set.sample(i, j) != transferred.level_set.sample(i, j))
            throw std::runtime_error("comparison level-set samples differ");

      const auto domain = topd2::geometry::make_cut_cell_domain_2d(
        uniform.level_set, 12);
      const auto points = common_points(domain);
      const std::vector<std::pair<std::string, const ArchivedField *>> fields{
        {"uniform", &uniform}, {"transferred", &transferred}};
      constexpr unsigned int maximum_refinement = 5;
      std::array<topd2::models::ImplicitHeatCircleResult2D, 2> cut_states;
      std::array<std::vector<double>, 2> cut_samples;
      std::array<std::vector<topd2::models::ConformalSampledHeatResult2D>, 2>
        conformal_ladders;
      std::array<std::vector<double>, 2> solve_seconds;
      std::ofstream output(argv[3]);
      if (!output)
        throw std::runtime_error("cannot create comparison output CSV");
      for (std::size_t field_index = 0; field_index < fields.size(); ++field_index)
        {
          const auto *field = fields[field_index].second;
          topd2::models::ImplicitHeatDensityOptions2D options;
          options.minimum_density = field->minimum_density;
          options.minimum_conductivity_ratio = field->minimum_conductivity_ratio;
          options.simp_exponent = field->simp_exponent;
          options.source = field->source;
          options.nitsche_penalty = field->nitsche_penalty;
          options.ghost_penalty = field->ghost_penalty;
          cut_states[field_index] =
            topd2::models::solve_implicit_heat_density_2d(
            field->level_set, field->active_density, options);
          cut_samples[field_index] =
            topd2::models::sample_implicit_heat_density_state_2d(
              field->level_set, cut_states[field_index], points);
          for (unsigned int level = 0; level <= maximum_refinement; ++level)
            {
              const auto start = std::chrono::steady_clock::now();
              const auto conformal = topd2::models::solve_conformal_sampled_heat_2d(
                field->level_set, field->active_density,
                field->minimum_density, field->minimum_conductivity_ratio,
                field->simp_exponent, level, points, field->source);
              const double seconds = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
              conformal_ladders[field_index].push_back(conformal);
              solve_seconds[field_index].push_back(seconds);
            }
        }
      output << std::setprecision(17)
        << "field,refinement_level,interface_segments,conformal_cells,conformal_dofs,polygon_area,mesh_area,cut_area,area_relative_difference,conformal_perimeter,density_volume_fraction,conformal_compliance,cut_compliance,compliance_relative_difference,state_rms_vs_cut,state_rms_vs_other_conformal,state_rms_vs_previous_refinement,relative_algebraic_residual,relative_heat_balance,solve_seconds\n";
      std::cout << std::setprecision(12);
      for (unsigned int level = 0; level <= maximum_refinement; ++level)
        for (std::size_t field_index = 0; field_index < fields.size(); ++field_index)
          {
            const auto &name = fields[field_index].first;
            const auto &conformal = conformal_ladders[field_index][level];
            const auto &cut = cut_states[field_index];
            const auto &other = conformal_ladders[1 - field_index][level];
            const double area_relative = std::abs(
              conformal.mesh_area - cut.inside_area) /
              std::max(conformal.mesh_area, cut.inside_area);
            const double compliance_relative = std::abs(
              conformal.compliance - cut.thermal_compliance) /
              std::max(std::abs(conformal.compliance),
                       std::abs(cut.thermal_compliance));
            const double state_cut_rms = rms_difference(
              cut_samples[field_index], conformal.sampled_state);
            const double other_field_rms = rms_difference(
              conformal.sampled_state, other.sampled_state);
            const double previous_rms = level == 0 ? 0.0 : rms_difference(
                conformal_ladders[field_index][level - 1].sampled_state,
                conformal.sampled_state);
            output << name << ',' << level << ',' << conformal.interface_segments
              << ',' << conformal.active_cells << ',' << conformal.degrees_of_freedom
              << ',' << conformal.polygon_area << ',' << conformal.mesh_area
              << ',' << cut.inside_area << ',' << area_relative
              << ',' << conformal.perimeter << ','
              << conformal.density_volume_fraction << ',' << conformal.compliance
              << ',' << cut.thermal_compliance << ',' << compliance_relative
              << ',' << state_cut_rms << ',' << other_field_rms << ','
              << previous_rms << ',' << conformal.relative_algebraic_residual
              << ',' << conformal.relative_heat_balance << ','
              << solve_seconds[field_index][level] << '\n';
            std::cout << "field=" << name << " level=" << level
              << " segments=" << conformal.interface_segments
              << " cells=" << conformal.active_cells
              << " dofs=" << conformal.degrees_of_freedom
              << " polygon_area=" << conformal.polygon_area
              << " mesh_area=" << conformal.mesh_area
              << " cut_area=" << cut.inside_area
              << " compliance=" << conformal.compliance
              << " cut_compliance=" << cut.thermal_compliance
              << " state_rms_vs_cut=" << state_cut_rms
              << " state_rms_vs_other_conformal=" << other_field_rms
              << " state_rms_vs_previous=" << previous_rms
              << " residual=" << conformal.relative_algebraic_residual
              << " heat_balance=" << conformal.relative_heat_balance
              << " seconds=" << solve_seconds[field_index][level] << '\n';
          }
      if (!output)
        throw std::runtime_error("failed writing comparison output CSV");
      return 0;
    }
  catch (const std::exception &error)
    {
      std::cerr << "implicit_heat_sampled_conformal_comparison: " << error.what()
                << '\n';
      return 1;
    }
}
