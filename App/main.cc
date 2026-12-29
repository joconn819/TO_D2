#include "../Models/Elasticity.hpp"
#include "../Geometry/BoundaryPatchRows.hpp"
#include "../Models/DisplacementObjective3D.hpp"
#include "../Models/ElasticityGmshDesignExport.hpp"
#include "../Models/LBracketStress3DOptimization.hpp"
#include "../Models/ElasticitySANDOptimization.hpp"
#include "../Models/ElasticityGmshSolidReanalysis.hpp"
#include "../Models/DesignMetrics.hpp"
#include "../Models/Heat.hpp"
#include "../Models/LocalHeatTransfer.hpp"
#include "../Models/LocalHeatTransfer3D.hpp"
#include "../Models/LocalElasticityTransfer.hpp"
#include "../Models/LocalElasticityTransfer3D.hpp"
#include "../Models/HeatSANDOptimization.hpp"
#include "../Models/ImplicitHeat2D.hpp"
#include "../Models/ImplicitHeatNested2D.hpp"
#include "../Models/ImplicitElasticity2D.hpp"
#include "../Geometry/CutCellDomain2D.hpp"
#include "../Models/Material.hpp"
#include "../Optimizers/OptimizerCapabilities.hpp"
#include "../Optimizers/DenseEqualitySQP.hpp"

#include <Kokkos_Core.hpp>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <cmath>
#include <algorithm>
#include <array>
#include <chrono>
#include <cctype>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <cstdint>
#include <utility>

namespace
{
  template <int dim>
  void
  write_density_memory(const std::array<unsigned int, dim> &counts,
                       const std::vector<double> &density)
  {
    std::vector<unsigned int> subdivisions(counts.begin(), counts.end());
    dealii::Triangulation<dim> triangulation;
    dealii::Point<dim> upper;
    for (unsigned int axis = 0; axis < dim; ++axis)
      upper[axis] = 1.0;
    dealii::GridGenerator::subdivided_hyper_rectangle(
      triangulation, subdivisions, dealii::Point<dim>(), upper);
    if (triangulation.n_active_cells() != density.size())
      throw std::invalid_argument("density memory grid size mismatch");
    std::vector<double> ordered(density.size());
    for (const auto &cell : triangulation.active_cell_iterators())
      {
        const auto center = cell->center();
        std::size_t index = 0;
        std::size_t stride = 1;
        for (unsigned int axis = 0; axis < dim; ++axis)
          {
            const auto coordinate = std::min(
              counts[axis] - 1,
              static_cast<unsigned int>(center[axis] * counts[axis]));
            index += stride * coordinate;
            stride *= counts[axis];
          }
        ordered[index] = density[cell->active_cell_index()];
      }
    std::cout << "\nTO_D2_DENSITY_JSON [" << std::setprecision(17);
    for (std::size_t i = 0; i < ordered.size(); ++i)
      {
        if (!std::isfinite(ordered[i]) || ordered[i] < 0.0 || ordered[i] > 1.0)
          throw std::invalid_argument("physical density must be in [0, 1]");
        if (i != 0)
          std::cout << ',';
        std::cout << ordered[i];
      }
    std::cout << "]\n";
  }

  std::unordered_map<std::string, std::string> parse_arguments(const int argc,
                                                               char **argv)
  {
    std::unordered_map<std::string, std::string> options;
    for (int i = 1; i < argc; ++i)
      {
        const std::string key = argv[i];
        if (key == "--help")
          {
            std::cout << "topd2 --physics elasticity|heat --dimension 2|3 "
                         "--nx N --ny N [--nz N] "
                         "[--fe-degree 1|2] "
                         "[physics-specific material and load options] "
                         "--volume-fraction VF --iterations N --filter-radius R "
                         "--design-filter one_field_sensitivity|two_field_density "
                         "[--filter-storage csr|on_the_fly] "
                         "--move-limit M --backend serial|cuda "
                         "[--linear-solver SparseDirectUMFPACK|CG|CGJacobi|CGSSOR|CGMG] "
                         "[--optimizer OC|MMA|GCMMA|ESO|BESO|BESO_CONNECTED|SAND_SQP] "
                         "[--formulation NAND|SAND] "
                         "[--operator-representation assembled|matrix_free|matrix_free_cpu] "
                         "[--l-bracket-stress-3d-pilot OUTPUT_PREFIX "
                         "--stress-upper-bound S --stress-scale S] "
                         "[--fixed-density-reference true] "
                         "[--sampled-heat-nested-optimization CASE.json "
                         "--sampled-level-set GRID.csv --output-prefix PATH] "
                         "[--kkt-failure-snapshot PATH] "
                         "[--kkt-snapshot-qp N | --kkt-snapshot-min-iterations N] "
                         "[--kkt-snapshot PATH] "
                         "[--density-output final|none] "
                         "[--report-maximum-von-mises-stress true|false] "
                         "--output-prefix PATH\n";
            std::exit(EXIT_SUCCESS);
          }
        if (key.rfind("--", 0) != 0 || i + 1 >= argc)
          throw std::invalid_argument("expected an option followed by a value: " + key);
        if (!options.emplace(key, argv[++i]).second)
          throw std::invalid_argument("duplicate option: " + key);
      }
    return options;
  }

  const std::string &required(const std::unordered_map<std::string, std::string> &options,
                              const std::string &key)
  {
    const auto found = options.find(key);
    if (found == options.end())
      throw std::invalid_argument("missing required option: " + key);
    return found->second;
  }

  unsigned int positive_integer(
    const std::unordered_map<std::string, std::string> &options,
    const std::string &key)
  {
    const std::string &value = required(options, key);
    std::size_t consumed = 0;
    const unsigned long parsed = std::stoul(value, &consumed);
    if (consumed != value.size() || parsed == 0 || parsed > 1000000)
      throw std::invalid_argument(key + " must be a positive integer");
    return static_cast<unsigned int>(parsed);
  }

  unsigned int nonnegative_integer(
    const std::unordered_map<std::string, std::string> &options,
    const std::string &key,
    const unsigned int default_value)
  {
    const auto found = options.find(key);
    if (found == options.end())
      return default_value;
    std::size_t consumed = 0;
    const unsigned long parsed = std::stoul(found->second, &consumed);
    if (consumed != found->second.size() || parsed > 1000000)
      throw std::invalid_argument(key + " must be a non-negative integer");
    return static_cast<unsigned int>(parsed);
  }

  double finite_number(
    const std::unordered_map<std::string, std::string> &options,
    const std::string &key)
  {
    const std::string &value = required(options, key);
    std::size_t consumed = 0;
    const double parsed = std::stod(value, &consumed);
    if (consumed != value.size() || !std::isfinite(parsed))
      throw std::invalid_argument(key + " must be finite");
    return parsed;
  }

  double optional_finite_number(
    const std::unordered_map<std::string, std::string> &options,
    const std::string &key,
    const double default_value)
  {
    return options.count(key) == 0 ? default_value : finite_number(options, key);
  }

  void run_sampled_elasticity_reference(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    const std::filesystem::path case_path = required(options, "--sampled-elasticity-reference");
    pt::ptree root;
    std::ifstream case_stream(case_path);
    if (!case_stream) throw std::invalid_argument("cannot open sampled elasticity case JSON: " + case_path.string());
    pt::read_json(case_stream, root);
    if (root.get<std::string>("physics") != "elasticity" || root.get<unsigned int>("dimension") != 2 ||
        root.get<std::string>("benchmark") != "implicit_elasticity_reference" ||
        root.get<std::string>("run_mode") != "fixed_density_reference")
      throw std::invalid_argument("sampled elasticity requires a 2D fixed_density_reference elasticity case");
    const auto &mesh = root.get_child("mesh");
    if (mesh.get<std::string>("type") != "sampled_level_set")
      throw std::invalid_argument("sampled elasticity requires mesh.type=sampled_level_set");
    const unsigned int nx = mesh.get<unsigned int>("nx"), ny = mesh.get<unsigned int>("ny");
    const std::string linear_solver = root.get<std::string>(
      "linear_solver", "SparseDirectUMFPACK");
    const std::size_t sample_limit =
      linear_solver == "SparseDirectUMFPACK" ? 10000 : 40000;
    if (nx < 2 || ny < 2 || static_cast<std::size_t>(nx) * ny > sample_limit)
      throw std::invalid_argument(
        "sampled elasticity grid exceeds its nodal limit for the selected solver");
    const auto &bounds = mesh.get_child("bounds");
    if (bounds.size() != 4) throw std::invalid_argument("mesh.bounds must contain xmin,xmax,ymin,ymax");
    auto bound = bounds.begin();
    const double xmin = bound++->second.get_value<double>(), xmax = bound++->second.get_value<double>();
    const double ymin = bound++->second.get_value<double>(), ymax = bound->second.get_value<double>();
    if (!(std::isfinite(xmin) && std::isfinite(xmax) && std::isfinite(ymin) && std::isfinite(ymax) && xmin < xmax && ymin < ymax))
      throw std::invalid_argument("sampled elasticity bounds must be finite and ordered");
    const std::filesystem::path samples_path = required(options, "--sampled-level-set");
    if (!std::filesystem::is_regular_file(samples_path) || std::filesystem::file_size(samples_path) > 1024ULL * 1024)
      throw std::invalid_argument("sampled elasticity CSV must be a regular file no larger than 1 MiB");
    std::ifstream samples_stream(samples_path);
    if (!samples_stream) throw std::invalid_argument("cannot open sampled elasticity CSV: " + samples_path.string());
    std::vector<double> samples;
    samples.reserve(static_cast<std::size_t>(nx) * ny);
    std::string line;
    unsigned int rows = 0;
    while (std::getline(samples_stream, line))
      {
        if (line.empty() || line.back() == ',') throw std::invalid_argument("sampled elasticity CSV contains a blank row or trailing comma");
        std::istringstream row(line);
        std::string token;
        unsigned int columns = 0;
        while (std::getline(row, token, ','))
          {
            const auto first = token.find_first_not_of(" \t\r"), last = token.find_last_not_of(" \t\r");
            if (first == std::string::npos) throw std::invalid_argument("sampled elasticity CSV contains an empty value");
            token = token.substr(first, last - first + 1);
            std::size_t consumed = 0;
            const double value = std::stod(token, &consumed);
            if (consumed != token.size() || !std::isfinite(value)) throw std::invalid_argument("sampled elasticity values must be finite numbers");
            samples.push_back(value);
            ++columns;
          }
        if (columns != nx || ++rows > ny) throw std::invalid_argument("sampled elasticity CSV dimensions do not match mesh.nx and mesh.ny");
      }
    if (rows != ny || samples.size() != static_cast<std::size_t>(nx) * ny)
      throw std::invalid_argument("sampled elasticity CSV dimensions do not match mesh.nx and mesh.ny");
    topd2::geometry::SampledLevelSet2D level_set(xmin, xmax, ymin, ymax, nx, ny, std::move(samples));
    const auto &config = root.get_child("implicit_elasticity_reference");
    topd2::models::ImplicitElasticityReferenceOptions2D settings;
    settings.young_modulus = config.get<double>("young_modulus");
    settings.poisson_ratio = config.get<double>("poisson_ratio");
    settings.nitsche_penalty = config.get<double>("nitsche_penalty");
    settings.ghost_penalty = config.get<double>("ghost_penalty", 0.0);
    settings.ssor_omega = config.get<double>("ssor_omega", 1.2);
    settings.chebyshev_degree = config.get<unsigned int>("chebyshev_degree", 4);
    settings.linear_solver = linear_solver;
    settings.maximum_iterations =
      root.get<unsigned int>("solver_options.maximum_iterations", 1000);
    settings.relative_tolerance =
      root.get<double>("solver_options.relative_tolerance", 1e-10);
    auto read_vector = [&](const std::string &key, auto &target) {
      const auto &array = config.get_child(key);
      if (array.size() != target.size()) throw std::invalid_argument("implicit_elasticity_reference." + key + " has incorrect length");
      std::size_t i = 0;
      for (const auto &entry : array) target[i++] = entry.second.get_value<double>();
    };
    read_vector("reference_point", settings.reference_point);
    read_vector("displacement_offset", settings.displacement_offset);
    if (const auto tags = config.get_child_optional("dirichlet_box_boundary_tags"))
      for (const auto &entry : *tags)
        settings.dirichlet_box_boundary_tags.push_back(
          entry.second.get_value<unsigned int>());
    const auto &gradient = config.get_child("displacement_gradient");
    if (gradient.size() != 2) throw std::invalid_argument("displacement_gradient must be a 2x2 array");
    auto gradient_row = gradient.begin();
    for (unsigned int i = 0; i < 2; ++i, ++gradient_row)
      {
        const auto &row = gradient_row->second;
        if (row.size() != 2) throw std::invalid_argument("displacement_gradient must be a 2x2 array");
        auto value = row.begin();
        for (unsigned int j = 0; j < 2; ++j, ++value) settings.displacement_gradient[2*i+j] = value->second.get_value<double>();
      }
    const auto result = topd2::models::solve_implicit_elasticity_sampled_2d(level_set, settings);
    std::cout << std::setprecision(17)
      << "{\"analysis\":\"sampled_implicit_elasticity_fixed_density\",\"background_cells\":" << result.background_cells
      << ",\"active_cells\":" << result.active_cells << ",\"intersected_cells\":" << result.intersected_cells
      << ",\"empty_intersected_cells\":" << result.empty_intersected_cells
      << ",\"selected_box_boundary_measure\":" << result.selected_box_boundary_measure
      << ",\"manufactured_boundary_complete\":"
      << (result.manufactured_boundary_complete ? "true" : "false")
      << ",\"minimum_estimated_intersected_volume_fraction\":" << result.minimum_estimated_intersected_volume_fraction
      << ",\"degrees_of_freedom\":" << result.degrees_of_freedom
      << ",\"linear_solver\":\"" << result.linear_solver << "\""
      << ",\"preconditioner\":\"" << result.preconditioner << "\""
      << ",\"linear_iterations\":" << result.linear_iterations
      << ",\"preconditioner_setup_seconds\":" << result.preconditioner_setup_seconds
      << ",\"linear_solve_seconds\":" << result.linear_solve_seconds
      << ",\"minimum_intersected_quadrature_fraction\":"
      << result.minimum_intersected_quadrature_fraction
      << ",\"l2_displacement_error\":" << result.l2_displacement_error
      << ",\"relative_algebraic_residual\":" << result.relative_algebraic_residual
      << ",\"relative_traction_error\":" << result.relative_traction_error
      << ",\"relative_force_imbalance\":" << result.relative_force_imbalance << "}\n";
  }

  void run_sampled_heat_reference(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    pt::ptree root;
    const std::filesystem::path case_path =
      required(options, "--sampled-heat-reference");
    std::ifstream case_stream(case_path);
    if (!case_stream)
      throw std::invalid_argument("cannot open sampled heat case JSON: " +
                                  case_path.string());
    pt::read_json(case_stream, root);
    if (root.get<std::string>("physics") != "heat" ||
        root.get<unsigned int>("dimension") != 2 ||
        root.get<std::string>("benchmark") != "implicit_heat_reference" ||
        root.get<std::string>("run_mode") != "fixed_density_reference")
      throw std::invalid_argument(
        "sampled heat reference requires a 2D fixed_density_reference heat case");
    const auto &mesh = root.get_child("mesh");
    if (mesh.get<std::string>("type") != "sampled_level_set")
      throw std::invalid_argument(
        "sampled heat reference requires mesh.type=sampled_level_set");
    const unsigned int nx = mesh.get<unsigned int>("nx");
    const unsigned int ny = mesh.get<unsigned int>("ny");
    if (nx < 2 || ny < 2 || nx > 2048 || ny > 2048 ||
        static_cast<std::size_t>(nx) * ny > 40000)
      throw std::invalid_argument(
        "sampled level-set grid dimensions are invalid or exceed 40000 nodes");
    const auto &bounds = mesh.get_child("bounds");
    if (bounds.size() != 4)
      throw std::invalid_argument("mesh.bounds must contain xmin,xmax,ymin,ymax");
    auto bound = bounds.begin();
    const double x_min = bound++->second.get_value<double>();
    const double x_max = bound++->second.get_value<double>();
    const double y_min = bound++->second.get_value<double>();
    const double y_max = bound->second.get_value<double>();
    if (!std::isfinite(x_min) || !std::isfinite(x_max) ||
        !std::isfinite(y_min) || !std::isfinite(y_max) ||
        !(x_min < x_max) || !(y_min < y_max))
      throw std::invalid_argument("sampled heat bounds must be finite and ordered");
    const std::filesystem::path samples_path =
      required(options, "--sampled-level-set");
    if (!std::filesystem::is_regular_file(samples_path) ||
        std::filesystem::file_size(samples_path) > 16ULL * 1024 * 1024)
      throw std::invalid_argument(
        "sampled level-set CSV must be a regular file no larger than 16 MiB");
    std::ifstream samples_stream(samples_path);
    if (!samples_stream)
      throw std::invalid_argument("cannot open sampled level-set CSV: " +
                                  samples_path.string());
    std::vector<double> samples;
    samples.reserve(static_cast<std::size_t>(nx) * ny);
    std::string line;
    unsigned int rows = 0;
    while (std::getline(samples_stream, line))
      {
        if (line.empty() || line.back() == ',')
          throw std::invalid_argument(
            "sampled level-set CSV contains a blank row or trailing comma");
        std::istringstream row(line);
        std::string token;
        unsigned int columns = 0;
        while (std::getline(row, token, ','))
          {
            const auto first = token.find_first_not_of(" \t\r");
            const auto last = token.find_last_not_of(" \t\r");
            if (first == std::string::npos)
              throw std::invalid_argument("sampled level-set CSV has an empty value");
            token = token.substr(first, last - first + 1);
            std::size_t consumed = 0;
            const double value = std::stod(token, &consumed);
            if (consumed != token.size() || !std::isfinite(value))
              throw std::invalid_argument(
                "sampled level-set values must be finite numbers");
            samples.push_back(value);
            ++columns;
          }
        if (columns != nx)
          throw std::invalid_argument(
            "sampled level-set CSV row width does not match mesh.nx");
        ++rows;
        if (rows > ny)
          throw std::invalid_argument(
            "sampled level-set CSV has more rows than mesh.ny");
      }
    if (rows != ny || samples.size() != static_cast<std::size_t>(nx) * ny)
      throw std::invalid_argument(
        "sampled level-set CSV row count does not match mesh.ny");
    topd2::geometry::SampledLevelSet2D level_set(
      x_min,x_max,y_min,y_max,nx,ny,std::move(samples));
    const auto &reference = root.get_child("implicit_heat_reference");
    topd2::models::ImplicitHeatDensityOptions2D density_options;
    const double density = reference.get<double>("density");
    density_options.minimum_density = reference.get<double>("minimum_density");
    density_options.minimum_conductivity_ratio =
      reference.get<double>("minimum_conductivity_ratio");
    density_options.simp_exponent = reference.get<double>("simp_exponent");
    density_options.nitsche_penalty = reference.get<double>("nitsche_penalty");
    density_options.ghost_penalty = reference.get<double>("ghost_penalty");
    const std::string preconditioner_name =
      reference.get<std::string>("preconditioner", "ssor");
    if (preconditioner_name == "ssor")
      density_options.preconditioner =
        topd2::models::ImplicitHeatPreconditioner2D::ssor;
    else if (preconditioner_name == "jacobi")
      density_options.preconditioner =
        topd2::models::ImplicitHeatPreconditioner2D::jacobi;
    else if (preconditioner_name == "chebyshev")
      density_options.preconditioner =
        topd2::models::ImplicitHeatPreconditioner2D::chebyshev;
    else
      throw std::invalid_argument(
        "implicit_heat_reference.preconditioner must be ssor, jacobi, or chebyshev");
    density_options.ssor_omega = reference.get<double>("ssor_omega", 1.4);
    density_options.chebyshev_degree =
      reference.get<unsigned int>("chebyshev_degree", 3);
    if (const auto source_samples = reference.get_optional<std::string>(
          "source_samples_file");
        source_samples && !source_samples->empty())
      {
        const std::filesystem::path source_path =
          case_path.parent_path() / *source_samples;
        if (!std::filesystem::is_regular_file(source_path) ||
            std::filesystem::file_size(source_path) > 16ULL * 1024 * 1024)
          throw std::invalid_argument(
            "sampled heat source CSV must be a regular file no larger than 16 MiB");
        std::ifstream source_stream(source_path);
        if (!source_stream)
          throw std::invalid_argument(
            "cannot open sampled heat source CSV: " + source_path.string());
        auto &source_values = density_options.source_nodal_values;
        source_values.reserve(static_cast<std::size_t>(nx) * ny);
        std::string source_line;
        unsigned int source_rows = 0;
        while (std::getline(source_stream, source_line))
          {
            if (source_line.empty() || source_line.back() == ',')
              throw std::invalid_argument(
                "sampled heat source CSV contains a blank row or trailing comma");
            std::istringstream source_row(source_line);
            std::string token;
            unsigned int columns = 0;
            while (std::getline(source_row, token, ','))
              {
                const auto first = token.find_first_not_of(" \t\r");
                const auto last = token.find_last_not_of(" \t\r");
                if (first == std::string::npos)
                  throw std::invalid_argument(
                    "sampled heat source CSV has an empty value");
                token = token.substr(first, last - first + 1);
                std::size_t consumed = 0;
                const double value = std::stod(token, &consumed);
                if (consumed != token.size() || !std::isfinite(value) ||
                    value < 0.0)
                  throw std::invalid_argument(
                    "sampled heat source values must be finite and nonnegative");
                source_values.push_back(value);
                ++columns;
              }
            if (columns != nx)
              throw std::invalid_argument(
                "sampled heat source CSV row width does not match mesh.nx");
            ++source_rows;
            if (source_rows > ny)
              throw std::invalid_argument(
                "sampled heat source CSV has more rows than mesh.ny");
          }
        if (source_rows != ny ||
            source_values.size() != static_cast<std::size_t>(nx) * ny)
          throw std::invalid_argument(
            "sampled heat source CSV row count does not match mesh.ny");
      }
    if (const auto tags = reference.get_child_optional(
          "dirichlet_box_boundary_tags"))
      {
        const std::set<unsigned int> allowed_tags{
          topd2::models::implicit_heat_box_x_min_tag_2d,
          topd2::models::implicit_heat_box_x_max_tag_2d,
          topd2::models::implicit_heat_box_y_min_tag_2d,
          topd2::models::implicit_heat_box_y_max_tag_2d};
        std::set<unsigned int> unique_tags;
        for (const auto &entry : *tags)
          {
            const auto tag = entry.second.get_value<unsigned int>();
            if (allowed_tags.count(tag) == 0 ||
                !unique_tags.insert(tag).second)
              throw std::invalid_argument(
                "implicit_heat_reference.dirichlet_box_boundary_tags must contain unique box tags 10, 11, 12, or 13");
            density_options.dirichlet_box_boundary_tags.push_back(tag);
          }
      }
    if (const auto boundary_values = reference.get_child_optional(
          "dirichlet_box_boundary_values"))
      {
        const std::map<std::string, unsigned int> allowed_keys{
          {"10", topd2::models::implicit_heat_box_x_min_tag_2d},
          {"11", topd2::models::implicit_heat_box_x_max_tag_2d},
          {"12", topd2::models::implicit_heat_box_y_min_tag_2d},
          {"13", topd2::models::implicit_heat_box_y_max_tag_2d}};
        const std::set<unsigned int> selected_tags(
          density_options.dirichlet_box_boundary_tags.begin(),
          density_options.dirichlet_box_boundary_tags.end());
        std::set<unsigned int> seen_tags;
        for (const auto &entry : *boundary_values)
          {
            const auto key = allowed_keys.find(entry.first);
            if (key == allowed_keys.end())
              throw std::invalid_argument(
                "implicit_heat_reference.dirichlet_box_boundary_values keys must be canonical box tags 10, 11, 12, or 13");
            if (selected_tags.count(key->second) == 0)
              throw std::invalid_argument(
                "implicit_heat_reference.dirichlet_box_boundary_values may only specify tags selected in dirichlet_box_boundary_tags");
            if (!seen_tags.insert(key->second).second)
              throw std::invalid_argument(
                "implicit_heat_reference.dirichlet_box_boundary_values must not repeat a box tag");
            const double value = entry.second.get_value<double>();
            if (!std::isfinite(value))
              throw std::invalid_argument(
                "implicit_heat_reference.dirichlet_box_boundary_values values must be finite numbers");
            density_options.dirichlet_box_boundary_values.emplace_back(
              key->second, value);
          }
      }
    if (const auto boundary_samples = reference.get_child_optional(
          "dirichlet_box_boundary_samples_files"))
      {
        const std::map<std::string, unsigned int> allowed_keys{
          {"10", topd2::models::implicit_heat_box_x_min_tag_2d},
          {"11", topd2::models::implicit_heat_box_x_max_tag_2d},
          {"12", topd2::models::implicit_heat_box_y_min_tag_2d},
          {"13", topd2::models::implicit_heat_box_y_max_tag_2d}};
        const std::set<unsigned int> selected_tags(
          density_options.dirichlet_box_boundary_tags.begin(),
          density_options.dirichlet_box_boundary_tags.end());
        std::set<unsigned int> specified_tags;
        for (const auto &[tag, value] :
             density_options.dirichlet_box_boundary_values)
          {
            (void)value;
            specified_tags.insert(tag);
          }
        for (const auto &entry : *boundary_samples)
          {
            const auto key = allowed_keys.find(entry.first);
            if (key == allowed_keys.end())
              throw std::invalid_argument(
                "implicit_heat_reference.dirichlet_box_boundary_samples_files keys must be canonical box tags 10, 11, 12, or 13");
            if (selected_tags.count(key->second) == 0)
              throw std::invalid_argument(
                "implicit_heat_reference.dirichlet_box_boundary_samples_files may only specify selected tags");
            if (!specified_tags.insert(key->second).second)
              throw std::invalid_argument(
                "a selected boundary tag cannot have both scalar and sampled values");
            const std::filesystem::path path =
              case_path.parent_path() / entry.second.get_value<std::string>();
            if (!std::filesystem::is_regular_file(path) ||
                std::filesystem::file_size(path) > 16ULL * 1024 * 1024)
              throw std::invalid_argument(
                "sampled heat boundary CSV must be a regular file no larger than 16 MiB");
            std::ifstream stream(path);
            if (!stream)
              throw std::invalid_argument(
                "cannot open sampled heat boundary CSV: " + path.string());
            std::vector<double> values;
            values.reserve(static_cast<std::size_t>(nx) * ny);
            std::string csv_line;
            unsigned int row_count = 0;
            while (std::getline(stream, csv_line))
              {
                if (csv_line.empty() || csv_line.back() == ',')
                  throw std::invalid_argument(
                    "sampled heat boundary CSV contains a blank row or trailing comma");
                std::istringstream row(csv_line);
                std::string token;
                unsigned int column_count = 0;
                while (std::getline(row, token, ','))
                  {
                    const auto first = token.find_first_not_of(" \t\r");
                    const auto last = token.find_last_not_of(" \t\r");
                    if (first == std::string::npos)
                      throw std::invalid_argument(
                        "sampled heat boundary CSV has an empty value");
                    token = token.substr(first, last - first + 1);
                    std::size_t consumed = 0;
                    const double value = std::stod(token, &consumed);
                    if (consumed != token.size() || !std::isfinite(value))
                      throw std::invalid_argument(
                        "sampled heat boundary values must be finite numbers");
                    values.push_back(value);
                    ++column_count;
                  }
                if (column_count != nx)
                  throw std::invalid_argument(
                    "sampled heat boundary CSV row width does not match mesh.nx");
                ++row_count;
                if (row_count > ny)
                  throw std::invalid_argument(
                    "sampled heat boundary CSV row count exceeds mesh.ny");
              }
            if (row_count != ny ||
                values.size() != static_cast<std::size_t>(nx) * ny)
              throw std::invalid_argument(
                "sampled heat boundary CSV row count does not match mesh.ny");
            density_options.dirichlet_box_boundary_nodal_values.emplace_back(
              key->second, std::move(values));
          }
      }
    const double source = reference.get<double>("source");
    density_options.source = source;
    if (!std::isfinite(density) || density < density_options.minimum_density ||
        density > 1.0 || !std::isfinite(density_options.minimum_density) ||
        density_options.minimum_density <= 0.0 ||
        density_options.minimum_density > 1.0 ||
        !std::isfinite(density_options.minimum_conductivity_ratio) ||
        density_options.minimum_conductivity_ratio <= 0.0 ||
        density_options.minimum_conductivity_ratio > 1.0 ||
        !std::isfinite(density_options.simp_exponent) ||
        density_options.simp_exponent <= 0.0 ||
        !std::isfinite(density_options.nitsche_penalty) ||
        density_options.nitsche_penalty <= 0.0 ||
        !std::isfinite(density_options.ghost_penalty) ||
        density_options.ghost_penalty < 0.0 ||
        !std::isfinite(source) || source <= 0.0)
      throw std::invalid_argument(
        "unsupported sampled heat reference material/source settings");
    const auto domain = topd2::geometry::make_cut_cell_domain_2d(level_set,12);
    std::vector<double> active_density(
      domain.active_background_cell_indices.size(),density);
    const auto result = topd2::models::solve_implicit_heat_density_2d(
      level_set,active_density,density_options);
    std::cout << std::setprecision(17)
              << "{\"analysis\":\"sampled_implicit_heat_fixed_density\""
              << ",\"background_cells\":" << result.background_cells
              << ",\"active_cells\":" << result.active_cells
              << ",\"intersected_cells\":" << result.intersected_cells
              << ",\"degrees_of_freedom\":" << result.degrees_of_freedom
              << ",\"cg_iterations\":" << result.cg_iterations
              << ",\"preconditioner\":\""
              << (density_options.preconditioner ==
                    topd2::models::ImplicitHeatPreconditioner2D::ssor
                    ? "ssor" :
                  density_options.preconditioner ==
                    topd2::models::ImplicitHeatPreconditioner2D::jacobi
                    ? "jacobi" : "chebyshev") << "\""
              << ",\"ssor_omega\":" << density_options.ssor_omega
              << ",\"chebyshev_degree\":"
              << density_options.chebyshev_degree
              << ",\"preconditioner_setup_seconds\":"
              << result.preconditioner_setup_seconds
              << ",\"linear_solve_seconds\":"
              << result.linear_solve_seconds
              << ",\"minimum_intersected_volume_fraction\":"
              << result.minimum_intersected_volume_fraction
              << ",\"empty_intersected_cells\":"
              << result.empty_intersected_cell_count
              << ",\"inside_area\":" << result.inside_area
              << ",\"thermal_compliance\":" << result.thermal_compliance
              << ",\"generated_heat\":" << result.generated_heat
              << ",\"relative_heat_balance\":" << result.relative_heat_balance
              << ",\"relative_algebraic_residual\":"
              << result.relative_algebraic_residual
              << ",\"exterior_dirichlet_measure\":"
              << result.exterior_dirichlet_measure
              << ",\"design_volume_fraction\":" << result.design_volume_fraction
              << ",\"reference_density\":" << density << "}\n";
  }

  std::string json_string(const std::string &value)
  {
    std::ostringstream escaped;
    for (const unsigned char character : value)
      switch (character)
        {
          case '"': escaped << "\\\""; break;
          case '\\': escaped << "\\\\"; break;
          case '\b': escaped << "\\b"; break;
          case '\f': escaped << "\\f"; break;
          case '\n': escaped << "\\n"; break;
          case '\r': escaped << "\\r"; break;
          case '\t': escaped << "\\t"; break;
          default:
            if (character < 0x20)
              escaped << "\\u00" << std::hex << std::setw(2)
                      << std::setfill('0') << static_cast<unsigned int>(character)
                      << std::dec << std::setfill(' ');
            else
              escaped << static_cast<char>(character);
        }
    return escaped.str();
  }

  void run_sampled_heat_nested_optimization(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    if (options.size() != 3 || options.count("--sampled-heat-nested-optimization") == 0 ||
        options.count("--sampled-level-set") == 0 ||
        options.count("--output-prefix") == 0)
      throw std::invalid_argument(
        "sampled heat nested optimization accepts only --sampled-heat-nested-optimization, --sampled-level-set, and --output-prefix");

    pt::ptree root;
    const std::filesystem::path case_path =
      required(options, "--sampled-heat-nested-optimization");
    std::ifstream case_stream(case_path);
    if (!case_stream)
      throw std::invalid_argument("cannot open sampled heat case JSON: " +
                                  case_path.string());
    pt::read_json(case_stream, root);
    if (root.get<std::string>("physics") != "heat" ||
        root.get<unsigned int>("dimension") != 2 ||
        root.get<std::string>("benchmark") !=
          "implicit_heat_nested_optimization" ||
        root.get<std::string>("run_mode") != "nested_density_optimization" ||
        root.get<std::string>("formulation") != "NAND" ||
        root.get<std::string>("optimizer") != "MMA" ||
        root.get<std::string>("backend", "serial") != "serial")
      throw std::invalid_argument(
        "sampled nested heat requires a serial 2D NAND MMA nested_density_optimization case");
    if (root.get<bool>("realization.enabled", false) ||
        !root.get_child("constraints").empty() ||
        !root.get_child("domain_regions").empty())
      throw std::invalid_argument(
        "sampled nested heat does not support realization, extra constraints, or domain regions");
    const auto &mesh = root.get_child("mesh");
    if (mesh.get<std::string>("type") != "sampled_level_set")
      throw std::invalid_argument(
        "sampled nested heat requires mesh.type=sampled_level_set");
    const unsigned int nx = mesh.get<unsigned int>("nx");
    const unsigned int ny = mesh.get<unsigned int>("ny");
    if (nx < 2 || ny < 2 || nx > 2048 || ny > 2048 ||
        static_cast<std::size_t>(nx) * ny > 100000)
      throw std::invalid_argument(
        "sampled level-set grid dimensions are invalid or exceed 100000 nodes");
    const auto &bounds = mesh.get_child("bounds");
    if (bounds.size() != 4)
      throw std::invalid_argument("mesh.bounds must contain xmin,xmax,ymin,ymax");
    auto bound = bounds.begin();
    const double x_min = bound++->second.get_value<double>();
    const double x_max = bound++->second.get_value<double>();
    const double y_min = bound++->second.get_value<double>();
    const double y_max = bound->second.get_value<double>();
    if (!std::isfinite(x_min) || !std::isfinite(x_max) ||
        !std::isfinite(y_min) || !std::isfinite(y_max) ||
        !(x_min < x_max) || !(y_min < y_max))
      throw std::invalid_argument("sampled heat bounds must be finite and ordered");

    const std::filesystem::path samples_path =
      required(options, "--sampled-level-set");
    if (!std::filesystem::is_regular_file(samples_path) ||
        std::filesystem::file_size(samples_path) > 16ULL * 1024 * 1024)
      throw std::invalid_argument(
        "sampled level-set CSV must be a regular file no larger than 16 MiB");
    std::ifstream samples_stream(samples_path);
    if (!samples_stream)
      throw std::invalid_argument("cannot open sampled level-set CSV: " +
                                  samples_path.string());
    std::vector<double> samples;
    samples.reserve(static_cast<std::size_t>(nx) * ny);
    std::string line;
    unsigned int rows = 0;
    while (std::getline(samples_stream, line))
      {
        if (line.empty() || line.back() == ',')
          throw std::invalid_argument(
            "sampled level-set CSV contains a blank row or trailing comma");
        std::istringstream row(line);
        std::string token;
        unsigned int columns = 0;
        while (std::getline(row, token, ','))
          {
            const auto first = token.find_first_not_of(" \t\r");
            const auto last = token.find_last_not_of(" \t\r");
            if (first == std::string::npos)
              throw std::invalid_argument("sampled level-set CSV has an empty value");
            token = token.substr(first, last - first + 1);
            std::size_t consumed = 0;
            const double value = std::stod(token, &consumed);
            if (consumed != token.size() || !std::isfinite(value))
              throw std::invalid_argument(
                "sampled level-set values must be finite numbers");
            samples.push_back(value);
            ++columns;
          }
        if (columns != nx)
          throw std::invalid_argument(
            "sampled level-set CSV row width does not match mesh.nx");
        if (++rows > ny)
          throw std::invalid_argument(
            "sampled level-set CSV has more rows than mesh.ny");
      }
    if (rows != ny || samples.size() != static_cast<std::size_t>(nx) * ny)
      throw std::invalid_argument(
        "sampled level-set CSV row count does not match mesh.ny");
    topd2::geometry::SampledLevelSet2D level_set(
      x_min, x_max, y_min, y_max, nx, ny, std::move(samples));

    const auto &reference = root.get_child("implicit_heat_reference");
    if (reference.get<std::string>("source_samples_file", "") != "" ||
        !reference.get_child("dirichlet_box_boundary_tags").empty() ||
        !reference.get_child("dirichlet_box_boundary_values").empty() ||
        !reference.get_child("dirichlet_box_boundary_samples_files").empty())
      throw std::invalid_argument(
        "nested cut heat currently supports a scalar source and no exterior box Dirichlet maps");

    const auto &optimization = root.get_child("optimization");
    const auto &nested = root.get_child("implicit_heat_nested_optimization");
    topd2::models::ImplicitHeatNestedOptions2D nested_options;
    const unsigned int maximum_active_cells =
      nested.get<unsigned int>("maximum_active_cells", 512);
    if (maximum_active_cells == 0 || maximum_active_cells > 16384)
      throw std::invalid_argument(
        "implicit_heat_nested_optimization.maximum_active_cells must be in [1,16384]");
    const auto cut_domain = topd2::geometry::make_cut_cell_domain_2d(
      level_set, 12);
    if (cut_domain.active_background_cell_indices.size() > maximum_active_cells)
      throw std::invalid_argument(
        "sampled cut domain exceeds implicit_heat_nested_optimization.maximum_active_cells");
    nested_options.maximum_iterations =
      optimization.get<unsigned int>("iterations");
    if (nested_options.maximum_iterations == 0 ||
        nested_options.maximum_iterations > 1000)
      throw std::invalid_argument(
        "nested heat optimization.iterations must be between 1 and 1000");
    nested_options.maximum_volume_fraction =
      optimization.get<double>("volume_fraction");
    nested_options.density_filter_radius =
      optimization.get<double>("filter_radius");
    nested_options.move_limit = optimization.get<double>("move_limit");
    nested_options.design_change_tolerance =
      optimization.get<double>("change_tolerance");
    nested_options.stable_updates = nested.get<unsigned int>("stable_updates", 5);
    if (nested_options.stable_updates == 0 || nested_options.stable_updates > 100)
      throw std::invalid_argument(
        "implicit_heat_nested_optimization.stable_updates must be between 1 and 100");
    auto &density = nested_options.density;
    density.minimum_density = optimization.get<double>("minimum_density");
    if (std::abs(density.minimum_density -
                 reference.get<double>("minimum_density")) > 1e-14)
      throw std::invalid_argument(
        "optimization.minimum_density must match implicit_heat_reference.minimum_density");
    const std::string initial_design_file =
      nested.get<std::string>("initial_design_file", "");
    if (!initial_design_file.empty())
      {
        const std::filesystem::path relative_path(initial_design_file);
        if (relative_path.is_absolute())
          throw std::invalid_argument(
            "nested initial design file must be case-relative");
        const std::filesystem::path initial_path =
          case_path.parent_path() / relative_path;
        if (!std::filesystem::is_regular_file(initial_path) ||
            std::filesystem::file_size(initial_path) > 16ULL * 1024 * 1024)
          throw std::invalid_argument(
            "nested initial design JSON must be a regular file no larger than 16 MiB");
        pt::ptree initial_root;
        std::ifstream initial_stream(initial_path);
        if (!initial_stream)
          throw std::invalid_argument(
            "cannot open nested initial design JSON: " + initial_path.string());
        pt::read_json(initial_stream, initial_root);
        if (initial_root.get<unsigned int>("schema_version") != 1 ||
            initial_root.get<std::string>("cell_order") !=
              "background_cells_row_major_yx")
          throw std::invalid_argument(
            "nested initial design schema or cell ordering is unsupported");
        const auto &grid_nodes = initial_root.get_child("grid_nodes");
        if (grid_nodes.size() != 2 ||
            grid_nodes.begin()->second.get_value<unsigned int>() != nx ||
            std::next(grid_nodes.begin())->second.get_value<unsigned int>() != ny)
          throw std::invalid_argument(
            "nested initial design grid does not match the sampled level set");
        const auto &initial_bounds = initial_root.get_child("bounds");
        const std::array<double, 4> expected_bounds{{
          x_min, x_max, y_min, y_max}};
        if (initial_bounds.size() != expected_bounds.size())
          throw std::invalid_argument(
            "nested initial design bounds do not match the sampled level set");
        auto initial_bound = initial_bounds.begin();
        for (const double expected : expected_bounds)
          if (initial_bound++->second.get_value<double>() != expected)
            throw std::invalid_argument(
              "nested initial design bounds do not match the sampled level set");
        const std::string level_set_sha256 =
          initial_root.get<std::string>("level_set_sha256");
        if (level_set_sha256.size() != 64 ||
            !std::all_of(level_set_sha256.begin(), level_set_sha256.end(),
              [](const unsigned char value) {
                return std::isxdigit(value) != 0;
              }))
          throw std::invalid_argument(
            "nested initial design must contain a level-set SHA-256 fingerprint");
        std::vector<double> background_design;
        background_design.reserve(static_cast<std::size_t>(nx - 1) * (ny - 1));
        for (const auto &entry : initial_root.get_child("values"))
          {
            const double value = entry.second.get_value<double>();
            if (!std::isfinite(value) || value < density.minimum_density ||
                value > 1.0)
              throw std::invalid_argument(
                "nested initial design values must be finite and within [minimum_density,1]");
            background_design.push_back(value);
          }
        if (background_design.size() !=
            static_cast<std::size_t>(nx - 1) * (ny - 1))
          throw std::invalid_argument(
            "nested initial design must provide one value per background cell");
        nested_options.initial_design_density.reserve(
          cut_domain.active_background_cell_indices.size());
        for (const std::size_t background_index :
             cut_domain.active_background_cell_indices)
          nested_options.initial_design_density.push_back(
            background_design[background_index]);
      }
    density.minimum_conductivity_ratio =
      reference.get<double>("minimum_conductivity_ratio");
    density.simp_exponent = reference.get<double>("simp_exponent");
    density.source = reference.get<double>("source");
    density.nitsche_penalty = reference.get<double>("nitsche_penalty");
    density.ghost_penalty = reference.get<double>("ghost_penalty");
    const std::string preconditioner =
      reference.get<std::string>("preconditioner", "ssor");
    if (preconditioner == "ssor")
      density.preconditioner =
        topd2::models::ImplicitHeatPreconditioner2D::ssor;
    else if (preconditioner == "jacobi")
      density.preconditioner =
        topd2::models::ImplicitHeatPreconditioner2D::jacobi;
    else if (preconditioner == "chebyshev")
      density.preconditioner =
        topd2::models::ImplicitHeatPreconditioner2D::chebyshev;
    else
      throw std::invalid_argument(
        "implicit_heat_reference.preconditioner must be ssor, jacobi, or chebyshev");
    density.ssor_omega = reference.get<double>("ssor_omega", 1.4);
    density.chebyshev_degree = reference.get<unsigned int>("chebyshev_degree", 3);

    const auto result = topd2::models::optimize_implicit_heat_nested_2d(
      level_set, nested_options);
    const std::filesystem::path output_prefix =
      required(options, "--output-prefix");
    if (!output_prefix.parent_path().empty())
      std::filesystem::create_directories(output_prefix.parent_path());
    const std::filesystem::path history_path = output_prefix.string() + ".csv";
    const std::filesystem::path design_path = output_prefix.string() + ".design.csv";
    const std::filesystem::path physical_path =
      output_prefix.string() + ".physical-density.csv";
    const std::filesystem::path optimization_path =
      output_prefix.string() + ".optimization.json";

    const auto write_history = [&]() {
      std::ofstream output(history_path);
      if (!output)
        throw std::runtime_error("cannot write nested heat history: " +
                                 history_path.string());
      output << std::setprecision(17)
             << "iteration,compliance,volume_fraction,max_design_change,CG_iterations,relative_residual,relative_heat_balance\n";
      for (const auto &row : result.history)
        output << row.iteration << ',' << row.compliance << ','
               << row.volume_fraction << ',' << row.maximum_design_change << ','
               << row.cg_iterations << ',' << row.relative_residual << ','
               << row.relative_heat_balance << '\n';
      if (!output)
        throw std::runtime_error("failed writing nested heat history");
    };
    write_history();
    const auto write_density = [&](const std::filesystem::path &path,
                                   const std::vector<double> &values,
                                   const bool physical) {
      if (values.size() != result.final_analysis.active_background_cell_indices.size() ||
          result.final_analysis.cell_inside_areas.size() != values.size())
        throw std::runtime_error("nested heat density output size mismatch");
      std::ofstream output(path);
      if (!output)
        throw std::runtime_error("cannot write nested heat density: " + path.string());
      output << std::setprecision(17)
             << (physical ?
                 "active_index,background_cell,inside_area,physical_density\n" :
                 "active_index,background_cell,inside_area,design_density\n");
      for (std::size_t i = 0; i < values.size(); ++i)
        output << i << ',' << result.final_analysis.active_background_cell_indices[i]
               << ',' << result.final_analysis.cell_inside_areas[i] << ','
               << values[i] << '\n';
      if (!output)
        throw std::runtime_error("failed writing nested heat density");
    };
    write_density(design_path, result.final_design_density, false);
    write_density(physical_path, result.final_physical_density, true);

    const double initial_compliance =
      result.initial_analysis.thermal_compliance;
    const double initial_volume = result.initial_analysis.design_volume_fraction;
    const double final_compliance = result.final_analysis.thermal_compliance;
    const double final_volume = result.final_analysis.design_volume_fraction;
    const unsigned int active_cells = result.final_analysis.active_cells;
    const unsigned int dofs = result.final_analysis.degrees_of_freedom;
    {
      std::ofstream output(optimization_path);
      if (!output)
        throw std::runtime_error("cannot write nested heat optimization summary: " +
                                 optimization_path.string());
      output << std::setprecision(17)
             << "{\"analysis\":\"sampled_implicit_heat_nested_optimization\","
             << "\"formulation\":\"NAND\",\"optimizer\":\"MMA\","
             << "\"stop_reason\":\"" << json_string(result.stop_reason) << "\","
             << "\"iterations\":" << result.history.size() << ','
             << "\"stable_update_count\":" << result.stable_update_count << ','
             << "\"initial_compliance\":" << initial_compliance << ','
             << "\"initial_volume_fraction\":" << initial_volume << ','
             << "\"final_compliance\":" << final_compliance << ','
             << "\"volume_fraction\":" << final_volume << ','
             << "\"active_cells\":" << active_cells << ','
             << "\"degrees_of_freedom\":" << dofs << ','
             << "\"relative_residual\":"
             << result.final_analysis.relative_algebraic_residual << ','
             << "\"relative_heat_balance\":"
             << result.final_analysis.relative_heat_balance << ','
             << "\"maximum_volume_fraction\":"
             << nested_options.maximum_volume_fraction << ','
             << "\"filter_radius\":" << nested_options.density_filter_radius << ','
             << "\"move_limit\":" << nested_options.move_limit << ','
             << "\"design_change_tolerance\":"
             << nested_options.design_change_tolerance << ','
             << "\"history_file\":\"" << json_string(history_path.string()) << "\","
             << "\"design_file\":\"" << json_string(design_path.string()) << "\","
             << "\"physical_density_file\":\""
             << json_string(physical_path.string()) << "\"}\n";
      if (!output)
        throw std::runtime_error("failed writing nested heat optimization summary");
    }
    std::cout << std::setprecision(17)
              << "{\"analysis\":\"sampled_implicit_heat_nested_optimization\","
              << "\"formulation\":\"NAND\",\"optimizer\":\"MMA\","
              << "\"stop_reason\":\"" << json_string(result.stop_reason) << "\","
              << "\"iterations\":" << result.history.size() << ','
              << "\"stable_update_count\":" << result.stable_update_count << ','
              << "\"initial_compliance\":" << initial_compliance << ','
              << "\"initial_volume_fraction\":" << initial_volume << ','
              << "\"final_compliance\":" << final_compliance << ','
              << "\"volume_fraction\":" << final_volume << ','
              << "\"active_cells\":" << active_cells << ','
              << "\"degrees_of_freedom\":" << dofs << ','
              << "\"relative_residual\":"
              << result.final_analysis.relative_algebraic_residual << ','
              << "\"relative_heat_balance\":"
              << result.final_analysis.relative_heat_balance << ','
              << "\"history_file\":\"" << json_string(history_path.string()) << "\","
              << "\"design_file\":\"" << json_string(design_path.string()) << "\","
              << "\"physical_density_file\":\""
              << json_string(physical_path.string()) << "\","
              << "\"optimization_file\":\""
              << json_string(optimization_path.string()) << "\"}\n";
  }

  topd2::HeatSourceRegions heat_source_regions(
    const std::unordered_map<std::string, std::string> &options,
    const unsigned int dimension)
  {
    const auto found = options.find("--heat-source-regions-json");
    namespace pt = boost::property_tree;
    pt::ptree root;
    if (found != options.end())
      {
        std::istringstream input(found->second);
        pt::read_json(input, root);
      }
    topd2::HeatSourceRegions regions;
    for (const auto &entry : root)
      {
        const auto &region = entry.second;
        topd2::HeatSourceRegion value;
        value.name = region.get<std::string>("name");
        value.additional_intensity = region.get<double>("intensity");
        const auto &bounds = region.get_child("bounds");
        const std::array<std::string, 3> axes{{"x", "y", "z"}};
        if (bounds.size() != dimension)
          throw std::invalid_argument("heat source region bounds axes do not match dimension");
        for (unsigned int axis = 0; axis < dimension; ++axis)
          {
            const auto &interval = bounds.get_child(axes[axis]);
            if (interval.size() != 2)
              throw std::invalid_argument("heat source region bounds must be two-value intervals");
            auto item = interval.begin();
            value.lower[axis] = item++->second.get_value<double>();
            value.upper[axis] = item->second.get_value<double>();
          }
        regions.push_back(std::move(value));
      }
    if (const auto sampled = options.find("--heat-source-samples-csv");
        sampled != options.end())
      {
        if (dimension != 2 && dimension != 3)
          throw std::invalid_argument(
            "sampled heat sources require a 2D or 3D problem");
        std::ifstream file(sampled->second);
        if (!file)
          throw std::invalid_argument("cannot open sampled heat source CSV: " +
                                      sampled->second);
        if (std::filesystem::file_size(sampled->second) > 256 * 1024)
          throw std::invalid_argument(
            "sampled heat source CSV must be at most 256 KiB");
        topd2::HeatSourceRegion grid;
        grid.name = "__sampled_grid";
        grid.is_sampled_grid = true;
        grid.sampled_nz = 0;
        std::string line;
        unsigned int rows_in_layer = 0;
        unsigned int expected_rows_in_layer = 0;
        bool separator_at_end = false;
        const auto finish_layer = [&]() {
          if (rows_in_layer == 0)
            throw std::invalid_argument(
              "sampled heat source CSV contains an empty z layer");
          if (expected_rows_in_layer == 0)
            expected_rows_in_layer = rows_in_layer;
          else if (rows_in_layer != expected_rows_in_layer)
            throw std::invalid_argument(
              "sampled heat source CSV z layers must have equal row counts");
          if (grid.sampled_nz == 0)
            grid.sampled_ny = rows_in_layer;
          ++grid.sampled_nz;
          rows_in_layer = 0;
        };
        while (std::getline(file, line))
          {
            const auto first_nonspace = line.find_first_not_of(" \t\r");
            if (first_nonspace == std::string::npos)
              {
                if (dimension != 3 || separator_at_end)
                  throw std::invalid_argument(
                    "blank sampled heat source rows separate 3D z layers only");
                finish_layer();
                separator_at_end = true;
                continue;
              }
            separator_at_end = false;
            line = line.substr(first_nonspace);
            if (line.back() == ',')
              throw std::invalid_argument(
                "sampled heat source CSV rows must not end with a comma");
            std::istringstream row(line);
            std::string field;
            unsigned int columns = 0;
            while (std::getline(row, field, ','))
              {
                const auto first = field.find_first_not_of(" \t\r");
                const auto last = field.find_last_not_of(" \t\r");
                if (first == std::string::npos)
                  throw std::invalid_argument(
                    "sampled heat source CSV values must be numeric");
                field = field.substr(first, last - first + 1);
                std::size_t consumed = 0;
                const double value = std::stod(field, &consumed);
                if (consumed != field.size() || !std::isfinite(value) || value < 0.0)
                  throw std::invalid_argument(
                    "sampled heat source CSV values must be finite and nonnegative");
                grid.sampled_values.push_back(value);
                ++columns;
                if (grid.sampled_values.size() > 4096)
                  throw std::invalid_argument(
                    "sampled heat source CSV may contain at most 4096 samples");
              }
            if (grid.sampled_nx == 0)
              grid.sampled_nx = columns;
            else if (columns != grid.sampled_nx)
              throw std::invalid_argument(
                "sampled heat source CSV rows must have equal lengths");
            ++rows_in_layer;
          }
        if (separator_at_end)
          throw std::invalid_argument(
            "sampled heat source CSV must not end with a blank z separator");
        if (rows_in_layer != 0)
          finish_layer();
        if (grid.sampled_nx < 2 || grid.sampled_ny < 2 ||
            (dimension == 3 && grid.sampled_nz < 2) ||
            (dimension == 2 && grid.sampled_nz != 1) ||
            grid.sampled_values.size() !=
              static_cast<std::size_t>(grid.sampled_nx) * grid.sampled_ny *
                grid.sampled_nz)
          throw std::invalid_argument(
            "sampled heat source CSV must be a rectangular 2D grid or 3D z stack with at least two samples per axis");
        regions.push_back(std::move(grid));
      }
    topd2::validate_heat_source_regions(regions, dimension);
    return regions;
  }

  std::vector<double> read_initial_design(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--initial-design-csv");
    if (found == options.end())
      return {};
    if (std::filesystem::file_size(found->second) > 64ULL * 1024 * 1024)
      throw std::invalid_argument("initial design CSV must be at most 64 MiB");
    std::ifstream input(found->second);
    if (!input)
      throw std::invalid_argument("cannot open initial design CSV: " +
                                  found->second);
    std::string line;
    if (!std::getline(input, line) || line != "active_design_index,design_value")
      throw std::invalid_argument(
        "initial design CSV must start with active_design_index,design_value");
    std::vector<double> values;
    while (std::getline(input, line))
      {
        if (line.empty())
          throw std::invalid_argument("initial design CSV has an empty row");
        std::istringstream row(line);
        std::string index_field, value_field, extra;
        if (!std::getline(row, index_field, ',') ||
            !std::getline(row, value_field, ',') ||
            std::getline(row, extra, ','))
          throw std::invalid_argument(
            "initial design CSV rows must have exactly two columns");
        std::size_t index_consumed = 0;
        const auto index = std::stoull(index_field, &index_consumed);
        if (index_consumed != index_field.size() || index != values.size())
          throw std::invalid_argument(
            "initial design CSV indices must be contiguous from zero");
        std::size_t value_consumed = 0;
        const double value = std::stod(value_field, &value_consumed);
        if (value_consumed != value_field.size() || !std::isfinite(value))
          throw std::invalid_argument(
            "initial design CSV values must be finite numbers");
        values.push_back(value);
      }
    return values;
  }

  void write_heat_design_csv(const std::vector<double> &design,
                             const std::string &path)
  {
    std::ofstream output(path);
    if (!output)
      throw std::runtime_error("cannot open heat design CSV: " + path);
    output << "active_design_index,design_value\n" << std::setprecision(17);
    for (std::size_t i = 0; i < design.size(); ++i)
      output << i << ',' << design[i] << '\n';
    if (!output)
      throw std::runtime_error("failed writing heat design CSV: " + path);
  }

  topd2::DomainRegions2D domain_regions(
    const std::unordered_map<std::string, std::string> &options,
    const unsigned int dimension)
  {
    const auto found = options.find("--domain-regions-json");
    if (found == options.end())
      return {};
    if (dimension != 2)
      throw std::invalid_argument(
        "domain regions currently require generated 2D meshes");
    namespace pt = boost::property_tree;
    pt::ptree root;
    std::istringstream input(found->second);
    pt::read_json(input, root);
    topd2::DomainRegions2D regions;
    for (const auto &entry : root)
      {
        const auto &item = entry.second;
        topd2::DomainRegion2D region;
        region.name = item.get<std::string>("name");
        region.material_scale = item.get<double>("material_scale", 1.0);
        region.poisson_ratio = item.get<double>("poisson_ratio", -2.0);
        const auto role = item.get<std::string>("role");
        if (role == "design")
          region.role = topd2::DomainRegionRole::design;
        else if (role == "nondesign_solid")
          region.role = topd2::DomainRegionRole::nondesign_solid;
        else if (role == "nondesign_void")
          region.role = topd2::DomainRegionRole::nondesign_void;
        else
          throw std::invalid_argument(
            "domain region role must be design, nondesign_solid, or nondesign_void");
        const auto &bounds = item.get_child("bounds");
        const std::array<std::string, 2> axes{{"x", "y"}};
        if (bounds.size() != axes.size())
          throw std::invalid_argument(
            "2D domain region bounds must define x and y intervals");
        for (unsigned int axis = 0; axis < axes.size(); ++axis)
          {
            const auto &interval = bounds.get_child(axes[axis]);
            if (interval.size() != 2)
              throw std::invalid_argument(
                "domain region bounds must be two-value intervals");
            auto value = interval.begin();
            region.lower[axis] = value++->second.get_value<double>();
            region.upper[axis] = value->second.get_value<double>();
          }
        regions.push_back(std::move(region));
      }
    return regions;
  }

  std::vector<topd2::HeatDomainRegionRole> heat_cell_roles(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--heat-cell-roles-json");
    if (found == options.end())
      return {};
    namespace pt = boost::property_tree;
    pt::ptree root;
    std::istringstream input(found->second);
    pt::read_json(input, root);
    std::vector<topd2::HeatDomainRegionRole> roles;
    for (const auto &entry : root)
      {
        const auto code = entry.second.get_value<unsigned int>();
        if (code == 0)
          roles.push_back(topd2::HeatDomainRegionRole::design);
        else if (code == 1)
          roles.push_back(topd2::HeatDomainRegionRole::nondesign_solid);
        else if (code == 2)
          roles.push_back(topd2::HeatDomainRegionRole::nondesign_void);
        else
          throw std::invalid_argument(
            "heat cell role codes must be 0 (design), 1 (solid), or 2 (void)");
      }
    return roles;
  }

  std::vector<std::pair<unsigned int, unsigned int>> gmsh_boundary_remapping(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--gmsh-boundary-remapping");
    if (found == options.end())
      return {};
    std::vector<std::pair<unsigned int, unsigned int>> mapping;
    std::istringstream input(found->second);
    std::string item;
    while (std::getline(input, item, ','))
      {
        const auto separator = item.find(':');
        if (separator == std::string::npos)
          throw std::invalid_argument(
            "--gmsh-boundary-remapping items must be physical:solver IDs");
        std::size_t consumed_physical = 0, consumed_solver = 0;
        const auto physical = std::stoul(item.substr(0, separator), &consumed_physical);
        const auto solver = std::stoul(item.substr(separator + 1), &consumed_solver);
        if (consumed_physical != separator ||
            consumed_solver != item.size() - separator - 1 || solver > 4)
          throw std::invalid_argument("invalid Gmsh heat boundary remapping");
        mapping.emplace_back(static_cast<unsigned int>(physical),
                             static_cast<unsigned int>(solver));
      }
    return mapping;
  }

  topd2::HeatBoundaryFluxes2D gmsh_heat_boundary_fluxes(
    const std::unordered_map<std::string, std::string> &options,
    const std::string &option = "--gmsh-heat-boundary-fluxes",
    const unsigned int dimension = 2)
  {
    const auto found = options.find(option);
    if (found == options.end())
      return {};
    topd2::HeatBoundaryFluxes2D fluxes;
    std::set<unsigned int> seen_ids;
    std::istringstream input(found->second);
    std::string item;
    while (std::getline(input, item, ','))
      {
        const auto separator = item.find(':');
        if (separator == std::string::npos)
          throw std::invalid_argument(
            "--gmsh-heat-boundary-fluxes items must be canonical-id:value");
        std::size_t consumed_id = 0, consumed_flux = 0;
        const auto id = std::stoul(item.substr(0, separator), &consumed_id);
        const double flux = std::stod(item.substr(separator + 1), &consumed_flux);
        if (consumed_id != separator ||
            consumed_flux != item.size() - separator - 1 || id >= 2*dimension ||
            (option == "--generated-heat-boundary-fluxes" && id == 0) ||
            !std::isfinite(flux) || flux == 0.0 ||
            !seen_ids.insert(static_cast<unsigned int>(id)).second)
          throw std::invalid_argument(
            "invalid heat flux: use unique non-sink face IDs and finite nonzero values");
        fluxes.emplace_back(static_cast<unsigned int>(id), flux);
      }
    return fluxes;
  }

  topd2::DomainRegions3D domain_regions_3d(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--domain-regions-json");
    if (found == options.end())
      return {};
    namespace pt = boost::property_tree;
    pt::ptree root;
    std::istringstream input(found->second);
    pt::read_json(input, root);
    topd2::DomainRegions3D regions;
    for (const auto &entry : root)
      {
        const auto &item = entry.second;
        topd2::DomainRegion3D region;
        region.name = item.get<std::string>("name");
        region.material_scale = item.get<double>("material_scale", 1.0);
        region.poisson_ratio = item.get<double>("poisson_ratio", -2.0);
        const auto role = item.get<std::string>("role");
        if (role == "design")
          region.role = topd2::DomainRegionRole::design;
        else if (role == "nondesign_solid")
          region.role = topd2::DomainRegionRole::nondesign_solid;
        else if (role == "nondesign_void")
          region.role = topd2::DomainRegionRole::nondesign_void;
        else
          throw std::invalid_argument(
            "domain region role must be design, nondesign_solid, or nondesign_void");
        const auto &bounds = item.get_child("bounds");
        const std::array<std::string, 3> axes{{"x", "y", "z"}};
        if (bounds.size() != axes.size())
          throw std::invalid_argument(
            "3D domain region bounds must define x, y, and z intervals");
        for (unsigned int axis = 0; axis < axes.size(); ++axis)
          {
            const auto &interval = bounds.get_child(axes[axis]);
            if (interval.size() != 2)
              throw std::invalid_argument(
                "domain region bounds must be two-value intervals");
            auto value = interval.begin();
            region.lower[axis] = value++->second.get_value<double>();
            region.upper[axis] = value->second.get_value<double>();
          }
        regions.push_back(std::move(region));
      }
    return regions;
  }

  std::vector<topd2::HeatLoadCase> heat_load_cases(
    const std::unordered_map<std::string, std::string> &options,
    const unsigned int dimension)
  {
    const auto found = options.find("--heat-load-cases-json");
    if (found == options.end())
      return {};
    namespace pt = boost::property_tree;
    std::istringstream input(found->second);
    pt::ptree root;
    pt::read_json(input, root);
    std::vector<topd2::HeatLoadCase> cases;
    const std::array<std::string, 3> axes{{"x", "y", "z"}};
    for (const auto &entry : root)
      {
        if (!entry.first.empty())
          throw std::invalid_argument("heat load cases must be a JSON array");
        const auto &item = entry.second;
        topd2::HeatLoadCase load_case;
        load_case.name = item.get<std::string>("name");
        load_case.weight = item.get<double>("weight");
        load_case.heat_source = item.get<double>("heat_source");
        if (const auto fluxes = item.get_child_optional("boundary_fluxes"))
          for (const auto &[face, value] : *fluxes)
            {
              const unsigned int id = face == "x_max" ? 1 :
                face == "y_min" ? 2 : face == "y_max" ? 3 :
                dimension == 3 && face == "z_min" ? 4 :
                dimension == 3 && face == "z_max" ? 5 : 0;
              if (id == 0)
                throw std::invalid_argument("unsupported heat load-case flux face");
              load_case.boundary_fluxes.emplace_back(id, value.get_value<double>());
            }
        for (const auto &source_entry : item.get_child("source_regions"))
          {
            const auto &region = source_entry.second;
            topd2::HeatSourceRegion value;
            value.name = region.get<std::string>("name");
            value.additional_intensity = region.get<double>("intensity");
            const auto &bounds = region.get_child("bounds");
            if (bounds.size() != dimension)
              throw std::invalid_argument(
                "heat load-case source bounds do not match dimension");
            for (unsigned int axis = 0; axis < dimension; ++axis)
              {
                const auto &interval = bounds.get_child(axes[axis]);
                if (interval.size() != 2)
                  throw std::invalid_argument(
                    "heat source bounds must be two-value intervals");
                auto value_it = interval.begin();
                value.lower[axis] = value_it++->second.get_value<double>();
                value.upper[axis] = value_it->second.get_value<double>();
              }
            load_case.source_regions.push_back(std::move(value));
          }
        if (const auto sampled_path = item.get_optional<std::string>(
              "sampled_source"))
          {
            const std::unordered_map<std::string, std::string> sampled_options{
              {"--heat-source-samples-csv", *sampled_path}};
            auto sampled_regions = heat_source_regions(sampled_options,
                                                       dimension);
            load_case.source_regions.insert(
              load_case.source_regions.end(),
              std::make_move_iterator(sampled_regions.begin()),
              std::make_move_iterator(sampled_regions.end()));
          }
        if (const auto sink = item.get_child_optional("sink_patch"))
          {
            if (sink->size() != 2 || sink->get<std::string>("face") != "x_min")
              throw std::invalid_argument(
                "heat load-case sink_patch must name face x_min and ranges");
            const auto &ranges = sink->get_child("ranges");
            if (ranges.size() != dimension - 1)
              throw std::invalid_argument(
                "heat load-case sink ranges do not match dimension");
            const std::array<std::string, 2> sink_axes{{"y", "z"}};
            for (unsigned int axis = 0; axis < dimension - 1; ++axis)
              {
                const auto &interval = ranges.get_child(sink_axes[axis]);
                if (interval.size() != 2)
                  throw std::invalid_argument(
                    "heat load-case sink ranges must be two-value intervals");
                auto value_it = interval.begin();
                load_case.sink_bounds[2 * axis] =
                  value_it++->second.get_value<double>();
                load_case.sink_bounds[2 * axis + 1] =
                  value_it->second.get_value<double>();
              }
            load_case.has_sink_patch = true;
          }
        topd2::validate_heat_source_regions(load_case.source_regions, dimension);
        cases.push_back(std::move(load_case));
      }
    topd2::validate_heat_load_cases(cases, dimension);
    return cases;
  }

  std::vector<topd2::HeatResponseConstraint> heat_response_constraints(
    const std::unordered_map<std::string, std::string> &options,
    const unsigned int dimension)
  {
    const auto found = options.find("--heat-constraints-json");
    if (found == options.end())
      return {};
    namespace pt = boost::property_tree;
    std::istringstream input(found->second);
    pt::ptree root;
    pt::read_json(input, root);
    std::vector<topd2::HeatResponseConstraint> constraints;
    for (const auto &entry : root)
      {
        if (!entry.first.empty())
          throw std::invalid_argument(
            "heat response constraints must be a JSON array");
        const auto &item = entry.second;
        topd2::HeatResponseConstraint constraint;
        constraint.type = item.get<std::string>("type");
        constraint.upper_bound = item.get<double>("upper_bound");
        constraint.scale = item.get<double>("scale");
        if (constraint.type == "ks_maximum_temperature")
          constraint.ks_parameter = item.get<double>("ks_parameter");
        const auto &region = item.get_child("region");
        constraint.name = region.get<std::string>("name");
        const std::array<std::string, 3> axes{{"x", "y", "z"}};
        for (unsigned int axis = 0; axis < dimension; ++axis)
          {
            constraint.lower[axis] =
              region.get<double>(axes[axis] + "_min");
            constraint.upper[axis] =
              region.get<double>(axes[axis] + "_max");
          }
        constraints.push_back(std::move(constraint));
      }
    return constraints;
  }

  std::optional<boost::property_tree::ptree>
  elasticity_constraint_item(
    const std::unordered_map<std::string, std::string> &options,
    const std::string &type, const unsigned int occurrence = 0)
  {
    const auto found = options.find("--elasticity-constraints-json");
    if (found == options.end())
      return {};
    namespace pt = boost::property_tree;
    std::istringstream input(found->second);
    pt::ptree root;
    pt::read_json(input, root);
    if (root.empty() || root.size() > 2)
      throw std::invalid_argument("elasticity requires one or two response constraints");
    std::optional<pt::ptree> result;
    std::unordered_set<std::string> types;
    unsigned int matching = 0;
    for (const auto &entry : root)
      {
        const auto name = entry.second.get<std::string>("type");
        if (!entry.first.empty() ||
            (name != "displacement_projection" && name != "displacement_magnitude" &&
             name != "ks_maximum_von_mises_stress") ||
            (!types.insert(name).second && name != "ks_maximum_von_mises_stress"))
          throw std::invalid_argument("unsupported or duplicate elasticity response constraint");
        if (name == type && matching++ == occurrence)
          result = entry.second;
      }
    return result;
  }

  topd2::ElasticityLoadScope response_scope(const boost::property_tree::ptree &item)
  {
    const auto name = item.get_optional<std::string>("load_case");
    const auto aggregation = item.get_optional<std::string>("load_aggregation");
    if ((name && (name->empty() || aggregation)) ||
        (aggregation && *aggregation != "weighted_sum" && *aggregation != "worst_case"))
      throw std::invalid_argument("invalid response load selection");
    return {name.get_value_or(""), aggregation && *aggregation == "worst_case"};
  }

  std::string scope_json(const topd2::ElasticityLoadScope &scope)
  {
    if (!scope.load_case.empty())
      return ", \"load_case\": \"" + scope.load_case + "\"";
    return scope.worst_case ? ", \"load_aggregation\": \"worst_case\"" :
                              ", \"load_aggregation\": \"weighted_sum\"";
  }

  std::optional<topd2::ElasticityDisplacementProjectionConstraint2D>
  elasticity_displacement_constraint(
    const std::unordered_map<std::string, std::string> &options)
  {
    auto item = elasticity_constraint_item(options, "displacement_projection");
    const auto magnitude = elasticity_constraint_item(options, "displacement_magnitude");
    if (magnitude)
      {
        if (item)
          throw std::invalid_argument("only one displacement constraint is supported");
        item = magnitude;
      }
    const auto objective = options.find("--elasticity-displacement-objective-json");
    if (objective != options.end())
      {
        if (item || options.count("--elasticity-constraints-json"))
          throw std::invalid_argument("displacement objective cannot be combined with response constraints");
        std::istringstream input(objective->second);
        boost::property_tree::ptree root;
        boost::property_tree::read_json(input, root);
        item = root;
      }
    if (!item)
      return {};
    topd2::ElasticityDisplacementProjectionConstraint2D constraint;
    const auto &point = item->get_child("point");
    constraint.point = {{point.get<double>("x"), point.get<double>("y")}};
    constraint.magnitude = magnitude.has_value() ||
      (objective != options.end() &&
       item->get<std::string>("type", "") == "displacement_magnitude");
    if (!constraint.magnitude)
      {
        const auto &direction = item->get_child("direction");
        if (direction.size() != 2)
          throw std::invalid_argument(
            "elasticity displacement direction must have two components");
        auto component = direction.begin();
        constraint.direction[0] = component++->second.get_value<double>();
        constraint.direction[1] = component->second.get_value<double>();
      }
    constraint.scope = response_scope(*item);
    constraint.objective = objective != options.end();
    constraint.upper_bound = constraint.objective ? 0.0 : item->get<double>("upper_bound");
    constraint.scale = item->get<double>("scale");
    return constraint;
  }

  std::optional<topd2::DisplacementObjective3D>
  elasticity_displacement_objective_3d(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto item = options.find("--elasticity-displacement-objective-json");
    boost::property_tree::ptree root;
    bool constraint = false;
    if (item != options.end())
      {
        std::istringstream input(item->second);
        boost::property_tree::read_json(input, root);
      }
    else
      {
        auto spec = elasticity_constraint_item(options, "displacement_projection");
        if (!spec)
          spec = elasticity_constraint_item(options, "displacement_magnitude");
        if (!spec)
          return {};
        root = *spec;
        constraint = true;
      }
    topd2::DisplacementObjective3D result;
    const auto &point = root.get_child("point");
    result.point = {{point.get<double>("x"), point.get<double>("y"), point.get<double>("z")}};
    result.scale = root.get<double>("scale");
    result.constraint = constraint;
    if (constraint)
      {
        result.upper_bound = root.get<double>("upper_bound");
        result.load_case = root.get<std::string>("load_case", "");
      }
    result.magnitude = root.get<std::string>("type", "") == "displacement_magnitude";
    if (!result.magnitude)
      {
        const auto &direction = root.get_child("direction");
        if (direction.size() != 3)
          throw std::invalid_argument("3D displacement direction must have three components");
        unsigned int i = 0;
        for (const auto &component : direction)
          result.direction[i++] = component.second.get_value<double>();
      }
    return result;
  }

  template <std::size_t N>
  std::array<double, N> finite_array(const boost::property_tree::ptree &node)
  {
    if (node.size() != N)
      throw std::invalid_argument("incorrect array length in elasticity case");
    std::array<double, N> values{};
    std::size_t i = 0;
    for (const auto &entry : node)
      {
        const auto value = entry.second.get_value<double>();
        if (!entry.first.empty() || !std::isfinite(value))
          throw std::invalid_argument("expected finite elasticity array");
        values[i++] = value;
      }
    return values;
  }

  std::optional<topd2::ElasticityKsMaximumStressConstraint2D>
  elasticity_ks_maximum_stress_constraint(
    const std::unordered_map<std::string, std::string> &options,
    const unsigned int occurrence = 0)
  {
    const auto item = elasticity_constraint_item(options, "ks_maximum_von_mises_stress",
                                                 occurrence);
    if (!item)
      return {};
    topd2::ElasticityKsMaximumStressConstraint2D constraint;
    constraint.upper_bound = item->get<double>("upper_bound");
    constraint.scale = item->get<double>("scale");
    constraint.scope = response_scope(*item);
    constraint.ks_parameter = item->get<double>("ks_parameter");
    if (const auto region = item->get_child_optional("region"))
      constraint.sampling.region = finite_array<4>(*region);
    const auto sampling = item->get<std::string>("sampling", "state_solver_quadrature_points");
    if (sampling != "cell_centers" && sampling != "state_solver_quadrature_points")
      throw std::invalid_argument("unknown von Mises stress sampling rule");
    constraint.sampling.cell_centers = sampling == "cell_centers";
    return constraint;
  }

  topd2::HeatLoadCaseAggregation heat_load_case_aggregation(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--heat-case-aggregation");
    const std::string name = found == options.end() ?
      "weighted_sum" : found->second;
    if (name == "weighted_sum")
      return topd2::HeatLoadCaseAggregation::weighted_sum;
    if (name == "worst_case")
      return topd2::HeatLoadCaseAggregation::worst_case;
    throw std::invalid_argument(
      "--heat-case-aggregation must be weighted_sum or worst_case");
  }

  topd2::HeatSinkPatch3D parse_heat_sink_patch_3d(
    const std::unordered_map<std::string, std::string> &options)
  {
    return {optional_finite_number(options, "--heat-sink-y-min", 0.0),
            optional_finite_number(options, "--heat-sink-y-max", 1.0),
            optional_finite_number(options, "--heat-sink-z-min", 0.0),
            optional_finite_number(options, "--heat-sink-z-max", 1.0)};
  }

  topd2::HeatSinkPatch2D parse_heat_sink_patch_2d(
    const std::unordered_map<std::string, std::string> &options)
  {
    topd2::HeatSinkPatch2D patch{
      optional_finite_number(options, "--heat-sink-y-center", 0.5),
      optional_finite_number(options, "--heat-sink-y-width", 1.0),
      {}};
    const auto found = options.find("--heat-sink-y-patches-json");
    if (found != options.end())
      {
        if (options.count("--heat-sink-y-center") != 0 ||
            options.count("--heat-sink-y-width") != 0)
          throw std::invalid_argument(
            "use either --heat-sink-y-patches-json or scalar sink options");
        namespace pt = boost::property_tree;
        std::istringstream input(found->second);
        pt::ptree root;
        pt::read_json(input, root);
        if (root.size() < 2)
          throw std::invalid_argument(
            "--heat-sink-y-patches-json must contain at least two patches");
        for (const auto &entry : root)
          {
            if (!entry.first.empty())
              throw std::invalid_argument(
                "--heat-sink-y-patches-json must be a JSON array");
            const auto &item = entry.second;
            if (item.size() != 2)
              throw std::invalid_argument(
                "each 2D sink patch must contain center_y and width_y");
            const double center = item.get<double>("center_y");
            const double width = item.get<double>("width_y");
            patch.intervals.push_back(
              {{center - 0.5 * width, center + 0.5 * width}});
          }
      }
    topd2::validate_heat_sink_patch_2d(patch);
    return patch;
  }

  std::optional<boost::property_tree::ptree> body_force_tree(
    const boost::property_tree::ptree &item)
  {
    const auto inline_grid = item.get_child_optional("body_force");
    const auto file = item.get_optional<std::string>("body_force_file");
    if (inline_grid && file)
      throw std::invalid_argument("body force must use either a file or an inline grid");
    if (file)
      {
        std::ifstream input(*file);
        if (!input)
          throw std::invalid_argument("cannot open body-force grid");
        boost::property_tree::ptree result;
        boost::property_tree::read_json(input, result);
        return result;
      }
    if (inline_grid)
      return *inline_grid;
    return std::nullopt;
  }

  topd2::ElasticityBodyForceGrid2D body_force_grid_2d(
    const boost::property_tree::ptree &grid)
  {
    namespace pt = boost::property_tree;
    topd2::ElasticityBodyForceGrid2D value;
    value.nx = grid.get<unsigned int>("nx");
    value.ny = grid.get<unsigned int>("ny");
    auto pair = [](const pt::ptree &node) {
      std::array<double, 2> result{};
      unsigned int i = 0;
      for (const auto &entry : node)
        {
          if (!entry.first.empty() || i >= 2)
            throw std::invalid_argument("body-force vectors require two values");
          result[i++] = entry.second.get_value<double>();
        }
      if (i != 2 || !std::isfinite(result[0]) || !std::isfinite(result[1]))
        throw std::invalid_argument("body-force vectors must be finite pairs");
      return result;
    };
    value.lower = pair(grid.get_child("lower"));
    value.upper = pair(grid.get_child("upper"));
    for (const auto &entry : grid.get_child("values"))
      value.values.push_back(pair(entry.second));
    return value;
  }

  std::vector<topd2::ElasticityLoadCase2D> elasticity_load_cases(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--elasticity-load-cases-json");
    if (found == options.end())
      return {};
    namespace pt = boost::property_tree;
    std::istringstream input(found->second);
    pt::ptree root;
    pt::read_json(input, root);
    std::vector<topd2::ElasticityLoadCase2D> load_cases;
    const auto face_id = [](const std::string &name) -> unsigned int {
      if (name == "left") return 0;
      if (name == "right") return 1;
      if (name == "bottom") return 2;
      if (name == "top") return 3;
      throw std::invalid_argument("invalid support or traction face");
    };
    for (const auto &entry : root)
      {
        if (!entry.first.empty())
          throw std::invalid_argument(
            "elasticity load cases must be a JSON array");
        const auto &item = entry.second;
        if (const auto traction = item.get_child_optional("traction"))
          {
            if (item.size() != 4 || traction->size() != 3)
              throw std::invalid_argument("unexpected explicit traction fields");
            topd2::ElasticityLoadCase2D load;
            load.name = item.get<std::string>("name");
            load.weight = item.get<double>("weight");
            load.faces = topd2::ElasticityFaceLoading2D{
              face_id(item.get<std::string>("support")),
              face_id(traction->get<std::string>("side")),
              finite_array<2>(traction->get_child("range")),
              finite_array<2>(traction->get_child("vector"))};
            load_cases.push_back(load);
            continue;
          }
        const auto &patch = item.get_child("patch");
        load_cases.push_back({item.get<std::string>("name"),
                              item.get<double>("weight"),
                              item.get<double>("vertical_traction"),
                              {patch.get<double>("center_y"),
                               patch.get<double>("width_y")}});
        if (const auto grid = body_force_tree(item))
          {
            load_cases.back().body_force = body_force_grid_2d(*grid);
          }
      }
    return load_cases;
  }

  std::vector<topd2::ElasticityLoadCase3D> elasticity_load_cases_3d(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--elasticity-load-cases-json");
    if (found == options.end())
      return {};
    namespace pt = boost::property_tree;
    std::istringstream input(found->second);
    pt::ptree root;
    pt::read_json(input, root);
    std::vector<topd2::ElasticityLoadCase3D> load_cases;
    for (const auto &entry : root)
      {
        if (!entry.first.empty())
          throw std::invalid_argument(
            "elasticity load cases must be a JSON array");
        const auto &item = entry.second;
        const auto &patch = item.get_child("patch");
        load_cases.push_back({item.get<std::string>("name"),
                              item.get<double>("weight"),
                              item.get<double>("vertical_traction", 0.0),
                              {patch.get<double>("center_y"),
                               patch.get<double>("center_z"),
                               patch.get<double>("width_y"),
                               patch.get<double>("width_z")}});
        if (const auto vector = item.get_child_optional("traction_vector"))
          {
            if (item.get_optional<double>("vertical_traction"))
              throw std::invalid_argument("choose one 3D traction representation");
            load_cases.back().traction_vector = finite_array<3>(*vector);
          }
        if (const auto grid = body_force_tree(item))
          {
            topd2::ElasticityBodyForceGrid3D value;
            value.nx = grid->get<unsigned int>("nx");
            value.ny = grid->get<unsigned int>("ny");
            value.nz = grid->get<unsigned int>("nz");
            auto vector = [](const pt::ptree &node) {
              std::array<double, 3> result{};
              unsigned int i = 0;
              for (const auto &entry : node)
                {
                  if (!entry.first.empty() || i >= 3)
                    throw std::invalid_argument("3D body-force vectors require three values");
                  result[i++] = entry.second.get_value<double>();
                }
              if (i != 3 || !std::all_of(result.begin(), result.end(),
                                         [](double x) { return std::isfinite(x); }))
                throw std::invalid_argument("3D body-force vectors must be finite");
              return result;
            };
            value.lower = vector(grid->get_child("lower"));
            value.upper = vector(grid->get_child("upper"));
            for (const auto &entry : grid->get_child("values"))
              value.values.push_back(vector(entry.second));
            load_cases.back().body_force = std::move(value);
          }
      }
    return load_cases;
  }

  std::vector<unsigned int> selected_patch_indices(
    const unsigned int count, const double lower, const double upper)
  {
    std::vector<unsigned int> selected;
    for (unsigned int i = 0; i < count; ++i)
      {
        const double center = (i + 0.5) / count;
        if (lower <= center && center <= upper)
          selected.push_back(i);
      }
    if (selected.empty())
      selected.push_back(std::min(count - 1,
        static_cast<unsigned int>(0.5 * (lower + upper) * count)));
    return selected;
  }

  void write_application_timing_json(
    const std::filesystem::path &output_prefix,
    const double application_initialization_seconds,
    const double optimization_call_seconds,
    const double optimization_loop_seconds,
    const double output_seconds,
    const double model_setup_seconds,
    const double projection_volume_correction_seconds,
    const double gradient_evaluation_seconds,
    const double optimizer_update_seconds)
  {
    const std::filesystem::path path = output_prefix.string() + ".timing.json";
    std::ofstream output(path);
    if (!output)
      throw std::runtime_error("cannot open application timing output: " +
                               path.string());
    output << std::setprecision(17)
           << "{\n  \"schema_version\": 2,\n  \"seconds\": {\n"
           << "    \"application_initialization\": "
           << application_initialization_seconds << ",\n"
           << "    \"optimization_call\": " << optimization_call_seconds
           << ",\n"
           << "    \"optimization_loop\": " << optimization_loop_seconds
           << ",\n"
           << "    \"output_files\": " << output_seconds << ",\n"
           << "    \"model_setup\": " << model_setup_seconds << ",\n"
           << "    \"projection_volume_correction\": "
           << projection_volume_correction_seconds << ",\n"
           << "    \"gradient_evaluation\": "
           << gradient_evaluation_seconds << ",\n"
           << "    \"optimizer_update\": " << optimizer_update_seconds
           << "\n  },\n"
           << "  \"scope\": {\n"
           << "    \"application_initialization\": \"CLI parsing, Kokkos initialization, output directory creation, and shared input validation before physics dispatch; excludes response-region validation and finite-element setup\",\n"
           << "    \"optimization_call\": \"physics dispatch through optimize_* return, including response-region validation where applicable, model setup, initial evaluation, optimizer loop, and result finalization\",\n"
           << "    \"optimization_loop\": \"wall time around the model outer iteration loop, including state and adjoint work, sensitivities, updates, and in-memory history rows\",\n"
           << "    \"model_setup\": \"model-side design arrays, filter, optimizer state, and initial mapping setup before the first design evaluation; excludes the first and later PDE evaluations\",\n"
           << "    \"projection_volume_correction\": \"cumulative synchronized time in each projection volume-correction call, including the initial design and loop updates; this counter overlaps model setup or optimization loop as applicable\",\n"
           << "    \"gradient_evaluation\": \"cumulative synchronized wall time around each full design evaluation, including finite-element setup, state/adjoint solves, and objective sensitivity assembly; includes initial and updated designs and overlaps the optimization loop\",\n"
           << "    \"optimizer_update\": \"cumulative synchronized time inside optimizer update routines only; a subset of optimization loop time\",\n"
           << "    \"output_files\": \"history CSV, optimization summary JSON, and selected final density VTU write when enabled; excludes stdout summary and this timing JSON write\"\n"
           << "  }\n}\n";
    if (!output)
      throw std::runtime_error("failed writing application timing output: " +
                               path.string());
  }

  void append_reported_von_mises_metric(
    const std::filesystem::path &output_prefix,
    const double value)
  {
    const std::filesystem::path path =
      output_prefix.string() + ".optimization.json";
    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("cannot read optimization summary for metric: " +
                               path.string());
    std::ostringstream buffer;
    buffer << input.rdbuf();
    std::string contents = buffer.str();
    const auto closing_brace = contents.find_last_not_of(" \t\r\n");
    if (closing_brace == std::string::npos || contents[closing_brace] != '}')
      throw std::runtime_error("optimization summary is not a JSON object: " +
                               path.string());
    std::ostringstream metric;
    metric << std::setprecision(17)
           << ",\n  \"reported_metrics\": [{\"name\": "
           << "\"maximum_von_mises_stress\", \"value\": " << value
           << ", \"role\": \"reported_metric\", "
              "\"units\": \"same_as_material.young_modulus\", "
              "\"kinematics\": \"plane_strain\", "
              "\"total_design_sensitivity_available\": false, "
              "\"sampling\": \"maximum_over_state_solver_quadrature_points\"}]";
    contents.insert(closing_brace, metric.str());
    std::ofstream output(path, std::ios::trunc);
    if (!output)
      throw std::runtime_error("cannot update optimization summary metric: " +
                               path.string());
    output << contents;
    if (!output)
      throw std::runtime_error("failed writing optimization summary metric: " +
                               path.string());
  }

  void append_ks_stress_constraint_summary(
    const std::filesystem::path &output_prefix,
    const topd2::ElasticityOptimizationResult &result,
    const std::string &scope, const bool independently_reanalyzed)
  {
    const std::filesystem::path path =
      output_prefix.string() + ".optimization.json";
    std::ifstream input(path);
    if (!input)
      throw std::runtime_error("cannot read optimization summary for KS stress constraint: " +
                               path.string());
    std::ostringstream buffer;
    buffer << input.rdbuf();
    std::string contents = buffer.str();
    const auto closing_brace = contents.find_last_not_of(" \t\r\n");
    if (closing_brace == std::string::npos || contents[closing_brace] != '}')
      throw std::runtime_error("optimization summary is not a JSON object: " +
                               path.string());
    std::ostringstream constraint;
    constraint << std::setprecision(17)
               << (result.has_displacement_constraint ? ", {\"type\": " :
                   ",\n  \"response_constraints\": [{\"type\": ")
               << "\"ks_maximum_von_mises_stress\", \"initial\": "
               << result.initial_ks_maximum_von_mises_stress
               << ", \"final\": "
               << result.final_ks_maximum_von_mises_stress
               << ", \"normalized_final_residual\": "
               << result.final_ks_maximum_von_mises_constraint_residual
               << ", \"upper_bound\": "
               << result.ks_maximum_von_mises_constraint_upper_bound
               << ", \"scale\": "
               << result.ks_maximum_von_mises_constraint_scale
               << ", \"ks_parameter\": "
               << result.ks_maximum_von_mises_constraint_parameter << scope;
    if (independently_reanalyzed)
      constraint << ", \"independent_state_reanalysis_relative_gap\": "
                 << result.ks_maximum_von_mises_state_reanalysis_relative_gap;
    constraint << ", \"total_design_sensitivity_available\": true}]";
    if (result.has_displacement_constraint)
      {
        const auto key = contents.find("\"response_constraints\"");
        const auto end = key == std::string::npos ? std::string::npos :
                         contents.find(']', key);
        if (end == std::string::npos)
          throw std::runtime_error("missing displacement constraint summary");
        // The existing array already supplies its closing bracket.
        std::string entry = constraint.str();
        entry.pop_back();
        contents.insert(end, entry);
      }
    else
      contents.insert(closing_brace, constraint.str());
    std::ofstream output(path, std::ios::trunc);
    if (!output)
      throw std::runtime_error("cannot update optimization summary with KS stress constraint: " +
                               path.string());
    output << contents;
    if (!output)
      throw std::runtime_error("failed writing KS stress constraint summary: " +
                               path.string());
  }

  void append_second_ks_stress_constraint_summary(
    const std::filesystem::path &output_prefix,
    const topd2::ElasticityOptimizationResult &result,
    const topd2::ElasticityKsMaximumStressConstraint2D &constraint)
  {
    const std::filesystem::path path = output_prefix.string() + ".optimization.json";
    std::ifstream input(path);
    std::ostringstream buffer;
    buffer << input.rdbuf();
    auto contents = buffer.str();
    const auto key = contents.find("\"response_constraints\"");
    const auto start = key == std::string::npos ? std::string::npos : contents.find('[', key);
    if (start == std::string::npos || result.history.empty())
      throw std::runtime_error("missing response constraint summary");
    unsigned int depth = 1;
    bool quoted = false, escaped = false;
    std::size_t end = start + 1;
    for (; end < contents.size() && depth; ++end)
      {
        const char c = contents[end];
        if (quoted)
          {
            if (escaped) escaped = false;
            else if (c == '\\') escaped = true;
            else if (c == '"') quoted = false;
          }
        else if (c == '"') quoted = true;
        else if (c == '[') ++depth;
        else if (c == ']') --depth;
      }
    if (depth || end == 0)
      throw std::runtime_error("invalid response constraint summary");
    std::ostringstream entry;
    entry << std::setprecision(17)
          << ", {\"type\":\"ks_maximum_von_mises_stress\",\"initial\":"
          << result.history.front().second_ks_stress
          << ",\"final\":" << result.history.back().second_ks_stress
          << ",\"normalized_final_residual\":" << result.history.back().second_ks_stress_residual
          << ",\"upper_bound\":" << constraint.upper_bound
          << ",\"scale\":" << constraint.scale
          << ",\"ks_parameter\":" << constraint.ks_parameter
          << scope_json(constraint.scope)
          << ",\"sampling\":\"" << (constraint.sampling.cell_centers ?
             "cell_centers" : "state_solver_quadrature_points") << "\""
          << ",\"region\":[" << constraint.sampling.region[0] << ','
          << constraint.sampling.region[1] << ',' << constraint.sampling.region[2] << ','
          << constraint.sampling.region[3] << "],\"total_design_sensitivity_available\":true}";
    contents.insert(end - 1, entry.str());
    std::ofstream output(path, std::ios::trunc);
    output << contents;
    if (!output)
      throw std::runtime_error("cannot write second stress constraint summary");
  }

  void write_optimization_summary_json(
    const std::filesystem::path &output_prefix,
    const std::string &physics,
    const double initial_objective,
    const double final_objective,
    const double volume_fraction,
    const unsigned int iterations,
    const std::string &stop_reason,
    const unsigned int optimization_dofs,
    const std::size_t filter_neighbor_count,
    const topd2::SmoothProjectionOptions &projection,
    const std::vector<topd2::ElasticityLoadCaseResponse> &initial_load_cases = {},
    const std::vector<topd2::ElasticityLoadCaseResponse> &final_load_cases = {},
    const std::vector<topd2::HeatLoadCaseResponse> &initial_heat_cases = {},
    const std::vector<topd2::HeatLoadCaseResponse> &final_heat_cases = {},
    const std::string &load_case_aggregation = {},
    const std::vector<double> &initial_heat_constraints = {},
    const std::vector<double> &final_heat_constraints = {},
    const bool has_displacement_constraint = false,
    const double initial_displacement_projection = 0.0,
    const double final_displacement_projection = 0.0,
    const double displacement_constraint_upper_bound = 0.0,
    const double displacement_constraint_scale = 1.0,
    const double final_displacement_constraint_residual = 0.0,
    const std::string &filter_storage = "csr",
    const unsigned int best_beso_design_iteration = 0,
    const bool best_beso_design_restored = false,
    const unsigned int beso_cycle_start_iteration = 0,
    const unsigned int beso_cycle_period = 0,
    const unsigned int beso_local_volume_radius_cells = 0,
    const double beso_local_volume_limit_fraction = 0.5,
    const double beso_local_volume_multiplier = 0.0,
    const double beso_local_volume_violation = 0.0,
    const double beso_local_volume_max_fraction = 0.0,
    const std::vector<topd2::BesoCandidateReanalysisRecord> &
      beso_candidate_reanalysis = {},
    const std::string &formulation = "NAND",
    const double sand_pde_residual_inf = 0.0,
    const double sand_state_reanalysis_gap_inf = 0.0,
    const double sand_projected_stationarity = 0.0,
    const unsigned int sand_restoration_calls = 0,
    const double sand_maximum_restoration_norm = 0.0,
    const double sand_maximum_restoration_residual_before = 0.0,
    const double sand_maximum_restoration_residual_after = 0.0,
    const bool sand_kkt_converged = false,
    const unsigned int sand_line_search_backtracks = 0,
    const unsigned int sand_trust_region_capped_steps = 0,
    const double sand_last_line_search_alpha = 0.0,
    const double sand_last_line_search_objective_change = 0.0,
    const double sand_last_line_search_directional_derivative = 0.0,
    const double sand_last_line_search_feasibility_l1 = 0.0,
    const double sand_last_qp_step_norm = 0.0,
    const double sand_last_qp_model_directional_derivative = 0.0,
    const double sand_first_line_search_objective_change = 0.0,
    const double sand_first_line_search_directional_derivative = 0.0,
    const double sand_first_line_search_feasibility_l1 = 0.0,
    const double sand_first_line_search_actual_step_norm = 0.0,
    const bool sand_first_line_search_trial_evaluated = false,
    const bool sand_last_line_search_trial_evaluated = false,
    const unsigned int sand_variables = 0,
    const unsigned int sand_equalities = 0,
    const unsigned int sand_qp_solves = 0,
    const unsigned int sand_maximum_kkt_dimension = 0,
    const double sand_equality_jacobian_seconds = 0.0,
    const double sand_qp_solve_seconds = 0.0,
    const double sand_feasibility_restoration_seconds = 0.0,
    const std::uint64_t sand_estimated_dense_numeric_bytes = 0,
    const topd2::OriginalInequalityKKTDiagnostics *original_kkt_estimate =
      nullptr,
    const bool sand_has_independent_state_reanalysis = true,
    const unsigned int sand_fraction_to_boundary_index =
      std::numeric_limits<unsigned int>::max(),
    const double sand_fraction_to_boundary_x = 0.0,
    const double sand_fraction_to_boundary_bound = 0.0,
    const double sand_fraction_to_boundary_step = 0.0,
    const unsigned int sand_non_descent_hessian_resets = 0,
    const bool sand_has_independent_nand_reanalysis = false,
    const unsigned int sand_nand_reanalysis_dofs = 0,
    const double sand_nand_reanalysis_compliance = 0.0,
    const double sand_nand_reanalysis_relative_gap = 0.0,
    const double sand_nand_reanalysis_relative_free_residual = 0.0,
    const topd2::optimizers::DenseEqualitySQPDiagnostics *sqp_diagnostics =
      nullptr,
    const std::vector<double> &sand_load_case_compliances = {},
    const std::vector<double> &sand_load_case_pde_residuals = {},
    const bool displacement_magnitude = false,
    const std::string &displacement_scope = {},
    const std::string &objective_case = {})
  {
    const std::filesystem::path path =
      output_prefix.string() + ".optimization.json";
    std::ofstream output(path);
    if (!output)
      throw std::runtime_error("cannot open optimization summary output: " +
                               path.string());
    output << std::setprecision(17)
           << "{\n  \"schema_version\": 1,\n"
           << "  \"physics\": \"" << physics << "\",\n"
           << "  \"formulation\": \"" << formulation << "\",\n"
           << "  \"initial_objective\": " << initial_objective << ",\n"
           << "  \"final_objective\": " << final_objective << ",\n"
           << "  \"volume_fraction\": " << volume_fraction << ",\n"
           << "  \"optimization_dofs\": " << optimization_dofs << ",\n"
           << "  \"filter_neighbor_count\": " << filter_neighbor_count << ",\n"
           << "  \"filter_storage\": \"" << filter_storage << "\",\n"
           << "  \"iterations\": " << iterations << ",\n"
           << "  \"stop_reason\": \"" << stop_reason << "\"";
    if (projection.robust)
      {
        const char *field = topd2::reported_projection_field<const char *>(
          projection.output_field, "eroded", "intermediate", "dilated");
        output << ",\n  \"projection_fields\": {\"response\": \"eroded\", "
               << "\"volume_fraction\": \"dilated\", \"regularization\": \"intermediate\", "
               << "\"gray_fraction\": \"" << field << "\", \"density\": \"" << field << "\"}";
      }
    if (formulation == "SAND")
      {
        output << ",\n  \"sand_diagnostics\": {\n"
             << "    \"pde_residual_inf\": " << sand_pde_residual_inf << ",\n"
             << "    \"load_case_pde_residual_inf\": [";
        for (std::size_t i = 0; i < sand_load_case_pde_residuals.size(); ++i)
          output << (i == 0 ? "" : ", ") << sand_load_case_pde_residuals[i];
        output << "],\n"
             << "    \"independent_state_reanalysis\": "
             << (sand_has_independent_state_reanalysis ? "true" : "false")
             << ",\n"
             << "    \"independent_state_gap_inf\": ";
        if (sand_has_independent_state_reanalysis)
          output << sand_state_reanalysis_gap_inf << ",\n";
        else
          output << "null,\n";
        output << "    \"projected_stationarity\": "
               << sand_projected_stationarity << ",\n"
               << "    \"equality_restoration_calls\": "
               << sand_restoration_calls << ",\n"
               << "    \"maximum_restoration_norm\": "
               << sand_maximum_restoration_norm << ",\n"
               << "    \"maximum_restoration_residual_before\": "
               << sand_maximum_restoration_residual_before << ",\n"
               << "    \"maximum_restoration_residual_after\": "
               << sand_maximum_restoration_residual_after << ",\n"
               << "    \"line_search_backtracks\": "
               << sand_line_search_backtracks << ",\n"
               << "    \"trust_region_capped_steps\": "
               << sand_trust_region_capped_steps << ",\n"
               << "    \"last_line_search_alpha\": "
               << sand_last_line_search_alpha << ",\n"
               << "    \"fraction_to_boundary_index\": ";
        if (sand_fraction_to_boundary_index ==
            std::numeric_limits<unsigned int>::max())
          output << "null,\n";
        else
          output << sand_fraction_to_boundary_index << ",\n";
        output << "    \"fraction_to_boundary_x\": "
               << sand_fraction_to_boundary_x << ",\n"
               << "    \"fraction_to_boundary_bound\": "
               << sand_fraction_to_boundary_bound << ",\n"
               << "    \"fraction_to_boundary_step\": "
               << sand_fraction_to_boundary_step << ",\n"
               << "    \"non_descent_hessian_resets\": "
               << sand_non_descent_hessian_resets << ",\n"
               << "    \"hessian_magnitude_resets\": "
               << (sqp_diagnostics == nullptr ? 0 :
                   sqp_diagnostics->hessian_magnitude_resets) << ",\n"
               << "    \"maximum_bfgs_hessian_abs_entry\": ";
        if (sqp_diagnostics != nullptr && std::isfinite(
              sqp_diagnostics->maximum_bfgs_hessian_abs_entry))
          output << sqp_diagnostics->maximum_bfgs_hessian_abs_entry << ",\n";
        else
          output << "null,\n";
        output << "    \"hessian_abs_entry_reset_threshold\": ";
        if (sqp_diagnostics != nullptr && std::isfinite(
              sqp_diagnostics->hessian_abs_entry_reset_threshold))
          output << sqp_diagnostics->hessian_abs_entry_reset_threshold << ",\n";
        else
          output << "null,\n";
        output
               << "    \"hessian_magnitude_is_upper_bound\": "
               << (sqp_diagnostics != nullptr &&
                   sqp_diagnostics->hessian_magnitude_is_upper_bound ?
                   "true" : "false") << ",\n"
               << "    \"last_line_search_objective_change\": "
               << sand_last_line_search_objective_change << ",\n"
               << "    \"last_line_search_directional_derivative\": "
               << sand_last_line_search_directional_derivative << ",\n"
               << "    \"last_line_search_feasibility_l1\": "
               << sand_last_line_search_feasibility_l1 << ",\n"
               << "    \"last_qp_step_norm\": "
               << sand_last_qp_step_norm << ",\n"
               << "    \"last_qp_model_directional_derivative\": "
               << sand_last_qp_model_directional_derivative << ",\n"
               << "    \"first_line_search_objective_change\": "
               << sand_first_line_search_objective_change << ",\n"
               << "    \"first_line_search_directional_derivative\": "
               << sand_first_line_search_directional_derivative << ",\n"
               << "    \"first_line_search_feasibility_l1\": "
               << sand_first_line_search_feasibility_l1 << ",\n"
               << "    \"first_line_search_actual_step_norm\": "
               << sand_first_line_search_actual_step_norm << ",\n"
               << "    \"first_line_search_trial_evaluated\": "
               << (sand_first_line_search_trial_evaluated ? "true" : "false")
               << ",\n"
               << "    \"last_line_search_trial_evaluated\": "
               << (sand_last_line_search_trial_evaluated ? "true" : "false")
               << ",\n"
               << "    \"kkt_converged\": "
               << (sand_kkt_converged ? "true" : "false") << ",\n"
               << "    \"qp_linear_solver\": \""
               << (sqp_diagnostics == nullptr ? "dense_gaussian" :
                   sqp_diagnostics->kkt_linear_solver) << "\",\n"
               << "    \"limited_memory_bfgs\": "
               << (sqp_diagnostics != nullptr &&
                   sqp_diagnostics->limited_memory_bfgs ? "true" : "false")
               << ",\n"
               << "    \"bfgs_memory_size\": "
               << (sqp_diagnostics == nullptr ? 0 :
                   sqp_diagnostics->bfgs_memory_size) << ",\n"
               << "    \"total_kkt_linear_iterations\": "
               << (sqp_diagnostics == nullptr ? 0 :
                   sqp_diagnostics->total_kkt_linear_iterations) << ",\n"
               << "    \"total_kkt_linear_matvecs\": "
               << (sqp_diagnostics == nullptr ? 0 :
                   sqp_diagnostics->total_kkt_linear_matvecs) << ",\n"
               << "    \"maximum_kkt_linear_restarts\": "
               << (sqp_diagnostics == nullptr ? 0 :
                   sqp_diagnostics->maximum_kkt_linear_restarts) << ",\n"
               << "    \"kkt_linear_failures_recovered\": "
               << (sqp_diagnostics == nullptr ? 0 :
                   sqp_diagnostics->kkt_linear_failures_recovered) << ",\n"
               << "    \"maximum_kkt_relative_residual\": "
               << (sqp_diagnostics == nullptr ? 0.0 :
                   sqp_diagnostics->maximum_kkt_relative_residual) << ",\n"
               << "    \"variables\": " << sand_variables << ",\n"
               << "    \"equalities\": " << sand_equalities << ",\n"
               << "    \"qp_solves\": " << sand_qp_solves << ",\n"
               << "    \"selected_kkt_snapshot_qp\": "
               << (sqp_diagnostics == nullptr ? 0 :
                   sqp_diagnostics->selected_kkt_snapshot_qp) << ",\n"
               << "    \"selected_kkt_snapshot_path\": \""
               << json_string(sqp_diagnostics == nullptr ? std::string{} :
                   sqp_diagnostics->selected_kkt_snapshot_path) << "\",\n"
               << "    \"selected_kkt_snapshot_status\": \""
               << (sqp_diagnostics == nullptr ? "disabled" :
                   sqp_diagnostics->selected_kkt_snapshot_status) << "\",\n"
               << "    \"maximum_kkt_dimension\": "
               << sand_maximum_kkt_dimension << ",\n"
               << "    \"equality_jacobian_seconds\": "
               << sand_equality_jacobian_seconds << ",\n"
               << "    \"qp_solve_seconds\": " << sand_qp_solve_seconds << ",\n"
               << "    \"feasibility_restoration_seconds\": "
               << sand_feasibility_restoration_seconds << ",\n"
               << "    \"estimated_dense_numeric_bytes\": "
               << sand_estimated_dense_numeric_bytes;
        if (sand_has_independent_nand_reanalysis)
          output << ",\n    \"independent_nand_reanalysis\": {\n"
                 << "      \"dofs\": " << sand_nand_reanalysis_dofs << ",\n"
                 << "      \"compliance\": "
                 << sand_nand_reanalysis_compliance << ",\n"
                 << "      \"relative_compliance_gap\": "
                 << sand_nand_reanalysis_relative_gap << ",\n"
                 << "      \"relative_free_residual\": "
                 << sand_nand_reanalysis_relative_free_residual << "\n"
                 << "    }";
        if (sqp_diagnostics != nullptr)
          {
            output << ",\n    \"iteration_trace\": [";
            for (std::size_t i = 0;
                 i < sqp_diagnostics->iteration_trace.size(); ++i)
              {
                const auto &entry = sqp_diagnostics->iteration_trace[i];
                output << (i == 0 ? "\n" : ",\n")
                       << "      {\"iteration\": " << entry.iteration
                       << ", \"objective\": " << entry.objective
                       << ", \"scaled_feasibility_l1\": "
                       << entry.scaled_feasibility_l1
                       << ", \"projected_stationarity\": "
                       << entry.projected_stationarity
                       << ", \"normalized_lagrangian_gradient\": "
                       << entry.normalized_lagrangian_gradient
                       << ", \"normalized_dual_violation\": "
                       << entry.normalized_dual_violation
                       << ", \"normalized_bound_dual_violation\": "
                       << entry.normalized_bound_dual_violation
                       << ", \"normalized_inequality_dual_violation\": "
                       << entry.normalized_inequality_dual_violation
                       << ", \"most_violated_bound_index\": "
                       << entry.most_violated_bound_index
                       << ", \"most_violated_bound_side\": "
                       << entry.most_violated_bound_side
                       << ", \"active_inequalities\": "
                       << entry.active_inequalities
                       << ", \"active_bounds\": " << entry.active_bounds
                       << ", \"kkt_regularization\": "
                       << entry.kkt_regularization
                       << ", \"kkt_linear_iterations\": "
                       << entry.kkt_linear_iterations
                       << ", \"kkt_linear_restarts\": "
                       << entry.kkt_linear_restarts
                       << ", \"kkt_linear_matvecs\": "
                       << entry.kkt_linear_matvecs
                       << ", \"kkt_relative_residual\": "
                       << entry.kkt_relative_residual
                       << ", \"hessian_max_abs_entry\": "
                       << entry.hessian_max_abs_entry
                       << ", \"hessian_magnitude_reset\": "
                       << (entry.hessian_magnitude_reset ? "true" : "false")
                       << ", \"qp_step_norm\": " << entry.qp_step_norm
                       << ", \"qp_model_directional_derivative\": "
                       << entry.qp_model_directional_derivative
                       << ", \"line_search_trials\": "
                       << entry.line_search_trials
                       << ", \"accepted\": "
                       << (entry.accepted ? "true" : "false")
                       << ", \"accepted_alpha\": " << entry.accepted_alpha
                       << ", \"actual_step_norm\": "
                       << entry.actual_step_norm
                       << ", \"actual_directional_derivative\": "
                       << entry.actual_directional_derivative
                       << ", \"accepted_objective_change\": "
                       << entry.accepted_objective_change
                       << ", \"accepted_feasibility_l1\": "
                       << entry.accepted_feasibility_l1
                       << ", \"last_trial_alpha\": "
                       << entry.last_trial_alpha
                       << ", \"last_trial_actual_step_norm\": "
                       << entry.last_trial_actual_step_norm
                       << ", \"last_trial_directional_derivative\": "
                       << entry.last_trial_directional_derivative
                       << ", \"last_trial_objective_change\": "
                       << entry.last_trial_objective_change
                       << ", \"last_trial_feasibility_l1\": "
                       << entry.last_trial_feasibility_l1 << "}";
              }
            if (!sqp_diagnostics->iteration_trace.empty())
              output << "\n    ";
            output << "]";
            output << ",\n    \"qp_linear_trace\": [";
            for (std::size_t i = 0;
                 i < sqp_diagnostics->qp_linear_trace.size(); ++i)
              {
                const auto &entry = sqp_diagnostics->qp_linear_trace[i];
                output << (i == 0 ? "\n" : ",\n")
                       << "      {\"iteration\": " << entry.iteration
                       << ", \"constraint_rows\": "
                       << entry.constraint_rows
                       << ", \"linear_iterations\": "
                       << entry.linear_iterations
                       << ", \"linear_restarts\": "
                       << entry.linear_restarts
                       << ", \"linear_matvecs\": "
                       << entry.linear_matvecs
                       << ", \"regularization_retries\": "
                       << entry.regularization_retries
                       << ", \"regularization\": " << entry.regularization
                       << ", \"relative_true_residual\": ";
                if (std::isfinite(entry.relative_residual))
                  output << entry.relative_residual;
                else
                  output << "null"; // No finite residual was obtained for this QP.
                output << ", \"schur_setup_seconds\": "
                       << entry.schur_setup_seconds
                       << ", \"schur_apply_seconds\": "
                       << entry.schur_apply_seconds
                       << ", \"schur_low_rank_fallbacks\": "
                       << entry.schur_low_rank_fallbacks << "}";
              }
            if (!sqp_diagnostics->qp_linear_trace.empty())
              output << "\n    ";
            output << "]";
          }
        output << "\n  }";
      }
    if (best_beso_design_restored)
      output << ",\n  \"best_design_restored\": true,\n"
             << "  \"best_design_iteration\": "
             << best_beso_design_iteration;
    if (beso_cycle_period > 0)
      output << ",\n  \"cycle_start_iteration\": "
             << beso_cycle_start_iteration
             << ",\n  \"cycle_period\": " << beso_cycle_period;
    if (beso_local_volume_radius_cells > 0)
      output << ",\n  \"local_volume_constraint\": {\n"
             << "    \"radius_cells\": " << beso_local_volume_radius_cells << ",\n"
             << "    \"max_fraction_target\": "
             << beso_local_volume_limit_fraction << ",\n"
             << "    \"last_multiplier\": " << beso_local_volume_multiplier << ",\n"
             << "    \"last_ks_violation\": " << beso_local_volume_violation << ",\n"
             << "    \"last_max_local_fraction\": "
             << beso_local_volume_max_fraction << "\n  }";
    if (!load_case_aggregation.empty())
      output << ",\n  \"load_case_aggregation\": \""
             << load_case_aggregation << "\"";
    else if (!initial_load_cases.empty())
      output << ",\n  \"load_case_aggregation\": \"weighted_sum\"";
    if (!objective_case.empty())
      output << ",\n  \"objective_case\": \"" << objective_case << "\"";
    if (!initial_load_cases.empty() &&
        initial_load_cases.size() == final_load_cases.size())
      {
        output << ",\n  \"load_case_responses\": [";
        for (std::size_t i = 0; i < initial_load_cases.size(); ++i)
          {
            const auto &initial = initial_load_cases[i];
            const auto &final = final_load_cases[i];
            if (i != 0)
              output << ',';
            output << "\n    {\"name\": \"" << final.name << "\"";
            if (load_case_aggregation == "single")
              output << ", \"objective_selected\": "
                     << (final.name == objective_case ? "true" : "false");
            else
              output << ", \"weight\": " << final.weight;
            output << ", \"initial_compliance\": " << initial.compliance
                   << ", \"final_compliance\": " << final.compliance;
            if (initial_load_cases.size() > 1 && initial.displacement && final.displacement)
              output << ", \"initial_displacement\": " << *initial.displacement
                     << ", \"final_displacement\": " << *final.displacement;
            if (initial_load_cases.size() > 1 && initial.ks_stress && final.ks_stress)
              output << ", \"initial_ks_stress\": " << *initial.ks_stress
                     << ", \"final_ks_stress\": " << *final.ks_stress;
            if (i < sand_load_case_compliances.size())
              {
                const double sand_compliance = sand_load_case_compliances[i];
                output << ", \"sand_final_compliance\": " << sand_compliance
                       << ", \"independent_relative_compliance_gap\": "
                       << std::abs(final.compliance - sand_compliance) /
                            std::max(std::abs(sand_compliance), 1e-14);
              }
            if (i < sand_load_case_pde_residuals.size())
              output << ", \"sand_pde_residual_inf\": "
                     << sand_load_case_pde_residuals[i];
            output << '}';
          }
        output << "\n  ]";
      }
    else if (!initial_heat_cases.empty() &&
             initial_heat_cases.size() == final_heat_cases.size())
      {
        output << ",\n  \"load_case_responses\": [";
        for (std::size_t i = 0; i < initial_heat_cases.size(); ++i)
          {
            const auto &initial = initial_heat_cases[i];
            const auto &final = final_heat_cases[i];
            if (i != 0)
              output << ',';
            output << "\n    {\"name\": \"" << final.name
                   << "\", \"weight\": " << final.weight
                   << ", \"initial_response\": " << initial.response
                   << ", \"final_response\": " << final.response << '}';
          }
        output << "\n  ]";
      }
    if (initial_heat_constraints.size() == final_heat_constraints.size() &&
        !initial_heat_constraints.empty())
      {
        output << ",\n  \"response_constraint_residuals\": [";
        for (std::size_t i = 0; i < initial_heat_constraints.size(); ++i)
          {
            if (i != 0)
              output << ',';
            output << "\n    {\"initial\": " << initial_heat_constraints[i]
                   << ", \"final\": " << final_heat_constraints[i] << '}';
          }
        output << "\n  ]";
      }
    if (has_displacement_constraint)
      output << ",\n  \"response_constraints\": [{\"type\": "
             << (displacement_magnitude ? "\"displacement_magnitude\"" :
                                          "\"displacement_projection\"")
             << ", \"initial\": "
             << initial_displacement_projection << ", \"final\": "
             << final_displacement_projection << ", \"normalized_final_residual\": "
             << final_displacement_constraint_residual
             << ", \"upper_bound\": "
             << displacement_constraint_upper_bound
             << ", \"scale\": " << displacement_constraint_scale << displacement_scope << "}]";
    if (!beso_candidate_reanalysis.empty())
      {
        output << ",\n  \"beso_candidate_reanalysis\": [";
        for (std::size_t i = 0; i < beso_candidate_reanalysis.size(); ++i)
          {
            const auto &candidate = beso_candidate_reanalysis[i];
            if (i != 0)
              output << ',';
            output << "\n    {\"iteration\": " << candidate.iteration
                   << ", \"add_cell\": " << candidate.add_cell
                   << ", \"remove_cell\": " << candidate.remove_cell
                   << ", \"filtered_ranking_gain\": "
                   << candidate.filtered_ranking_gain
                   << ", \"first_order_compliance_change\": "
                   << candidate.first_order_compliance_change
                   << ", \"cgm_compliance_change\": "
                   << candidate.cgm_compliance_change
                   << ", \"cgm_iterations\": "
                   << candidate.cgm_iterations
                   << ", \"cgm_relative_residual\": "
                   << candidate.cgm_relative_residual
                   << ", \"woodbury_compliance_change\": "
                   << candidate.woodbury_compliance_change
                   << ", \"woodbury_seconds\": "
                   << candidate.woodbury_seconds
                   << ", \"woodbury_factorization_seconds\": "
                   << candidate.woodbury_factorization_seconds
                   << ", \"direct_reanalysis_seconds\": "
                   << candidate.direct_reanalysis_seconds
                   << ", \"direct_compliance_change\": "
                   << candidate.direct_compliance_change << '}';
          }
        output << "\n  ]";
      }
    if (original_kkt_estimate != nullptr)
      {
        output << ",\n  \"original_problem_kkt_estimate\": {\n"
               << "    \"method\": \""
               << original_kkt_estimate->method << "\",\n"
               << "    \"estimated\": "
               << (original_kkt_estimate->estimated ? "true" : "false")
               << ",\n    \"converged\": "
               << (original_kkt_estimate->converged ? "true" : "false")
               << ",\n    \"constraint_order\": [\"volume_fraction\", "
                  "\"response_constraint\"],\n"
               << "    \"inequality_multipliers\": [";
        for (std::size_t i = 0;
             i < original_kkt_estimate->inequality_multipliers.size(); ++i)
          {
            if (i != 0) output << ", ";
            output << original_kkt_estimate->inequality_multipliers[i];
          }
        output << "],\n"
               << "    \"primal_infeasibility\": "
               << original_kkt_estimate->primal_infeasibility << ",\n"
               << "    \"dual_infeasibility\": "
               << original_kkt_estimate->dual_infeasibility << ",\n"
               << "    \"complementarity\": "
               << original_kkt_estimate->complementarity << ",\n"
               << "    \"normalized_complementarity\": "
               << original_kkt_estimate->normalized_complementarity << ",\n"
               << "    \"projected_stationarity\": "
               << original_kkt_estimate->projected_stationarity << ",\n"
               << "    \"normalized_projected_stationarity\": "
               << original_kkt_estimate->normalized_projected_stationarity
               << ",\n"
               << "    \"bound_infeasibility\": "
               << original_kkt_estimate->bound_infeasibility << ",\n"
               << "    \"multiplier_fit_residual\": "
               << original_kkt_estimate->multiplier_fit_residual << ",\n"
               << "    \"free_variables\": "
               << original_kkt_estimate->free_variables << ",\n"
               << "    \"active_lower_bounds\": "
               << original_kkt_estimate->active_lower_bounds << ",\n"
               << "    \"active_upper_bounds\": "
               << original_kkt_estimate->active_upper_bounds << "\n  }";
      }
    output << "\n}\n";
    if (!output)
      throw std::runtime_error("failed writing optimization summary output: " +
                               path.string());
  }

  topd2::LinearSolverType selected_solver(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--linear-solver");
    const std::string name = found == options.end() ? "SparseDirectUMFPACK" : found->second;
    if (name == "SparseDirectUMFPACK")
      return topd2::LinearSolverType::sparse_direct;
    if (name == "CG")
      return topd2::LinearSolverType::cg;
    if (name == "CGJacobi")
      return topd2::LinearSolverType::cg_jacobi;
    if (name == "CGSSOR")
      return topd2::LinearSolverType::cg_ssor;
    if (name == "CGMG")
      return topd2::LinearSolverType::cg_mg;
    throw std::invalid_argument("unsupported --linear-solver: " + name);
  }

  topd2::LinearPreconditionerType selected_preconditioner(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--preconditioner");
    const std::string name =
      found == options.end() ? "automatic" : found->second;
    if (name == "automatic")
      return topd2::LinearPreconditionerType::automatic;
    if (name == "none")
      return topd2::LinearPreconditionerType::none;
    if (name == "jacobi")
      return topd2::LinearPreconditionerType::jacobi;
    if (name == "geometric_multigrid")
      return topd2::LinearPreconditionerType::geometric_multigrid;
    throw std::invalid_argument("unsupported --preconditioner: " + name);
  }

  topd2::LinearOperatorRepresentation selected_operator_representation(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--operator-representation");
    const std::string name = found == options.end() ? "assembled" : found->second;
    if (name == "assembled")
      return topd2::LinearOperatorRepresentation::assembled;
    if (name == "matrix_free")
      return topd2::LinearOperatorRepresentation::matrix_free;
    if (name == "matrix_free_cpu")
      return topd2::LinearOperatorRepresentation::matrix_free_cpu;
    if (name == "matrix_free_portable")
      return topd2::LinearOperatorRepresentation::matrix_free_portable;
    throw std::invalid_argument(
      "--operator-representation must be assembled, matrix_free, matrix_free_cpu, or matrix_free_portable");
  }

  topd2::OptimizerType selected_optimizer(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--optimizer");
    const std::string name = found == options.end() ? "OC" : found->second;
    if (name == "OC")
      return topd2::OptimizerType::optimality_criteria;
    if (name == "MMA")
      return topd2::OptimizerType::moving_asymptotes;
    if (name == "GCMMA")
      return topd2::OptimizerType::gcmma;
    if (name == "ESO")
      return topd2::OptimizerType::evolutionary_structural_optimization;
    if (name == "BESO")
      return topd2::OptimizerType::bidirectional_evolution;
    if (name == "BESO_CONNECTED")
      return topd2::OptimizerType::connected_bidirectional_evolution;
    if (name == "SAND_SQP")
      return topd2::OptimizerType::sand_sqp;
    throw std::invalid_argument(
      "--optimizer must be OC, MMA, GCMMA, ESO, BESO, BESO_CONNECTED, or SAND_SQP");
  }

  topd2::OptimizationFormulation selected_formulation(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--formulation");
    const std::string name = found == options.end() ? "NAND" : found->second;
    if (name == "NAND")
      return topd2::OptimizationFormulation::nand;
    if (name == "SAND")
      return topd2::OptimizationFormulation::sand;
    throw std::invalid_argument("--formulation must be NAND or SAND");
  }

  topd2::MaterialInterpolation selected_material_interpolation(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--material-interpolation");
    const std::string name = found == options.end() ? "SIMP" : found->second;
    if (name == "SIMP")
      return topd2::MaterialInterpolation::simp;
    if (name == "RAMP")
      return topd2::MaterialInterpolation::ramp;
    throw std::invalid_argument(
      "--material-interpolation must be SIMP or RAMP");
  }

  bool selected_on_the_fly_filter(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--filter-storage");
    const std::string name = found == options.end() ? "csr" : found->second;
    if (name == "csr")
      return false;
    if (name == "on_the_fly")
      return true;
    throw std::invalid_argument(
      "--filter-storage must be csr or on_the_fly");
  }

  bool selected_sensitivity_filter(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto found = options.find("--design-filter");
    const std::string name = found == options.end() ?
      "two_field_density" : found->second;
    if (name == "identity" || name == "two_field_density")
      return false;
    if (name == "one_field_sensitivity")
      return true;
    if (name == "three_field_projected")
      return false;
    throw std::invalid_argument(
      "--design-filter must be identity, one_field_sensitivity, "
      "two_field_density, or three_field_projected");
  }

  topd2::SmoothProjectionOptions selected_projection(
    const std::unordered_map<std::string, std::string> &options)
  {
    const auto design_filter = options.find("--design-filter");
    topd2::SmoothProjectionOptions projection;
    projection.enabled = design_filter != options.end() &&
                         design_filter->second == "three_field_projected";
    projection.threshold = optional_finite_number(
      options, "--projection-threshold", 0.5);
    const auto projection_mode = options.find("--projection-mode");
    if (projection_mode != options.end())
      {
        if (projection_mode->second == "single")
          projection.robust = false;
        else if (projection_mode->second == "robust_three_field")
          projection.robust = true;
        else
          throw std::invalid_argument(
            "--projection-mode must be single or robust_three_field");
      }
    projection.threshold_offset = optional_finite_number(
      options, "--projection-threshold-offset", 0.05);
    projection.beta = optional_finite_number(options, "--projection-beta", 1.0);
    projection.beta_final = optional_finite_number(
      options, "--projection-beta-final", projection.beta);
    projection.continuation_iterations = nonnegative_integer(
      options, "--projection-beta-continuation-iterations", 0);
    if (!(projection.threshold > 0.0 && projection.threshold < 1.0) ||
        !(projection.beta > 0.0) || !(projection.beta_final > 0.0))
      throw std::invalid_argument("projection threshold and beta values are invalid");
    if (options.count("--projection-output-field"))
      {
        const auto field = required(options, "--projection-output-field");
        if (!projection.robust)
          throw std::invalid_argument("--projection-output-field requires robust_three_field");
        if (field == "eroded")
          projection.output_field = topd2::ProjectionField::eroded;
        else if (field == "dilated")
          projection.output_field = topd2::ProjectionField::dilated;
        else if (field != "intermediate")
          throw std::invalid_argument("projection output field must be eroded, intermediate or dilated");
      }
    if (projection.enabled && projection.robust)
      (void)topd2::projection_thresholds(projection);
    if (!projection.enabled &&
        (projection.threshold != 0.5 || projection.beta != 1.0 ||
         projection.robust || projection.threshold_offset != 0.05 ||
         projection.beta_final != 1.0 ||
         projection.continuation_iterations != 0))
      throw std::invalid_argument(
        "projection settings require --design-filter three_field_projected");
    return projection;
  }

  topd2::DensityRegularizationOptions selected_regularization(
    const std::unordered_map<std::string, std::string> &options)
  {
    topd2::DensityRegularizationOptions regularization;
    const auto type = options.find("--regularization-type");
    const std::string name = type == options.end() ? "none" : type->second;
    if (name == "none")
      regularization.type = topd2::DensityRegularizationType::none;
    else if (name == "gradient")
      regularization.type = topd2::DensityRegularizationType::gradient;
    else if (name == "double_well")
      regularization.type = topd2::DensityRegularizationType::double_well;
    else if (name == "phase_field")
      regularization.type = topd2::DensityRegularizationType::phase_field;
    else
      throw std::invalid_argument(
        "--regularization-type must be none, gradient, double_well, or phase_field");
    regularization.weight = optional_finite_number(
      options, "--regularization-weight", 0.0);
    regularization.length_scale = optional_finite_number(
      options, "--regularization-length-scale", 1.0);
    regularization.weight_final = optional_finite_number(
      options, "--regularization-weight-final", regularization.weight);
    regularization.continuation_iterations = nonnegative_integer(
      options, "--regularization-continuation-iterations", 0);
    if (name == "none")
      {
        if (regularization.weight != 0.0 || regularization.weight_final != 0.0 ||
            regularization.continuation_iterations != 0 || regularization.length_scale != 1.0)
          throw std::invalid_argument(
            "regularization parameters require a selected regularization type");
      }
    else if (!(regularization.weight > 0.0 && regularization.weight_final > 0.0 &&
               regularization.length_scale > 0.0))
      throw std::invalid_argument(
        "regularization weight and length scale must be positive");
    if (!regularization.continuation_iterations &&
        regularization.weight_final != regularization.weight)
      throw std::invalid_argument("regularization weight continuation requires positive iterations");
    return regularization;
  }

  void run_solid_reanalysis(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    pt::ptree profile;
    pt::read_json(required(options, "--solid-profile"), profile);
    if (profile.get<std::string>("format", "") != "TO_D2_PLANAR_PROFILE" ||
        profile.get<std::string>("coordinate_frame", "") != "local_cartesian")
      throw std::invalid_argument(
        "solid reanalysis requires a TO_D2 local Cartesian profile");

    const auto &mask_rows = profile.get_child("mask");
    const unsigned int ny = static_cast<unsigned int>(mask_rows.size());
    if (ny == 0)
      throw std::invalid_argument("solid profile mask must have at least one row");
    const unsigned int nx = static_cast<unsigned int>(mask_rows.begin()->second.size());
    if (nx == 0)
      throw std::invalid_argument("solid profile mask must have at least one column");
    std::vector<unsigned char> mask;
    mask.reserve(static_cast<std::size_t>(nx) * ny);
    for (const auto &row : mask_rows)
      {
        if (row.second.size() != nx)
          throw std::invalid_argument("solid profile mask rows have inconsistent lengths");
        for (const auto &cell : row.second)
          {
            const unsigned int value = cell.second.get_value<unsigned int>();
            if (value > 1)
              throw std::invalid_argument("solid profile mask values must be 0 or 1");
            mask.push_back(static_cast<unsigned char>(value));
          }
      }
    const auto &dimensions = profile.get_child("dimensions");
    if (dimensions.size() != 2)
      throw std::invalid_argument("solid profile dimensions must be two-dimensional");
    const double width = dimensions.begin()->second.get_value<double>();
    const double height = std::next(dimensions.begin())->second.get_value<double>();
    const auto &origin = profile.get_child("origin");
    const auto &spacing = profile.get_child("spacing");
    if (origin.size() != 2 || spacing.size() != 2)
      throw std::invalid_argument(
        "solid profile origin and spacing must be two-dimensional");
    const double origin_x = origin.begin()->second.get_value<double>();
    const double origin_y = std::next(origin.begin())->second.get_value<double>();
    const double spacing_x = spacing.begin()->second.get_value<double>();
    const double spacing_y = std::next(spacing.begin())->second.get_value<double>();
    if (!(std::isfinite(width) && width > 0.0 &&
          std::isfinite(height) && height > 0.0 &&
          std::isfinite(origin_x) && std::isfinite(origin_y) &&
          std::isfinite(spacing_x) && spacing_x > 0.0 &&
          std::isfinite(spacing_y) && spacing_y > 0.0) ||
        std::abs(spacing_x - width / nx) > 1e-10 * width ||
        std::abs(spacing_y - height / ny) > 1e-10 * height)
      throw std::invalid_argument(
        "solid profile must match its uniform rectangular grid metadata");
    const topd2::DomainGeometry2D geometry{origin_x, origin_y, width, height};

    std::vector<unsigned char> supported_rows(ny, 0);
    std::vector<unsigned char> loaded_rows(ny, 0);
    const double load_patch_center = optional_finite_number(
      options, "--load-patch-y-center", 0.5);
    const double load_patch_width = optional_finite_number(
      options, "--load-patch-y-width", 0.2);
    if (!std::isfinite(load_patch_center) || !std::isfinite(load_patch_width) ||
        !(load_patch_width > 0.0 && load_patch_width <= 1.0) ||
        load_patch_center - 0.5 * load_patch_width < 0.0 ||
        load_patch_center + 0.5 * load_patch_width > 1.0)
      throw std::invalid_argument("invalid solid-reanalysis load patch");
    const auto patch_rows = topd2::boundary_patch_rows(ny, load_patch_center, load_patch_width);
    for (unsigned int row = 0; row < ny; ++row)
      if (patch_rows[row] && !mask[row * nx + nx - 1])
        throw std::invalid_argument(
          "solid profile is missing a cell under the prescribed traction patch");
    bool support_tag = false;
    bool load_tag = false;
    const auto &attachments = profile.get_child("attachments");
    for (const auto &item : attachments)
      {
        const std::string kind = item.second.get<std::string>("kind", "");
        const std::string side = item.second.get<std::string>("side", "");
        const std::string expected_side = kind == "support" ? "left" :
          kind == "load" ? "right" : "";
        if (expected_side.empty() || side != expected_side)
          throw std::invalid_argument(
            "solid reanalysis currently requires left support and right load tags");
        support_tag = support_tag || kind == "support";
        load_tag = load_tag || kind == "load";
        const auto &attachment_cells = item.second.get_child("cells");
        if (attachment_cells.empty())
          throw std::invalid_argument("solid attachment cell list cannot be empty");
        for (const auto &cell : attachment_cells)
          {
            if (cell.second.size() != 2)
              throw std::invalid_argument(
                "solid attachment coordinates must be integer (x,y) pairs");
            const unsigned int x = cell.second.begin()->second.get_value<unsigned int>();
            const unsigned int y =
              std::next(cell.second.begin())->second.get_value<unsigned int>();
            if (x >= nx || y >= ny ||
                (kind == "support" && x != 0) ||
                (kind == "load" && x + 1 != nx) ||
                (kind == "load" && !patch_rows[y]) ||
                mask[y * nx + x] != 1)
              throw std::invalid_argument(
                "solid attachment cells must be retained support cells or lie in the load patch");
            auto &rows = kind == "support" ? supported_rows : loaded_rows;
            if (rows[y])
              throw std::invalid_argument(
                "solid attachment rows must not overlap within a boundary kind");
            rows[y] = 1;
          }
      }
    if (!support_tag || !load_tag)
      throw std::invalid_argument(
        "solid profile must retain both support and load attachments");
    if (std::find(supported_rows.begin(), supported_rows.end(), 0) !=
        supported_rows.end() ||
        std::find(loaded_rows.begin(), loaded_rows.end(), 1) ==
          loaded_rows.end())
      throw std::invalid_argument(
        "solid reanalysis requires a full-height support strip and load-patch cells");

    topd2::LinearSolverOptions solver_options;
    solver_options.relative_tolerance = optional_finite_number(
      options, "--solver-tolerance", solver_options.relative_tolerance);
    solver_options.maximum_iterations = options.count("--solver-max-iterations") == 0 ?
      solver_options.maximum_iterations :
      positive_integer(options, "--solver-max-iterations");
    const auto result = topd2::solve_elasticity_solid_mask(
      nx,
      ny,
      geometry,
      mask,
      finite_number(options, "--young-modulus"),
      finite_number(options, "--poisson-ratio"),
      finite_number(options, "--vertical-traction"),
      selected_solver(options),
      solver_options,
      topd2::ElasticityLoadPatch2D{
        load_patch_center,
        load_patch_width});

    const std::filesystem::path output_path = required(options, "--solid-output");
    if (!output_path.parent_path().empty())
      std::filesystem::create_directories(output_path.parent_path());
    std::ofstream output(output_path);
    if (!output)
      throw std::runtime_error("cannot open solid reanalysis output: " +
                               output_path.string());
    output << std::setprecision(17)
           << "{\n  \"schema_version\": 1,\n"
           << "  \"analysis\": \"solid_only_elasticity\",\n"
           << "  \"material_model\": \"plane_strain\",\n"
           << "  \"origin\": [" << geometry.origin_x << ", "
           << geometry.origin_y << "],\n"
           << "  \"dimensions\": [" << geometry.width << ", "
           << geometry.height << "],\n"
           << "  \"dofs\": " << result.dofs << ",\n"
           << "  \"retained_cells\": " << result.retained_cells << ",\n"
           << "  \"compliance\": " << result.compliance << ",\n"
           << "  \"maximum_displacement\": " << result.maximum_displacement << ",\n"
           << "  \"applied_vertical_force\": " << result.applied_vertical_force << ",\n"
           << "  \"relative_free_residual\": "
           << result.relative_free_residual << ",\n"
           << "  \"relative_vertical_force_imbalance\": "
           << result.relative_vertical_force_imbalance << "\n}\n";
    if (!output)
      throw std::runtime_error("failed writing solid reanalysis output: " +
                               output_path.string());
  }

  void run_solid_mbb_reanalysis(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    const bool full_domain = options.count("--solid-mbb-full-profile") != 0;
    pt::ptree profile;
    pt::read_json(required(options, full_domain ? "--solid-mbb-full-profile" :
                                                "--solid-mbb-profile"), profile);
    const std::string expected_profile_format = full_domain ?
      "TO_D2_MBB_FULL_ADAPTATION_PLANAR_PROFILE" :
      "TO_D2_MBB_PLANAR_PROFILE";
    if (profile.get<std::string>("format", "") != expected_profile_format ||
        profile.get<std::string>("coordinate_frame", "") != "local_cartesian")
      throw std::invalid_argument("solid MBB reanalysis requires a TO_D2 MBB profile");

    const auto &mask_rows = profile.get_child("mask");
    const unsigned int ny = static_cast<unsigned int>(mask_rows.size());
    if (ny < 2)
      throw std::invalid_argument("solid MBB profile must have at least two rows");
    const unsigned int nx =
      static_cast<unsigned int>(mask_rows.begin()->second.size());
    if (nx < 2)
      throw std::invalid_argument("solid MBB profile must have at least two columns");
    std::vector<unsigned char> mask;
    mask.reserve(static_cast<std::size_t>(nx) * ny);
    for (const auto &row : mask_rows)
      {
        if (row.second.size() != nx)
          throw std::invalid_argument("solid MBB mask rows have inconsistent lengths");
        for (const auto &cell : row.second)
          {
            const unsigned int value = cell.second.get_value<unsigned int>();
            if (value > 1)
              throw std::invalid_argument("solid MBB mask values must be 0 or 1");
            mask.push_back(static_cast<unsigned char>(value));
          }
      }
    const auto read_pair = [&profile](const std::string &key) {
      const auto &values = profile.get_child(key);
      if (values.size() != 2)
        throw std::invalid_argument("solid MBB profile " + key +
                                    " must have two values");
      return std::pair<double, double>{
        values.begin()->second.get_value<double>(),
        std::next(values.begin())->second.get_value<double>()};
    };
    const auto dimensions = read_pair("dimensions");
    const auto origin = read_pair("origin");
    const auto spacing = read_pair("spacing");
    const topd2::DomainGeometry2D domain{
      origin.first, origin.second, dimensions.first, dimensions.second};
    if (!domain.is_valid() || !std::isfinite(spacing.first) ||
        !std::isfinite(spacing.second) || spacing.first <= 0. || spacing.second <= 0. ||
        std::abs(spacing.first * nx - domain.width) > 1e-10 * domain.width ||
        std::abs(spacing.second * ny - domain.height) > 1e-10 * domain.height ||
        (full_domain && (std::abs(domain.width - 3.) > 1e-12 ||
          std::abs(domain.height - 1.) > 1e-12 ||
          std::abs(domain.origin_x) > 1e-12 || std::abs(domain.origin_y) > 1e-12)))
      throw std::invalid_argument("invalid solid MBB profile bounds or spacing");

    topd2::LinearSolverOptions solver_options;
    solver_options.relative_tolerance = optional_finite_number(
      options, "--solver-tolerance", solver_options.relative_tolerance);
    solver_options.maximum_iterations = options.count("--solver-max-iterations") == 0 ?
      solver_options.maximum_iterations :
      positive_integer(options, "--solver-max-iterations");
    const unsigned int solid_refinement_level =
      nonnegative_integer(options, "--solid-refinement-level", 0);
    const unsigned int solid_fe_degree = options.count("--solid-fe-degree") == 0 ?
      1 : positive_integer(options, "--solid-fe-degree");
    if (solid_refinement_level > 4)
      throw std::invalid_argument(
        "--solid-refinement-level must be from 0 through 4 for MBB reanalysis");
    const bool q2_memory_probe =
      options.count("--q2-mbb-memory-probe") != 0 &&
      options.at("--q2-mbb-memory-probe") == "true" &&
      !full_domain && nx == 60 && ny == 20 &&
      solid_fe_degree == 2 && solid_refinement_level == 3;
    if (solid_refinement_level > 2 && solid_fe_degree > 1 && !q2_memory_probe)
      throw std::invalid_argument(
        "Q2 MBB solid analysis is capped at refinement level 2 "
        "by the assembled-matrix memory limit");
    const unsigned int solid_refinement_factor =
      1u << solid_refinement_level;
    if (nx > std::numeric_limits<unsigned int>::max() /
               solid_refinement_factor ||
        ny > std::numeric_limits<unsigned int>::max() /
               solid_refinement_factor)
      throw std::invalid_argument(
        "MBB solid refinement overflows the effective mesh subdivisions");
    const auto result = topd2::solve_elasticity_mbb_solid_mask(
      nx,
      ny,
      mask,
      finite_number(options, "--young-modulus"),
      finite_number(options, "--poisson-ratio"),
      finite_number(options, "--point-force"),
      selected_solver(options),
      solver_options,
      solid_fe_degree,
      solid_refinement_level,
      full_domain,
      q2_memory_probe, domain);

    const std::filesystem::path output_path = required(options, "--solid-output");
    if (!output_path.parent_path().empty())
      std::filesystem::create_directories(output_path.parent_path());
    std::ofstream output(output_path);
    if (!output)
      throw std::runtime_error("cannot open MBB solid reanalysis output: " +
                               output_path.string());
    output << std::setprecision(17)
           << "{\n  \"schema_version\": 1,\n"
           << "  \"analysis\": \"solid_only_elasticity\",\n"
           << "  \"benchmark\": \""
           << (full_domain ? "mbb_full_adaptation" : "mbb_half") << "\",\n"
           << "  \"origin\": [" << domain.origin_x << ", " << domain.origin_y << "],\n"
           << "  \"dimensions\": [" << domain.width << ", " << domain.height << "],\n"
           << "  \"material_model\": \"plane_stress\",\n"
           << "  \"polynomial_degree\": "
           << (options.count("--solid-fe-degree") == 0 ? 1 :
                 positive_integer(options, "--solid-fe-degree")) << ",\n"
           << "  \"refinement_level\": " << solid_refinement_level << ",\n"
           << "  \"design_subdivisions\": [" << nx << ", " << ny << "],\n"
           << "  \"effective_subdivisions\": ["
           << nx * solid_refinement_factor << ", "
           << ny * solid_refinement_factor << "],\n"
           << "  \"dofs\": " << result.dofs << ",\n"
           << "  \"retained_cells\": " << result.retained_cells << ",\n"
           << "  \"compliance\": " << result.compliance << ",\n"
           << "  \"maximum_displacement\": " << result.maximum_displacement << ",\n"
           << "  \"relative_free_residual\": "
           << result.relative_free_residual << ",\n"
           << "  \"relative_vertical_force_imbalance\": "
           << result.relative_vertical_force_imbalance << "\n}\n";
    if (!output)
      throw std::runtime_error("failed writing MBB solid reanalysis output: " +
                               output_path.string());
  }

  void run_solid_voxel_reanalysis(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    const std::filesystem::path record_path =
      required(options, "--solid-voxel-record");
    pt::ptree record;
    pt::read_json(record_path.string(), record);
    if (record.get<unsigned int>("schema_version", 0) != 1 ||
        record.get<std::string>("format", "") != "TO_D2_VOXEL_REALIZATION")
      throw std::invalid_argument("unsupported 3D voxel realization record");

    const auto &mesh = record.get_child("mesh");
    const auto read_triplet = [](const pt::ptree &values,
                                 const std::string &label) {
      if (values.size() != 3)
        throw std::invalid_argument(label + " must contain exactly 3 values");
      std::array<double, 3> result{};
      unsigned int axis = 0;
      for (const auto &value : values)
        result[axis++] = value.second.get_value<double>();
      return result;
    };
    const auto read_dimensions = [](const pt::ptree &values) {
      if (values.size() != 3)
        throw std::invalid_argument("3D realization dimensions must have length 3");
      std::array<unsigned int, 3> result{};
      unsigned int axis = 0;
      for (const auto &value : values)
        result[axis++] = value.second.get_value<unsigned int>();
      return result;
    };
    const auto dimensions = read_dimensions(mesh.get_child("dimensions"));
    const auto origin = read_triplet(mesh.get_child("origin"), "mesh origin");
    const auto spacing = read_triplet(mesh.get_child("spacing"), "mesh spacing");
    const auto physical_dimensions = read_triplet(
      mesh.get_child("physical_dimensions"), "mesh physical dimensions");
    const topd2::DomainGeometry3D domain{origin, physical_dimensions};
    if (!domain.is_valid() ||
        mesh.get<std::string>("array_order", "") != "density[z][y][x]")
      throw std::invalid_argument("invalid 3D realization geometry");
    for (unsigned int axis = 0; axis < 3; ++axis)
      if (!dimensions[axis] || !std::isfinite(spacing[axis]) || spacing[axis] <= 0. ||
          std::abs(spacing[axis] * dimensions[axis] - physical_dimensions[axis]) >
            1e-10 * physical_dimensions[axis])
        throw std::invalid_argument("3D realization spacing does not match box dimensions");
    const std::size_t nx = dimensions[0];
    const std::size_t ny = dimensions[1];
    const std::size_t nz = dimensions[2];
    if (nx > std::numeric_limits<std::size_t>::max() / ny ||
        nx * ny > std::numeric_limits<std::size_t>::max() / nz)
      throw std::invalid_argument("3D realization grid size overflows this platform");
    const std::size_t cell_count = nx * ny * nz;

    const auto &mask_metadata = record.get_child("mask_artifact");
    const std::filesystem::path mask_path =
      record_path.parent_path() / mask_metadata.get<std::string>("file");
    if (mask_metadata.get<std::string>("format", "") != "uint8_binary" ||
        mask_metadata.get<std::string>("array_order", "") != "mask[z][y][x]" ||
        mask_metadata.get<std::size_t>("byte_count", 0) != cell_count)
      throw std::invalid_argument("3D realization mask metadata is inconsistent");
    std::ifstream mask_stream(mask_path, std::ios::binary);
    if (!mask_stream)
      throw std::runtime_error("cannot open 3D realization mask: " +
                               mask_path.string());
    const std::vector<unsigned char> mask(
      std::istreambuf_iterator<char>(mask_stream), {});
    if (mask.size() != cell_count ||
        std::any_of(mask.begin(), mask.end(),
                    [](const unsigned char value) { return value > 1; }))
      throw std::invalid_argument(
        "3D realization mask has an invalid size or non-binary values");
    const auto mask_index = [dimensions](const unsigned int x,
                                         const unsigned int y,
                                         const unsigned int z) {
      return (static_cast<std::size_t>(z) * dimensions[1] + y) *
        dimensions[0] + x;
    };
    const auto patch = topd2::ElasticityLoadPatch3D{
      optional_finite_number(options, "--load-patch-y-center", 0.5),
      optional_finite_number(options, "--load-patch-z-center", 0.5),
      optional_finite_number(options, "--load-patch-y-width", 0.2),
      optional_finite_number(options, "--load-patch-z-width", 0.2)};
    const auto selected_axis_cells = [](const unsigned int count,
                                        const double center,
                                        const double width) {
      if (!std::isfinite(center) || !std::isfinite(width) || width <= 0.0 ||
          width > 1.0 || center < 0.5 * width ||
          center > 1.0 - 0.5 * width)
        throw std::invalid_argument("invalid centered 3D load patch");
      std::vector<unsigned int> selected;
      const double low = center - 0.5 * width;
      const double high = center + 0.5 * width;
      for (unsigned int i = 0; i < count; ++i)
        {
          const double cell_low = static_cast<double>(i) / count;
          const double cell_high = static_cast<double>(i + 1) / count;
          if (std::min(cell_high, high) > std::max(cell_low, low))
            selected.push_back(i);
        }
      if (selected.empty())
        throw std::invalid_argument("3D load patch overlaps no boundary cells");
      return selected;
    };
    const auto selected_y = selected_axis_cells(dimensions[1], patch.center_y,
                                                 patch.width_y);
    const auto selected_z = selected_axis_cells(dimensions[2], patch.center_z,
                                                 patch.width_z);
    std::set<std::size_t> support_cells;
    std::set<std::size_t> load_cells;
    unsigned int support_tags = 0;
    unsigned int load_tags = 0;
    for (const auto &attachment : record.get_child("attachments"))
      {
        const auto &value = attachment.second;
        const std::string kind = value.get<std::string>("kind", "");
        const std::string face = value.get<std::string>("face", "");
        auto &target = kind == "support" ? support_cells : load_cells;
        if (kind == "support" && face == "x_min")
          ++support_tags;
        else if (kind == "load" && face == "x_max")
          ++load_tags;
        else
          throw std::invalid_argument(
            "3D cantilever realization requires x_min support and x_max load tags");
        const auto &cells = value.get_child("cells");
        if (cells.empty())
          throw std::invalid_argument("3D realization attachment has no cells");
        for (const auto &cell : cells)
          {
            const auto coordinates = read_dimensions(cell.second);
            const unsigned int x = coordinates[0];
            const unsigned int y = coordinates[1];
            const unsigned int z = coordinates[2];
            if (x >= dimensions[0] || y >= dimensions[1] ||
                z >= dimensions[2] || (kind == "support" && x != 0) ||
                (kind == "load" && x + 1 != dimensions[0]) ||
                !mask[mask_index(x, y, z)] ||
                !target.insert(mask_index(x, y, z)).second)
              throw std::invalid_argument(
                "3D realization attachment coordinates do not match the mask");
          }
      }
    std::set<std::size_t> expected_support;
    for (unsigned int z = 0; z < dimensions[2]; ++z)
      for (unsigned int y = 0; y < dimensions[1]; ++y)
        expected_support.insert(mask_index(0, y, z));
    std::set<std::size_t> expected_load;
    for (const unsigned int z : selected_z)
      for (const unsigned int y : selected_y)
        expected_load.insert(mask_index(dimensions[0] - 1, y, z));
    if (support_tags != 1 || load_tags != 1 ||
        support_cells != expected_support || load_cells != expected_load)
      throw std::invalid_argument(
        "3D realization attachment tags do not preserve the full clamp and centered load patch");
    const unsigned int retained_cells = static_cast<unsigned int>(
      std::count(mask.begin(), mask.end(), static_cast<unsigned char>(1)));
    if (record.get<unsigned int>("geometry.retained_voxel_count", 0) !=
        retained_cells)
      throw std::invalid_argument(
        "3D realization mask count does not match its record");

    topd2::LinearSolverOptions solver_options;
    solver_options.relative_tolerance = optional_finite_number(
      options, "--solver-tolerance", solver_options.relative_tolerance);
    solver_options.maximum_iterations =
      options.count("--solver-max-iterations") == 0 ?
        solver_options.maximum_iterations :
        positive_integer(options, "--solver-max-iterations");
    const auto result = topd2::solve_elasticity_solid_mask_3d(
      dimensions[0], dimensions[1], dimensions[2], mask,
      finite_number(options, "--young-modulus"),
      finite_number(options, "--poisson-ratio"),
      finite_number(options, "--vertical-traction"),
      selected_solver(options), solver_options, patch, domain);
    const std::filesystem::path output_path = required(options, "--solid-output");
    if (!output_path.parent_path().empty())
      std::filesystem::create_directories(output_path.parent_path());
    std::ofstream output(output_path);
    if (!output)
      throw std::runtime_error("cannot open 3D solid reanalysis output: " +
                               output_path.string());
    output << std::setprecision(17)
           << "{\n  \"schema_version\": 1,\n"
           << "  \"analysis\": \"solid_only_elasticity_3d\",\n"
           << "  \"material_model\": \"three_dimensional_linear_elasticity\",\n"
           << "  \"dimensions\": [" << dimensions[0] << ", "
           << dimensions[1] << ", " << dimensions[2] << "],\n"
           << "  \"origin\": [" << origin[0] << ", " << origin[1] << ", " << origin[2] << "],\n"
           << "  \"physical_dimensions\": [" << physical_dimensions[0] << ", "
           << physical_dimensions[1] << ", " << physical_dimensions[2] << "],\n"
           << "  \"dofs\": " << result.dofs << ",\n"
           << "  \"retained_voxels\": " << result.retained_cells << ",\n"
           << "  \"compliance\": " << result.compliance << ",\n"
           << "  \"maximum_displacement\": " << result.maximum_displacement << ",\n"
           << "  \"applied_vertical_force\": "
           << result.applied_vertical_force << ",\n"
           << "  \"vertical_support_reaction\": "
           << result.vertical_support_reaction << ",\n"
           << "  \"relative_free_residual\": "
           << result.relative_free_residual << ",\n"
           << "  \"relative_vertical_force_imbalance\": "
           << result.relative_vertical_force_imbalance << "\n}\n";
    if (!output)
      throw std::runtime_error("failed writing 3D solid reanalysis output: " +
                               output_path.string());
  }

  void run_solid_heat_voxel_reanalysis(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    const std::filesystem::path record_path =
      required(options, "--solid-heat-voxel-record");
    pt::ptree record;
    pt::read_json(record_path.string(), record);
    if (record.get<unsigned int>("schema_version", 0) != 1 ||
        record.get<std::string>("format", "") != "TO_D2_VOXEL_REALIZATION")
      throw std::invalid_argument("unsupported 3D voxel realization record");
    const auto &mesh = record.get_child("mesh");
    const auto &dimension_values = mesh.get_child("dimensions");
    const auto &origin = mesh.get_child("origin");
    const auto &spacing = mesh.get_child("spacing");
    const auto &physical = mesh.get_child("physical_dimensions");
    if (dimension_values.size() != 3 || origin.size() != 3 ||
        spacing.size() != 3 || physical.size() != 3 ||
        mesh.get<std::string>("array_order", "") != "density[z][y][x]")
      throw std::invalid_argument("3D heat realization mesh metadata is invalid");
    std::array<unsigned int, 3> dimensions{};
    unsigned int axis = 0;
    for (const auto &value : dimension_values)
      dimensions[axis++] = value.second.get_value<unsigned int>();
    std::array<double, 3> origin_values{};
    std::array<double, 3> spacing_values{};
    std::array<double, 3> physical_values{};
    axis = 0;
    for (const auto &value : origin)
      origin_values[axis++] = value.second.get_value<double>();
    axis = 0;
    for (const auto &value : spacing)
      spacing_values[axis++] = value.second.get_value<double>();
    axis = 0;
    for (const auto &value : physical)
      physical_values[axis++] = value.second.get_value<double>();
    const unsigned int nx = dimensions[0];
    const unsigned int ny = dimensions[1];
    const unsigned int nz = dimensions[2];
    const topd2::DomainGeometry3D domain{origin_values, physical_values};
    if (!domain.is_valid() || nx == 0 || ny == 0 || nz == 0 ||
        nx > std::numeric_limits<std::size_t>::max() / ny ||
        static_cast<std::size_t>(nx) * ny >
          std::numeric_limits<std::size_t>::max() / nz)
      throw std::invalid_argument("invalid 3D heat realization geometry");
    for (unsigned int direction = 0; direction < 3; ++direction)
      if (!std::isfinite(spacing_values[direction]) || spacing_values[direction] <= 0. ||
          std::abs(spacing_values[direction] * dimensions[direction] - physical_values[direction]) >
            1e-10 * physical_values[direction])
        throw std::invalid_argument("3D heat realization spacing does not match box dimensions");
    const std::size_t cell_count = static_cast<std::size_t>(nx) * ny * nz;
    const auto &mask_metadata = record.get_child("mask_artifact");
    if (mask_metadata.get<std::string>("format", "") != "uint8_binary" ||
        mask_metadata.get<std::string>("array_order", "") != "mask[z][y][x]" ||
        mask_metadata.get<std::size_t>("byte_count", 0) != cell_count)
      throw std::invalid_argument("3D heat realization mask metadata is invalid");
    const auto mask_path = record_path.parent_path() /
      mask_metadata.get<std::string>("file");
    std::ifstream mask_stream(mask_path, std::ios::binary);
    if (!mask_stream)
      throw std::runtime_error("cannot open 3D heat realization mask: " +
                               mask_path.string());
    const std::vector<unsigned char> mask(
      std::istreambuf_iterator<char>(mask_stream), {});
    if (mask.size() != cell_count ||
        std::any_of(mask.begin(), mask.end(),
                    [](unsigned char value) { return value > 1; }))
      throw std::invalid_argument("3D heat realization mask is not binary");
    const auto mask_index = [nx, ny](unsigned int x, unsigned int y,
                                     unsigned int z) {
      return (static_cast<std::size_t>(z) * ny + y) * nx + x;
    };
    const auto sink_patch = parse_heat_sink_patch_3d(options);
    const auto sink_y = selected_patch_indices(
      ny, sink_patch.y_min, sink_patch.y_max);
    const auto sink_z = selected_patch_indices(
      nz, sink_patch.z_min, sink_patch.z_max);
    std::set<std::size_t> expected_sink_cells;
    for (const unsigned int z : sink_z)
      for (const unsigned int y : sink_y)
        expected_sink_cells.insert(mask_index(0, y, z));
    std::set<std::size_t> sink_cells;
    unsigned int sink_tags = 0;
    for (const auto &entry : record.get_child("attachments"))
      {
        const auto &attachment = entry.second;
        if (attachment.get<std::string>("kind", "") != "sink" ||
            attachment.get<std::string>("face", "") != "x_min")
          throw std::invalid_argument(
            "3D heat reanalysis requires an x_min sink attachment");
        ++sink_tags;
        const auto &cells = attachment.get_child("cells");
        for (const auto &cell : cells)
          {
            if (cell.second.size() != 3)
              throw std::invalid_argument(
                "3D heat sink attachment cells must be integer triplets");
            std::array<unsigned int, 3> coordinates{};
            unsigned int coordinate = 0;
            for (const auto &value : cell.second)
              coordinates[coordinate++] = value.second.get_value<unsigned int>();
            const auto x = coordinates[0];
            const auto y = coordinates[1];
            const auto z = coordinates[2];
            if (x != 0 || y >= ny || z >= nz ||
                !mask[mask_index(x, y, z)] ||
                !sink_cells.insert(mask_index(x, y, z)).second)
              throw std::invalid_argument(
                "3D heat sink attachment cells do not match the mask");
          }
      }
    if (sink_tags != 1 || sink_cells != expected_sink_cells)
      throw std::invalid_argument(
        "3D heat realization sink attachment does not match the configured x_min patch");
    const unsigned int retained = static_cast<unsigned int>(
      std::count(mask.begin(), mask.end(), static_cast<unsigned char>(1)));
    if (record.get<unsigned int>("geometry.retained_voxel_count", 0) != retained)
      throw std::invalid_argument("3D heat voxel count differs from its record");

    topd2::LinearSolverOptions solver_options;
    solver_options.relative_tolerance = optional_finite_number(
      options, "--solver-tolerance", solver_options.relative_tolerance);
    solver_options.maximum_iterations = options.count("--solver-max-iterations") == 0 ?
      solver_options.maximum_iterations :
      positive_integer(options, "--solver-max-iterations");
    const auto result = topd2::solve_heat_solid_mask_3d(
      nx, ny, nz, mask,
      finite_number(options, "--thermal-conductivity"),
      finite_number(options, "--heat-source"), selected_solver(options),
      solver_options, heat_source_regions(options, 3), sink_patch, domain);
    const std::filesystem::path output_path = required(options, "--solid-output");
    if (!output_path.parent_path().empty())
      std::filesystem::create_directories(output_path.parent_path());
    std::ofstream output(output_path);
    if (!output)
      throw std::runtime_error("cannot open 3D heat reanalysis output: " +
                               output_path.string());
    output << std::setprecision(17)
           << "{\n  \"schema_version\": 1,\n"
           << "  \"analysis\": \"solid_only_heat_3d\",\n"
           << "  \"material_model\": \"three_dimensional_heat_conduction\",\n"
           << "  \"dimensions\": [" << nx << ", " << ny << ", " << nz << "],\n"
           << "  \"origin\": [" << origin_values[0] << ", " << origin_values[1] << ", "
           << origin_values[2] << "],\n"
           << "  \"physical_dimensions\": [" << physical_values[0] << ", "
           << physical_values[1] << ", " << physical_values[2] << "],\n"
           << "  \"dofs\": " << result.dofs << ",\n"
           << "  \"retained_voxels\": " << result.retained_cells << ",\n"
           << "  \"thermal_compliance\": " << result.thermal_compliance << ",\n"
           << "  \"maximum_temperature\": " << result.maximum_temperature << ",\n"
           << "  \"generated_heat\": " << result.generated_heat << ",\n"
           << "  \"sink_heat_rate\": " << result.sink_heat_rate << ",\n"
           << "  \"relative_free_residual\": "
           << result.relative_free_residual << ",\n"
           << "  \"relative_heat_imbalance\": "
           << result.relative_heat_imbalance << "\n}\n";
    if (!output)
      throw std::runtime_error("failed writing 3D heat reanalysis output: " +
                               output_path.string());
  }

  void run_solid_heat_profile_reanalysis(
    const std::unordered_map<std::string, std::string> &options)
  {
    namespace pt = boost::property_tree;
    const std::filesystem::path profile_path =
      required(options, "--solid-heat-profile");
    pt::ptree profile;
    pt::read_json(profile_path.string(), profile);
    if (profile.get<unsigned int>("schema_version", 0) != 1 ||
        profile.get<std::string>("format", "") != "TO_D2_PLANAR_PROFILE")
      throw std::invalid_argument("unsupported 2D heat profile format");
    const auto &origin = profile.get_child("origin");
    const auto &spacing = profile.get_child("spacing");
    const auto &physical = profile.get_child("dimensions");
    const auto &dimension_values = profile.get_child("mesh_dimensions");
    if (origin.size() != 2 || spacing.size() != 2 || physical.size() != 2 ||
        dimension_values.size() != 2)
      throw std::invalid_argument("2D heat profile mesh metadata is invalid");
    std::array<double, 2> origin_values{};
    std::array<double, 2> spacing_values{};
    std::array<double, 2> physical_values{};
    std::array<unsigned int, 2> mesh_dimensions{};
    unsigned int axis = 0;
    for (const auto &value : origin)
      origin_values[axis++] = value.second.get_value<double>();
    axis = 0;
    for (const auto &value : spacing)
      spacing_values[axis++] = value.second.get_value<double>();
    axis = 0;
    for (const auto &value : physical)
      physical_values[axis++] = value.second.get_value<double>();
    axis = 0;
    for (const auto &value : dimension_values)
      mesh_dimensions[axis++] = value.second.get_value<unsigned int>();
    const unsigned int nx = mesh_dimensions[0];
    const unsigned int ny = mesh_dimensions[1];
    if (nx == 0 || ny == 0 ||
        std::any_of(origin_values.begin(), origin_values.end(),
                    [](double value) { return !std::isfinite(value); }) ||
        std::any_of(physical_values.begin(), physical_values.end(),
                    [](double value) { return !std::isfinite(value) || value <= 0.0; }) ||
        std::any_of(spacing_values.begin(), spacing_values.end(),
                    [](double value) { return !std::isfinite(value) || value <= 0.0; }) ||
        std::abs(spacing_values[0] - physical_values[0] / nx) >
          1e-10 * physical_values[0] ||
        std::abs(spacing_values[1] - physical_values[1] / ny) >
          1e-10 * physical_values[1])
      throw std::invalid_argument(
        "2D heat reanalysis requires a uniform rectangular profile");
    const topd2::DomainGeometry2D geometry{
      origin_values[0], origin_values[1], physical_values[0], physical_values[1]};

    std::vector<unsigned char> mask(static_cast<std::size_t>(nx) * ny, 0);
    const auto &mask_rows = profile.get_child("mask");
    if (mask_rows.size() != ny)
      throw std::invalid_argument("2D heat profile mask height is invalid");
    unsigned int y = 0;
    for (const auto &row : mask_rows)
      {
        if (row.second.size() != nx)
          throw std::invalid_argument("2D heat profile mask width is invalid");
        unsigned int x = 0;
        for (const auto &cell : row.second)
          {
            const unsigned int value = cell.second.get_value<unsigned int>();
            if (value > 1)
              throw std::invalid_argument("2D heat profile mask is not binary");
            mask[static_cast<std::size_t>(y) * nx + x++] =
              static_cast<unsigned char>(value);
          }
        ++y;
      }
    std::vector<unsigned char> sink_rows(ny, 0);
    unsigned int sink_tags = 0;
    for (const auto &entry : profile.get_child("attachments"))
      {
        const auto &attachment = entry.second;
        if (attachment.get<std::string>("kind", "") != "sink" ||
            attachment.get<std::string>("side", "") != "left")
          throw std::invalid_argument(
            "2D heat reanalysis requires a left-edge sink attachment");
        ++sink_tags;
        for (const auto &cell : attachment.get_child("cells"))
          {
            if (cell.second.size() != 2)
              throw std::invalid_argument(
                "2D heat sink cells must be integer pairs");
            std::array<unsigned int, 2> coordinates{};
            unsigned int coordinate = 0;
            for (const auto &value : cell.second)
              coordinates[coordinate++] = value.second.get_value<unsigned int>();
            const auto x = coordinates[0];
            const auto row = coordinates[1];
            if (x != 0 || row >= ny || sink_rows[row] ||
                !mask[static_cast<std::size_t>(row) * nx])
              throw std::invalid_argument(
                "2D heat sink attachment cells do not match the profile mask");
            sink_rows[row] = 1;
          }
      }
    const auto sink_patch = parse_heat_sink_patch_2d(options);
    const auto sink_intervals = topd2::heat_sink_intervals_2d(sink_patch);
    if (sink_tags != sink_intervals.size())
      throw std::invalid_argument(
        "2D heat profile must contain one sink tag per configured sink patch");
    std::vector<unsigned char> expected_sink_rows(ny, 0);
    std::vector<unsigned int> sink_patch_by_row(ny, 0);
    for (std::size_t patch = 0; patch < sink_intervals.size(); ++patch)
      {
        const auto &interval = sink_intervals[patch];
        bool any_sink_center = false;
        for (unsigned int row = 0; row < ny; ++row)
          if (interval[0] <= (row + 0.5) / ny &&
              (row + 0.5) / ny <= interval[1])
            {
              expected_sink_rows[row] = 1;
              sink_patch_by_row[row] = static_cast<unsigned int>(patch + 1);
              any_sink_center = true;
            }
        if (!any_sink_center)
          {
            const auto row = std::min(
            ny - 1, static_cast<unsigned int>(
                      0.5 * (interval[0] + interval[1]) * ny));
            expected_sink_rows[row] = 1;
            sink_patch_by_row[row] = static_cast<unsigned int>(patch + 1);
          }
      }
    if (expected_sink_rows != sink_rows)
      throw std::invalid_argument(
        "2D heat profile sink rows do not match the configured sink interval");

    topd2::LinearSolverOptions solver_options;
    solver_options.relative_tolerance = optional_finite_number(
      options, "--solver-tolerance", solver_options.relative_tolerance);
    solver_options.maximum_iterations = options.count("--solver-max-iterations") == 0 ?
      solver_options.maximum_iterations :
      positive_integer(options, "--solver-max-iterations");
    const auto result = topd2::solve_heat_solid_mask_2d(
      nx, ny, mask, sink_rows,
      finite_number(options, "--thermal-conductivity"),
      finite_number(options, "--heat-source"), selected_solver(options),
      solver_options, heat_source_regions(options, 2), geometry,
      sink_patch_by_row);
    const std::filesystem::path output_path = required(options, "--solid-output");
    if (!output_path.parent_path().empty())
      std::filesystem::create_directories(output_path.parent_path());
    std::ofstream output(output_path);
    if (!output)
      throw std::runtime_error("cannot open 2D heat reanalysis output: " +
                               output_path.string());
    output << std::setprecision(17)
           << "{\n  \"schema_version\": 1,\n"
           << "  \"analysis\": \"solid_only_heat_2d\",\n"
           << "  \"material_model\": \"two_dimensional_heat_conduction\",\n"
           << "  \"dimensions\": [" << nx << ", " << ny << "],\n"
           << "  \"origin\": [" << geometry.origin_x << ", "
           << geometry.origin_y << "],\n"
           << "  \"physical_dimensions\": [" << geometry.width << ", "
           << geometry.height << "],\n"
           << "  \"dofs\": " << result.dofs << ",\n"
           << "  \"retained_cells\": " << result.retained_cells << ",\n"
           << "  \"thermal_compliance\": " << result.thermal_compliance << ",\n"
           << "  \"maximum_temperature\": " << result.maximum_temperature << ",\n"
           << "  \"generated_heat\": " << result.generated_heat << ",\n"
           << "  \"sink_heat_rate\": " << result.sink_heat_rate << ",\n"
           << "  \"sink_heat_rates\": [";
    for (std::size_t patch = 0; patch < result.sink_heat_rates.size(); ++patch)
      output << (patch == 0 ? "" : ", ") << result.sink_heat_rates[patch];
    output << "],\n"
           << "  \"relative_free_residual\": "
           << result.relative_free_residual << ",\n"
           << "  \"relative_heat_imbalance\": "
           << result.relative_heat_imbalance << "\n}\n";
    if (!output)
      throw std::runtime_error("failed writing 2D heat reanalysis output: " +
                               output_path.string());
  }
  void run_l_bracket_stress_3d_pilot(
    const std::unordered_map<std::string, std::string> &arguments)
  {
    topd2::LBracketStress3DOptions options;
    options.solver_tolerance = optional_finite_number(arguments, "--solver-tolerance", options.solver_tolerance);
    if (arguments.count("--solver-max-iterations"))
      options.solver_max_iterations = positive_integer(arguments, "--solver-max-iterations");
    options.subdivisions = nonnegative_integer(arguments, "--nx", 20);
    options.depth_subdivisions = nonnegative_integer(arguments, "--nz", 2);
    options.maximum_iterations = nonnegative_integer(arguments, "--iterations", 20);
    options.volume_fraction = optional_finite_number(
      arguments, "--volume-fraction", options.volume_fraction);
    options.filter_radius = optional_finite_number(
      arguments, "--filter-radius", options.filter_radius);
    options.move_limit = optional_finite_number(
      arguments, "--move-limit", options.move_limit);
    options.stationarity_tolerance = optional_finite_number(
      arguments, "--stationarity-tolerance", options.stationarity_tolerance);
    if (arguments.count("--projected-kkt-stop"))
      {
        const auto value = required(arguments, "--projected-kkt-stop");
        if (value != "true" && value != "false")
          throw std::invalid_argument("--projected-kkt-stop must be true or false");
        options.projected_stationarity_stop = value == "true";
      }
    options.initial_design = read_initial_design(arguments);
    if (arguments.count("--primary-resultant-x"))
      for (unsigned int d = 0; d < 3; ++d)
        options.primary_resultant[d] = finite_number(
          arguments, "--primary-resultant-" + std::string(1, "xyz"[d]));
    if (arguments.count("--secondary-displacement-bound"))
      {
        topd2::LBracketDisplacement3D spec;
        spec.upper_bound = finite_number(arguments, "--secondary-displacement-bound");
        spec.scale = finite_number(arguments, "--secondary-displacement-scale");
        for (unsigned int d = 0; d < 3; ++d)
          {
            const std::string axis(1, "xyz"[d]);
            spec.resultant[d] = finite_number(arguments, "--secondary-resultant-" + axis);
            spec.point[d] = finite_number(arguments, "--secondary-point-" + axis);
          }
        options.secondary_displacement = spec;
      }
    if (arguments.count("--stress-objective"))
      {
        const auto value = required(arguments, "--stress-objective");
        if (value != "true" && value != "false")
          throw std::invalid_argument("--stress-objective must be true or false");
        options.stress_objective = value == "true";
      }
    options.stress_scale = options.stress_objective ? 1. :
      finite_number(arguments, "--stress-scale");
    options.ks_parameter = optional_finite_number(
      arguments, "--ks-parameter", options.ks_parameter);
    if (arguments.count("--stress-measure"))
      {
        const auto measure = required(arguments, "--stress-measure");
        if (measure == "maximum_principal")
          options.stress_measure = topd2::LBracketStressMeasure::maximum_principal;
        else if (measure == "minimum_principal")
          options.stress_measure = topd2::LBracketStressMeasure::minimum_principal;
        else if (measure != "von_mises")
          throw std::invalid_argument("invalid 3D bracket stress measure");
      }
    const std::string stress_name =
      options.stress_measure == topd2::LBracketStressMeasure::maximum_principal ?
        "maximum_principal" :
      options.stress_measure == topd2::LBracketStressMeasure::minimum_principal ?
        "minimum_principal" : "von_mises";
    const std::string stress_column = "ks_" + stress_name + "_stress";
    const bool lower_bound = options.stress_measure ==
      topd2::LBracketStressMeasure::minimum_principal;
    if (!options.stress_objective)
      options.stress_bound = finite_number(arguments,
        lower_bound ? "--stress-lower-bound" : "--stress-upper-bound");
    const auto representation = selected_operator_representation(arguments);
    if (representation != topd2::LinearOperatorRepresentation::assembled &&
        representation != topd2::LinearOperatorRepresentation::matrix_free)
      throw std::invalid_argument("3D bracket supports assembled or matrix_free");
    options.portable_matrix_free =
      representation == topd2::LinearOperatorRepresentation::matrix_free;
    const auto backend = arguments.count("--backend") ? required(arguments, "--backend") : "serial";
    if (backend != "serial" && backend != "cuda")
      throw std::invalid_argument("--backend must be serial or cuda");
    if (options.portable_matrix_free)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        if (backend != "cuda")
#else
        if (backend != "serial")
#endif
          throw std::invalid_argument("portable 3D bracket requires the build's default execution space");
      }
    else if (backend != "serial")
      throw std::invalid_argument("assembled 3D bracket requires the serial backend");
    if (arguments.count("--stress-aggregation"))
      {
        const auto aggregation = required(arguments, "--stress-aggregation");
        if (aggregation == "volume_normalized_log_mean_exp")
          options.volume_normalized_log_mean_exp = true;
        else if (aggregation != "conservative_maximum")
          throw std::invalid_argument(
            "--stress-aggregation must be conservative_maximum or volume_normalized_log_mean_exp");
      }
    const std::filesystem::path prefix = required(arguments, "--l-bracket-stress-3d-pilot");
    if (!prefix.parent_path().empty())
      std::filesystem::create_directories(prefix.parent_path());
    std::ofstream progress;
    if (arguments.count("--progress-path"))
      {
        const std::filesystem::path path = required(arguments, "--progress-path");
        if (!path.parent_path().empty())
          std::filesystem::create_directories(path.parent_path());
        progress.open(path);
        if (!progress)
          throw std::runtime_error("could not open 3D L-bracket progress output");
        progress << std::setprecision(17)
                 << "iteration,compliance,volume_fraction," << stress_column
                 << ",relative_residual,max_design_change"
                 << (options.secondary_displacement ? ",displacement" : "") << "\n";
        progress.flush();
        options.progress = [&](const topd2::LBracketStress3DIteration &row) {
          progress << row.iteration << ',' << row.compliance << ',' << row.volume << ','
                   << row.ks_stress << ',' << row.residual << ',' << row.maximum_change;
          if (options.secondary_displacement) progress << ',' << row.displacement;
          progress << '\n';
          progress.flush();
          if (!progress)
            throw std::runtime_error("failed writing 3D L-bracket progress output");
        };
      }
    const auto result = topd2::optimize_l_bracket_stress_3d(options);
    std::ofstream history(prefix.string() + ".history.csv");
    std::ofstream density(prefix.string() + ".density.csv");
    if (!history || !density)
      throw std::runtime_error("could not open 3D L-bracket pilot outputs");
    history << std::setprecision(17)
            << "iteration,compliance,volume_fraction," << stress_column
            << ",relative_residual,max_design_change"
            << (options.secondary_displacement ? ",displacement" : "") << "\n";
    for (const auto &row : result.history)
      {
        history << row.iteration << ',' << row.compliance << ',' << row.volume << ','
                << row.ks_stress << ',' << row.residual << ',' << row.maximum_change;
        if (options.secondary_displacement) history << ',' << row.displacement;
        history << '\n';
      }
    density << std::setprecision(17) << "x,y,z,design,density\n";
    for (std::size_t i = 0; i < result.density.size(); ++i)
      density << result.final.centers[i][0] << ',' << result.final.centers[i][1]
              << ',' << result.final.centers[i][2] << ',' << result.design[i]
              << ',' << result.density[i] << '\n';
    history.close();
    density.close();
    if (!history || !density)
      throw std::runtime_error("failed writing 3D L-bracket pilot outputs");
    const auto &first = result.history.front();
    const auto &last = result.history.back();
    std::cout << std::setprecision(17)
      << "{\"initial_compliance\":" << first.compliance
      << ",\"final_compliance\":" << last.compliance
      << ",\"initial_" << stress_column << "\":" << first.ks_stress
      << ",\"final_" << stress_column << "\":" << last.ks_stress;
    if (options.secondary_displacement)
      std::cout << ",\"initial_displacement\":" << first.displacement
                << ",\"final_displacement\":" << last.displacement
                << ",\"normalized_displacement_residual\":"
                << (last.displacement-options.secondary_displacement->upper_bound)/
                   options.secondary_displacement->scale;
    if (options.stress_objective)
      std::cout << ",\"objective_response\":\"stress\"";
    else
      std::cout << (lower_bound ? ",\"stress_lower_bound\":" : ",\"stress_upper_bound\":")
                << options.stress_bound << ",\"stress_scale\":" << options.stress_scale
                << ",\"normalized_stress_residual\":"
                << (lower_bound ? -1. : 1.) * (last.ks_stress-options.stress_bound)/options.stress_scale;
    std::cout
      << ",\"stress_aggregation\":\""
      << (options.volume_normalized_log_mean_exp ?
            "volume_normalized_log_mean_exp" : "conservative_maximum")
      << "\""
      << ",\"final_sampled_" << stress_name << "_stress\":"
      << result.final.sampled_extreme_stress
      << ",\"final_ks_minus_sampled_signed\":"
      << (lower_bound ? -1. : 1.) *
           (last.ks_stress - result.final.sampled_extreme_stress)
      << ",\"volume_fraction\":" << last.volume
      << ",\"relative_residual\":" << last.residual
      << ",\"maximum_design_change\":" << last.maximum_change
      << ",\"sample_count\":" << result.final.sample_count
      << ",\"dofs\":" << result.final.dofs
      << ",\"iterations\":" << last.iteration
      << ",\"stop_reason\":\"" << result.stop_reason << "\"";
    if (result.kkt)
      std::cout << ",\"kkt_normalized_stationarity\":" << result.kkt->normalized_projected_stationarity
                << ",\"kkt_normalized_complementarity\":" << result.kkt->normalized_complementarity
                << ",\"kkt_primal_infeasibility\":" << result.kkt->primal_infeasibility
                << ",\"kkt_converged\":" << (result.kkt->converged ? "true" : "false");
    if (result.projected_kkt)
      std::cout << ",\"kkt_unit_step_stationarity\":" << result.projected_kkt->stationarity
                << ",\"kkt_unit_step_complementarity\":" << result.projected_kkt->complementarity
                << ",\"projected_kkt_converged\":" << (result.stop_reason == "projected_stationarity_tolerance" ? "true" : "false");
    std::cout << "}\n";
  }
}

int main(int argc, char **argv)
{
  using Clock = std::chrono::steady_clock;
  const auto application_start = Clock::now();
  bool kokkos_initialized = false;
  try
    {
      const auto options = parse_arguments(argc, argv);
      if (options.count("--classical-nand-pilot"))
        {
          const auto physics = required(options, "--classical-nand-pilot");
          const auto nx = positive_integer(options, "--nx");
          if (options.size() != 2 || (nx != 8 && nx != 16) ||
              (physics != "heat" && physics != "elasticity"))
            throw std::invalid_argument("invalid bounded classical NAND pilot");
          Kokkos::ScopeGuard guard;
          std::vector<double> design(nx * (nx / 2));
          const auto write_response = [&](const auto &response) {
            std::cout << std::setprecision(17) << response.compliance;
            for (const double derivative : response.design_sensitivities)
              std::cout << ' ' << derivative;
            std::cout << std::endl;
          };
          // One complete raw design per line. Keep Kokkos alive across
          // optimizer evaluations and return the raw-design adjoint.
          std::string line;
          while (std::getline(std::cin, line))
            {
              std::istringstream input(line);
              for (auto &x : design)
                if (!(input >> x) || !std::isfinite(x) || x < 0.001 || x > 1.0)
                  throw std::invalid_argument("invalid pilot design");
              if (!(input >> std::ws).eof())
                throw std::invalid_argument("excess pilot design entries");
              if (physics == "heat")
                write_response(topd2::evaluate_heat_volume_to_sink(
                  nx, nx / 2, 1., 1., design, .35, false, .001,
                  topd2::MaterialInterpolation::simp, 3., 3., {}, {}, {},
                  topd2::HeatLoadCaseAggregation::weighted_sum,
                  {0., 0., 2., 1.}, {}, .001, {{1, .5}}));
              else
                write_response(topd2::evaluate_elasticity_cantilever_compliance(
                  nx, nx / 2, 1., .3, -1., design, .35, false, {.5, .2}));
            }
          return EXIT_SUCCESS;
        }
      if (options.count("--local-heat-transfer-3d"))
        {
          topd2::run_local_heat_transfer_3d_cli(required(options, "--local-heat-transfer-3d"));
          return EXIT_SUCCESS;
        }
      if (options.count("--local-heat-transfer"))
        {
          topd2::run_local_heat_transfer_cli(required(options, "--local-heat-transfer"));
          return EXIT_SUCCESS;
        }
      if (options.count("--local-elasticity-transfer-3d"))
        {
          topd2::run_local_elasticity_transfer_3d_cli(
            required(options, "--local-elasticity-transfer-3d"));
          return EXIT_SUCCESS;
        }
      if (options.count("--local-elasticity-transfer"))
        {
          topd2::run_local_elasticity_transfer_cli(
            required(options, "--local-elasticity-transfer"));
          return EXIT_SUCCESS;
        }
      if (options.count("--l-bracket-stress-3d-pilot"))
        {
          Kokkos::initialize();
          kokkos_initialized = true;
          run_l_bracket_stress_3d_pilot(options);
          Kokkos::finalize();
          kokkos_initialized = false;
          return EXIT_SUCCESS;
        }
      if (options.count("--sampled-heat-nested-optimization") != 0)
        {
          Kokkos::initialize();
          kokkos_initialized = true;
          run_sampled_heat_nested_optimization(options);
          Kokkos::finalize();
          kokkos_initialized = false;
          return EXIT_SUCCESS;
        }
      if (options.count("--sampled-heat-reference") != 0)
        {
          run_sampled_heat_reference(options);
          return EXIT_SUCCESS;
        }
      if (options.count("--sampled-elasticity-reference") != 0)
        {
          run_sampled_elasticity_reference(options);
          return EXIT_SUCCESS;
        }
      if (options.count("--gmsh-elasticity-reference") != 0)
        {
          topd2::ElasticityGmshReferenceProblem problem;
          problem.mesh_file = required(options, "--gmsh-elasticity-reference");
          problem.clamp_boundary_physical_id = positive_integer(
            options, "--clamp-boundary-physical-id");
          problem.load_boundary_physical_id = positive_integer(
            options, "--load-boundary-physical-id");
          problem.young_modulus = options.count("--young-modulus") ?
            finite_number(options, "--young-modulus") : 1.0;
          problem.poisson_ratio = options.count("--poisson-ratio") ?
            finite_number(options, "--poisson-ratio") : 0.3;
          problem.vertical_traction = options.count("--vertical-traction") ?
            finite_number(options, "--vertical-traction") : -1.0;
          const std::string kinematics = options.count("--kinematics") ?
            required(options, "--kinematics") : "plane_strain";
          if (kinematics != "plane_strain" && kinematics != "plane_stress")
            throw std::invalid_argument(
              "--kinematics must be plane_strain or plane_stress");
          problem.plane_stress = kinematics == "plane_stress";
          const auto result = topd2::solve_elasticity_gmsh_reference(problem);
          std::cout << std::setprecision(17)
                    << "{\"dofs\":" << result.dofs
                    << ",\"compliance\":" << result.compliance
                    << ",\"applied_vertical_force\":"
                    << result.applied_vertical_force
                    << ",\"relative_solve_residual\":"
                    << result.relative_solve_residual << "}\n";
          return EXIT_SUCCESS;
        }
      if (options.count("--gmsh-elasticity-solid-reanalysis") != 0)
        {
          topd2::ElasticityGmshSolidReanalysisProblem problem;
          problem.mesh_file = required(
            options, "--gmsh-elasticity-solid-reanalysis");
          if (options.count("--gmsh-elastic-materials-json"))
            {
              namespace pt = boost::property_tree;
              pt::ptree root;
              std::istringstream input(required(options, "--gmsh-elastic-materials-json"));
              pt::read_json(input, root);
              for (const auto &entry : root)
                problem.materials.push_back({
                  entry.second.get<unsigned int>("physical_id"),
                  entry.second.get<double>("young_modulus"),
                  entry.second.get<double>("poisson_ratio")});
            }
          problem.clamp_boundary_physical_id = positive_integer(
            options, "--clamp-boundary-physical-id");
          problem.load_boundary_physical_id = positive_integer(
            options, "--load-boundary-physical-id");
          problem.young_modulus = optional_finite_number(
            options, "--young-modulus", problem.young_modulus);
          problem.poisson_ratio = optional_finite_number(
            options, "--poisson-ratio", problem.poisson_ratio);
          problem.vertical_resultant = optional_finite_number(
            options, "--vertical-resultant", problem.vertical_resultant);
          const std::string kinematics = options.count("--kinematics") ?
            required(options, "--kinematics") : "plane_stress";
          if (kinematics != "plane_strain" && kinematics != "plane_stress")
            throw std::invalid_argument(
              "--kinematics must be plane_strain or plane_stress");
          problem.plane_stress = kinematics == "plane_stress";
          const auto representation = selected_operator_representation(options);
          if (representation != topd2::LinearOperatorRepresentation::assembled &&
              representation != topd2::LinearOperatorRepresentation::matrix_free &&
              representation != topd2::LinearOperatorRepresentation::matrix_free_portable)
            throw std::invalid_argument("Gmsh solid supports assembled or portable matrix-free operators");
          problem.portable_matrix_free =
            representation != topd2::LinearOperatorRepresentation::assembled;
          problem.solver = selected_solver(options);
          problem.solver_options.relative_tolerance = optional_finite_number(
            options, "--solver-tolerance",
            problem.solver_options.relative_tolerance);
          problem.solver_options.maximum_iterations =
            options.count("--solver-max-iterations") ?
              positive_integer(options, "--solver-max-iterations") :
              problem.solver_options.maximum_iterations;

          std::ifstream mask_stream(
            required(options, "--retained-cell-mask-csv"));
          if (!mask_stream)
            throw std::runtime_error("cannot open retained-cell mask CSV");
          std::string line;
          if (!std::getline(mask_stream, line) ||
              line != "active_cell_index,retained")
            throw std::invalid_argument(
              "retained-cell mask CSV has an invalid header");
          while (std::getline(mask_stream, line))
            {
              if (line.empty())
                continue;
              std::istringstream row(line);
              unsigned int active_index = 0;
              int retained = -1;
              char separator = '\0';
              std::string trailing;
              if (!(row >> active_index >> separator >> retained) ||
                  separator != ',' || (row >> trailing) ||
                  active_index != problem.retained_active_cells.size() ||
                  (retained != 0 && retained != 1))
                throw std::invalid_argument(
                  "retained-cell mask CSV rows must be ordered binary active indices");
              problem.retained_active_cells.push_back(
                static_cast<unsigned char>(retained));
            }
          if (problem.portable_matrix_free)
            {
              Kokkos::initialize();
              kokkos_initialized = true;
            }
          const auto result =
            topd2::solve_elasticity_gmsh_solid_mask(problem);
          if (kokkos_initialized)
            {
              Kokkos::finalize();
              kokkos_initialized = false;
            }
          std::cout << std::setprecision(17)
                    << "{\"dofs\":" << result.dofs
                    << ",\"operator_representation\":\""
                    << (problem.portable_matrix_free ? "matrix_free_portable" : "assembled")
                    << "\",\"solver_iterations\":" << result.solver_iterations
                    << ",\"retained_cells\":" << result.retained_cells
                    << ",\"compliance\":" << result.compliance
                    << ",\"maximum_displacement\":"
                    << result.maximum_displacement
                    << ",\"applied_vertical_force\":"
                    << result.applied_vertical_force
                    << ",\"vertical_support_reaction\":"
                    << result.vertical_support_reaction
                    << ",\"relative_free_residual\":"
                    << result.relative_free_residual
                    << ",\"relative_vertical_force_imbalance\":"
                    << result.relative_vertical_force_imbalance
                    << ",\"maximum_sampled_von_mises_stress\":"
                    << result.maximum_sampled_von_mises_stress
                    << ",\"stress_sample_count\":"
                    << result.stress_sample_count << "}\n";
          return EXIT_SUCCESS;
        }
      if (options.count("--gmsh-elasticity-optimize") != 0)
        {
          topd2::ElasticityGmshOptimizationProblem problem;
          problem.mesh_file = required(options, "--gmsh-elasticity-optimize");
          if (options.count("--gmsh-body-force-file"))
            {
              boost::property_tree::ptree reference;
              reference.put("body_force_file", required(options, "--gmsh-body-force-file"));
              problem.body_force = body_force_grid_2d(*body_force_tree(reference));
            }
          if (options.count("--gmsh-elastic-materials-json"))
            {
              namespace pt = boost::property_tree;
              pt::ptree root;
              std::istringstream input(required(options, "--gmsh-elastic-materials-json"));
              pt::read_json(input, root);
              for (const auto &entry : root)
                problem.materials.push_back({
                  entry.second.get<unsigned int>("physical_id"),
                  entry.second.get<double>("young_modulus"),
                  entry.second.get<double>("poisson_ratio")});
            }
          topd2::GmshDesignRoles gmsh_roles;
          if (options.count("--gmsh-design-roles-json"))
            {
              namespace pt = boost::property_tree;
              pt::ptree root;
              std::istringstream input(required(options, "--gmsh-design-roles-json"));
              pt::read_json(input, root);
              for (const auto &entry : root)
                {
                  const auto id = entry.second.get<unsigned int>("physical_id");
                  const auto name = entry.second.get<std::string>("role");
                  const auto role = name == "design" ? topd2::DomainRegionRole::design :
                    name == "nondesign_solid" ? topd2::DomainRegionRole::nondesign_solid :
                    name == "nondesign_void" ? topd2::DomainRegionRole::nondesign_void :
                    throw std::invalid_argument("invalid Gmsh design role");
                  if (!id || !gmsh_roles.emplace(id, role).second)
                    throw std::invalid_argument("invalid or duplicate Gmsh role group");
                }
              if (gmsh_roles.empty())
                throw std::invalid_argument("empty Gmsh role map");
            }
          problem.initial_design_active_cell_order = read_initial_design(options);
          if (options.count("--initial-design-structured-order"))
            {
              const auto order = required(options, "--initial-design-structured-order");
              if (order != "true" && order != "false")
                throw std::invalid_argument("initial design structured order must be true or false");
              problem.initial_design_structured_order = order == "true";
            }
          problem.clamp_boundary_physical_id = positive_integer(
            options, "--clamp-boundary-physical-id");
          problem.load_boundary_physical_id = positive_integer(
            options, "--load-boundary-physical-id");
          problem.young_modulus = optional_finite_number(
            options, "--young-modulus", problem.young_modulus);
          problem.poisson_ratio = optional_finite_number(
            options, "--poisson-ratio", problem.poisson_ratio);
          problem.vertical_resultant = optional_finite_number(
            options, "--vertical-resultant", problem.vertical_resultant);
          if (options.count("--gmsh-secondary-resultant-x"))
            {
              problem.horizontal_resultant = optional_finite_number(
                options, "--gmsh-primary-resultant-x", 0.);
              problem.secondary_resultant = {{finite_number(options, "--gmsh-secondary-resultant-x"),
                                               finite_number(options, "--gmsh-secondary-resultant-y")}};
              topd2::ElasticityDisplacementProjectionConstraint2D displacement;
              displacement.point = {{finite_number(options, "--gmsh-displacement-point-x"),
                                     finite_number(options, "--gmsh-displacement-point-y")}};
              displacement.upper_bound = finite_number(options, "--gmsh-displacement-upper-bound");
              displacement.scale = finite_number(options, "--gmsh-displacement-scale");
              const auto mode = required(options, "--gmsh-displacement-mode");
              if (mode != "magnitude" && mode != "projection")
                throw std::invalid_argument("invalid Gmsh displacement mode");
              displacement.magnitude = mode == "magnitude";
              if (!displacement.magnitude)
                displacement.direction = {{finite_number(options, "--gmsh-displacement-direction-x"),
                                           finite_number(options, "--gmsh-displacement-direction-y")}};
              problem.secondary_displacement = displacement;
            }
          problem.volume_fraction = optional_finite_number(
            options, "--volume-fraction", problem.volume_fraction);
          problem.filter_radius = optional_finite_number(
            options, "--filter-radius", problem.filter_radius);
          problem.simp_penalty = optional_finite_number(
            options, "--simp-penalty", problem.simp_penalty);
          problem.minimum_stiffness_ratio = optional_finite_number(
            options, "--minimum-stiffness-ratio",
            problem.minimum_stiffness_ratio);
          problem.minimum_density = optional_finite_number(
            options, "--minimum-density", problem.minimum_density);
          problem.move_limit = optional_finite_number(
            options, "--move-limit", problem.move_limit);
          problem.maximum_iterations = nonnegative_integer(
            options, "--iterations", problem.maximum_iterations);
          problem.solver = selected_solver(options);
          problem.change_tolerance = optional_finite_number(
            options, "--change-tolerance", problem.change_tolerance);
          problem.stationarity_tolerance = optional_finite_number(
            options, "--stationarity-tolerance", problem.stationarity_tolerance);
          const auto gmsh_operator = selected_operator_representation(options);
          if (gmsh_operator != topd2::LinearOperatorRepresentation::assembled &&
              gmsh_operator != topd2::LinearOperatorRepresentation::matrix_free &&
              gmsh_operator != topd2::LinearOperatorRepresentation::matrix_free_portable)
            throw std::invalid_argument("Gmsh elasticity supports assembled or matrix_free");
          problem.portable_matrix_free =
            gmsh_operator != topd2::LinearOperatorRepresentation::assembled;
          problem.solver_options.relative_tolerance = optional_finite_number(
            options, "--solver-tolerance",
            problem.solver_options.relative_tolerance);
          problem.solver_options.maximum_iterations =
            options.count("--solver-max-iterations") ?
              positive_integer(options, "--solver-max-iterations") :
              problem.solver_options.maximum_iterations;
          const std::string kinematics = options.count("--kinematics") ?
            required(options, "--kinematics") : "plane_stress";
          if (kinematics != "plane_strain" && kinematics != "plane_stress")
            throw std::invalid_argument(
              "--kinematics must be plane_strain or plane_stress");
          problem.plane_stress = kinematics == "plane_stress";
          std::optional<topd2::PrincipalStress> gmsh_principal;
          if (options.count("--ks-stress-measure"))
            {
              const auto measure = required(options, "--ks-stress-measure");
              if (measure == "maximum_principal")
                gmsh_principal = topd2::PrincipalStress::maximum;
              else if (measure == "minimum_principal")
                gmsh_principal = topd2::PrincipalStress::minimum;
              else
                throw std::invalid_argument("invalid Gmsh principal stress measure");
            }
          const bool gmsh_lower_bound = gmsh_principal &&
            *gmsh_principal == topd2::PrincipalStress::minimum;
          const std::string gmsh_stress_name = gmsh_principal ?
            (gmsh_lower_bound ? "minimum_principal_stress" : "maximum_principal_stress") :
            "von_mises_stress";
          bool gmsh_stress_objective = false;
          if (options.count("--ks-stress-objective"))
            {
              const auto value = required(options, "--ks-stress-objective");
              if (value != "true" && value != "false")
                throw std::invalid_argument("stress objective must be true or false");
              gmsh_stress_objective = value == "true";
            }
          if (options.count("--ks-stress-upper-bound") ||
              options.count("--ks-stress-lower-bound") || gmsh_stress_objective)
            {
              problem.stress_constraint = topd2::ElasticityKsMaximumStressConstraint2D{
                gmsh_stress_objective ? 1. : finite_number(options, gmsh_lower_bound ?
                  "--ks-stress-lower-bound" : "--ks-stress-upper-bound"),
                gmsh_stress_objective ? 1. : finite_number(options, "--ks-stress-scale"),
                finite_number(options, "--ks-stress-parameter")};
              if (options.count("--ks-stress-aggregation"))
                {
                  const auto aggregation = required(
                    options, "--ks-stress-aggregation");
                  if (aggregation == "conservative_maximum")
                    problem.stress_constraint->aggregation =
                      topd2::ElasticityKsStressAggregation::conservative_maximum;
                  else if (aggregation == "volume_normalized_log_mean_exp")
                    problem.stress_constraint->aggregation =
                      topd2::ElasticityKsStressAggregation::volume_normalized_log_mean_exp;
                  else
                    throw std::invalid_argument(
                      "--ks-stress-aggregation must be conservative_maximum or volume_normalized_log_mean_exp");
                }
              if (options.count("--ks-stress-feasible-line-search"))
                {
                  const auto value = required(options, "--ks-stress-feasible-line-search");
                  if (value != "true" && value != "false")
                    throw std::invalid_argument("stress line search must be true or false");
                  problem.stress_constraint->feasible_line_search = value == "true";
                }
            }
          const std::string backend = options.count("--backend") ?
            required(options, "--backend") : "serial";
          if (backend != "serial" && backend != "cuda")
            throw std::invalid_argument("--backend must be serial or cuda");
          Kokkos::initialize();
          kokkos_initialized = true;
          std::vector<double> raw_design;
          const bool export_design = options.count("--export-raw-design") &&
            required(options, "--export-raw-design") == "true";
          const auto result = !gmsh_roles.empty() ?
            topd2::optimize_elasticity_gmsh_regions(
              problem, backend == "cuda", gmsh_roles, export_design ? &raw_design : nullptr,
              gmsh_principal, gmsh_stress_objective) :
            gmsh_stress_objective ?
            topd2::optimize_elasticity_gmsh_l_bracket_stress_objective(
              problem, backend == "cuda", gmsh_principal, export_design ? &raw_design : nullptr) :
            gmsh_principal ?
            topd2::optimize_elasticity_gmsh_l_bracket_principal(
              problem, backend == "cuda", *gmsh_principal, export_design ? &raw_design : nullptr) :
            export_design ?
            topd2::optimize_elasticity_gmsh_l_bracket_with_design(
              problem, backend == "cuda", raw_design) :
            topd2::optimize_elasticity_gmsh_l_bracket(problem, backend == "cuda");
          std::cout << std::setprecision(17)
                    << "{\"dofs\":" << result.dofs
                    << ",\"active_cells\":" << result.active_cells
                    << ",\"active_domain_measure\":"
                    << result.active_domain_measure
                    << ",\"requested_vertical_resultant\":"
                    << result.requested_vertical_resultant
                    << ",\"applied_vertical_resultant\":"
                    << result.applied_vertical_resultant
                    << ",\"filter_neighbor_count\":"
                    << result.filter_neighbor_count
                    << ",\"initial_compliance\":"
                    << result.initial_compliance
                    << ",\"final_compliance\":"
                    << result.final_compliance
                    << ",\"final_active_volume_fraction\":"
                    << result.final_active_volume_fraction
                    << ",\"relative_solve_residual\":"
                    << result.relative_solve_residual
                    << ",\"iterations\":" << result.iterations
                    << ",\"stop_reason\":\"" << result.stop_reason
                    << "\"";
          if (problem.stress_constraint)
            std::cout << ",\"initial_ks_" << gmsh_stress_name << "\":"
                      << result.initial_ks_von_mises_stress
                      << ",\"final_ks_" << gmsh_stress_name << "\":"
                      << result.final_ks_von_mises_stress;
          if (problem.secondary_displacement)
            std::cout << ",\"initial_displacement\":" << result.initial_displacement
                      << ",\"final_displacement\":" << result.final_displacement;
          if (gmsh_stress_objective)
            std::cout << ",\"objective_response\":\"stress\"";
          std::cout << ",\"history\":[";
          for (std::size_t i = 0; i < result.history.size(); ++i)
            {
              if (i != 0)
                std::cout << ',';
              const auto &record = result.history[i];
              std::cout << "{\"iteration\":" << record.iteration
                        << ",\"compliance\":" << record.compliance
                        << ",\"volume_fraction\":"
                        << record.active_volume_fraction
                        << ",\"max_design_change\":"
                        << record.maximum_design_change
                        << ",\"relative_solve_residual\":"
                        << record.relative_solve_residual;
              if (problem.stress_constraint)
                std::cout << ",\"ks_" << gmsh_stress_name << "\":"
                          << record.ks_von_mises_stress;
              if (problem.secondary_displacement)
                std::cout << ",\"displacement\":" << record.displacement;
              std::cout << '}';
            }
          std::cout << "],\"final_density_active_cell_order\":[";
          for (std::size_t i = 0;
               i < result.final_density_active_cell_order.size(); ++i)
            {
              if (i != 0)
                std::cout << ',';
              std::cout << result.final_density_active_cell_order[i];
            }
          std::cout << "],\"final_cell_centers_active_cell_order\":[";
          for (std::size_t i = 0;
               i < result.final_cell_centers_active_cell_order.size(); ++i)
            {
              if (i != 0)
                std::cout << ',';
              const auto &center =
                result.final_cell_centers_active_cell_order[i];
              std::cout << '[' << center[0] << ',' << center[1] << ']';
            }
          std::cout << ']';
          if (export_design)
            {
              std::cout << ",\"final_design_active_cell_order\":[";
              for (std::size_t i = 0; i < raw_design.size(); ++i)
                {
                  if (i != 0) std::cout << ',';
                  std::cout << raw_design[i];
                }
              std::cout << ']';
            }
          if (options.count("--export-initial-gradients") &&
              required(options, "--export-initial-gradients") == "true")
            {
              const auto write_gradient = [](const char *name, const std::vector<double> &values) {
                std::cout << ",\"" << name << "\":[";
                for (std::size_t i = 0; i < values.size(); ++i)
                  {
                    if (i != 0) std::cout << ',';
                    std::cout << values[i];
                  }
                std::cout << ']';
              };
              write_gradient("initial_design_stress_gradient", result.initial_design_stress_gradient);
              if (problem.secondary_displacement)
                write_gradient("initial_design_displacement_gradient", result.initial_design_displacement_gradient);
              write_gradient("initial_design_objective_gradient", result.initial_design_objective_gradient);
              write_gradient("initial_design_volume_gradient", result.initial_design_volume_gradient);
            }
          if (result.kkt)
            std::cout << ",\"kkt_normalized_stationarity\":" << result.kkt->normalized_projected_stationarity
                      << ",\"kkt_normalized_complementarity\":" << result.kkt->normalized_complementarity
                      << ",\"kkt_primal_infeasibility\":" << result.kkt->primal_infeasibility
                      << ",\"kkt_converged\":" << (result.kkt->converged ? "true" : "false");
          std::cout << "}\n";
          Kokkos::finalize();
          kokkos_initialized = false;
          return EXIT_SUCCESS;
        }
      if (options.count("--gmsh-heat-reference") != 0)
        {
          topd2::HeatProblem problem;
          problem.gmsh_mesh_file = required(options, "--gmsh-heat-reference");
          problem.conductivity = options.count("--conductivity") ?
            finite_number(options, "--conductivity") : 1.0;
          const double source = options.count("--source-strength") ?
            finite_number(options, "--source-strength") : 1.0;
          const double sink_temperature = options.count("--sink-temperature") ?
            finite_number(options, "--sink-temperature") : 0.0;
          problem.source = [source](const dealii::Point<2> &) { return source; };
          problem.boundaries = {
            {0, topd2::HeatBoundaryType::dirichlet,
             [sink_temperature](const dealii::Point<2> &) {
               return sink_temperature;
             }},
            {1, topd2::HeatBoundaryType::insulated, {}},
            {2, topd2::HeatBoundaryType::insulated, {}},
            {3, topd2::HeatBoundaryType::insulated, {}}};
          const auto remapping_text = required(options, "--gmsh-boundary-remapping");
          std::istringstream remapping_stream(remapping_text);
          std::string item;
          while (std::getline(remapping_stream, item, ','))
            {
              const auto separator = item.find(':');
              if (separator == std::string::npos)
                throw std::invalid_argument(
                  "--gmsh-boundary-remapping items must be physical:solver IDs");
              const auto physical_id = static_cast<unsigned int>(
                std::stoul(item.substr(0, separator)));
              const auto solver_id = static_cast<unsigned int>(
                std::stoul(item.substr(separator + 1)));
              problem.gmsh_boundary_id_remapping.emplace_back(
                physical_id, solver_id);
            }
          const auto result = topd2::solve_heat(problem);
          std::cout << std::setprecision(17)
                    << "{\"dofs\":" << result.dofs
                    << ",\"compliance\":" << result.compliance
                    << ",\"source_integral\":" << result.source_integral
                    << ",\"relative_solve_residual\":"
                    << result.state_solve_diagnostics.relative_residual
                    << "}\n";
          return EXIT_SUCCESS;
        }
      const unsigned int solid_modes =
        (options.count("--solid-profile") != 0) +
        (options.count("--solid-mbb-profile") != 0) +
        (options.count("--solid-mbb-full-profile") != 0) +
        (options.count("--solid-heat-profile") != 0) +
        (options.count("--solid-voxel-record") != 0) +
        (options.count("--solid-heat-voxel-record") != 0);
      if (solid_modes > 1)
        throw std::invalid_argument(
          "choose exactly one solid reanalysis input mode");
      if (options.count("--solid-profile") != 0)
        {
          run_solid_reanalysis(options);
          return EXIT_SUCCESS;
        }
      if (options.count("--solid-mbb-profile") != 0 ||
          options.count("--solid-mbb-full-profile") != 0)
        {
          run_solid_mbb_reanalysis(options);
          return EXIT_SUCCESS;
        }
      if (options.count("--solid-heat-profile") != 0)
        {
          run_solid_heat_profile_reanalysis(options);
          return EXIT_SUCCESS;
        }
      if (options.count("--solid-voxel-record") != 0)
        {
          run_solid_voxel_reanalysis(options);
          return EXIT_SUCCESS;
        }
      if (options.count("--solid-heat-voxel-record") != 0)
        {
          run_solid_heat_voxel_reanalysis(options);
          return EXIT_SUCCESS;
        }
      const std::string physics = required(options, "--physics");
      if (physics != "elasticity" && physics != "heat")
        throw std::invalid_argument("--physics must be elasticity or heat");
      const std::string backend = required(options, "--backend");
      if (backend != "serial" && backend != "cuda")
        throw std::invalid_argument("--backend must be serial or cuda");
      const bool use_cuda = backend == "cuda";
      const std::filesystem::path output_prefix = required(options, "--output-prefix");
      if (output_prefix.empty())
        throw std::invalid_argument("--output-prefix cannot be empty");
      const std::string density_output = options.count("--density-output") == 0 ?
        "final" : required(options, "--density-output");
      if (density_output != "final" && density_output != "none")
        throw std::invalid_argument("--density-output must be final or none");
      const std::string design_output = options.count("--design-output") == 0 ?
        "final" : required(options, "--design-output");
      if (design_output != "final" && design_output != "none")
        throw std::invalid_argument("--design-output must be final or none");
      const std::string density_memory = options.count("--density-memory") == 0 ?
        "false" : required(options, "--density-memory");
      if (density_memory != "true" && density_memory != "false")
        throw std::invalid_argument("--density-memory must be true or false");
      const auto stress_metric_option =
        options.find("--report-maximum-von-mises-stress");
      const bool report_maximum_von_mises_stress =
        stress_metric_option != options.end() &&
        stress_metric_option->second == "true";
      if (stress_metric_option != options.end() &&
          stress_metric_option->second != "true" &&
          stress_metric_option->second != "false")
        throw std::invalid_argument(
          "--report-maximum-von-mises-stress must be true or false");

      Kokkos::initialize();
      kokkos_initialized = true;
      if (!output_prefix.parent_path().empty())
        std::filesystem::create_directories(output_prefix.parent_path());
      const unsigned int dimension = options.count("--dimension") == 0 ?
        2 : positive_integer(options, "--dimension");
      if (dimension != 2 && dimension != 3)
        throw std::invalid_argument("--dimension must be 2 or 3");
      topd2::OptimizationCheckpointOptions checkpoint;
      checkpoint.checkpoint_file = options.count("--checkpoint-file") ?
        required(options, "--checkpoint-file") : "";
      checkpoint.resume_file = options.count("--resume-from") ?
        required(options, "--resume-from") : "";
      checkpoint.identity = options.count("--checkpoint-identity") ?
        required(options, "--checkpoint-identity") : "";
      checkpoint.every_updates = options.count("--checkpoint-every") ?
        positive_integer(options, "--checkpoint-every") : 1;
      if (physics == "elasticity" && dimension == 2 &&
          required(options, "--benchmark") == "cantilever" &&
          selected_formulation(options) == topd2::OptimizationFormulation::nand)
        checkpoint.initial_design = read_initial_design(options);
      if ((!checkpoint.checkpoint_file.empty() ||
           !checkpoint.resume_file.empty()) &&
          (physics != "elasticity" || dimension != 2 ||
           required(options, "--benchmark") != "cantilever"))
        throw std::invalid_argument(
          "restart checkpoints currently support 2D elasticity cantilevers only");
      const auto subdivisions_x = positive_integer(options, "--nx");
      const auto subdivisions_y = positive_integer(options, "--ny");
      const auto subdivisions_z = dimension == 3 ?
        positive_integer(options, "--nz") : 1;
      const unsigned int polynomial_degree = options.count("--fe-degree") == 0 ?
        1 : positive_integer(options, "--fe-degree");
      if (polynomial_degree < 1 || polynomial_degree > 2)
        throw std::invalid_argument("--fe-degree must be 1 or 2");
      const auto width = finite_number(options, "--width");
      const auto height = finite_number(options, "--height");
      const auto depth = dimension == 3 ? finite_number(options, "--depth") : 1.0;
      const topd2::DomainGeometry2D geometry_2d{
        optional_finite_number(options, "--origin-x", 0.0),
        optional_finite_number(options, "--origin-y", 0.0),
        width,
        height};
      const topd2::DomainGeometry3D geometry_3d{
        {{geometry_2d.origin_x, geometry_2d.origin_y,
          optional_finite_number(options, "--origin-z", 0.0)}},
        {{width, height, depth}}};
      const std::string benchmark = required(options, "--benchmark");
      if (report_maximum_von_mises_stress &&
          (physics != "elasticity" || dimension != 2 ||
           benchmark != "cantilever" ||
           required(options, "--response-type") != "compliance" ||
           selected_formulation(options) !=
             topd2::OptimizationFormulation::nand))
        throw std::invalid_argument(
          "maximum von Mises stress reporting currently requires 2D NAND elasticity cantilever optimization");
      if (physics == "heat" && benchmark != "volume_to_sink" &&
          benchmark != "uniform_square_center_sink")
        throw std::invalid_argument("unsupported heat benchmark");
      if (physics == "heat" && benchmark == "uniform_square_center_sink" &&
          dimension != 2)
        throw std::invalid_argument(
          "uniform_square_center_sink is supported in 2D only");
      if (dimension == 3)
        {
          if (!geometry_3d.is_valid())
            throw std::invalid_argument("3D mesh origin and extents must define a finite positive box");
        }
      else if (benchmark == "mbb_full")
        {
          if (std::abs(width - 3.0) > 1e-12 ||
              std::abs(height - 1.0) > 1e-12 ||
              std::abs(geometry_2d.origin_x) > 1e-12 ||
              std::abs(geometry_2d.origin_y) > 1e-12)
            throw std::invalid_argument(
              "Full MBB requires the canonical zero-origin 3×1 domain");
        }
      else if (physics == "heat" && benchmark == "uniform_square_center_sink" &&
               std::abs(width - height) > 1e-12 * std::max(width, height))
        throw std::invalid_argument("uniform_square_center_sink requires a square domain");
      if (dimension == 2 && !geometry_2d.is_valid())
        throw std::invalid_argument(
          "2D mesh origin and extents must define a finite positive rectangle");
      const auto volume_fraction = finite_number(options, "--volume-fraction");
      const bool fixed_density_reference =
        options.count("--fixed-density-reference") != 0 &&
        options.at("--fixed-density-reference") == "true";
      const bool until_converged = options.at("--iterations") == "until-converged";
      const bool spectral_requested = options.count("--spectral-gradient") &&
        options.at("--spectral-gradient") == "true";
      const bool quasi_requested = options.count("--spectral-quasi-newton") &&
        options.at("--spectral-quasi-newton") == "true";
      if (until_converged && (fixed_density_reference || !spectral_requested ||
          !((physics == "elasticity" && dimension == 3) || (dimension == 2 && quasi_requested))))
        throw std::invalid_argument("until-converged requires 3D spectral elasticity or 2D spectral quasi-Newton");
      const auto iterations = until_converged ? std::numeric_limits<unsigned int>::max() :
        (fixed_density_reference ? nonnegative_integer(options, "--iterations", 0) :
                                  positive_integer(options, "--iterations"));
      if (fixed_density_reference && iterations != 0)
        throw std::invalid_argument(
          "fixed-density reference mode requires --iterations 0");
      const auto filter_radius = finite_number(options, "--filter-radius");
      const auto move_limit = finite_number(options, "--move-limit");
      const auto penalty = optional_finite_number(options, "--penalty", 3.0);
      const auto penalty_final = optional_finite_number(
        options, "--penalty-final", penalty);
      const auto penalty_continuation_iterations = nonnegative_integer(
        options, "--penalty-continuation-iterations", 0);
      const auto material_interpolation = selected_material_interpolation(options);
      const auto ramp_parameter = optional_finite_number(
        options, "--ramp-parameter", 3.0);
      const auto ramp_parameter_final = optional_finite_number(
        options, "--ramp-parameter-final", ramp_parameter);
      const auto ramp_parameter_continuation_iterations = nonnegative_integer(
        options, "--ramp-parameter-continuation-iterations", 0);
      if (ramp_parameter < 0.0)
        throw std::invalid_argument("--ramp-parameter must be non-negative");
      if (ramp_parameter_final < 0.0)
        throw std::invalid_argument("--ramp-parameter-final must be non-negative");
      const auto minimum_density = optional_finite_number(
        options, "--minimum-density", 1e-3);
      const auto minimum_stiffness_ratio = optional_finite_number(
        options, "--minimum-stiffness-ratio", 1e-3);
      if (physics == "heat" && minimum_stiffness_ratio != 1e-3)
        throw std::invalid_argument(
          "--minimum-stiffness-ratio is supported only for elasticity; "
          "use --minimum-conductivity-ratio for heat");
      const auto minimum_conductivity_ratio = optional_finite_number(
        options, "--minimum-conductivity-ratio", 1e-3);
      if (physics == "elasticity" && minimum_conductivity_ratio != 1e-3)
        throw std::invalid_argument(
          "--minimum-conductivity-ratio is supported only for heat");
      const auto change_tolerance = optional_finite_number(
        options, "--change-tolerance", 0.0);
      if (until_converged && !(change_tolerance > 0. && change_tolerance < 1.))
        throw std::invalid_argument("until-converged requires a positive change tolerance");
      const topd2::BesoEvolutionOptions beso_options{
        nonnegative_integer(options, "--beso-rate-decay-iterations", 0),
        optional_finite_number(options, "--beso-final-evolutionary-rate", 0.005),
        nonnegative_integer(options, "--beso-stability-window", 0),
        optional_finite_number(options, "--beso-volume-evolution-rate", 0.0),
        optional_finite_number(options, "--beso-maximum-addition-ratio", 0.02),
        optional_finite_number(options, "--beso-swap-budget-ratio", 0.0),
        nonnegative_integer(options, "--beso-swap-tabu-updates", 0),
        nonnegative_integer(options, "--beso-maximum-member-width-cells", 0),
        optional_finite_number(options, "--beso-maximum-member-width-penalty", 0.0),
        nonnegative_integer(options, "--beso-local-volume-radius-cells", 0),
        optional_finite_number(options, "--beso-local-volume-max-fraction", 0.5),
        optional_finite_number(options, "--beso-local-volume-dual-step", 1.0),
        optional_finite_number(options, "--beso-local-volume-multiplier-cap", 100.0),
        optional_finite_number(options, "--beso-local-volume-ks-tolerance", 0.02),
        nonnegative_integer(options, "--beso-candidate-reanalysis-count", 0),
        nonnegative_integer(options, "--beso-candidate-reanalysis-state-count", 1),
        nonnegative_integer(options, "--beso-candidate-reanalysis-state-interval", 10),
        nonnegative_integer(options, "--beso-candidate-reanalysis-cg-iterations", 40),
        options.count("--beso-initialization") == 0 ? "full" :
          required(options, "--beso-initialization"),
        nonnegative_integer(options, "--beso-initial-seed", 0)};
      const topd2::LinearSolverType linear_solver = selected_solver(options);
      const auto operator_representation =
        selected_operator_representation(options);
      if (operator_representation ==
          topd2::LinearOperatorRepresentation::matrix_free_portable)
        {
          if ((physics != "heat" && !(physics == "elasticity" && benchmark == "cantilever")) ||
              (dimension != 2 && dimension != 3) || polynomial_degree != 1 ||
              (linear_solver != topd2::LinearSolverType::cg &&
               linear_solver != topd2::LinearSolverType::cg_jacobi))
            throw std::invalid_argument("portable operator requires Q1 heat or cantilever elasticity and CG or CG-Jacobi");
#if defined(KOKKOS_ENABLE_CUDA)
          if (!use_cuda)
#else
          if (use_cuda)
#endif
            throw std::invalid_argument("portable operator requires the build's default execution space");
        }
      const std::uint64_t base_maximum_cells = dimension == 2 ?
        (linear_solver == topd2::LinearSolverType::sparse_direct ? 32768 : 131072) :
        (linear_solver == topd2::LinearSolverType::sparse_direct ? 8192 : 65536);
      // The 1024-cell direct-Q2 ceiling has a measured 16x16x32-equivalent
      // cantilever point. Only matrix-free CG gets the 32768-cell 3D reference
      // rung; assembled iterative Q2 stays at its conservative 8192-cell cap.
      const std::uint64_t q2_cell_budget_divisor = dimension == 3 ?
        (linear_solver == topd2::LinearSolverType::sparse_direct ||
         operator_representation !=
           topd2::LinearOperatorRepresentation::matrix_free ? 8 : 2) : 4;
      const std::uint64_t maximum_cells = polynomial_degree == 2 ?
        std::max<std::uint64_t>(1, base_maximum_cells / q2_cell_budget_divisor) :
        base_maximum_cells;
      std::uint64_t cell_count = subdivisions_x;
      if (subdivisions_y > maximum_cells / cell_count)
        throw std::invalid_argument(
          "mesh exceeds the memory-aware cell-count preflight limit");
      cell_count *= subdivisions_y;
      if (dimension == 3)
        {
          if (subdivisions_z > maximum_cells / cell_count)
            throw std::invalid_argument(
              "mesh exceeds the memory-aware cell-count preflight limit");
          cell_count *= subdivisions_z;
        }
      if (cell_count > maximum_cells)
        throw std::invalid_argument(
          "mesh exceeds the memory-aware cell-count preflight limit");
      const bool q2_heat_case = physics == "heat" &&
        (dimension == 2 || dimension == 3) &&
        (benchmark == "volume_to_sink" ||
         (dimension == 2 && benchmark == "uniform_square_center_sink"));
      const bool q2_elasticity_case = physics == "elasticity" &&
        ((dimension == 2 &&
          (benchmark == "cantilever" || benchmark == "mbb_half" || benchmark == "mbb_full")) ||
         (dimension == 3 && benchmark == "cantilever"));
      const bool q2_matrix_free_case = operator_representation ==
          topd2::LinearOperatorRepresentation::matrix_free &&
        ((physics == "heat" && benchmark == "volume_to_sink") ||
         (physics == "elasticity" && benchmark == "cantilever"));
      if (polynomial_degree > 1 &&
          (!(q2_heat_case || q2_elasticity_case) ||
           (operator_representation !=
              topd2::LinearOperatorRepresentation::assembled &&
            !q2_matrix_free_case)))
        throw std::invalid_argument(
          "Q2 supports assembled heat/elasticity cases (including the 2D uniform-square center-sink case) and matrix_free volume-to-sink heat or cantilever elasticity; matrix_free_cpu remains Q1-only");
      const auto optimizer = selected_optimizer(options);
      const auto formulation = selected_formulation(options);
      if (options.count("--kkt-failure-snapshot") != 0 &&
          (physics != "elasticity" ||
           optimizer != topd2::OptimizerType::sand_sqp ||
           formulation != topd2::OptimizationFormulation::sand))
        throw std::invalid_argument(
          "--kkt-failure-snapshot requires elasticity SAND_SQP");
      if ((options.count("--kkt-snapshot-qp") != 0 ||
           options.count("--kkt-snapshot-min-iterations") != 0 ||
           options.count("--kkt-snapshot") != 0) &&
          (physics != "elasticity" ||
           optimizer != topd2::OptimizerType::sand_sqp ||
           formulation != topd2::OptimizationFormulation::sand))
        throw std::invalid_argument(
          "KKT snapshot selectors require elasticity SAND_SQP");
      if ((options.count("--kkt-snapshot-qp") != 0 &&
           options.count("--kkt-snapshot-min-iterations") != 0) ||
          ((options.count("--kkt-snapshot-qp") != 0 ||
            options.count("--kkt-snapshot-min-iterations") != 0) !=
           (options.count("--kkt-snapshot") != 0)))
        throw std::invalid_argument(
          "--kkt-snapshot requires exactly one QP selector");
      if (topd2::is_beso_optimizer(optimizer) &&
          (physics != "elasticity" || dimension != 2 || benchmark != "cantilever"))
        throw std::invalid_argument(
          "BESO currently supports only 2D elasticity cantilevers");
      if (optimizer ==
            topd2::OptimizerType::evolutionary_structural_optimization &&
          (physics != "elasticity" || dimension != 2 ||
           benchmark != "cantilever" ||
           formulation != topd2::OptimizationFormulation::nand))
        throw std::invalid_argument(
          "ESO currently supports only 2D NAND elasticity cantilevers");
      // Every generated case has one shared volume limit. Count the actual
      // response list before entering a physics-specific model or solver.
      std::size_t inequality_count = 1;
      for (const auto &key : {"--heat-constraints-json", "--elasticity-constraints-json"})
        if (const auto entry = options.find(key); entry != options.end())
          {
            if (std::string(key) != "--" + physics + "-constraints-json")
              throw std::invalid_argument("constraint list does not match selected physics");
            std::istringstream input(entry->second);
            boost::property_tree::ptree list;
            boost::property_tree::read_json(input, list);
            if (list.empty())
              throw std::invalid_argument("expected a nonempty response constraint list");
            for (const auto &item : list)
              {
                const auto kind = item.second.get<std::string>("type");
                if (!item.first.empty() || kind == "volume" ||
                    !topd2::supports_optimizer_constraint(optimizer, kind))
                  throw std::invalid_argument(
                    std::string(topd2::optimizer_capabilities(optimizer).name) +
                    " does not declare response constraint " + kind);
                ++inequality_count;
              }
          }
      topd2::validate_optimizer_request(
        optimizer,
        formulation,
        inequality_count,
        formulation == topd2::OptimizationFormulation::sand ? 1 : 0,
        !topd2::is_binary_design_optimizer(optimizer),
        inequality_count == 1);
      const bool sensitivity_filter = selected_sensitivity_filter(options);
      const auto projection = selected_projection(options);
      const auto regularization = selected_regularization(options);
      const bool spectral_quasi_newton = options.count("--spectral-quasi-newton") != 0;
      const bool mma_scaled_regularization = options.count("--mma-scaled-regularization") != 0;
      if (mma_scaled_regularization &&
          (required(options, "--mma-scaled-regularization") != "true" || dimension != 3 ||
           physics != "elasticity" || benchmark != "cantilever" ||
           optimizer != topd2::OptimizerType::moving_asymptotes ||
           formulation != topd2::OptimizationFormulation::nand ||
           required(options, "--response-type") != "compliance"))
        throw std::invalid_argument("--mma-scaled-regularization requires 3D cantilever MMA compliance");
      const bool mma_line_search = options.count("--mma-line-search") != 0;
      if (mma_line_search &&
          (required(options, "--mma-line-search") != "true" || dimension != 3 ||
           physics != "elasticity" || benchmark != "cantilever" ||
           optimizer != topd2::OptimizerType::moving_asymptotes ||
           formulation != topd2::OptimizationFormulation::nand ||
           required(options, "--response-type") != "compliance"))
        throw std::invalid_argument("--mma-line-search requires 3D cantilever MMA compliance");
      if (spectral_quasi_newton && required(options, "--spectral-quasi-newton") != "true")
        throw std::invalid_argument("--spectral-quasi-newton requires true");
      const bool spectral_density_metric = options.count("--spectral-density-metric") != 0;
      if (spectral_density_metric && required(options, "--spectral-density-metric") != "true")
        throw std::invalid_argument("--spectral-density-metric requires true");
      const bool spectral_gradient = options.count("--spectral-gradient") != 0;
      if (spectral_gradient && required(options, "--spectral-gradient") != "true")
        throw std::invalid_argument("--spectral-gradient requires true");
      if ((spectral_density_metric && (!spectral_gradient || dimension == 3)) ||
          (spectral_quasi_newton && !spectral_gradient))
        throw std::invalid_argument("invalid spectral search options");
      const bool oc_line_search = options.count("--oc-line-search") != 0;
      if (oc_line_search &&
          (required(options, "--oc-line-search") != "true" ||
           (dimension != 2 && !(dimension == 3 && physics == "elasticity" &&
                                 benchmark == "cantilever" && spectral_gradient &&
                                 !spectral_density_metric)) ||
           formulation != topd2::OptimizationFormulation::nand ||
           optimizer != topd2::OptimizerType::optimality_criteria ||
           !((physics == "heat" &&
              (benchmark == "volume_to_sink" || benchmark == "uniform_square_center_sink") &&
              required(options, "--response-type") == "thermal_compliance") ||
             (physics == "elasticity" && benchmark == "cantilever" &&
              required(options, "--response-type") == "compliance")) ||
           options.count("--checkpoint-file") ||
           options.count("--resume-from") || options.count("--fixed-density-reference")))
        throw std::invalid_argument(
          "--oc-line-search true requires supported compliance OC optimization without checkpointing");
      if (spectral_gradient && !oc_line_search)
        throw std::invalid_argument("--spectral-gradient requires --oc-line-search");
      if (formulation == topd2::OptimizationFormulation::sand)
        {
          const auto design_filter = options.find("--design-filter");
          const bool identity_filter = design_filter != options.end() &&
            design_filter->second == "identity";
          const bool density_filter = design_filter != options.end() &&
            design_filter->second == "two_field_density";
          const auto filter_radius = optional_finite_number(
            options, "--filter-radius", 0.0);
          const std::string response_type = options.count("--response-type") ?
            required(options, "--response-type") :
            (physics == "heat" ? "thermal_compliance" : "compliance");
          const bool heat_sand_problem =
            physics == "heat" && benchmark == "volume_to_sink" &&
            response_type == "thermal_compliance";
          const std::string kinematics = options.count("--kinematics") ?
            required(options, "--kinematics") : "plane_strain";
          const bool elasticity_sand_problem =
            physics == "elasticity" && benchmark == "cantilever" &&
            response_type == "compliance" && kinematics == "plane_strain";
          if (heat_sand_problem &&
              options.count("--initial-design-csv") != 0)
            throw std::invalid_argument(
              "SAND_SQP initial-design CSV warm starts currently require elasticity cantilever optimization");
          if (optimizer != topd2::OptimizerType::sand_sqp ||
              !(heat_sand_problem || elasticity_sand_problem) ||
              dimension != 2 || polynomial_degree != 1 ||
              backend != "serial" ||
              linear_solver != topd2::LinearSolverType::sparse_direct ||
              operator_representation !=
                topd2::LinearOperatorRepresentation::assembled ||
              (!(identity_filter && filter_radius == 0.0) &&
               !(physics == "elasticity" && density_filter &&
                 filter_radius > 0.0)) ||
              (density_filter && selected_on_the_fly_filter(options)) ||
              projection.enabled ||
              regularization.type != topd2::DensityRegularizationType::none ||
              selected_material_interpolation(options) !=
                topd2::MaterialInterpolation::simp ||
              optional_finite_number(options, "--minimum-density", 1e-3) <= 0.0)
            throw std::invalid_argument(
              "SAND_SQP supports 2D Q1 SIMP heat volume_to_sink with identity mapping or plane-strain elasticity cantilever with identity or density filtering, no regularization, and Serial assembled direct solves");
          if (elasticity_sand_problem &&
              (options.count("--elasticity-constraints-json") != 0 ||
               options.count("--elasticity-load-cases-json") != 0 ||
               options.count("--domain-regions-json") != 0 ||
               options.count("--checkpoint-file") != 0 ||
               options.count("--resume-from") != 0))
            {
              const auto ks_constraint =
                elasticity_ks_maximum_stress_constraint(options);
              const auto displacement_response =
                elasticity_displacement_constraint(options);
              const bool only_supported_response =
                ks_constraint.has_value() && !displacement_response.has_value();
              const bool has_load_cases =
                options.count("--elasticity-load-cases-json") != 0;
              if ((!only_supported_response &&
                   !(has_load_cases && !ks_constraint.has_value() &&
                     !displacement_response.has_value())) ||
                  (has_load_cases && ks_constraint.has_value()) ||
                  options.count("--domain-regions-json") != 0 ||
                  options.count("--checkpoint-file") != 0 ||
                  options.count("--resume-from") != 0)
                throw std::invalid_argument(
                "elasticity SAND_SQP supports volume-only weighted-sum load cases or one single-load KS maximum-stress constraint; domain regions and checkpoints are unsupported");
            }
        }
      topd2::LinearSolverOptions solver_options;
      solver_options.relative_tolerance = optional_finite_number(
        options, "--solver-tolerance", solver_options.relative_tolerance);
      solver_options.maximum_iterations = options.count("--solver-max-iterations") == 0 ?
        solver_options.maximum_iterations : positive_integer(options, "--solver-max-iterations");
      solver_options.preconditioner = selected_preconditioner(options);
      const topd2::ElasticityLoadPatch3D load_patch{
        optional_finite_number(options, "--load-patch-y-center", 0.5),
        optional_finite_number(options, "--load-patch-z-center", 0.5),
        optional_finite_number(options, "--load-patch-y-width", 0.2),
        optional_finite_number(options, "--load-patch-z-width", 0.2)};
      const topd2::ElasticityLoadPatch2D load_patch_2d{
        optional_finite_number(options, "--load-patch-y-center", 0.5),
        optional_finite_number(options, "--load-patch-y-width", 0.2)};
      const auto elasticity_load_cases = dimension == 2 ?
        ::elasticity_load_cases(options) :
        std::vector<topd2::ElasticityLoadCase2D>{};
      const auto elasticity_load_cases_3d = dimension == 3 ?
        ::elasticity_load_cases_3d(options) :
        std::vector<topd2::ElasticityLoadCase3D>{};
      const std::string elasticity_aggregation =
        options.count("--elasticity-case-aggregation") ?
          required(options, "--elasticity-case-aggregation") : "weighted_sum";
      const bool worst_case_elasticity = elasticity_aggregation == "worst_case";
      const auto objective_case = options.count("--elasticity-objective-case") ?
        required(options, "--elasticity-objective-case") : std::string{};
      if ((elasticity_aggregation == "single") != !objective_case.empty() ||
          (elasticity_aggregation != "weighted_sum" && !worst_case_elasticity &&
           elasticity_aggregation != "single"))
        throw std::invalid_argument("invalid elasticity objective aggregation or named case");
      if (elasticity_aggregation != "weighted_sum" &&
          (physics != "elasticity" ||
           (dimension != 2 && !(dimension == 3 && elasticity_aggregation == "single")) ||
           benchmark != "cantilever" ||
           formulation != topd2::OptimizationFormulation::nand))
        throw std::invalid_argument("selected elasticity objectives require a supported NAND cantilever");
      if ((!elasticity_load_cases.empty() && dimension != 2) ||
          (!elasticity_load_cases_3d.empty() && dimension != 3) ||
          (benchmark != "cantilever" &&
           (!elasticity_load_cases.empty() ||
            !elasticity_load_cases_3d.empty())))
        throw std::invalid_argument(
          "named elasticity load cases require a cantilever in their declared dimension");
      const double application_initialization_seconds =
        std::chrono::duration<double>(Clock::now() - application_start).count();
      if (physics == "elasticity")
        {
          topd2::ElasticityOptimizationResult result;
          topd2::ElasticitySANDOptimizationResult2D sand_result;
          bool elasticity_sand = false;
          bool sand_has_independent_nand_reanalysis = false;
          topd2::ElasticityFixedDensityAnalysisResult sand_nand_reanalysis;
          topd2::ElasticityKsStressResult sand_nand_stress_reanalysis;
          const auto design_regions = dimension == 2 ?
            domain_regions(options, dimension) : topd2::DomainRegions2D{};
          const auto displacement_constraint =
            dimension == 2 ? elasticity_displacement_constraint(options) :
                             std::optional<topd2::ElasticityDisplacementProjectionConstraint2D>{};
          const auto displacement_objective_3d = dimension == 3 ?
            elasticity_displacement_objective_3d(options) :
            std::optional<topd2::DisplacementObjective3D>{};
          const auto ks_stress_constraint = dimension == 2 ?
            elasticity_ks_maximum_stress_constraint(options) :
            std::optional<topd2::ElasticityKsMaximumStressConstraint2D>{};
          std::optional<topd2::StressConstraint3D> stress_constraint_3d;
          if (dimension == 3)
            if (const auto item = elasticity_constraint_item(options, "ks_maximum_von_mises_stress"))
              {
                topd2::StressConstraint3D spec;
                spec.upper_bound = item->get<double>("upper_bound");
                spec.scale = item->get<double>("scale");
                spec.ks_parameter = item->get<double>("ks_parameter");
                spec.load_case = item->get<std::string>("load_case");
                if (const auto region = item->get_child_optional("region"))
                  spec.region = finite_array<6>(*region);
                if (item->get<std::string>("sampling", "cell_centers") != "cell_centers")
                  throw std::invalid_argument("3D stress requires cell-center sampling");
                stress_constraint_3d = spec;
              }
          const auto second_ks_stress_constraint =
            elasticity_ks_maximum_stress_constraint(options, 1);
          if (dimension == 3 && elasticity_aggregation == "single" &&
              (!displacement_objective_3d || !displacement_objective_3d->constraint ||
               displacement_objective_3d->load_case.empty()))
            throw std::invalid_argument(
              "named 3D elasticity requires a scoped displacement constraint and compliance objective");
          if (stress_constraint_3d &&
              (!displacement_objective_3d || !displacement_objective_3d->constraint ||
               objective_case.empty() || elasticity_load_cases_3d.empty()))
            throw std::invalid_argument(
              "3D scoped stress requires a named displacement constraint and compliance objective");
          if (second_ks_stress_constraint &&
              (dimension != 2 || benchmark != "cantilever" ||
               formulation != topd2::OptimizationFormulation::nand ||
               optimizer != topd2::OptimizerType::moving_asymptotes))
            throw std::invalid_argument("two stress constraints require a 2D NAND MMA cantilever");
          const std::string displacement_scope = displacement_constraint &&
            elasticity_load_cases.size() > 1 ? scope_json(displacement_constraint->scope) :
            (displacement_objective_3d && !displacement_objective_3d->load_case.empty() ?
              ", \"load_case\": \"" + displacement_objective_3d->load_case + "\"" : "");
          std::string stress_scope;
          if (stress_constraint_3d)
            {
              const auto &s = *stress_constraint_3d;
              std::ostringstream metadata;
              metadata << std::setprecision(17) << ", \"load_case\": \"" << s.load_case
                       << "\", \"sampling\": \"cell_centers\", \"region\": [";
              for (unsigned int i = 0; i < 6; ++i)
                metadata << (i ? "," : "") << s.region[i];
              metadata << ']';
              stress_scope = metadata.str();
            }
          if (ks_stress_constraint)
            {
              const auto &sampling = ks_stress_constraint->sampling;
              if (elasticity_load_cases.size() > 1)
                stress_scope = scope_json(ks_stress_constraint->scope);
              std::ostringstream metadata;
              metadata << ", \"sampling\": \"" << (sampling.cell_centers ?
                "cell_centers" : "state_solver_quadrature_points") << "\"";
              if (sampling.region != topd2::ElasticityStressSampling2D{}.region)
                metadata << std::setprecision(17) << ", \"region\": ["
                         << sampling.region[0] << ',' << sampling.region[1] << ','
                         << sampling.region[2] << ',' << sampling.region[3] << ']';
              stress_scope += metadata.str();
              if (formulation != topd2::OptimizationFormulation::nand &&
                  (sampling.cell_centers ||
                   sampling.region != topd2::ElasticityStressSampling2D{}.region))
                throw std::invalid_argument("regional stress sampling requires NAND");
            }
          if (std::any_of(elasticity_load_cases.begin(), elasticity_load_cases.end(),
                          [](const auto &load) { return load.faces.has_value(); }) &&
              (formulation != topd2::OptimizationFormulation::nand || !design_regions.empty()))
            throw std::invalid_argument("explicit support faces require NAND without domain regions");
          const auto selected_design_filter = options.find("--design-filter");
          if (displacement_constraint &&
              (dimension != 2 || benchmark != "cantilever" ||
               formulation != topd2::OptimizationFormulation::nand ||
               required(options, "--response-type") !=
                 (displacement_constraint->objective ?
                    (displacement_constraint->magnitude ? "displacement_magnitude" :
                                                          "displacement_projection") : "compliance") ||
               (selected_design_filter != options.end() &&
                selected_design_filter->second != "two_field_density")))
            throw std::invalid_argument(
              "displacement projection requires 2D NAND cantilever compliance and the density-weighted two_field_density filter");
          if (ks_stress_constraint &&
              (dimension != 2 || benchmark != "cantilever" ||
               required(options, "--response-type") != "compliance" ||
               operator_representation !=
                 topd2::LinearOperatorRepresentation::assembled ||
               (formulation == topd2::OptimizationFormulation::nand &&
                (optimizer != topd2::OptimizerType::moving_asymptotes ||
                 (selected_design_filter != options.end() &&
                  selected_design_filter->second != "two_field_density"))) ||
               (formulation == topd2::OptimizationFormulation::sand &&
                (optimizer != topd2::OptimizerType::sand_sqp ||
                 (selected_design_filter != options.end() &&
                  selected_design_filter->second != "identity" &&
                  selected_design_filter->second != "two_field_density")))))
            throw std::invalid_argument(
              "KS maximum von Mises constraint requires 2D assembled cantilever compliance with NAND MMA/two_field_density or SAND_SQP density mapping");
          const auto design_regions_3d = dimension == 3 ?
            domain_regions_3d(options) : topd2::DomainRegions3D{};
          if ((!design_regions.empty() || !design_regions_3d.empty()) &&
              (benchmark != "cantilever" ||
               formulation != topd2::OptimizationFormulation::nand ||
               required(options, "--response-type") != "compliance"))
            throw std::invalid_argument(
              "elasticity domain regions require NAND cantilever compliance optimization");
          const auto optimization_call_start = Clock::now();
          if (formulation == topd2::OptimizationFormulation::sand)
            {
              topd2::ElasticitySANDOptimizationOptions2D sand_options;
              sand_options.problem.subdivisions_x = subdivisions_x;
              sand_options.problem.subdivisions_y = subdivisions_y;
              sand_options.problem.domain = geometry_2d;
              sand_options.problem.young_modulus =
                finite_number(options, "--young-modulus");
              sand_options.problem.poisson_ratio =
                finite_number(options, "--poisson-ratio");
              sand_options.problem.simp_penalty = penalty;
              sand_options.problem.minimum_density = minimum_density;
              sand_options.problem.minimum_stiffness_ratio =
                minimum_stiffness_ratio;
              sand_options.problem.vertical_resultant =
                finite_number(options, "--vertical-traction") *
                geometry_2d.height * load_patch_2d.width_y;
              sand_options.problem.load_patch_center_y =
                load_patch_2d.center_y;
              sand_options.problem.load_patch_width_y =
                load_patch_2d.width_y;
              for (const auto &load_case : elasticity_load_cases)
                sand_options.problem.load_cases.push_back(
                  {load_case.name,
                   load_case.weight,
                   load_case.vertical_traction * geometry_2d.height *
                     load_case.patch.width_y,
                   load_case.patch.center_y,
                   load_case.patch.width_y});
              sand_options.maximum_iterations = iterations;
              if (options.count("--kkt-failure-snapshot") != 0)
                {
                  sand_options.matrix_free_kkt_failure_snapshot_path =
                    required(options, "--kkt-failure-snapshot");
                  if (sand_options.matrix_free_kkt_failure_snapshot_path.empty())
                    throw std::invalid_argument(
                      "--kkt-failure-snapshot path cannot be empty");
                }
              if (options.count("--kkt-snapshot") != 0)
                {
                  if (options.count("--kkt-snapshot-qp") != 0)
                    sand_options.matrix_free_kkt_snapshot_qp =
                      positive_integer(options, "--kkt-snapshot-qp");
                  else
                    sand_options.matrix_free_kkt_snapshot_min_iterations =
                      positive_integer(options, "--kkt-snapshot-min-iterations");
                  sand_options.matrix_free_kkt_snapshot_path =
                    required(options, "--kkt-snapshot");
                  if (sand_options.matrix_free_kkt_snapshot_path.empty())
                    throw std::invalid_argument(
                      "--kkt-snapshot path cannot be empty");
                }
              sand_options.maximum_volume_fraction = volume_fraction;
              sand_options.density_filter_radius =
                options.count("--design-filter") != 0 &&
                    required(options, "--design-filter") == "two_field_density" ?
                  finite_number(options, "--filter-radius") : 0.0;
              sand_options.initial_density = read_initial_design(options);
              if (ks_stress_constraint)
                {
                  sand_options.has_ks_stress_constraint = true;
                  sand_options.ks_stress_constraint.upper_bound =
                    ks_stress_constraint->upper_bound;
                  sand_options.ks_stress_constraint.scale =
                    ks_stress_constraint->scale;
                  sand_options.ks_stress_constraint.ks_parameter =
                    ks_stress_constraint->ks_parameter;
                }
              sand_result = topd2::optimize_elasticity_sand_2d(
                sand_options);
              elasticity_sand = true;
              if (elasticity_load_cases.empty())
                sand_nand_reanalysis =
                  topd2::analyze_elasticity_cantilever_fixed_density(
                    subdivisions_x, subdivisions_y,
                    sand_options.problem.young_modulus,
                    sand_options.problem.poisson_ratio,
                    finite_number(options, "--vertical-traction"),
                    sand_result.final_density, penalty,
                    minimum_stiffness_ratio, linear_solver, solver_options,
                    load_patch_2d, geometry_2d);
              if (!elasticity_load_cases.empty())
                {
                  double weighted_nand_compliance = 0.0;
                  double maximum_free_residual = 0.0;
                  for (std::size_t case_index = 0;
                       case_index < elasticity_load_cases.size(); ++case_index)
                    {
                      const auto &load_case = elasticity_load_cases[case_index];
                      const topd2::ElasticityLoadPatch2D patch{
                        load_case.patch.center_y, load_case.patch.width_y};
                      const auto case_analysis =
                        topd2::analyze_elasticity_cantilever_fixed_density(
                          subdivisions_x, subdivisions_y,
                          sand_options.problem.young_modulus,
                          sand_options.problem.poisson_ratio,
                          load_case.vertical_traction,
                          sand_result.final_density, penalty,
                          minimum_stiffness_ratio, linear_solver,
                          solver_options, patch, geometry_2d);
                      weighted_nand_compliance +=
                        load_case.weight * case_analysis.compliance;
                      maximum_free_residual = std::max(
                        maximum_free_residual,
                        case_analysis.relative_free_residual);
                      result.initial_load_case_responses.push_back(
                        {load_case.name, load_case.weight,
                         sand_result.initial_load_case_compliances[case_index]});
                      result.final_load_case_responses.push_back(
                        {load_case.name, load_case.weight,
                         case_analysis.compliance});
                      sand_nand_reanalysis.state_solve = case_analysis.state_solve;
                      sand_nand_reanalysis.dofs = case_analysis.dofs;
                    }
                  sand_nand_reanalysis.compliance = weighted_nand_compliance;
                  sand_nand_reanalysis.relative_free_residual =
                    maximum_free_residual;
                }
              sand_has_independent_nand_reanalysis = true;
              if (sand_options.has_ks_stress_constraint)
                {
                  sand_nand_stress_reanalysis =
                    topd2::evaluate_elasticity_cantilever_ks_maximum_von_mises(
                      subdivisions_x, subdivisions_y,
                      sand_options.problem.young_modulus,
                      sand_options.problem.poisson_ratio,
                      finite_number(options, "--vertical-traction"),
                      sand_result.final_density,
                      sand_options.ks_stress_constraint.ks_parameter,
                      linear_solver, solver_options,
                      topd2::LinearOperatorRepresentation::assembled,
                      penalty, minimum_stiffness_ratio,
                      topd2::MaterialInterpolation::simp, 3.0,
                      load_patch_2d, 1, geometry_2d);
                }
              result.linear_solve_history.push_back(
                {1, 0, "independent_nand_final_design_reanalysis",
                 sand_nand_reanalysis.state_solve,
                 "independent_state_reanalysis"});
              result.initial_compliance = sand_result.initial_compliance;
              result.final_compliance = sand_result.final_compliance;
              result.final_volume_fraction =
                sand_result.final_volume_fraction;
              if (sand_options.has_ks_stress_constraint)
                {
                  result.has_ks_maximum_von_mises_constraint = true;
                  result.initial_ks_maximum_von_mises_stress =
                    sand_result.initial_ks_stress;
                  result.final_ks_maximum_von_mises_stress =
                    sand_result.final_ks_stress;
                  result.ks_maximum_von_mises_constraint_upper_bound =
                    sand_options.ks_stress_constraint.upper_bound;
                  result.ks_maximum_von_mises_constraint_scale =
                    sand_options.ks_stress_constraint.scale;
                  result.ks_maximum_von_mises_constraint_parameter =
                    sand_options.ks_stress_constraint.ks_parameter;
                  result.final_ks_maximum_von_mises_constraint_residual =
                    sand_result.final_ks_stress_constraint_residual;
                  result.ks_maximum_von_mises_state_reanalysis_relative_gap =
                    std::abs(sand_nand_stress_reanalysis.value -
                             sand_result.final_ks_stress) /
                    std::max(std::abs(sand_result.final_ks_stress), 1e-14);
                }
              result.optimization_dofs = sand_result.optimizer.variables;
              result.iterations = sand_result.optimizer.iterations;
              result.stop_reason = sand_result.optimizer.stop_reason;
              result.final_density = sand_result.final_density;
              result.optimization_loop_seconds =
                std::chrono::duration<double>(Clock::now() -
                  optimization_call_start).count();

              topd2::ElasticityIterationRecord initial_record;
              initial_record.iteration = 0;
              initial_record.compliance = sand_result.initial_compliance;
              initial_record.volume_fraction = volume_fraction;
              initial_record.material_interpolation = "SIMP";
              initial_record.material_parameter = penalty;
              initial_record.gray_fraction = topd2::gray_fraction(
                std::vector<double>(sand_result.final_density.size(),
                                    volume_fraction));
              result.history.push_back(std::move(initial_record));
              topd2::ElasticityIterationRecord final_record;
              final_record.iteration = result.iterations;
              final_record.compliance = sand_result.final_compliance;
              final_record.volume_fraction =
                sand_result.final_volume_fraction;
              final_record.material_interpolation = "SIMP";
              final_record.material_parameter = penalty;
              final_record.gray_fraction =
                topd2::gray_fraction(sand_result.final_density);
              result.history.push_back(std::move(final_record));
            }
          else if (dimension == 3)
            {
              const auto initial_design = read_initial_design(options);
              if (spectral_gradient && (displacement_objective_3d || stress_constraint_3d ||
                                        !elasticity_load_cases_3d.empty()))
                throw std::invalid_argument("3D spectral search requires a single unconstrained compliance state");
              if (!initial_design.empty() &&
                  (formulation != topd2::OptimizationFormulation::nand ||
                   benchmark != "cantilever" ||
                   required(options, "--response-type") != "compliance"))
                throw std::invalid_argument(
                  "initial elasticity design requires 3D NAND cantilever compliance optimization");
              if (benchmark != "cantilever")
                throw std::invalid_argument(
                  "3D elasticity currently supports the cantilever benchmark only");
              if (displacement_objective_3d)
                {
                  if (benchmark != "cantilever" ||
                      formulation != topd2::OptimizationFormulation::nand ||
                      optimizer != topd2::OptimizerType::moving_asymptotes ||
                      sensitivity_filter || projection.enabled ||
                      regularization.type != topd2::DensityRegularizationType::none ||
                      material_interpolation != topd2::MaterialInterpolation::simp ||
                      penalty_continuation_iterations != 0 ||
                      (!elasticity_load_cases_3d.empty() &&
                       (!displacement_objective_3d->constraint ||
                        displacement_objective_3d->load_case.empty() || objective_case.empty())) ||
                      !design_regions_3d.empty() ||
                      (options.count("--elasticity-constraints-json") &&
                       !displacement_objective_3d->constraint) ||
                      required(options, "--response-type") !=
                        (displacement_objective_3d->constraint ? "compliance" :
                         (displacement_objective_3d->magnitude ?
                            "displacement_magnitude" : "displacement_projection")) ||
                      (selected_design_filter != options.end() &&
                       selected_design_filter->second != "two_field_density"))
                    throw std::invalid_argument("unsupported 3D displacement objective configuration");
                  result = topd2::optimize_elasticity_displacement_3d(
                    subdivisions_x, subdivisions_y, subdivisions_z,
                    finite_number(options, "--young-modulus"),
                    finite_number(options, "--poisson-ratio"),
                    finite_number(options, "--vertical-traction"),
                    volume_fraction, iterations, filter_radius, move_limit, use_cuda,
                    linear_solver, solver_options, operator_representation, penalty,
                    load_patch, change_tolerance, minimum_stiffness_ratio,
                    minimum_density, polynomial_degree, selected_on_the_fly_filter(options),
                    *displacement_objective_3d, geometry_3d,
                    elasticity_load_cases_3d, objective_case, stress_constraint_3d,
                    initial_design);
                }
              else
                result = topd2::optimize_elasticity_cantilever_3d(
                subdivisions_x,
                subdivisions_y,
                subdivisions_z,
                finite_number(options, "--young-modulus"),
                finite_number(options, "--poisson-ratio"),
                finite_number(options, "--vertical-traction"),
                volume_fraction,
                iterations,
                filter_radius,
                move_limit,
                use_cuda,
                linear_solver,
                solver_options,
                operator_representation,
                optimizer,
                sensitivity_filter,
                penalty,
                penalty_final,
                penalty_continuation_iterations,
                material_interpolation,
                ramp_parameter,
                ramp_parameter_final,
                ramp_parameter_continuation_iterations,
                projection,
                regularization,
                load_patch,
                change_tolerance,
                minimum_stiffness_ratio,
                minimum_density,
                elasticity_load_cases_3d,
                polynomial_degree, selected_on_the_fly_filter(options),
                design_regions_3d,
                initial_design, geometry_3d, spectral_gradient, spectral_quasi_newton,
                mma_line_search, mma_scaled_regularization);
            }
          else if (benchmark == "mbb_half")
            result = topd2::optimize_elasticity_mbb_half_beam(
              subdivisions_x,
              subdivisions_y,
              finite_number(options, "--young-modulus"),
              finite_number(options, "--poisson-ratio"),
              volume_fraction,
              iterations,
              filter_radius,
              move_limit,
              use_cuda,
              finite_number(options, "--point-force"),
              penalty,
              minimum_stiffness_ratio,
              change_tolerance,
              minimum_density,
              linear_solver,
              solver_options,
              optimizer,
              sensitivity_filter,
              penalty_final,
              penalty_continuation_iterations,
              material_interpolation,
              ramp_parameter,
              ramp_parameter_final,
              ramp_parameter_continuation_iterations,
              projection,
              regularization,
              polynomial_degree, selected_on_the_fly_filter(options), geometry_2d);
          else if (benchmark == "mbb_full")
            result = topd2::optimize_elasticity_mbb_full_beam(
              subdivisions_x, subdivisions_y,
              finite_number(options, "--young-modulus"),
              finite_number(options, "--poisson-ratio"), volume_fraction,
              iterations, filter_radius, move_limit, use_cuda,
              finite_number(options, "--point-force"), penalty,
              minimum_stiffness_ratio, change_tolerance, minimum_density,
              linear_solver, solver_options, optimizer, sensitivity_filter,
              penalty_final, penalty_continuation_iterations,
              material_interpolation, ramp_parameter, ramp_parameter_final,
              ramp_parameter_continuation_iterations, projection, regularization,
              polynomial_degree, selected_on_the_fly_filter(options));
          else if (benchmark == "cantilever")
            result = topd2::optimize_elasticity_cantilever(
              subdivisions_x,
              subdivisions_y,
              finite_number(options, "--young-modulus"),
              finite_number(options, "--poisson-ratio"),
              finite_number(options, "--vertical-traction"),
              volume_fraction,
              iterations,
              filter_radius,
              move_limit,
              use_cuda,
              linear_solver,
              solver_options,
              operator_representation,
              optimizer,
              sensitivity_filter,
              penalty,
              penalty_final,
              penalty_continuation_iterations,
              material_interpolation,
              ramp_parameter,
              ramp_parameter_final,
              ramp_parameter_continuation_iterations,
              projection,
              regularization,
              change_tolerance,
              load_patch_2d,
              minimum_stiffness_ratio,
              minimum_density,
              elasticity_load_cases,
              polynomial_degree,
              geometry_2d, selected_on_the_fly_filter(options), checkpoint,
              beso_options, design_regions, displacement_constraint,
              report_maximum_von_mises_stress,
              ks_stress_constraint, worst_case_elasticity, objective_case,
              second_ks_stress_constraint, oc_line_search, spectral_gradient, spectral_density_metric, spectral_quasi_newton);
          else
            throw std::invalid_argument("unsupported elasticity benchmark");
          const double optimization_call_seconds =
            std::chrono::duration<double>(Clock::now() -
                                          optimization_call_start).count();
          const auto output_start = Clock::now();
          topd2::write_elasticity_optimization_history_csv(
            result, output_prefix.string() + ".csv");
          if (design_output == "final" && !result.final_design.empty())
            write_heat_design_csv(result.final_design,
                                  output_prefix.string() + ".design.csv");
          if (stress_constraint_3d && displacement_objective_3d)
            {
              std::ofstream history(output_prefix.string() + ".response-constraints.csv");
              history << "iteration,type,load_case,value,upper_bound,scale,normalized_residual\n"
                      << std::setprecision(17);
              for (const auto &row : result.history)
                {
                  history << row.iteration << ',' <<
                    (displacement_objective_3d->magnitude ? "displacement_magnitude" : "displacement_projection")
                    << ',' << displacement_objective_3d->load_case << ',' << row.displacement_projection
                    << ',' << displacement_objective_3d->upper_bound << ',' << displacement_objective_3d->scale
                    << ',' << row.displacement_constraint_residual << '\n';
                  history << row.iteration << ",ks_maximum_von_mises_stress,"
                    << stress_constraint_3d->load_case << ',' << row.ks_maximum_von_mises_stress
                    << ',' << stress_constraint_3d->upper_bound << ',' << stress_constraint_3d->scale
                    << ',' << row.ks_maximum_von_mises_constraint_residual << '\n';
                }
            }
          if (!elasticity_sand && elasticity_load_cases.size() > 1 &&
              (result.has_displacement_constraint || result.has_ks_maximum_von_mises_constraint))
            {
              std::ofstream history(output_prefix.string() + ".response-constraints.csv");
              history << "iteration,type,value,upper_bound,scale,normalized_residual,load_case\n"
                      << std::setprecision(17);
              const auto scope_label = [](const topd2::ElasticityLoadScope &scope) {
                return !scope.load_case.empty() ? scope.load_case :
                  (scope.worst_case ? std::string("worst_case") : std::string("weighted_sum"));
              };
              for (const auto &row : result.history)
                {
                  if (result.has_displacement_constraint)
                    history << row.iteration << ',' << (result.has_displacement_magnitude_constraint ?
                      "displacement_magnitude" : "displacement_projection") << ','
                      << row.displacement_projection << ',' << result.displacement_constraint_upper_bound
                      << ',' << result.displacement_constraint_scale << ','
                      << row.displacement_constraint_residual << ','
                      << scope_label(displacement_constraint->scope) << '\n';
                  if (result.has_ks_maximum_von_mises_constraint)
                    history << row.iteration << ",ks_maximum_von_mises_stress,"
                      << row.ks_maximum_von_mises_stress << ','
                      << result.ks_maximum_von_mises_constraint_upper_bound << ','
                      << result.ks_maximum_von_mises_constraint_scale << ','
                      << row.ks_maximum_von_mises_constraint_residual << ','
                      << scope_label(ks_stress_constraint->scope) << '\n';
                  if (second_ks_stress_constraint)
                    history << row.iteration << ",ks_maximum_von_mises_stress,"
                      << row.second_ks_stress << ',' << second_ks_stress_constraint->upper_bound
                      << ',' << second_ks_stress_constraint->scale << ','
                      << row.second_ks_stress_residual << ','
                      << scope_label(second_ks_stress_constraint->scope) << '\n';
                }
              history.close();
              if (!history)
                throw std::runtime_error("cannot write elasticity response constraint history");
            }
          if (!result.linear_solve_history.empty())
            topd2::write_elasticity_linear_solve_history_csv(
              result, output_prefix.string() + ".linear-solves.csv");
          if (density_output == "final")
            {
              if (dimension == 3)
                topd2::write_elasticity_density_vtu_3d(
                  subdivisions_x,
                  subdivisions_y,
                  subdivisions_z,
                  result.final_density,
                  output_prefix.string() + ".vtu", geometry_3d);
              else
                topd2::write_elasticity_density_vtu(
                  subdivisions_x,
                  subdivisions_y,
                  result.final_density,
                  output_prefix.string() + ".vtu",
                  geometry_2d);
            }
          if (density_memory == "true")
            {
              if (dimension == 3)
                write_density_memory<3>(
                  {{subdivisions_x, subdivisions_y, subdivisions_z}},
                  result.final_density);
              else
                write_density_memory<2>(
                  {{subdivisions_x, subdivisions_y}}, result.final_density);
            }
          write_optimization_summary_json(
            output_prefix, "elasticity", result.initial_compliance,
            result.final_compliance, result.final_volume_fraction,
            result.iterations, result.stop_reason, result.optimization_dofs,
            result.filter_neighbor_count, projection,
            result.initial_load_case_responses,
            result.final_load_case_responses,
            {}, {}, elasticity_load_cases.empty() && elasticity_load_cases_3d.empty() ?
              std::string{} : elasticity_aggregation, {}, {},
            result.has_displacement_constraint,
            result.initial_displacement_projection,
            result.final_displacement_projection,
            result.displacement_constraint_upper_bound,
            result.displacement_constraint_scale,
            result.final_displacement_constraint_residual,
            selected_on_the_fly_filter(options) ? "on_the_fly" : "csr",
            result.best_beso_design_iteration,
            result.best_beso_design_restored,
            result.beso_cycle_start_iteration,
            result.beso_cycle_period,
            result.beso_local_volume_radius_cells,
            result.beso_local_volume_limit_fraction,
            result.beso_local_volume_multiplier,
            result.beso_local_volume_violation,
            result.beso_local_volume_max_fraction,
            result.beso_candidate_reanalysis,
            elasticity_sand ? "SAND" : "NAND",
            sand_result.final_pde_residual_inf,
            0.0,
            sand_result.optimizer.projected_stationarity,
            sand_result.optimizer.equality_restoration_calls,
            sand_result.optimizer.maximum_equality_restoration_norm,
            sand_result.optimizer.maximum_restoration_residual_before,
            sand_result.optimizer.maximum_restoration_residual_after,
            sand_result.optimizer.converged,
            sand_result.optimizer.line_search_backtracks,
            sand_result.optimizer.trust_region_capped_steps,
            sand_result.optimizer.last_line_search_alpha,
            sand_result.optimizer.last_line_search_objective_change,
            sand_result.optimizer.last_line_search_directional_derivative,
            sand_result.optimizer.last_line_search_feasibility_l1,
            sand_result.optimizer.last_qp_step_norm,
            sand_result.optimizer.last_qp_model_directional_derivative,
            sand_result.optimizer.first_line_search_objective_change,
            sand_result.optimizer.first_line_search_directional_derivative,
            sand_result.optimizer.first_line_search_feasibility_l1,
            sand_result.optimizer.first_line_search_actual_step_norm,
            sand_result.optimizer.first_line_search_trial_evaluated,
            sand_result.optimizer.last_line_search_trial_evaluated,
            sand_result.optimizer.variables,
            sand_result.optimizer.equalities,
            sand_result.optimizer.qp_solves,
            sand_result.optimizer.maximum_kkt_dimension,
            sand_result.optimizer.equality_jacobian_seconds,
            sand_result.optimizer.qp_solve_seconds,
            sand_result.optimizer.feasibility_restoration_seconds,
            sand_result.estimated_dense_numeric_bytes,
            nullptr,
            !elasticity_sand,
            sand_result.optimizer.last_fraction_to_boundary_index,
            sand_result.optimizer.last_fraction_to_boundary_x,
            sand_result.optimizer.last_fraction_to_boundary_bound,
            sand_result.optimizer.last_fraction_to_boundary_step,
            sand_result.optimizer.non_descent_hessian_resets,
            sand_has_independent_nand_reanalysis,
            sand_nand_reanalysis.dofs,
            sand_nand_reanalysis.compliance,
            std::abs(sand_nand_reanalysis.compliance -
                     sand_result.final_compliance) /
              std::max(std::abs(sand_result.final_compliance), 1e-14),
            sand_nand_reanalysis.relative_free_residual,
            elasticity_sand ? &sand_result.optimizer : nullptr,
            elasticity_load_cases.empty() ? std::vector<double>{} :
              sand_result.load_case_compliances,
            elasticity_load_cases.empty() ? std::vector<double>{} :
              sand_result.load_case_pde_residual_inf,
            result.has_displacement_magnitude_constraint, displacement_scope, objective_case);
          if (result.has_displacement_objective)
            {
              const auto path = output_prefix.string() + ".optimization.json";
              std::ifstream input(path);
              std::ostringstream buffer;
              buffer << input.rdbuf();
              auto contents = buffer.str();
              const auto end = contents.find_last_not_of(" \t\r\n");
              if (end == std::string::npos || contents[end] != '}')
                throw std::runtime_error("invalid optimization summary");
              std::ostringstream metric;
              metric << std::setprecision(17)
                     << ",\n  \"objective_response\": {\"type\": "
                     << (result.has_displacement_magnitude_constraint ? "\"displacement_magnitude\", " :
                                                              "\"displacement_projection\", ")
                     << "\"initial\": " << result.initial_displacement_projection
                     << ", \"final\": " << result.final_displacement_projection
                     << ", \"scale\": " << result.displacement_constraint_scale << "}";
              contents.insert(end, metric.str());
              std::ofstream output(path, std::ios::trunc);
              output << contents;
              if (!output)
                throw std::runtime_error("cannot write displacement objective summary");
            }
          if (report_maximum_von_mises_stress)
            append_reported_von_mises_metric(
              output_prefix, result.maximum_von_mises_stress);
          if (result.has_ks_maximum_von_mises_constraint)
            append_ks_stress_constraint_summary(output_prefix, result, stress_scope,
                                                sand_has_independent_nand_reanalysis);
          if (second_ks_stress_constraint)
            append_second_ks_stress_constraint_summary(output_prefix, result,
                                                       *second_ks_stress_constraint);
          const double output_seconds =
            std::chrono::duration<double>(Clock::now() - output_start).count();
          write_application_timing_json(output_prefix,
                                         application_initialization_seconds,
                                         optimization_call_seconds,
                                         result.optimization_loop_seconds,
                                         output_seconds,
                                         result.model_setup_seconds,
                                         result.projection_volume_correction_seconds,
                                         result.gradient_evaluation_seconds,
                                         result.optimizer_update_seconds);
          std::cout << (result.has_displacement_objective ?
                         "{\"initial_objective\":" : "{\"initial_compliance\":")
                    << result.initial_compliance
                    << (result.has_displacement_objective ?
                         ",\"final_objective\":" : ",\"final_compliance\":")
                    << result.final_compliance
                    << ",\"volume_fraction\":" << result.final_volume_fraction
                    << ",\"gray_fraction\":"
                    << topd2::gray_fraction(result.final_density)
                    << ",\"material_interpolation\":\""
                    << topd2::material_interpolation_name(material_interpolation)
                    << "\",\"material_parameter\":"
                    << topd2::material_parameter_value(
                         material_interpolation,
                         topd2::simp_continuation_penalty(
                           penalty, penalty_final,
                           penalty_continuation_iterations, result.iterations),
                         topd2::ramp_continuation_parameter(
                           ramp_parameter, ramp_parameter_final,
                           ramp_parameter_continuation_iterations,
                           result.iterations))
                    << ",\"iterations\":" << result.iterations;
          if (report_maximum_von_mises_stress)
            std::cout << ",\"reported_metrics\":[{\"name\":"
                      << "\"maximum_von_mises_stress\",\"value\":"
                      << result.maximum_von_mises_stress
                      << ",\"role\":\"reported_metric\""
                      << ",\"units\":\"same_as_material.young_modulus\","
                         "\"kinematics\":\"plane_strain\","
                         "\"total_design_sensitivity_available\":false,"
                         "\"sampling\":\"maximum_over_state_solver_quadrature_points\"}]";
          if (result.has_displacement_constraint)
            std::cout << ",\"response_constraints\":[{\"type\":"
                      << (result.has_displacement_magnitude_constraint ?
                          "\"displacement_magnitude\",\"initial\":" :
                          "\"displacement_projection\",\"initial\":")
                      << result.initial_displacement_projection
                      << ",\"final\":" << result.final_displacement_projection
                      << ",\"normalized_final_residual\":"
                      << result.final_displacement_constraint_residual
                      << ",\"upper_bound\":"
                      << result.displacement_constraint_upper_bound
                      << ",\"scale\":" << result.displacement_constraint_scale
                      << displacement_scope << '}';
          if (result.has_ks_maximum_von_mises_constraint)
            std::cout << (result.has_displacement_constraint ? ",{\"type\":" :
                           ",\"response_constraints\":[{\"type\":")
                      << "\"ks_maximum_von_mises_stress\",\"initial\":"
                      << result.initial_ks_maximum_von_mises_stress
                      << ",\"final\":"
                      << result.final_ks_maximum_von_mises_stress
                      << ",\"normalized_final_residual\":"
                      << result.final_ks_maximum_von_mises_constraint_residual
                      << ",\"upper_bound\":"
                      << result.ks_maximum_von_mises_constraint_upper_bound
                      << ",\"scale\":"
                      << result.ks_maximum_von_mises_constraint_scale
                      << ",\"ks_parameter\":"
                      << result.ks_maximum_von_mises_constraint_parameter << stress_scope;
          if (result.has_ks_maximum_von_mises_constraint && sand_has_independent_nand_reanalysis)
            std::cout << ",\"independent_state_reanalysis_relative_gap\":"
                      << result.ks_maximum_von_mises_state_reanalysis_relative_gap;
          if (result.has_ks_maximum_von_mises_constraint)
            std::cout << ",\"total_design_sensitivity_available\":true}";
          if (second_ks_stress_constraint)
            std::cout << ",{\"type\":\"ks_maximum_von_mises_stress\",\"initial\":"
                      << result.history.front().second_ks_stress
                      << ",\"final\":" << result.history.back().second_ks_stress
                      << ",\"normalized_final_residual\":"
                      << result.history.back().second_ks_stress_residual
                      << ",\"upper_bound\":" << second_ks_stress_constraint->upper_bound
                      << ",\"scale\":" << second_ks_stress_constraint->scale
                      << ",\"ks_parameter\":" << second_ks_stress_constraint->ks_parameter
                      << scope_json(second_ks_stress_constraint->scope) << '}';
          if (result.has_displacement_constraint ||
              result.has_ks_maximum_von_mises_constraint)
            std::cout << ']';
          std::cout << "}\n";
        }
      else
        {
          const std::string response_type = required(options, "--response-type");
          const bool design_dependent_source =
            options.count("--design-dependent-heat-source") != 0;
          if (design_dependent_source &&
              (required(options, "--design-dependent-heat-source") != "true" ||
               dimension != 3 || response_type != "mean_temperature" ||
               benchmark != "volume_to_sink" ||
               formulation != topd2::OptimizationFormulation::nand ||
               optimizer != topd2::OptimizerType::moving_asymptotes))
            throw std::invalid_argument(
              "design-dependent heat requires 3D NAND MMA mean temperature");
          if (polynomial_degree > 1 && physics == "heat" &&
              response_type != "thermal_compliance")
            throw std::invalid_argument(
              "Q2 heat currently requires the thermal_compliance objective");
          if (benchmark == "uniform_square_center_sink" &&
              response_type != "thermal_compliance")
            throw std::invalid_argument(
              "uniform_square_center_sink requires thermal_compliance response");
          const topd2::HeatSinkPatch2D heat_sink_patch =
            parse_heat_sink_patch_2d(options);
          const topd2::HeatSinkPatch3D heat_sink_patch_3d =
            parse_heat_sink_patch_3d(options);
          const auto initial_design = read_initial_design(options);
          if (!initial_design.empty() &&
              (formulation != topd2::OptimizationFormulation::nand ||
               benchmark != "volume_to_sink" ||
               response_type != "thermal_compliance"))
            throw std::invalid_argument(
              "initial heat design warm starts currently require NAND volume_to_sink thermal_compliance optimization");
          if (benchmark == "uniform_square_center_sink")
            {
              if (heat_sink_patch.intervals.empty() &&
                  !(heat_sink_patch.width_y > 0.0 &&
                    heat_sink_patch.width_y < 1.0 &&
                    heat_sink_patch.center_y >= 0.5 * heat_sink_patch.width_y &&
                    heat_sink_patch.center_y <=
                      1.0 - 0.5 * heat_sink_patch.width_y))
                throw std::invalid_argument(
                  "uniform_square_center_sink requires a finite sink interval inside the edge");
              for (const auto &interval : heat_sink_patch.intervals)
                if (!(interval[1] - interval[0] < 1.0))
                  throw std::invalid_argument(
                    "uniform_square_center_sink requires finite sink intervals inside the edge");
            }
          topd2::HeatOptimizationResult result;
          const auto source_regions = heat_source_regions(options, dimension);
          const auto design_regions = dimension == 2 ?
            domain_regions(options, dimension) : topd2::DomainRegions2D{};
          const auto design_regions_3d = dimension == 3 ?
            domain_regions_3d(options) : topd2::DomainRegions3D{};
          const auto imported_heat_roles = heat_cell_roles(options);
          const auto imported_heat_boundary_remapping =
            gmsh_boundary_remapping(options);
          const auto imported_heat_boundary_fluxes =
            gmsh_heat_boundary_fluxes(options);
          auto heat_boundary_fluxes = imported_heat_boundary_fluxes;
          const auto generated_fluxes = gmsh_heat_boundary_fluxes(
            options, "--generated-heat-boundary-fluxes", dimension);
          if (!generated_fluxes.empty())
            {
              if (!imported_heat_boundary_fluxes.empty() ||
                  options.count("--gmsh-heat-optimization") ||
                  options.count("--heat-load-cases-json") ||
                  formulation != topd2::OptimizationFormulation::nand ||
                  response_type != "thermal_compliance")
                throw std::invalid_argument("generated heat fluxes require single-load NAND heat compliance");
              heat_boundary_fluxes = generated_fluxes;
            }
          const std::string imported_heat_mesh = options.count(
            "--gmsh-heat-optimization") != 0 ?
            required(options, "--gmsh-heat-optimization") : std::string{};
          if ((!imported_heat_mesh.empty() && imported_heat_roles.empty()) ||
              (imported_heat_mesh.empty() &&
               (!imported_heat_boundary_remapping.empty() ||
                !imported_heat_boundary_fluxes.empty())))
            throw std::invalid_argument(
              "Gmsh heat optimization requires a mesh, cell roles, and boundary remapping");
          if ((!design_regions.empty() || !design_regions_3d.empty()) &&
              (physics != "heat" || benchmark != "volume_to_sink" ||
               formulation != topd2::OptimizationFormulation::nand ||
               response_type != "thermal_compliance"))
            throw std::invalid_argument(
              "domain regions require NAND volume_to_sink heat with thermal_compliance response");
          const auto heat_cases = heat_load_cases(options, dimension);
          const auto response_constraints =
            heat_response_constraints(options, dimension);
          if (response_type == "ks_maximum_temperature" &&
              (!response_constraints.empty() ||
               formulation != topd2::OptimizationFormulation::nand ||
               optimizer != topd2::OptimizerType::moving_asymptotes))
            throw std::invalid_argument(
              "KS temperature objective requires NAND MMA without response constraints");
          const auto aggregation = heat_load_case_aggregation(options);
          topd2::validate_heat_load_case_aggregation(aggregation, heat_cases);
          if (!heat_cases.empty() && response_type != "thermal_compliance")
            throw std::invalid_argument(
              "heat load cases currently require thermal_compliance response");
          const auto optimization_call_start = Clock::now();
          if (formulation == topd2::OptimizationFormulation::sand)
            {
              if (response_type != "thermal_compliance" ||
                  !source_regions.empty() || !heat_cases.empty() ||
                  response_constraints.size() > 1 ||
                  (!response_constraints.empty() &&
                   response_constraints.front().type != "mean_temperature"))
                throw std::invalid_argument(
                  "SAND_SQP supports thermal_compliance with one uniform "
                  "source, the volume inequality, and at most one "
                  "mean_temperature upper bound");
              topd2::HeatSANDOptimizationOptions2D sand_options;
              sand_options.subdivisions_x = subdivisions_x;
              sand_options.subdivisions_y = subdivisions_y;
              sand_options.maximum_iterations = iterations;
              sand_options.conductivity = finite_number(options, "--thermal-conductivity");
              sand_options.heat_source = finite_number(options, "--heat-source");
              sand_options.maximum_volume_fraction = volume_fraction;
              sand_options.minimum_density = minimum_density;
              sand_options.minimum_conductivity_ratio = minimum_conductivity_ratio;
              sand_options.penalty = penalty;
              sand_options.ramp_parameter = ramp_parameter;
              sand_options.interpolation = material_interpolation;
              sand_options.sink_patch = heat_sink_patch;
              sand_options.domain = geometry_2d;
              if (!response_constraints.empty())
                {
                  sand_options.has_mean_temperature_constraint = true;
                  sand_options.mean_temperature_constraint =
                    response_constraints.front();
                }
              const auto sand_result =
                topd2::optimize_heat_sand_volume_to_sink_2d(sand_options);
              result.optimization_formulation = "SAND";
              result.optimization_dofs =
                sand_result.initial_analysis.dofs +
                static_cast<unsigned int>(sand_result.final_density.size());
              result.initial_objective = sand_result.initial_analysis.compliance;
              result.final_objective = sand_result.final_analysis.compliance;
              result.final_volume_fraction = sand_result.final_volume_fraction;
              result.iterations = sand_result.optimizer.iterations;
              result.stop_reason = sand_result.optimizer.stop_reason;
              result.final_density = sand_result.final_density;
              if (sand_options.has_mean_temperature_constraint)
                {
                  result.initial_response_constraint_residuals = {
                    sand_result.initial_mean_temperature_constraint_residual};
                  result.final_response_constraint_residuals = {
                    sand_result.final_mean_temperature_constraint_residual};
                }
              result.sand_pde_residual_inf = sand_result.final_pde_residual_inf;
              result.sand_state_reanalysis_gap_inf =
                sand_result.final_state_reanalysis_gap_inf;
              result.sand_projected_stationarity =
                sand_result.optimizer.projected_stationarity;
              result.sand_restoration_calls =
                sand_result.optimizer.equality_restoration_calls;
              result.sand_maximum_restoration_norm =
                sand_result.optimizer.maximum_equality_restoration_norm;
              result.sand_maximum_restoration_residual_before =
                sand_result.optimizer.maximum_restoration_residual_before;
              result.sand_maximum_restoration_residual_after =
                sand_result.optimizer.maximum_restoration_residual_after;
              result.sand_line_search_backtracks =
                sand_result.optimizer.line_search_backtracks;
              result.sand_trust_region_capped_steps =
                sand_result.optimizer.trust_region_capped_steps;
              result.sand_last_line_search_alpha =
                sand_result.optimizer.last_line_search_alpha;
              result.sand_last_line_search_objective_change =
                sand_result.optimizer.last_line_search_objective_change;
              result.sand_last_line_search_directional_derivative =
                sand_result.optimizer.last_line_search_directional_derivative;
              result.sand_last_line_search_feasibility_l1 =
                sand_result.optimizer.last_line_search_feasibility_l1;
              result.sand_last_qp_step_norm =
                sand_result.optimizer.last_qp_step_norm;
              result.sand_last_qp_model_directional_derivative =
                sand_result.optimizer.last_qp_model_directional_derivative;
              result.sand_first_line_search_objective_change =
                sand_result.optimizer.first_line_search_objective_change;
              result.sand_first_line_search_directional_derivative =
                sand_result.optimizer.first_line_search_directional_derivative;
              result.sand_first_line_search_feasibility_l1 =
                sand_result.optimizer.first_line_search_feasibility_l1;
              result.sand_first_line_search_actual_step_norm =
                sand_result.optimizer.first_line_search_actual_step_norm;
              result.sand_first_line_search_trial_evaluated =
                sand_result.optimizer.first_line_search_trial_evaluated;
              result.sand_last_line_search_trial_evaluated =
                sand_result.optimizer.last_line_search_trial_evaluated;
              result.sand_variables = sand_result.optimizer.variables;
              result.sand_equalities = sand_result.optimizer.equalities;
              result.sand_qp_solves = sand_result.optimizer.qp_solves;
              result.sand_maximum_kkt_dimension =
                sand_result.optimizer.maximum_kkt_dimension;
              result.sand_equality_jacobian_seconds =
                sand_result.optimizer.equality_jacobian_seconds;
              result.sand_qp_solve_seconds =
                sand_result.optimizer.qp_solve_seconds;
              result.sand_feasibility_restoration_seconds =
                sand_result.optimizer.feasibility_restoration_seconds;
              result.sand_estimated_dense_numeric_bytes =
                sand_result.estimated_dense_numeric_bytes;
              result.sand_kkt_converged = sand_result.optimizer.converged;
              result.optimization_loop_seconds =
                std::chrono::duration<double>(Clock::now() -
                  optimization_call_start).count();
              topd2::HeatOptimizationRecord initial_record;
              initial_record.iteration = 0;
              initial_record.objective = result.initial_objective;
              initial_record.volume_fraction = volume_fraction;
              initial_record.material_interpolation = "SIMP";
              initial_record.material_parameter = penalty;
              initial_record.gray_fraction = topd2::gray_fraction(
                std::vector<double>(sand_result.final_density.size(), volume_fraction));
              initial_record.state_solve_diagnostics =
                sand_result.initial_analysis.state_solve_diagnostics;
              result.history.push_back(std::move(initial_record));
              topd2::HeatOptimizationRecord final_record;
              final_record.iteration = result.iterations;
              final_record.objective = result.final_objective;
              final_record.volume_fraction = result.final_volume_fraction;
              final_record.material_interpolation = "SIMP";
              final_record.material_parameter = penalty;
              final_record.gray_fraction = topd2::gray_fraction(result.final_density);
              final_record.state_solve_diagnostics =
                sand_result.final_analysis.state_solve_diagnostics;
              result.history.push_back(std::move(final_record));
              result.linear_solve_history.push_back({1, 0, "sand_initialization",
                "state", sand_result.initial_analysis.state_solve_diagnostics});
              result.linear_solve_history.push_back({2, result.iterations,
                "sand_final_reanalysis", "state",
                sand_result.final_analysis.state_solve_diagnostics});
            }
          else if (dimension == 3)
            {
              if (response_type == "thermal_compliance")
                result = topd2::optimize_heat_volume_to_sink_3d(
                  subdivisions_x,
                  subdivisions_y,
                  subdivisions_z,
                  finite_number(options, "--thermal-conductivity"),
                  finite_number(options, "--heat-source"),
                  volume_fraction,
                  iterations,
                  filter_radius,
                  move_limit,
                  use_cuda,
                  linear_solver,
                  solver_options,
                  operator_representation,
                  optimizer,
                  sensitivity_filter,
                  penalty,
                  penalty_final,
                  penalty_continuation_iterations,
                  material_interpolation,
                  ramp_parameter,
                  ramp_parameter_final,
                  ramp_parameter_continuation_iterations,
                  projection,
                  regularization,
                  change_tolerance,
                  minimum_density,
                  minimum_conductivity_ratio,
                  source_regions,
                  heat_sink_patch_3d,
                  heat_cases,
                  aggregation,
                  response_constraints,
                  polynomial_degree, selected_on_the_fly_filter(options),
                  design_regions_3d, initial_design, geometry_3d, heat_boundary_fluxes);
              else if (response_type == "mean_temperature" ||
                       response_type == "ks_maximum_temperature")
                {
                  topd2::HeatRegion3D region{
                    required(options, "--response-region-name"),
                    finite_number(options, "--response-x-min"),
                    finite_number(options, "--response-x-max"),
                    finite_number(options, "--response-y-min"),
                    finite_number(options, "--response-y-max"),
                    finite_number(options, "--response-z-min"),
                    finite_number(options, "--response-z-max")};
                  if (response_type == "ks_maximum_temperature")
                    {
                      region.response_type = response_type;
                      region.ks_parameter = finite_number(options, "--response-ks-parameter");
                    }
                  result = topd2::optimize_heat_mean_temperature_3d(
                    subdivisions_x,
                    subdivisions_y,
                    subdivisions_z,
                    finite_number(options, "--thermal-conductivity"),
                    finite_number(options, "--heat-source"),
                    volume_fraction,
                    iterations,
                    filter_radius,
                    move_limit,
                    region,
                    use_cuda,
                    linear_solver,
                    solver_options,
                    operator_representation,
                    optimizer,
                    sensitivity_filter,
                    penalty,
                    penalty_final,
                    penalty_continuation_iterations,
                    material_interpolation,
                    ramp_parameter,
                    ramp_parameter_final,
                    ramp_parameter_continuation_iterations,
                    projection,
                    regularization,
                    change_tolerance,
                    minimum_density,
                    minimum_conductivity_ratio,
                    source_regions,
                    heat_sink_patch_3d, selected_on_the_fly_filter(options), geometry_3d,
                    design_dependent_source);
                }
              else
                throw std::invalid_argument(
                  "--response-type must be thermal_compliance, mean_temperature or ks_maximum_temperature");
            }
          else if (response_type == "thermal_compliance")
            result = topd2::optimize_heat_volume_to_sink(
              subdivisions_x,
              subdivisions_y,
              finite_number(options, "--thermal-conductivity"),
              finite_number(options, "--heat-source"),
              volume_fraction,
              iterations,
              filter_radius,
              move_limit,
              use_cuda,
              linear_solver,
              solver_options,
              operator_representation,
              optimizer,
              sensitivity_filter,
              penalty,
              penalty_final,
              penalty_continuation_iterations,
              material_interpolation,
              ramp_parameter,
              ramp_parameter_final,
              ramp_parameter_continuation_iterations,
              projection,
              regularization,
              heat_sink_patch,
              change_tolerance,
              minimum_density,
              minimum_conductivity_ratio,
              source_regions,
              heat_cases,
              aggregation,
              response_constraints,
              polynomial_degree,
              geometry_2d, selected_on_the_fly_filter(options),
              design_regions, imported_heat_roles, imported_heat_mesh,
              imported_heat_boundary_remapping,
              heat_boundary_fluxes, initial_design, oc_line_search, spectral_gradient, spectral_density_metric, spectral_quasi_newton);
          else if (response_type == "mean_temperature" ||
                   response_type == "ks_maximum_temperature")
            {
              topd2::HeatRegion region{
                required(options, "--response-region-name"),
                finite_number(options, "--response-x-min"),
                finite_number(options, "--response-x-max"),
                finite_number(options, "--response-y-min"),
                finite_number(options, "--response-y-max")};
              if (response_type == "ks_maximum_temperature")
                {
                  region.response_type = response_type;
                  region.ks_parameter = finite_number(options, "--response-ks-parameter");
                }
              result = topd2::optimize_heat_mean_temperature(
                subdivisions_x,
                subdivisions_y,
                finite_number(options, "--thermal-conductivity"),
                finite_number(options, "--heat-source"),
                volume_fraction,
                iterations,
                filter_radius,
                move_limit,
                region,
                use_cuda,
                linear_solver,
                solver_options,
                operator_representation,
                optimizer,
                sensitivity_filter,
                penalty,
                penalty_final,
                penalty_continuation_iterations,
                material_interpolation,
                ramp_parameter,
                ramp_parameter_final,
                ramp_parameter_continuation_iterations,
                projection,
                regularization,
                change_tolerance,
                minimum_density,
                minimum_conductivity_ratio,
                source_regions,
                heat_sink_patch,
                geometry_2d, selected_on_the_fly_filter(options));
            }
          else
            throw std::invalid_argument(
              "--response-type must be thermal_compliance, mean_temperature or ks_maximum_temperature");
          const double optimization_call_seconds =
            std::chrono::duration<double>(Clock::now() -
                                          optimization_call_start).count();
          const auto output_start = Clock::now();
          topd2::write_heat_optimization_history_csv(
            result, output_prefix.string() + ".csv");
          if (design_output == "final" && !result.final_design.empty())
            write_heat_design_csv(
              result.final_design, output_prefix.string() + ".design.csv");
          if (!result.linear_solve_history.empty())
            topd2::write_heat_linear_solve_history_csv(
              result, output_prefix.string() + ".linear-solves.csv");
          if (density_output == "final")
            {
              if (dimension == 2)
                topd2::write_heat_density_vtu(
                  subdivisions_x,
                  subdivisions_y,
                  result.final_density,
                  output_prefix.string() + ".vtu",
                  geometry_2d);
              else
                topd2::write_heat_density_vtu_3d(
                  subdivisions_x,
                  subdivisions_y,
                  subdivisions_z,
                  result.final_density,
                  output_prefix.string() + ".vtu", geometry_3d);
            }
          if (density_memory == "true")
            {
              if (dimension == 3)
                write_density_memory<3>(
                  {{subdivisions_x, subdivisions_y, subdivisions_z}},
                  result.final_density);
              else
                write_density_memory<2>(
                  {{subdivisions_x, subdivisions_y}}, result.final_density);
            }
          write_optimization_summary_json(
            output_prefix, "heat", result.initial_objective,
            result.final_objective, result.final_volume_fraction,
            result.iterations, result.stop_reason, result.optimization_dofs,
            result.filter_neighbor_count, projection,
            {}, {},
            result.initial_load_case_responses,
            result.final_load_case_responses,
            heat_cases.empty() ? std::string{} :
              (aggregation == topd2::HeatLoadCaseAggregation::weighted_sum ?
                 "weighted_sum" : "worst_case"),
            result.initial_response_constraint_residuals,
            result.final_response_constraint_residuals,
            false, 0.0, 0.0, 0.0, 1.0, 0.0,
            selected_on_the_fly_filter(options) ? "on_the_fly" : "csr",
            0, false, 0, 0, 0, 0.5, 0.0, 0.0, 0.0, {},
            result.optimization_formulation,
            result.sand_pde_residual_inf,
            result.sand_state_reanalysis_gap_inf,
            result.sand_projected_stationarity,
            result.sand_restoration_calls,
            result.sand_maximum_restoration_norm,
            result.sand_maximum_restoration_residual_before,
            result.sand_maximum_restoration_residual_after,
            result.sand_kkt_converged,
            result.sand_line_search_backtracks,
            result.sand_trust_region_capped_steps,
            result.sand_last_line_search_alpha,
            result.sand_last_line_search_objective_change,
            result.sand_last_line_search_directional_derivative,
            result.sand_last_line_search_feasibility_l1,
            result.sand_last_qp_step_norm,
            result.sand_last_qp_model_directional_derivative,
            result.sand_first_line_search_objective_change,
            result.sand_first_line_search_directional_derivative,
            result.sand_first_line_search_feasibility_l1,
            result.sand_first_line_search_actual_step_norm,
            result.sand_first_line_search_trial_evaluated,
            result.sand_last_line_search_trial_evaluated,
            result.sand_variables,
            result.sand_equalities,
            result.sand_qp_solves,
            result.sand_maximum_kkt_dimension,
            result.sand_equality_jacobian_seconds,
            result.sand_qp_solve_seconds,
            result.sand_feasibility_restoration_seconds,
            result.sand_estimated_dense_numeric_bytes,
            result.has_original_inequality_kkt ?
              &result.original_inequality_kkt : nullptr);
          const double output_seconds =
            std::chrono::duration<double>(Clock::now() - output_start).count();
          write_application_timing_json(output_prefix,
                                         application_initialization_seconds,
                                         optimization_call_seconds,
                                         result.optimization_loop_seconds,
                                         output_seconds,
                                         result.model_setup_seconds,
                                         result.projection_volume_correction_seconds,
                                         result.gradient_evaluation_seconds,
                                         result.optimizer_update_seconds);
          std::cout << std::setprecision(17)
                    << "{\"response_type\":\"" << response_type
                    << "\",\"initial_objective\":" << result.initial_objective
                    << ",\"final_objective\":" << result.final_objective
                    << ",\"volume_fraction\":" << result.final_volume_fraction;
          if (!result.final_response_constraint_residuals.empty())
            {
              std::cout << ",\"response_constraint_residuals\":[";
              for (std::size_t i = 0;
                   i < result.final_response_constraint_residuals.size(); ++i)
                {
                  if (i != 0)
                    std::cout << ',';
                  std::cout << result.final_response_constraint_residuals[i];
                }
              std::cout << ']';
            }
          std::cout << ",\"gray_fraction\":"
                    << topd2::gray_fraction(result.final_density)
                    << ",\"material_interpolation\":\""
                    << topd2::material_interpolation_name(material_interpolation)
                    << "\",\"material_parameter\":"
                    << topd2::material_parameter_value(
                         material_interpolation,
                         topd2::simp_continuation_penalty(
                           penalty, penalty_final,
                           penalty_continuation_iterations, result.iterations),
                         topd2::ramp_continuation_parameter(
                           ramp_parameter, ramp_parameter_final,
                           ramp_parameter_continuation_iterations,
                           result.iterations))
                    << ",\"iterations\":" << result.iterations << "}\n";
        }
      Kokkos::finalize();
      return EXIT_SUCCESS;
    }
  catch (const std::exception &error)
    {
      std::cerr << "topd2: " << error.what() << '\n';
      if (kokkos_initialized && Kokkos::is_initialized())
        Kokkos::finalize();
      return EXIT_FAILURE;
    }
}
