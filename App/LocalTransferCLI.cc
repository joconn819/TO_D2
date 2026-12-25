#include "../Models/LocalHeatTransfer.hpp"
#include "../Models/LocalHeatTransfer3D.hpp"
#include "../Models/LocalElasticityTransfer.hpp"
#include "../Models/LocalElasticityTransfer3D.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <iomanip>
#include <iostream>

namespace topd2
{
  namespace
  {
    void read_grid(const boost::property_tree::ptree &input, LocalDesignGrid2D &problem)
    {
      problem.nx = input.get<unsigned int>("nx");
      problem.ny = input.get<unsigned int>("ny");
      problem.width = input.get<double>("width");
      problem.height = input.get<double>("height");
      problem.filter_radius = input.get<double>("filter_radius");
      for (const auto &item : input.get_child("roles"))
        problem.roles.push_back(item.second.get_value<int>());
      if (const auto parents = input.get_child_optional("fixed_parents"))
        for (const auto &item : *parents)
          problem.fixed_parents.push_back(item.second.get_value<unsigned int>());
    }

    void read_grid(const boost::property_tree::ptree &input, LocalDesignGrid3D &problem)
    {
      problem.nx = input.get<unsigned int>("nx");
      problem.ny = input.get<unsigned int>("ny");
      problem.nz = input.get<unsigned int>("nz");
      problem.width = input.get<double>("width");
      problem.height = input.get<double>("height");
      problem.depth = input.get<double>("depth");
      problem.filter_radius = input.get<double>("filter_radius");
      for (const auto &item : input.get_child("roles"))
        problem.roles.push_back(item.second.get_value<int>());
      if (const auto parents = input.get_child_optional("fixed_parents"))
        for (const auto &item : *parents)
          problem.fixed_parents.push_back(item.second.get_value<unsigned int>());
    }

    std::vector<double> read_design(const boost::property_tree::ptree &input)
    {
      std::vector<double> design;
      for (const auto &item : input.get_child("design"))
        design.push_back(item.second.get_value<double>());
      return design;
    }

    void write_array(const std::vector<double> &values)
    {
      std::cout << '[';
      for (std::size_t i = 0; i < values.size(); ++i)
        std::cout << (i ? "," : "") << values[i];
      std::cout << ']';
    }

    template <typename Result>
    void write_result(const Result &result, const bool report_selection, const bool report_scores)
    {
      std::cout << std::setprecision(17)
                << "{\"compliance\":" << result.compliance
                << ",\"volume\":" << result.volume
                << ",\"free_residual\":" << result.free_residual
                << ",\"analysis_cells\":" << result.analysis_cells
                << ",\"design_cells\":" << result.design_cells
                << ",\"hanging_nodes\":" << result.hanging_nodes
                << ",\"degrees_of_freedom\":" << result.degrees_of_freedom
                << ",\"q2_cells\":" << result.q2_cells << ",\"gradient\":";
      write_array(result.gradient);
      std::cout << ",\"volume_gradient\":";
      write_array(result.volume_gradient);
      std::cout << ",\"physical_density\":";
      write_array(result.physical_density);
      if (report_selection && !result.selected_parents.empty())
        {
          std::cout << ",\"selected_parents\":[";
          for (std::size_t i = 0; i < result.selected_parents.size(); ++i)
            std::cout << (i ? "," : "") << result.selected_parents[i];
          std::cout << "]";
        }
      if (report_scores)
        {
          std::cout << ",\"patch_scores\":";
          write_array(result.patch_scores);
        }
      std::cout << "}\n";
    }
  }

  void run_local_heat_transfer_cli(const std::string &input_path)
  {
    boost::property_tree::ptree input;
    boost::property_tree::read_json(input_path, input);
    LocalHeatTransferProblem problem;
    read_grid(input, problem);
    problem.conductivity = input.get<double>("conductivity");
    problem.void_conductivity = input.get<double>("void_conductivity");
    problem.source = input.get<double>("source");
    const auto result = evaluate_local_heat_transfer(
      problem, input.get<std::string>("policy"), read_design(input));
    write_result(result, (input.get<std::string>("policy") == "adaptive" ||
                            input.get<std::string>("policy") == "adaptive_hp" ||
                            input.get<std::string>("policy") == "adaptive_weighted" ||
                            input.get<std::string>("policy") == "adaptive_patch" ||
                            input.get<std::string>("policy") == "fixed_patch"),
                 input.get<std::string>("policy") == "patch_pilot");
  }

  void run_local_heat_transfer_3d_cli(const std::string &input_path)
  {
    boost::property_tree::ptree input;
    boost::property_tree::read_json(input_path, input);
    LocalHeatTransferProblem3D problem;
    read_grid(input, problem);
    problem.conductivity = input.get<double>("conductivity");
    problem.void_conductivity = input.get<double>("void_conductivity");
    problem.source = input.get<double>("source");
    const auto result = evaluate_local_heat_transfer(
      problem, input.get<std::string>("policy"), read_design(input));
    write_result(result, (input.get<std::string>("policy") == "adaptive" ||
                            input.get<std::string>("policy") == "adaptive_hp" ||
                            input.get<std::string>("policy") == "adaptive_weighted" ||
                            input.get<std::string>("policy") == "adaptive_patch" ||
                            input.get<std::string>("policy") == "fixed_patch"),
                 input.get<std::string>("policy") == "patch_pilot");
  }

  void run_local_elasticity_transfer_3d_cli(const std::string &input_path)
  {
    boost::property_tree::ptree input;
    boost::property_tree::read_json(input_path, input);
    LocalElasticityTransferProblem3D problem;
    read_grid(input, problem);
    problem.young_modulus = input.get<double>("young_modulus");
    problem.void_modulus = input.get<double>("void_modulus");
    problem.poisson_ratio = input.get<double>("poisson_ratio");
    problem.vertical_traction = input.get<double>("vertical_traction");
    problem.bridge_support = input.get<bool>("bridge_support", false);
    const auto result = evaluate_local_elasticity_transfer(
      problem, input.get<std::string>("policy"), read_design(input));
    write_result(result, (input.get<std::string>("policy") == "adaptive" ||
                            input.get<std::string>("policy") == "adaptive_hp" ||
                            input.get<std::string>("policy") == "adaptive_patch" ||
                            input.get<std::string>("policy") == "fixed_patch"),
                 input.get<std::string>("policy") == "patch_pilot");
  }

  void run_local_elasticity_transfer_cli(const std::string &input_path)
  {
    boost::property_tree::ptree input;
    boost::property_tree::read_json(input_path, input);
    LocalElasticityTransferProblem problem;
    read_grid(input, problem);
    problem.young_modulus = input.get<double>("young_modulus");
    problem.void_modulus = input.get<double>("void_modulus");
    problem.poisson_ratio = input.get<double>("poisson_ratio");
    problem.vertical_traction = input.get<double>("vertical_traction");
    problem.bridge_support = input.get<bool>("bridge_support", false);
    const auto result = evaluate_local_elasticity_transfer(
      problem, input.get<std::string>("policy"), read_design(input));
    write_result(result, (input.get<std::string>("policy") == "adaptive" ||
                            input.get<std::string>("policy") == "adaptive_hp" ||
                            input.get<std::string>("policy") == "adaptive_patch" ||
                            input.get<std::string>("policy") == "fixed_patch"),
                 input.get<std::string>("policy") == "patch_pilot");
  }
}
