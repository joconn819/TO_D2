#include "../Models/LocalHeatTransfer.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <iomanip>
#include <iostream>

namespace topd2
{
  void run_local_heat_transfer_cli(const std::string &input_path)
  {
    boost::property_tree::ptree input;
    boost::property_tree::read_json(input_path, input);
    LocalHeatTransferProblem problem;
    problem.nx = input.get<unsigned int>("nx");
    problem.ny = input.get<unsigned int>("ny");
    problem.width = input.get<double>("width");
    problem.height = input.get<double>("height");
    problem.filter_radius = input.get<double>("filter_radius");
    problem.conductivity = input.get<double>("conductivity");
    problem.void_conductivity = input.get<double>("void_conductivity");
    problem.source = input.get<double>("source");
    for (const auto &item : input.get_child("roles"))
      problem.roles.push_back(item.second.get_value<int>());
    std::vector<double> design;
    for (const auto &item : input.get_child("design"))
      design.push_back(item.second.get_value<double>());
    const auto result = evaluate_local_heat_transfer(
      problem, input.get<std::string>("policy"), design);
    std::cout << std::setprecision(17)
              << "{\"compliance\":" << result.compliance
              << ",\"volume\":" << result.volume
              << ",\"free_residual\":" << result.free_residual
              << ",\"sink_length\":" << result.sink_length
              << ",\"analysis_cells\":" << result.analysis_cells
              << ",\"design_cells\":" << result.design_cells
              << ",\"hanging_nodes\":" << result.hanging_nodes
              << ",\"degrees_of_freedom\":" << result.degrees_of_freedom
              << ",\"q2_cells\":" << result.q2_cells;
    const auto array = [](const std::vector<double> &values) {
      std::cout << '[';
      for (std::size_t i = 0; i < values.size(); ++i)
        std::cout << (i ? "," : "") << values[i];
      std::cout << ']';
    };
    std::cout << ",\"gradient\":";
    array(result.gradient);
    std::cout << ",\"volume_gradient\":";
    array(result.volume_gradient);
    std::cout << ",\"physical_density\":";
    array(result.physical_density);
    std::cout << "}\n";
  }
}
