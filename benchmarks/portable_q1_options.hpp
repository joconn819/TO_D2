#pragma once
#include <stdexcept>
#include <cmath>
#include <string>

struct PortableOptions
{
  std::string output;
  unsigned int scale_updates = 0;
  unsigned int dimension = 0;
  bool jacobi = false;
  double filter_radius = 0.;
  double projection_beta = 0.;
};

inline PortableOptions portable_options(int argc, char **argv)
{
  PortableOptions options;
  for (int i = 1; i < argc; ++i)
    {
      const std::string arg(argv[i]);
      if (arg == "--jacobi") options.jacobi = true;
      else if (arg == "--projection-beta")
        {
          if (++i == argc) throw std::runtime_error("--projection-beta requires a value in [1, 8]");
          options.projection_beta = std::stod(argv[i]);
          if (!(options.projection_beta >= 1. && options.projection_beta <= 8.))
            throw std::runtime_error("--projection-beta requires a value in [1, 8]");
        }
      else if (arg == "--filter-radius")
        {
          if (++i == argc) throw std::runtime_error("--filter-radius requires a nonnegative length");
          options.filter_radius = std::stod(argv[i]);
          if (!std::isfinite(options.filter_radius) || options.filter_radius < 0.)
            throw std::runtime_error("--filter-radius requires a nonnegative length");
        }
      else if (arg == "--scale")
        {
          if (++i == argc) throw std::runtime_error("--scale requires 1 to 20 updates");
          const int updates = std::stoi(argv[i]);
          if (updates < 1 || updates > 20) throw std::runtime_error("--scale requires 1 to 20 updates");
          options.scale_updates = updates;
          options.jacobi = true;
        }
      else if (arg == "--dimension")
        {
          if (++i == argc) throw std::runtime_error("--dimension requires 2 or 3");
          const int dimension = std::stoi(argv[i]);
          if (dimension != 2 && dimension != 3) throw std::runtime_error("--dimension requires 2 or 3");
          options.dimension = dimension;
        }
      else if (!arg.empty() && arg[0] != '-' && options.output.empty()) options.output = arg;
      else throw std::runtime_error("usage: portable_q1 [output-directory] [--jacobi] [--scale UPDATES --dimension 2|3]");
    }
  if (options.scale_updates && !options.dimension)
    throw std::runtime_error("scale runs require an explicit dimension");
  return options;
}
