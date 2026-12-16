#pragma once
#include "../Design/DensityRegularization.hpp"
#include "../Design/DensityProjection.hpp"
#include "../Models/Material.hpp"
#include <stdexcept>
#include <cmath>
#include <string>

struct PortableOptions
{
  std::string output;
  unsigned int scale_updates = 0;
  unsigned int dimension = 0;
  bool jacobi = false;
  bool mma = false;
  bool sensitivity_filter = false;
  bool profile_transfers = false;
  double filter_radius = 0.;
  double projection_beta = 0.;
  double projection_final = 0.;
  unsigned int projection_steps = 0;
  double robust_offset = 0.;
  topd2::DensityRegularizationOptions regularization;
  topd2::MaterialInterpolation material = topd2::MaterialInterpolation::simp;
  double material_parameter = 3.;
  double material_final = -1.;
  unsigned int material_steps = 0;
};

inline double portable_material_parameter(const PortableOptions &options, const unsigned int iteration)
{
  const double final = options.material_final < 0. ? options.material_parameter : options.material_final;
  return options.material == topd2::MaterialInterpolation::simp ?
    topd2::simp_continuation_penalty(options.material_parameter, final, options.material_steps, iteration) :
    topd2::ramp_continuation_parameter(options.material_parameter, final, options.material_steps, iteration);
}

inline double portable_projection_beta(const PortableOptions &options, const unsigned int iteration)
{
  return topd2::projection_continuation_beta(options.projection_beta, options.projection_final,
                                              options.projection_steps, iteration);
}

inline PortableOptions portable_options(int argc, char **argv)
{
  PortableOptions options;
  for (int i = 1; i < argc; ++i)
    {
      const std::string arg(argv[i]);
      if (arg == "--jacobi") options.jacobi = true;
      else if (arg == "--sensitivity-filter") options.sensitivity_filter = true;
      else if (arg == "--profile-transfers") options.profile_transfers = true;
      else if (arg == "--optimizer")
        {
          if (++i == argc) throw std::runtime_error("--optimizer requires oc or mma");
          const std::string kind(argv[i]);
          if (kind == "mma") options.mma = true;
          else if (kind == "oc") options.mma = false;
          else throw std::runtime_error("unknown portable optimizer");
        }
      else if (arg == "--material")
        {
          if (++i == argc) throw std::runtime_error("--material requires simp or ramp");
          const std::string kind(argv[i]);
          if (kind == "simp") options.material = topd2::MaterialInterpolation::simp;
          else if (kind == "ramp") options.material = topd2::MaterialInterpolation::ramp;
          else throw std::runtime_error("unknown material interpolation");
        }
      else if (arg == "--material-parameter" || arg == "--material-final")
        {
          if (++i == argc) throw std::runtime_error(arg + " requires a finite parameter");
          const double value = std::stod(argv[i]);
          if (!std::isfinite(value) || value < 0.) throw std::runtime_error(arg + " requires a nonnegative parameter");
          if (arg == "--material-parameter") options.material_parameter = value;
          else options.material_final = value;
        }
      else if (arg == "--material-steps")
        {
          if (++i == argc) throw std::runtime_error("--material-steps requires 1 to 20");
          const int steps = std::stoi(argv[i]);
          if (steps < 1 || steps > 20) throw std::runtime_error("--material-steps requires 1 to 20");
          options.material_steps = steps;
        }
      else if (arg == "--regularization")
        {
          if (++i == argc) throw std::runtime_error("--regularization requires gradient, double-well or phase-field");
          const std::string kind(argv[i]);
          using Type = topd2::DensityRegularizationType;
          if (kind == "gradient") options.regularization.type = Type::gradient;
          else if (kind == "double-well") options.regularization.type = Type::double_well;
          else if (kind == "phase-field") options.regularization.type = Type::phase_field;
          else throw std::runtime_error("unknown density regularization");
          options.regularization.weight = .01;
          options.regularization.length_scale = .1;
        }
      else if (arg == "--projection-beta")
        {
          if (++i == argc) throw std::runtime_error("--projection-beta requires a value in [1, 8]");
          options.projection_beta = std::stod(argv[i]);
          if (!(options.projection_beta >= 1. && options.projection_beta <= 8.))
            throw std::runtime_error("--projection-beta requires a value in [1, 8]");
        }
      else if (arg == "--projection-final")
        {
          if (++i == argc) throw std::runtime_error("--projection-final requires a value in [1, 8]");
          options.projection_final = std::stod(argv[i]);
          if (!(options.projection_final >= 1. && options.projection_final <= 8.))
            throw std::runtime_error("--projection-final requires a value in [1, 8]");
        }
      else if (arg == "--projection-steps")
        {
          if (++i == argc) throw std::runtime_error("--projection-steps requires 1 to 20");
          const int steps = std::stoi(argv[i]);
          if (steps < 1 || steps > 20) throw std::runtime_error("--projection-steps requires 1 to 20");
          options.projection_steps = steps;
        }
      else if (arg == "--robust-offset")
        {
          if (++i == argc) throw std::runtime_error("--robust-offset requires a value in (0, 0.2]");
          options.robust_offset = std::stod(argv[i]);
          if (!(options.robust_offset > 0. && options.robust_offset <= .2))
            throw std::runtime_error("--robust-offset requires a value in (0, 0.2]");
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
  if (options.robust_offset > 0. && options.projection_beta == 0.)
    throw std::runtime_error("robust projection requires --projection-beta");
  if (options.sensitivity_filter && (options.filter_radius <= 0. || options.projection_beta > 0.))
    throw std::runtime_error("sensitivity filtering requires a positive radius and no projection");
  if ((options.projection_final > 0.) != (options.projection_steps > 0) ||
      (options.projection_steps && options.projection_beta == 0.))
    throw std::runtime_error("projection continuation requires beta, final and steps");
  if ((options.material_final >= 0.) != (options.material_steps > 0))
    throw std::runtime_error("material continuation requires both --material-final and --material-steps");
  const bool simp = options.material == topd2::MaterialInterpolation::simp;
  const double min_parameter = simp ? 1. : 0., max_parameter = simp ? 8. : 20.;
  if (options.material_parameter < min_parameter || options.material_parameter > max_parameter ||
      (options.material_final >= 0. &&
       (options.material_final < min_parameter || options.material_final > max_parameter)))
    throw std::runtime_error("material parameter outside supported range");
  return options;
}
