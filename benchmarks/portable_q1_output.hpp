#pragma once

#include <deal.II/numerics/data_out.h>
#include <Kokkos_Core.hpp>
#include <array>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

// Copy the final state and design to the host only when output is requested.
template <int dim, typename DeviceVector, typename Field>
void write_portable_q1(const std::string &directory,
                       const std::string &physics,
                       const dealii::DoFHandler<dim> &dofs,
                       const dealii::Portable::MatrixFree<dim, double> &matrix_free,
                       const DeviceVector &state,
                       const Field &rho,
                       const Field &gradient,
                       const std::array<unsigned int, dim> &sizes,
                       const Field &nominal = Field(),
                       const Field &dilated = Field())
{
  using namespace dealii;
  std::filesystem::create_directories(directory);
  LinearAlgebra::distributed::Vector<double, MemorySpace::Host> host_state;
  matrix_free.initialize_dof_vector(host_state);
  host_state.import_elements(state, VectorOperation::insert);
  Vector<double> density(dofs.get_triangulation().n_active_cells());
  Vector<double> derivative(density.size());
  const auto hr = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rho);
  const auto hg = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), gradient);
  Vector<double> nominal_density(density.size()), dilated_density(density.size());
  const auto hn = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), nominal);
  const auto hd = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dilated);
  for (const auto &cell : dofs.active_cell_iterators())
    {
      unsigned int index = 0, stride = 1;
      for (unsigned int d = 0; d < dim; ++d)
        {
          const auto c = std::min(sizes[d]-1,
            static_cast<unsigned int>(cell->center()[d]*sizes[d]));
          index += c*stride;
          stride *= sizes[d];
        }
      density[cell->active_cell_index()] = hr(index);
      derivative[cell->active_cell_index()] = hg(index);
      if (nominal.extent(0))
        {
          nominal_density[cell->active_cell_index()] = hn(index);
          dilated_density[cell->active_cell_index()] = hd(index);
        }
    }
  DataOut<dim> out;
  out.attach_dof_handler(dofs);
  if (physics == "heat")
    out.add_data_vector(host_state, "temperature");
  else
    {
      const std::vector<std::string> names(dim, "displacement");
      const std::vector<DataComponentInterpretation::DataComponentInterpretation>
        interpretation(dim, DataComponentInterpretation::component_is_part_of_vector);
      out.add_data_vector(host_state, names, DataOut<dim>::type_dof_data, interpretation);
    }
  out.add_data_vector(density, "density");
  if (nominal.extent(0))
    {
      out.add_data_vector(nominal_density, "density_nominal");
      out.add_data_vector(dilated_density, "density_dilated");
    }
  out.add_data_vector(derivative, "compliance_gradient");
  out.build_patches();
  const auto path = std::filesystem::path(directory) /
                    (physics + "-" + std::to_string(dim) + "d.vtu");
  std::ofstream stream(path);
  if (!stream) throw std::runtime_error("cannot open portable output: " + path.string());
  out.write_vtu(stream);
  if (!stream) throw std::runtime_error("cannot write portable output: " + path.string());
}
