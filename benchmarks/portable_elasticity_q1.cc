// Single-rank prototype based on deal.II step-104 Portable::MatrixFree.
#include <deal.II/base/function_lib.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/diagonal_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/matrix_free/portable_fe_evaluation.h>
#include <deal.II/matrix_free/portable_matrix_free.h>
#include <deal.II/matrix_free/tools.h>
#include <deal.II/numerics/vector_tools.h>
#include <Kokkos_Core.hpp>
#include "portable_q1_output.hpp"
#include "portable_q1_options.hpp"
#include "portable_q1_density_map.hpp"
#include "portable_transfer_profile.hpp"
#include <chrono>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace dealii;
using Space = MemorySpace::Default::kokkos_space;
using Field = Kokkos::View<double *, Space>;
// Unit Young modulus and Poisson ratio 0.3; plane strain in 2D.
constexpr double mu = 1./(2.*1.3);
constexpr double lambda = .3/(1.3*.4);
using DeviceVector = LinearAlgebra::distributed::Vector<double, MemorySpace::Default>;

template <int dim>
struct ElasticCell
{
  static constexpr unsigned int n_q_points = 1u << dim;
  const double *conductivity;
  unsigned int sizes[dim];

  DEAL_II_HOST_DEVICE unsigned int index(const typename Portable::MatrixFree<dim, double>::Data *data) const
  {
    const auto p = data->get_quadrature_point(data->cell_index, 0);
    unsigned int i = 0, stride = 1;
    for (unsigned int d = 0; d < dim; ++d)
      {
        const unsigned int c = static_cast<unsigned int>(p[d] * sizes[d]);
        i += (c < sizes[d] ? c : sizes[d]-1) * stride;
        stride *= sizes[d];
      }
    return i;
  }

  DEAL_II_HOST_DEVICE void operator()(
    const typename Portable::MatrixFree<dim, double>::Data *data,
    const Portable::DeviceVector<double> &src,
    Portable::DeviceVector<double> &dst) const
  {
    Portable::FEEvaluation<dim, 1, 2, dim, double> fe(data);
    fe.read_dof_values(src);
    fe.evaluate(EvaluationFlags::gradients);
    const double k = conductivity[index(data)];
    data->for_each_quad_point([&](const int q) {
      const auto strain = fe.get_symmetric_gradient(q);
      auto stress = 2.*mu*strain;
      for (unsigned int d = 0; d < dim; ++d)
        stress[d][d] += lambda*trace(strain);
      fe.submit_symmetric_gradient(k*stress, q);
    });
    fe.integrate(EvaluationFlags::gradients);
    fe.distribute_local_to_global(dst);
  }
};

// Quadrature action used to build the current material's Jacobi diagonal.
template <int dim>
struct ElasticDiagonal
{
  ElasticCell<dim> cell;
  DEAL_II_HOST_DEVICE void operator()(
    Portable::FEEvaluation<dim, 1, 2, dim, double> *fe, const int q) const
  {
    const double k = cell.conductivity[cell.index(fe->get_matrix_free_data())];
    const auto strain = fe->get_symmetric_gradient(q);
    auto stress = 2.*mu*strain;
    for (unsigned int d = 0; d < dim; ++d)
      stress[d][d] += lambda*trace(strain);
    fe->submit_symmetric_gradient(k*stress, q);
  }
};

template <int dim>
struct ElasticEnergy
{
  static constexpr unsigned int n_q_points = 1u << dim;
  ElasticCell<dim> cell;
  double *energy;
  DEAL_II_HOST_DEVICE void operator()(
    const typename Portable::MatrixFree<dim, double>::Data *data,
    const Portable::DeviceVector<double> &src,
    Portable::DeviceVector<double> &) const
  {
    Portable::FEEvaluation<dim, 1, 2, dim, double> fe(data);
    fe.read_dof_values(src);
    fe.evaluate(EvaluationFlags::gradients);
    const unsigned int i = cell.index(data);
    data->for_each_quad_point([&](const int q) {
      const auto strain = fe.get_symmetric_gradient(q);
      const double w = data->precomputed_data[0].JxW(q, data->cell_index);
      const double e = 2.*mu*scalar_product(strain,strain) + lambda*trace(strain)*trace(strain);
      Kokkos::atomic_add(&energy[i], e*w);
    });
  }
};

template <int dim>
struct ElasticOperator
{
  Portable::MatrixFree<dim, double> data;
  ElasticCell<dim> cell;
  void vmult(DeviceVector &dst, const DeviceVector &src) const
  {
    dst = 0.;
    data.cell_loop(cell, src, dst);
    data.copy_constrained_values(src, dst);
  }
};

template <int dim>
void run(const std::array<unsigned int, dim> &sizes, const PortableOptions &options)
{
  using Clock = std::chrono::steady_clock;
  const auto start = Clock::now();
  PortableTransferProfile profile(options.profile_transfers);
  const auto seconds = [](const auto a, const auto b) {
    return std::chrono::duration<double>(b-a).count();
  };
  unsigned int nc = 1;
  std::vector<unsigned int> repetitions(dim);
  for (unsigned int d = 0; d < dim; ++d)
    { nc *= sizes[d]; repetitions[d] = sizes[d]; }
  Triangulation<dim> mesh;
  Point<dim> upper;
  for (unsigned int d = 0; d < dim; ++d) upper[d] = 1.;
  GridGenerator::subdivided_hyper_rectangle(mesh, repetitions, Point<dim>(), upper);
  for (const auto &cell : mesh.active_cell_iterators())
    for (const auto &face : cell->face_iterators())
      if (face->at_boundary())
        face->set_boundary_id(std::abs(face->center()[0]) < 1e-12 ? 0 : 1);

  FESystem<dim> fe(FE_Q<dim>(1), dim);
  DoFHandler<dim> dofs(mesh);
  dofs.distribute_dofs(fe);
  AffineConstraints<double> constraints;
  VectorTools::interpolate_boundary_values(dofs, 0, Functions::ZeroFunction<dim>(dim), constraints);
  constraints.close();
  MappingQ1<dim> mapping;
  typename Portable::MatrixFree<dim, double>::AdditionalData additional;
  additional.mapping_update_flags = update_values | update_gradients | update_quadrature_points;
  ElasticOperator<dim> op;
  op.data.reinit(mapping, dofs, constraints, QGauss<1>(2), additional);
  Field conductivity("conductivity", nc);
  op.cell.conductivity = conductivity.data();
  for (unsigned int d = 0; d < dim; ++d) op.cell.sizes[d] = sizes[d];
  using DensityMap = PortableDensityMap<dim, Kokkos::DefaultExecutionSpace>;
  std::unique_ptr<DensityMap> density_map;
  Field rho, gradient;
  Field energy("energy", nc);
  const bool regularized = options.regularization.type != topd2::DensityRegularizationType::none;
  if (options.filter_radius > 0. || options.projection_beta > 0. || regularized || options.mma)
    {
      density_map = std::make_unique<DensityMap>(
        sizes, options.filter_radius, options.projection_beta, options.robust_offset,
        options.sensitivity_filter);
      rho = density_map->physical;
      gradient = density_map->physical_gradient;
    }
  else
    {
      rho = Field("density", nc);
      gradient = Field("gradient", nc);
      auto host_rho = Kokkos::create_mirror_view(rho);
      double mean = 0.;
      for (unsigned int i = 0; i < nc; ++i) mean += std::cos(0.37*i)/nc;
      for (unsigned int i = 0; i < nc; ++i)
        host_rho(i) = .4 + .05 * (std::cos(0.37 * i)-mean);
      Kokkos::deep_copy(rho, host_rho);
    }

  LinearAlgebra::distributed::Vector<double, MemorySpace::Host> rhs_host;
  op.data.initialize_dof_vector(rhs_host);
  VectorTools::create_right_hand_side(mapping, dofs, QGauss<dim>(2),
                                     ComponentSelectFunction<dim>(dim-1, -1., dim), rhs_host, constraints);
  DeviceVector rhs, state, residual, scratch, correction, refinement;
  op.data.initialize_dof_vector(rhs);
  op.data.initialize_dof_vector(state);
  op.data.initialize_dof_vector(residual);
  op.data.initialize_dof_vector(scratch);
  op.data.initialize_dof_vector(correction);
  op.data.initialize_dof_vector(refinement);
  rhs.import_elements(rhs_host, VectorOperation::insert);
  constexpr double floor_k = .001;
  const unsigned int n = nc;
  const auto interpolation = options.material;
  double current_material = options.material_parameter;

  // Independently assemble a host matrix for the current cell field.
  const auto reference = [&](const std::vector<double> &density) {
    DynamicSparsityPattern dsp(dofs.n_dofs());
    DoFTools::make_sparsity_pattern(dofs, dsp, constraints, false);
    SparsityPattern sparsity;
    sparsity.copy_from(dsp);
    SparseMatrix<double> matrix(sparsity);
    Vector<double> load(dofs.n_dofs()), solution(dofs.n_dofs());
    FEValues<dim> values(mapping, fe, QGauss<dim>(2),
                         update_gradients | update_values | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const unsigned int nd = fe.n_dofs_per_cell();
    FullMatrix<double> local(nd, nd);
    Vector<double> local_rhs(nd);
    std::vector<types::global_dof_index> indices(nd);
    for (const auto &cell : dofs.active_cell_iterators())
      {
        unsigned int index = 0, stride = 1;
        for (unsigned int d = 0; d < dim; ++d)
          {
            const unsigned int c = std::min(sizes[d]-1,
              static_cast<unsigned int>(cell->center()[d]*sizes[d]));
            index += c*stride; stride *= sizes[d];
          }
        const double k = topd2::material_stiffness(
          density[index], 1., floor_k, current_material, current_material, interpolation);
        local = 0.; local_rhs = 0.;
        values.reinit(cell);
        for (unsigned int q = 0; q < values.n_quadrature_points; ++q)
          for (unsigned int i = 0; i < nd; ++i)
            {
              const auto ei = values[displacement].symmetric_gradient(i,q);
              local_rhs(i) -= values[displacement].value(i,q)[dim-1]*values.JxW(q);
              for (unsigned int j = 0; j < nd; ++j)
                {
                  const auto ej = values[displacement].symmetric_gradient(j,q);
                  local(i,j) += k*(2.*mu*scalar_product(ei,ej) + lambda*trace(ei)*trace(ej))*values.JxW(q);
                }
            }
        cell->get_dof_indices(indices);
        constraints.distribute_local_to_global(local, local_rhs, indices, matrix, load);
      }
    SparseDirectUMFPACK direct;
    direct.initialize(matrix);
    direct.vmult(solution, load);
    constraints.distribute(solution);
    double objective = 0.;
    for (types::global_dof_index i = 0; i < load.size(); ++i)
      objective += load[i]*solution[i];
    std::vector<double> derivative(n);
    std::vector<SymmetricTensor<2,dim>> strains(values.n_quadrature_points);
    for (const auto &cell : dofs.active_cell_iterators())
      {
        unsigned int index = 0, stride = 1;
        for (unsigned int d = 0; d < dim; ++d)
          {
            const unsigned int c = std::min(sizes[d]-1,
              static_cast<unsigned int>(cell->center()[d]*sizes[d]));
            index += c*stride; stride *= sizes[d];
          }
        values.reinit(cell);
        values[displacement].get_function_symmetric_gradients(solution, strains);
        double e = 0.;
        for (unsigned int q = 0; q < strains.size(); ++q)
          e += (2.*mu*scalar_product(strains[q],strains[q]) + lambda*trace(strains[q])*trace(strains[q]))*values.JxW(q);
        derivative[index] = -topd2::material_stiffness_derivative(
          density[index], 1., floor_k, current_material, current_material, interpolation)*e;
      }
    return std::make_pair(objective, derivative);
  };

  std::cout << std::setprecision(12);
  double maximum_objective_gap = 0., maximum_gradient_gap = 0., maximum_residual = 0.;
  double solve_seconds = 0., reference_seconds = 0., maximum_volume = 0.;
  double diagonal_seconds = 0.;
  unsigned int residual_restarts = 0;
  unsigned int mma_volume_corrections = 0;
  const unsigned int updates = options.scale_updates ? options.scale_updates : 5;
  DiagonalMatrix<DeviceVector> preconditioner;
  const auto setup_done = Clock::now();
  profile.set_phase(1);
  for (unsigned int iteration = 0; iteration <= updates; ++iteration)
    {
      if (options.projection_steps)
        {
          const double beta = portable_projection_beta(options, iteration);
          density_map->set_projection_beta(beta);
          std::cout << "dim=" << dim << " iteration=" << iteration
                    << " projection_beta=" << beta << '\n';
        }
      current_material = portable_material_parameter(options, iteration);
      const double parameter = current_material;
      if (options.material_steps)
        std::cout << "dim=" << dim << " iteration=" << iteration
                  << " material_parameter=" << parameter << '\n';
      auto k = conductivity;
      Kokkos::parallel_for("elastic material", n, KOKKOS_LAMBDA(const int i) {
        k(i) = topd2::material_stiffness(rho(i), 1., floor_k, parameter, parameter, interpolation);
      });
      state = 0.;
      if (options.jacobi)
        {
          const auto diagonal_start = Clock::now();
          auto &inverse = preconditioner.get_vector();
          MatrixFreeTools::compute_diagonal<dim, 1, 2, dim, double>(
            op.data, inverse, ElasticDiagonal<dim>{op.cell},
            EvaluationFlags::gradients, EvaluationFlags::gradients);
          double *entries = inverse.get_values();
          Kokkos::parallel_for("invert diagonal", inverse.locally_owned_size(),
            KOKKOS_LAMBDA(const int i) { entries[i] = 1./entries[i]; });
          Kokkos::fence();
          diagonal_seconds += seconds(diagonal_start, Clock::now());
        }
      const auto solve_start = Clock::now();
      unsigned int cg_steps = 0;
      double r = 0.;
      refinement = 0.;
      for (unsigned int attempt = 0; attempt < 4; ++attempt)
        {
          // Accumulate refinement separately from the large state vector.
          const double tolerance = attempt == 0 ? 1e-12*rhs.l2_norm() : 1e-3*residual.l2_norm();
          if (attempt) { residual *= -1.; correction = 0.; }
          SolverControl control(10000, tolerance);
          SolverCG<DeviceVector> cg(control);
          DeviceVector &solution = attempt ? correction : state;
          const DeviceVector &load = attempt ? residual : rhs;
          if (options.jacobi) cg.solve(op, solution, load, preconditioner);
          else cg.solve(op, solution, load, PreconditionIdentity());
          if (attempt) refinement += correction;
          cg_steps += control.last_step();
          Kokkos::fence();
          op.vmult(residual, state);
          if (attempt)
            {
              op.vmult(scratch, refinement);
              residual += scratch;
            }
          residual -= rhs;
          r = residual.l2_norm()/rhs.l2_norm();
          if (r <= 1e-10 || !std::isfinite(r)) break;
          if (attempt < 3) ++residual_restarts;
        }
      state += refinement;
      solve_seconds += seconds(solve_start, Clock::now());
      maximum_residual = std::max(maximum_residual, r);
      if (!std::isfinite(r) || r > 1e-10)
        {
          std::cerr << "true_residual=" << std::scientific << r << '\n';
          throw std::runtime_error("portable elasticity true residual gate failed");
        }
      const double objective = rhs*state;
      Kokkos::deep_copy(energy, 0.);
      op.data.cell_loop(ElasticEnergy<dim>{op.cell, energy.data()}, state, scratch);
      auto grad = gradient;
      Kokkos::parallel_for("elastic derivative", n, KOKKOS_LAMBDA(const int i) {
        grad(i) = -topd2::material_stiffness_derivative(
          rho(i), 1., floor_k, parameter, parameter, interpolation)*energy(i);
      });
      if (density_map)
        {
          const double penalty = regularized ? density_map->regularize(options.regularization) : 0.;
          density_map->pullback(regularized);
          if (regularized)
            std::cout << "dim=" << dim << " iteration=" << iteration
                      << " regularization=" << penalty << " total_objective=" << objective+penalty << '\n';
          if (!options.scale_updates && iteration == 0)
            {
              profile.set_phase(2);
              const double gap = density_map->check_derivative([&](const std::vector<double> &density) {
                auto result = reference(density);
                result.first += density_map->reference_regularization(density, options.regularization);
                return result;
              });
              std::cout << "dim=" << dim << " filtered_derivative_relative_gap=" << gap << '\n';
              if (!std::isfinite(gap) || gap > 2e-5)
                throw std::runtime_error("filtered compliance derivative check failed");
              profile.set_phase(1);
            }
        }
      double volume = 0.;
      const auto volume_density = density_map ? density_map->volume_field() : rho;
      Kokkos::parallel_reduce("density volume", n, KOKKOS_LAMBDA(const int i, double &sum) {
        sum += volume_density(i)/n;
      }, volume);
      maximum_volume = std::max(maximum_volume, volume);
      if (!std::isfinite(volume) || volume > .4+1e-10 ||
          (!options.mma && std::abs(volume-.4) > 1e-8))
        throw std::runtime_error("portable OC volume gate failed");
      if (!options.scale_updates && (iteration == 0 || iteration == updates))
        {
          profile.set_phase(2);
          const auto reference_start = Clock::now();
          auto hr = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rho);
          auto hg = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), gradient);
          std::vector<double> density(n);
          for (unsigned int i = 0; i < n; ++i) density[i] = hr(i);
          const auto ref = reference(density);
          const double gap = std::abs(objective-ref.first)/std::abs(ref.first);
          maximum_objective_gap = std::max(maximum_objective_gap, gap);
          double ggap = 0., gscale = 0.;
          for (unsigned int i = 0; i < n; ++i)
            {
              ggap = std::max(ggap, std::abs(hg(i)-ref.second[i]));
              gscale = std::max(gscale, std::abs(ref.second[i]));
            }
          maximum_gradient_gap = std::max(maximum_gradient_gap, ggap/gscale);
          reference_seconds += seconds(reference_start, Clock::now());
          profile.set_phase(1);
        }
      std::cout << "dim=" << dim << " iteration=" << iteration
                << " compliance=" << objective << " residual=" << r
                << " cg=" << cg_steps << '\n';
      if (iteration == updates) break;
      if (density_map)
        {
          density_map->filter_sensitivity();
          if (options.mma) mma_volume_corrections += density_map->update_mma();
          else density_map->update();
          continue;
        }
      // Identity mapping and an area/volume weighted OC update on the device.
      double max_gradient = 0.;
      Kokkos::parallel_reduce("OC multiplier bound", n,
        KOKKOS_LAMBDA(const int i, double &value) {
          if (-grad(i) > value) value = -grad(i);
        }, Kokkos::Max<double>(max_gradient));
      double lower = 0., upper = fmax(max_gradient, 1e-30);
      for (unsigned int step = 0; step < 60; ++step)
        {
          const double lambda = .5*(lower+upper);
          double volume = 0.;
          Kokkos::parallel_reduce("OC volume", n, KOKKOS_LAMBDA(const int i, double &sum) {
            const double candidate = rho(i)*sqrt(fmax(0., -grad(i))/lambda);
            sum += fmax(.001, fmax(rho(i)-.1, fmin(1., fmin(rho(i)+.1, candidate))));
          }, volume);
          if (volume > .4*n) lower = lambda; else upper = lambda;
        }
      Kokkos::parallel_for("OC update", n, KOKKOS_LAMBDA(const int i) {
        const double candidate = rho(i)*sqrt(fmax(0., -grad(i))/upper);
        rho(i) = fmax(.001, fmax(rho(i)-.1, fmin(1., fmin(rho(i)+.1, candidate))));
      });
    }
  profile.set_phase(3);
  if (!options.output.empty()) write_portable_q1<dim>(options.output, "elasticity", dofs, op.data, state,
    rho, gradient, sizes, density_map ? density_map->nominal_field() : Field(),
    density_map ? density_map->dilated_field() : Field());
  profile.report(dim);
  if (options.mma)
    std::cout << "dim=" << dim << " mma_volume_corrections=" << mma_volume_corrections << '\n';
  std::cout << "dim=" << dim << " setup_seconds=" << seconds(start, setup_done)
            << " solve_seconds=" << solve_seconds << " residual_restarts=" << residual_restarts
            << " diagonal_seconds=" << diagonal_seconds
            << " reference_seconds=" << reference_seconds
            << " total_seconds=" << seconds(start, Clock::now())
            << " max_volume=" << maximum_volume << '\n';
  if (options.scale_updates)
    std::cout << "dim=" << dim << " reference_checked=0 max_residual=" << maximum_residual << '\n';
  else
    std::cout << "dim=" << dim << " max_objective_relative_gap=" << maximum_objective_gap
              << " max_gradient_relative_gap=" << maximum_gradient_gap
              << " max_residual=" << maximum_residual << '\n';
  if (maximum_objective_gap > 1e-8 || maximum_gradient_gap > 1e-8 ||
      maximum_residual > 1e-10 || maximum_volume > .4000000001)
    throw std::runtime_error("portable elasticity reference gate failed");
}

int main(int argc, char **argv)
{
  Utilities::MPI::MPI_InitFinalize mpi(argc, argv, 1);
  int status = 0;
  try
    {
      const auto options = portable_options(argc, argv);
      std::cout << "execution_space=" << Kokkos::DefaultExecutionSpace::name()
                << " preconditioner=" << (options.jacobi ? "jacobi" : "identity")
                << " optimizer=" << (options.mma ? "MMA" : "OC")
                << " filter_radius=" << options.filter_radius
                << " projection_beta=" << options.projection_beta
                << " robust_offset=" << options.robust_offset
                << " material=" << topd2::material_interpolation_name(options.material) << '\n';
      if (!options.dimension || options.dimension == 2)
        {
          if (options.scale_updates) run<2>({{512, 256}}, options);
          else run<2>({{16, 12}}, options);
        }
      if (!options.dimension || options.dimension == 3)
        {
          if (options.scale_updates) run<3>({{64, 32, 32}}, options);
          else run<3>({{8, 6, 6}}, options);
        }
    }
  catch (const std::exception &e)
    {
      std::cerr << e.what() << '\n';
      status = 1;
    }
  return status;
}
