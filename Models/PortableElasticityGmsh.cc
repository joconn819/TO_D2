#include "PortableElasticityGmsh.hpp"
#include "../Responses/PrincipalStress.hpp"

#include <deal.II/base/quadrature_lib.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/lac/diagonal_matrix.h>
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/matrix_free/portable_fe_evaluation.h>
#include <deal.II/matrix_free/portable_matrix_free.h>
#include <deal.II/matrix_free/tools.h>
#include <Kokkos_Core.hpp>
#include <Kokkos_Profiling_ScopedRegion.hpp>
#include <cmath>
#include <cstdlib>
#include <string_view>
#include <stdexcept>

namespace topd2
{
  namespace
  {
    using namespace dealii;
    using DeviceVector = LinearAlgebra::distributed::Vector<double, MemorySpace::Default>;
    using Field = Kokkos::View<double *, MemorySpace::Default::kokkos_space>;
    template <int dim> using MF = Portable::MatrixFree<dim, double>;
    template <int dim> using FE = Portable::FEEvaluation<dim, 1, 2, dim, double>;

    template <int dim>
    struct Cell
    {
      static constexpr unsigned int n_q_points = 1u << dim;
      const double *stiffness;
      double mu, lambda;
      const double *cell_mu = nullptr;
      const double *cell_lambda = nullptr;
      DEAL_II_HOST_DEVICE unsigned int index(const typename MF<dim>::Data *data) const
      {
        return data->local_q_point_id(data->cell_index, 0) / n_q_points;
      }
      DEAL_II_HOST_DEVICE void operator()(const typename MF<dim>::Data *data,
        const Portable::DeviceVector<double> &src, Portable::DeviceVector<double> &dst) const
      {
        FE<dim> fe(data);
        fe.read_dof_values(src);
        fe.evaluate(EvaluationFlags::gradients);
        const auto i = index(data);
        const double k = stiffness[i];
        const double local_mu = cell_mu ? cell_mu[i] : mu;
        const double local_lambda = cell_lambda ? cell_lambda[i] : lambda;
        data->for_each_quad_point([&](const int q) {
          const auto strain = fe.get_symmetric_gradient(q);
          auto stress = 2.*local_mu*strain;
          for (unsigned int d = 0; d < dim; ++d)
            stress[d][d] += local_lambda*trace(strain);
          fe.submit_symmetric_gradient(k*stress, q);
        });
        fe.integrate(EvaluationFlags::gradients);
        fe.distribute_local_to_global(dst);
      }
    };

    template <int dim>
    struct Diagonal
    {
      Cell<dim> cell;
      DEAL_II_HOST_DEVICE void operator()(FE<dim> *fe, const int q) const
      {
        const auto i = cell.index(fe->get_matrix_free_data());
        const double k = cell.stiffness[i];
        const double mu = cell.cell_mu ? cell.cell_mu[i] : cell.mu;
        const double lambda = cell.cell_lambda ? cell.cell_lambda[i] : cell.lambda;
        const auto strain = fe->get_symmetric_gradient(q);
        auto stress = 2.*mu*strain;
        for (unsigned int d = 0; d < dim; ++d)
          stress[d][d] += lambda*trace(strain);
        fe->submit_symmetric_gradient(k*stress, q);
      }
    };

    template <int dim>
    struct Strains
    {
      static constexpr unsigned int n_q_points = 1u << dim;
      Cell<dim> cell;
      double *values;
      DEAL_II_HOST_DEVICE void operator()(const typename MF<dim>::Data *data,
        const Portable::DeviceVector<double> &src, Portable::DeviceVector<double> &) const
      {
        FE<dim> fe(data);
        fe.read_dof_values(src);
        fe.evaluate(EvaluationFlags::gradients);
        const unsigned int i = cell.index(data);
        data->for_each_quad_point([&](const int q) {
          const auto strain = fe.get_symmetric_gradient(q);
          unsigned int component = 0;
          for (unsigned int a = 0; a < dim; ++a)
            for (unsigned int b = a; b < dim; ++b)
              values[(i*(1u << dim)+q)*(dim*(dim+1)/2)+component++] = strain[a][b];
        });
      }
    };

    template <int dim>
    struct VonMises
    {
      static constexpr unsigned int n_q_points = 1u << dim;
      Cell<dim> cell;
      const double *strains;
      double *values;
      const double *weights;
      bool assemble;
      int mode = 0;
      DEAL_II_HOST_DEVICE void operator()(const typename MF<dim>::Data *data,
        const Portable::DeviceVector<double> &, Portable::DeviceVector<double> &dst) const
      {
        FE<dim> fe(data);
        const unsigned int i = cell.index(data);
        const double mu = cell.cell_mu ? cell.cell_mu[i] : cell.mu;
        const double k = cell.stiffness[i];
        data->for_each_quad_point([&](const int q) -> void
          {
            SymmetricTensor<2,dim> strain;
            unsigned int component = 0;
            for (unsigned int a = 0; a < dim; ++a)
              for (unsigned int b = a; b < dim; ++b)
                strain[a][b] = strains[(i*n_q_points+q)*(dim*(dim+1)/2)+component++];
            // Von Mises uses the three-dimensional deviator, including
            // the zero out-of-plane strain for plane strain.
            auto stress = 2.*mu*k*strain;
            const double pressure = (cell.cell_lambda ? cell.cell_lambda[i] : cell.lambda)*k*trace(strain);
            for (unsigned int a = 0; a < dim; ++a) stress[a][a] += pressure;
            const double mean = trace(stress)/3.;
            auto dev = stress;
            for (unsigned int a = 0; a < dim; ++a) dev[a][a] -= mean;
            double norm = scalar_product(dev,dev);
            if constexpr (dim == 2) norm += mean*mean;
            double value = std::sqrt(1.5*norm);
            SymmetricTensor<2,dim> derivative;
            if (value > 0.) derivative = (3.*mu*k/value)*dev;
            if constexpr (dim == 3)
              if (mode != 0)
                {
                  const auto principal = evaluate_principal_stress_unchecked(
                    {{stress[0][0],stress[1][1],stress[2][2],
                      stress[0][1],stress[1][2],stress[0][2]}},
                    mode == 1 ? PrincipalStress::maximum : PrincipalStress::minimum);
                  const auto &p = principal.projector;
                  SymmetricTensor<2,dim> projector;
                  projector[0][0]=p[0]; projector[1][1]=p[1]; projector[2][2]=p[2];
                  projector[0][1]=p[3]; projector[1][2]=p[4]; projector[0][2]=p[5];
                  derivative = (2.*mu*k)*projector;
                  const double diagonal = (cell.cell_lambda ? cell.cell_lambda[i] : cell.lambda)*k*trace(projector);
                  for (unsigned int d = 0; d < dim; ++d) derivative[d][d] += diagonal;
                  value = principal.value;
                  if (mode == 2) { value = -value; derivative *= -1.; }
                }
            if (assemble)
              {
                const double weight = weights[i*n_q_points+q];
                SymmetricTensor<2,dim> gradient;
                gradient = (weight/data->precomputed_data[0].JxW(q, data->cell_index))*derivative;
                fe.submit_symmetric_gradient(gradient, q);
              }
            else values[i*n_q_points+q] = value;
          });
        if (assemble)
          {
            fe.integrate(EvaluationFlags::gradients);
            fe.distribute_local_to_global(dst);
          }
      }
    };

    template <int dim>
    struct CrossEnergy
    {
      static constexpr unsigned int n_q_points = 1u << dim;
      Cell<dim> cell;
      const double *values;
      double *energy;
      DEAL_II_HOST_DEVICE void operator()(const typename MF<dim>::Data *data,
        const Portable::DeviceVector<double> &src, Portable::DeviceVector<double> &) const
      {
        FE<dim> fe(data);
        fe.read_dof_values(src);
        fe.evaluate(EvaluationFlags::gradients);
        const unsigned int i = cell.index(data);
        const double mu = cell.cell_mu ? cell.cell_mu[i] : cell.mu;
        const double lambda = cell.cell_lambda ? cell.cell_lambda[i] : cell.lambda;
        data->for_each_quad_point([&](const int q) {
          const auto adjoint = fe.get_symmetric_gradient(q);
          SymmetricTensor<2,dim> strain;
          unsigned int component = 0;
          for (unsigned int a = 0; a < dim; ++a)
            for (unsigned int b = a; b < dim; ++b)
              strain[a][b] = values[(i*(1u << dim)+q)*(dim*(dim+1)/2)+component++];
          const double e = 2.*mu*scalar_product(strain,adjoint) +
                           lambda*trace(strain)*trace(adjoint);
          Kokkos::atomic_add(&energy[i], e*data->precomputed_data[0].JxW(q, data->cell_index));
        });
      }
    };

    template <int dim>
    struct Energy
    {
      static constexpr unsigned int n_q_points = 1u << dim;
      Cell<dim> cell;
      double *energy;
      DEAL_II_HOST_DEVICE void operator()(const typename MF<dim>::Data *data,
        const Portable::DeviceVector<double> &src, Portable::DeviceVector<double> &) const
      {
        FE<dim> fe(data);
        fe.read_dof_values(src);
        fe.evaluate(EvaluationFlags::gradients);
        const unsigned int i = cell.index(data);
        const double mu = cell.cell_mu ? cell.cell_mu[i] : cell.mu;
        const double lambda = cell.cell_lambda ? cell.cell_lambda[i] : cell.lambda;
        data->for_each_quad_point([&](const int q) {
          const auto strain = fe.get_symmetric_gradient(q);
          const double e = 2.*mu*scalar_product(strain,strain) +
                           lambda*trace(strain)*trace(strain);
          Kokkos::atomic_add(&energy[i], e*data->precomputed_data[0].JxW(q, data->cell_index));
        });
      }
    };
  }

  template <int dim>
  struct PortableElasticityQ1<dim>::Impl
  {
    MF<dim> data;
    Field stiffness, energy, mu, lambda, saved_strains, samples, sample_weights, sample_mask;
    bool strains_saved = false;
    int stress_mode = 0;
    std::vector<double> cached_sample_mask;
    Cell<dim> cell;
    std::vector<unsigned int> active_to_portable;
    DeviceVector state, rhs, residual, scratch, correction, refinement;
    LinearAlgebra::distributed::Vector<double, MemorySpace::Host> host;
    DiagonalMatrix<DeviceVector> preconditioner;
    bool diagonal_ready = false;
    unsigned int iterations = 0;
    void vmult(DeviceVector &dst, const DeviceVector &src) const
    {
      dst = 0.;
      data.cell_loop(cell, src, dst);
      data.copy_constrained_values(src, dst);
    }
  };

  template <int dim>
  PortableElasticityQ1<dim>::PortableElasticityQ1(
    const DoFHandler<dim> &dofs, const AffineConstraints<double> &constraints,
    const double mu, const double lambda) : impl(std::make_unique<Impl>())
  {
    const Kokkos::Profiling::ScopedRegion profile_region("topd2.elasticity.setup");
    typename MF<dim>::AdditionalData options;
    // Opt in to ordered cell scatter for stress replay studies.
    if (const char *setting = std::getenv("TOPD2_ELASTICITY_COLORING"))
      {
        const std::string_view value(setting);
        if (value != "0" && value != "1")
          throw std::invalid_argument("TOPD2_ELASTICITY_COLORING must be 0 or 1");
        options.use_coloring = value == "1";
      }
    options.mapping_update_flags = update_values | update_gradients | update_quadrature_points;
    impl->data.reinit(MappingQ1<dim>(), dofs, constraints, QGauss<1>(2), options);
    const unsigned int n = dofs.get_triangulation().n_active_cells();
    impl->stiffness = Field("gmsh stiffness", n);
    impl->energy = Field("gmsh unit energy", n);
    impl->cell = {impl->stiffness.data(), mu, lambda};
    impl->active_to_portable.resize(n);
    std::vector<bool> seen(n, false);
    for (unsigned int color = 0; color < impl->data.get_colored_graph().size(); ++color)
      {
        const auto info = impl->data.get_data(color);
        const unsigned int offset = info.row_start / info.padding_length;
        for (unsigned int j = 0; j < impl->data.n_cells_per_color(color); ++j)
          {
            const auto active = impl->data.get_cell_iterator(color, j)->active_cell_index();
            if (active >= n || offset+j >= n || seen[active])
              throw std::logic_error("invalid portable cell ordering");
            seen[active] = true;
            impl->active_to_portable[active] = offset+j;
          }
      }
    for (const bool value : seen)
      if (!value) throw std::logic_error("missing portable cell");
    impl->data.initialize_dof_vector(impl->host);
    impl->data.initialize_dof_vector(impl->state);
    impl->data.initialize_dof_vector(impl->rhs);
    impl->data.initialize_dof_vector(impl->residual);
    impl->data.initialize_dof_vector(impl->scratch);
    impl->data.initialize_dof_vector(impl->correction);
    impl->data.initialize_dof_vector(impl->refinement);
  }

  template <int dim>
  PortableElasticityQ1<dim>::~PortableElasticityQ1() = default;

  template <int dim>
  void PortableElasticityQ1<dim>::set_stiffness(const std::vector<double> &values)
  {
    const Kokkos::Profiling::ScopedRegion profile_region("topd2.elasticity.coefficients");
    if (values.size() != impl->active_to_portable.size())
      throw std::invalid_argument("portable stiffness size mismatch");
    auto host = Kokkos::create_mirror_view(impl->stiffness);
    for (unsigned int i = 0; i < values.size(); ++i)
      host(impl->active_to_portable[i]) = values[i];
    Kokkos::deep_copy(impl->stiffness, host);
    impl->diagonal_ready = false;
  }

  template <int dim>
  void PortableElasticityQ1<dim>::set_constitutive_coefficients(
    const std::vector<double> &mu, const std::vector<double> &lambda)
  {
    const auto n = impl->active_to_portable.size();
    if (mu.size() != n || lambda.size() != n)
      throw std::invalid_argument("portable constitutive coefficient size mismatch");
    impl->mu = Field("elasticity cell mu", n);
    impl->lambda = Field("elasticity cell lambda", n);
    auto host_mu = Kokkos::create_mirror_view(impl->mu);
    auto host_lambda = Kokkos::create_mirror_view(impl->lambda);
    for (unsigned int i = 0; i < n; ++i)
      {
        if (!(std::isfinite(mu[i]) && mu[i] > 0.0 &&
              std::isfinite(lambda[i]) && 2.0*mu[i] + dim*lambda[i] > 0.0))
          throw std::invalid_argument("invalid portable constitutive coefficients");
        const auto j = impl->active_to_portable[i];
        host_mu(j) = mu[i];
        host_lambda(j) = lambda[i];
      }
    Kokkos::deep_copy(impl->mu, host_mu);
    Kokkos::deep_copy(impl->lambda, host_lambda);
    impl->cell.cell_mu = impl->mu.data();
    impl->cell.cell_lambda = impl->lambda.data();
    impl->diagonal_ready = false;
  }

  template <int dim>
  double PortableElasticityQ1<dim>::solve(const Vector<double> &rhs, Vector<double> &solution,
    const double tolerance, const unsigned int max_iterations, const bool jacobi,
    const bool copy_solution)
  {
    return solve_internal(rhs, solution, tolerance, max_iterations, jacobi, copy_solution, false);
  }

  template <int dim>
  double PortableElasticityQ1<dim>::solve_saved_rhs(
    const double tolerance, const unsigned int max_iterations, const bool jacobi)
  {
    Vector<double> unused;
    return solve_internal(unused, unused, tolerance, max_iterations, jacobi, false, true);
  }

  template <int dim>
  double PortableElasticityQ1<dim>::solve_internal(const Vector<double> &rhs, Vector<double> &solution,
    const double tolerance, const unsigned int max_iterations, const bool jacobi,
    const bool copy_solution, const bool device_rhs)
  {
    const Kokkos::Profiling::ScopedRegion profile_region("topd2.elasticity.solve");
    auto &p = *impl;
    p.iterations = 0;
    if (!device_rhs)
      {
        for (unsigned int i = 0; i < rhs.size(); ++i) p.host.local_element(i) = rhs(i);
        p.rhs.import_elements(p.host, VectorOperation::insert);
      }
    if (jacobi && !p.diagonal_ready)
      {
        auto &inverse = p.preconditioner.get_vector();
        p.data.initialize_dof_vector(inverse);
        MatrixFreeTools::compute_diagonal<dim, 1, 2, dim, double>(
          p.data, inverse, Diagonal<dim>{p.cell}, EvaluationFlags::gradients, EvaluationFlags::gradients);
        double *entries = inverse.get_values();
        Kokkos::parallel_for("gmsh invert diagonal", inverse.locally_owned_size(),
          KOKKOS_LAMBDA(const int i) { entries[i] = 1./entries[i]; });
        p.diagonal_ready = true;
      }
    p.state = 0.;
    p.refinement = 0.;
    const double norm = p.rhs.l2_norm();
    if (norm == 0.) { solution = 0.; return 0.; }
    double relative = 1.;
    for (unsigned int attempt = 0; attempt < 4; ++attempt)
      {
        const double target = attempt == 0 ? tolerance*norm : 1e-3*p.residual.l2_norm();
        if (attempt) { p.residual *= -1.; p.correction = 0.; }
        SolverControl control(max_iterations, target);
        SolverCG<DeviceVector> cg(control);
        DeviceVector &x = attempt ? p.correction : p.state;
        const DeviceVector &b = attempt ? p.residual : p.rhs;
        if (jacobi) cg.solve(p, x, b, p.preconditioner);
        else cg.solve(p, x, b, PreconditionIdentity());
        p.iterations += control.last_step();
        if (attempt) p.refinement += p.correction;
        p.vmult(p.residual, p.state);
        if (attempt) { p.vmult(p.scratch, p.refinement); p.residual += p.scratch; }
        p.residual -= p.rhs;
        relative = p.residual.l2_norm()/norm;
        if (relative <= tolerance || !std::isfinite(relative)) break;
      }
    if (!std::isfinite(relative) || relative > tolerance)
      throw std::runtime_error("portable Gmsh elasticity true residual gate failed");
    p.state += p.refinement;
    if (copy_solution)
      {
        p.host.import_elements(p.state, VectorOperation::insert);
        for (unsigned int i = 0; i < solution.size(); ++i) solution(i) = p.host.local_element(i);
      }
    return relative;
  }

  template <int dim>
  void PortableElasticityQ1<dim>::save_state_strains()
  {
    const Kokkos::Profiling::ScopedRegion region("topd2.elasticity.save_strains");
    auto &p = *impl;
    if (!p.saved_strains.extent(0))
      p.saved_strains = Field("saved strains", p.active_to_portable.size() *
        (1u << dim) * (dim*(dim+1)/2));
    p.data.cell_loop(Strains<dim>{p.cell, p.saved_strains.data()}, p.state, p.scratch);
    p.strains_saved = true;
  }

  template <int dim>
  std::vector<double> PortableElasticityQ1<dim>::cross_energies() const
  {
    const Kokkos::Profiling::ScopedRegion region("topd2.elasticity.cross_energy");
    auto &p = *impl;
    if (!p.strains_saved) throw std::logic_error("state strains have not been saved");
    Kokkos::deep_copy(p.energy, 0.);
    p.data.cell_loop(CrossEnergy<dim>{p.cell, p.saved_strains.data(), p.energy.data()},
                     p.state, p.scratch);
    const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), p.energy);
    std::vector<double> result(p.active_to_portable.size());
    for (unsigned int i = 0; i < result.size(); ++i) result[i] = host(p.active_to_portable[i]);
    return result;
  }

  template <int dim>
  typename PortableElasticityQ1<dim>::StressKS
  PortableElasticityQ1<dim>::stress_ks(const std::vector<double> &mask,
                                         const double parameter, const int mode)
  {
    const Kokkos::Profiling::ScopedRegion region("topd2.elasticity.stress_ks");
    auto &p = *impl;
    constexpr unsigned int nq = 1u << dim;
    const auto n = p.active_to_portable.size();
    if (!p.strains_saved || mask.size() != n*nq || !(parameter > 0.) ||
        mode < 0 || mode > (dim == 3 ? 2 : 0))
      throw std::invalid_argument("invalid von Mises KS inputs");
    if (!p.samples.extent(0))
      {
        p.samples = Field("stress samples", n*nq);
        p.sample_weights = Field("stress weights", n*nq);
        p.sample_mask = Field("stress mask", n*nq);
      }
    p.stress_mode = mode;
    if (mask != p.cached_sample_mask)
      {
        auto host = Kokkos::create_mirror_view(p.sample_mask);
        unsigned int count = 0;
        for (unsigned int i = 0; i < n; ++i)
          for (unsigned int q = 0; q < nq; ++q)
            {
              const double m = mask[i*nq+q];
              if (m != 0. && m != 1.) throw std::invalid_argument("invalid stress mask");
              host(p.active_to_portable[i]*nq+q) = m;
              count += m != 0.;
            }
        if (!count) throw std::invalid_argument("empty stress mask");
        Kokkos::deep_copy(p.sample_mask, host);
        p.cached_sample_mask = mask;
      }
    p.data.cell_loop(VonMises<dim>{p.cell, p.saved_strains.data(), p.samples.data(), nullptr, false, mode},
                     p.state, p.scratch);
    const auto samples = p.samples;
    const auto active = p.sample_mask;
    const auto weights = p.sample_weights;
    double maximum = 0.;
    Kokkos::parallel_reduce("von Mises maximum", n*nq,
      KOKKOS_LAMBDA(const int i, double &v) {
        if (active(i) && samples(i) > v) v = samples(i);
      }, Kokkos::Max<double>(maximum));
    double sum = 0.;
    Kokkos::parallel_reduce("von Mises KS sum", n*nq,
      KOKKOS_LAMBDA(const int i, double &v) {
        if (active(i)) v += exp(parameter*(samples(i)-maximum));
      }, sum);
    Kokkos::parallel_for("von Mises KS weights", n*nq, KOKKOS_LAMBDA(const int i) {
      weights(i) = active(i) ? exp(parameter*(samples(i)-maximum))/sum : 0.;
    });
    // Direct material partial is weighted stress divided by modulus.
    const auto energy_view = p.energy;
    Kokkos::parallel_for("von Mises weighted cell values", n, KOKKOS_LAMBDA(const int i) {
      double value = 0.;
      for (unsigned int q = 0; q < nq; ++q)
        value += weights(i*nq+q)*samples(i*nq+q);
      energy_view(i) = value;
    });
    const auto energy = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), p.energy);
    StressKS result{maximum, maximum+std::log(sum)/parameter, std::vector<double>(n)};
    for (unsigned int i = 0; i < n; ++i) result.weighted_cell_values[i] = energy(p.active_to_portable[i]);
    return result;
  }

  template <int dim>
  void PortableElasticityQ1<dim>::assemble_saved_stress_rhs()
  {
    auto &p = *impl;
    if (!p.strains_saved || !p.sample_weights.extent(0))
      throw std::logic_error("missing stress weights");
    p.rhs = 0.;
    p.data.cell_loop(VonMises<dim>{p.cell, p.saved_strains.data(), nullptr,
                                  p.sample_weights.data(), true, p.stress_mode}, p.state, p.rhs);
  }

  template <int dim>
  double PortableElasticityQ1<dim>::state_work() const
  {
    return impl->rhs * impl->state;
  }

  template <int dim>
  unsigned int PortableElasticityQ1<dim>::last_iterations() const
  {
    return impl->iterations;
  }

  template <int dim>
  std::vector<double> PortableElasticityQ1<dim>::unit_energies() const
  {
    const Kokkos::Profiling::ScopedRegion profile_region("topd2.elasticity.energy");
    auto &p = *impl;
    Kokkos::deep_copy(p.energy, 0.);
    p.data.cell_loop(Energy<dim>{p.cell, p.energy.data()}, p.state, p.scratch);
    const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), p.energy);
    std::vector<double> result(p.active_to_portable.size());
    for (unsigned int i = 0; i < result.size(); ++i) result[i] = host(p.active_to_portable[i]);
    return result;
  }

  template class PortableElasticityQ1<2>;
  template class PortableElasticityQ1<3>;
}
