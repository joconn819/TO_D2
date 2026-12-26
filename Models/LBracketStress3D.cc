#include "LBracketStress3D.hpp"
#include "PortableElasticityGmsh.hpp"
#include "../Responses/ElasticityStress.hpp"
#include "../Responses/PrincipalStress.hpp"
#include "../Solvers/LinearSolver.hpp"

#include <deal.II/base/function_lib.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace topd2
{
  struct LBracketStress3DEvaluator::Impl
  {
    dealii::Triangulation<3> mesh;
    dealii::FESystem<3> element{dealii::FE_Q<3>(1), 3};
    dealii::DoFHandler<3> dofs{mesh};
    dealii::AffineConstraints<double> constraints;
    std::vector<unsigned int> index;
    std::unique_ptr<PortableElasticityQ1<3>> portable;
    double solver_tolerance;
    unsigned int solver_max_iterations;
    static constexpr double nu = .25, mu = 1/(2*(1+nu));
    static constexpr double lambda = nu/((1+nu)*(1-2*nu));

    Impl(const unsigned int n, const unsigned int nz, const bool portable_matrix_free,
         const double tolerance, const unsigned int max_iterations)
      : solver_tolerance(tolerance), solver_max_iterations(max_iterations)
    {
      if (!std::isfinite(tolerance) || tolerance <= 0 || tolerance >= 1 || max_iterations == 0)
        throw std::invalid_argument("invalid 3D bracket solver controls");
      using namespace dealii;
      if (n < 20 || n > 100 || n % 20 || nz == 0 || nz > 10000 ||
          static_cast<unsigned long long>(n) * n * nz > 21600)
        throw std::invalid_argument("invalid 3D L-bracket grid");
      Triangulation<3> box;
      GridGenerator::subdivided_hyper_rectangle(
        box, std::vector<unsigned int>{n, n, nz}, Point<3>(0, 0, 0),
        Point<3>(1, 1, .2));
      std::set<Triangulation<3>::active_cell_iterator> removed;
      for (const auto &cell : box.active_cell_iterators())
        if (cell->center()[0] > .4 && cell->center()[1] > .4)
          removed.insert(cell);
      GridGenerator::create_triangulation_with_removed_cells(box, removed, mesh);
      for (const auto &cell : mesh.active_cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              const auto c = face->center();
              if (std::abs(c[1] - 1) < 1e-10)
                face->set_boundary_id(1);
              else if (std::abs(c[1] - .4) < 1e-10 && c[0] > .95)
                face->set_boundary_id(2);
            }

      dofs.distribute_dofs(element);
      DoFTools::make_hanging_node_constraints(dofs, constraints);
      VectorTools::interpolate_boundary_values(
        dofs, 1, Functions::ZeroFunction<3>(3), constraints);
      constraints.close();
      std::vector<std::pair<unsigned int, unsigned int>> order;
      // Sort physical cell coordinates independently of deal.II's cell order.
      for (const auto &cell : dofs.active_cell_iterators())
        {
          const auto c = cell->center();
          const unsigned int i = std::min(n-1, unsigned(c[0]*n));
          const unsigned int j = std::min(n-1, unsigned(c[1]*n));
          const unsigned int k = std::min(nz-1, unsigned(c[2]*nz/.2));
          order.emplace_back((k*n+j)*n+i, cell->active_cell_index());
        }
      std::sort(order.begin(), order.end());
      index.resize(mesh.n_active_cells());
      for (unsigned int i = 0; i < order.size(); ++i)
        index[order[i].second] = i;
      if (portable_matrix_free)
        portable = std::make_unique<PortableElasticityQ1<3>>(
          dofs, constraints, mu, lambda);
    }
  };

  LBracketStress3DEvaluator::LBracketStress3DEvaluator(
    const unsigned int n, const unsigned int nz, const bool portable,
    const double tolerance, const unsigned int max_iterations)
    : impl(std::make_unique<Impl>(n, nz, portable, tolerance, max_iterations))
  {}

  LBracketStress3DEvaluator::~LBracketStress3DEvaluator() = default;

  LBracketStress3DResult evaluate_l_bracket_stress_3d(
    const unsigned int n, const unsigned int nz,
    const std::vector<double> &density, const double ks_parameter,
    const bool portable_matrix_free, const LBracketStressMeasure measure)
  {
    return LBracketStress3DEvaluator(n, nz, portable_matrix_free)
      .evaluate(density, ks_parameter, measure);
  }

  LBracketStress3DResult LBracketStress3DEvaluator::evaluate(
    const std::vector<double> &density, const double ks_parameter,
    const LBracketStressMeasure measure, const LBracketDisplacement3D *displacement_spec,
    const std::array<double, 3> &primary_resultant)
  {
    double primary_norm = 0.;
    for (const double component : primary_resultant)
      {
        if (!std::isfinite(component))
          throw std::invalid_argument("invalid primary bracket resultant");
        primary_norm += component * component;
      }
    if (!(primary_norm > 0.) || !std::isfinite(primary_norm))
      throw std::invalid_argument("invalid primary bracket resultant");
    using namespace dealii;
    auto &dofs = impl->dofs;
    const auto &element = impl->element;
    const auto &constraints = impl->constraints;
    const auto &index = impl->index;
    auto &portable = impl->portable;
    constexpr double mu = Impl::mu, lambda = Impl::lambda;
    if (density.size() != index.size() ||
        !(std::isfinite(ks_parameter) && ks_parameter > 0) ||
        (measure != LBracketStressMeasure::von_mises &&
         measure != LBracketStressMeasure::maximum_principal &&
         measure != LBracketStressMeasure::minimum_principal))
      throw std::invalid_argument("invalid 3D L-bracket grid or KS parameter");
    for (const double r : density)
      if (!(std::isfinite(r) && r > 0 && r <= 1))
        throw std::invalid_argument("invalid 3D L-bracket density");

    DynamicSparsityPattern dynamic(dofs.n_dofs());
    SparsityPattern pattern;
    SparseMatrix<double> matrix;
    if (!portable)
      {
        DoFTools::make_sparsity_pattern(dofs, dynamic, constraints, false);
        pattern.copy_from(dynamic);
        matrix.reinit(pattern);
      }
    Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs()),
                   residual(dofs.n_dofs()), adjoint_rhs(dofs.n_dofs()),
                   adjoint(dofs.n_dofs());
    const QGauss<3> quadrature(2);
    const QGauss<2> face_quadrature(2);
    FEValues<3> fe(element, quadrature, update_gradients |
                  update_JxW_values | update_quadrature_points);
    FEFaceValues<3> face_fe(element, face_quadrature, update_values |
                            update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const unsigned int nd = element.n_dofs_per_cell();
    FullMatrix<double> local(nd, nd);
    Vector<double> load(nd);
    std::vector<types::global_dof_index> indices(nd);

    LBracketStress3DResult result;
    // Principal stresses can have either sign. Store the signed maximum
    // in the same convention used by the log-sum-exp reduction.
    result.sampled_extreme_stress = -std::numeric_limits<double>::infinity();
    result.centers.resize(index.size());
    result.dofs = dofs.n_dofs();
    if (portable)
      {
        std::vector<double> stiffness(index.size());
        for (unsigned int active = 0; active < index.size(); ++active)
          {
            const double r = density[index[active]];
            stiffness[active] = .001 + .999*r*r*r;
          }
        portable->set_stiffness(stiffness);
      }
    double load_area = 0;
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const unsigned int c = index[cell->active_cell_index()];
        const auto center = cell->center();
        result.centers[c] = {{center[0], center[1], center[2]}};
        const double r = density[c], modulus = .001 + .999*r*r*r;
        result.volume_fraction += r / index.size();
        local = 0.;
        load = 0.;
        fe.reinit(cell);
        if (!portable)
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          for (unsigned int i = 0; i < nd; ++i)
            for (unsigned int j = 0; j < nd; ++j)
              {
                const auto a = fe[displacement].symmetric_gradient(i, q);
                const auto b = fe[displacement].symmetric_gradient(j, q);
                local(i,j) += modulus * (2*mu*scalar_product(a,b) +
                                          lambda*trace(a)*trace(b))*fe.JxW(q);
              }
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() == 2)
            {
              face_fe.reinit(cell, face);
              for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                {
                  load_area += face_fe.JxW(q);
                  for (unsigned int i = 0; i < nd; ++i)
                    for (unsigned int d = 0; d < 3; ++d)
                      load(i) += 100 * primary_resultant[d] *
                                 face_fe[displacement].value(i,q)[d] * face_fe.JxW(q);
                }
            }
        cell->get_dof_indices(indices);
        if (portable)
          constraints.distribute_local_to_global(load, indices, rhs);
        else
          constraints.distribute_local_to_global(local, load, indices, matrix, rhs);
      }
    if (std::abs(load_area - .01) > 1e-12)
      throw std::runtime_error("3D L-bracket load area mismatch");
    // Preserve the signed vertical value for the original downward pilot.
    result.load_resultant = primary_resultant[0] == 0. && primary_resultant[2] == 0. ?
      primary_resultant[1] * 100 * load_area : std::sqrt(primary_norm) * 100 * load_area;
    const bool device_stress = static_cast<bool>(portable);
    const int stress_mode = measure == LBracketStressMeasure::von_mises ? 0 :
      (measure == LBracketStressMeasure::maximum_principal ? 1 : 2);
    if (portable)
      result.relative_residual = portable->solve(rhs, solution, impl->solver_tolerance,
        impl->solver_max_iterations, true, !device_stress);
    else
      result.relative_residual = solve_linear_system(matrix, rhs, solution,
        LinearSolverType::sparse_direct, LinearSolverOptions{}).relative_residual;
    result.compliance = portable ? portable->state_work() : rhs * solution;
    if (!device_stress) constraints.distribute(solution);
    const auto portable_energy = portable ? portable->unit_energies() :
      std::vector<double>();

    std::vector<double> device_mask, device_weighted;
    if (device_stress) device_mask.assign(index.size()*8, 0.);
    if (device_stress)
      {
        portable->save_state_strains();

      }
    struct Sample
    {
      unsigned int cell;
      unsigned int quadrature;
      double value;
      SymmetricTensor<2,3> strain_gradient;
    };
    std::vector<Sample> samples;
    result.sampled_extreme_stress = -std::numeric_limits<double>::infinity();
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const unsigned int c = index[cell->active_cell_index()];
        const double r = density[c], modulus = .001 + .999*r*r*r;
        cell->get_dof_indices(indices);
        fe.reinit(cell);
        for (unsigned int q = 0; q < quadrature.size(); ++q)
          {
            const auto p = fe.quadrature_point(q);
            if (p[1] >= .9 || std::hypot(p[0]-.4,p[1]-.4) < .1 ||
                std::hypot(p[0]-.975,p[1]-.4) < .1)
              continue;
            if (device_stress)
              {
                device_mask[cell->active_cell_index()*8+q] = 1.;
                continue;
              }
            double value = 0;
            SymmetricTensor<2,3> gradient;
            if (!device_stress)
              {
                SymmetricTensor<2,3> strain;
                for (unsigned int i = 0; i < nd; ++i)
                  strain += solution(indices[i]) *
                                fe[displacement].symmetric_gradient(i,q);
                SymmetricTensor<2,3> stress = 2*mu*modulus*strain;
                const double pressure = lambda*modulus*trace(strain);
                for (unsigned int a = 0; a < 3; ++a)
                  stress[a][a] += pressure;
                if (measure == LBracketStressMeasure::von_mises)
                  {
                    const auto dev = dealii::deviator(stress);
                    value = std::sqrt(1.5*scalar_product(dev,dev));
                    if (value > 0)
                      gradient = (3*mu*modulus/value)*dev;
                  }
                else
                  {
                    const auto principal = evaluate_principal_stress(
                      {{stress[0][0],stress[1][1],stress[2][2],
                        stress[0][1],stress[1][2],stress[0][2]}},
                      measure == LBracketStressMeasure::maximum_principal ?
                        PrincipalStress::maximum : PrincipalStress::minimum);
                    value = principal.value;
                    const auto &p = principal.projector;
                    SymmetricTensor<2,3> projector;
                    projector[0][0]=p[0]; projector[1][1]=p[1]; projector[2][2]=p[2];
                    projector[0][1]=p[3]; projector[1][2]=p[4]; projector[0][2]=p[5];
                    gradient = (2*mu*modulus)*projector;
                    const double diagonal = lambda*modulus*trace(projector);
                    for (unsigned int a = 0; a < 3; ++a) gradient[a][a] += diagonal;
                    // A minimum-principal lower bound uses a maximum of the
                    // negated samples for the KS aggregation.
                    if (measure == LBracketStressMeasure::minimum_principal)
                      {
                        value = -value;
                        gradient *= -1.;
                      }
                  }
              }
            samples.push_back({c, q, value, gradient});
            result.sampled_extreme_stress =
              std::max(result.sampled_extreme_stress, value);
          }
      }
    std::vector<double> weights;
    if (device_stress)
      {
        auto ks = portable->stress_ks(device_mask, ks_parameter, stress_mode);
        result.sampled_extreme_stress = ks.maximum;
        result.ks_stress = ks.value;
        result.sample_count = std::count(device_mask.begin(), device_mask.end(), 1.);
        device_weighted = std::move(ks.weighted_cell_values);
      }
    else
      {
      if (samples.empty())
        throw std::invalid_argument("empty 3D stress sampling region");
      result.sample_count = samples.size();
      double sum = 0;
      for (const auto &s : samples)
        sum += std::exp(ks_parameter*(s.value-result.sampled_extreme_stress));
      result.ks_stress = result.sampled_extreme_stress + std::log(sum)/ks_parameter;
      weights.resize(samples.size());
      for (unsigned int i = 0; i < samples.size(); ++i)
        weights[i] = std::exp(ks_parameter*(samples[i].value-result.sampled_extreme_stress))/sum;
      }
    // Accumulate response state partials in the original cell order.
    std::size_t sample_index = 0;
    if (device_stress)
      portable->assemble_saved_stress_rhs();
    else
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const unsigned int c = index[cell->active_cell_index()];
        cell->get_dof_indices(indices);
        fe.reinit(cell);
        load = 0.;
        while (sample_index < samples.size() && samples[sample_index].cell == c)
          {
            const auto &s = samples[sample_index];
            for (unsigned int i = 0; i < nd; ++i)
              load(i) += weights[sample_index] *
                scalar_product(s.strain_gradient,
                  fe[displacement].symmetric_gradient(i,s.quadrature));
            ++sample_index;
          }
        constraints.distribute_local_to_global(load, indices, adjoint_rhs);
      }
    if (portable)
      {
        if (device_stress)
          portable->solve_saved_rhs(impl->solver_tolerance, impl->solver_max_iterations, true);
        else
          {
            portable->save_state_strains();
            portable->solve(adjoint_rhs, adjoint, impl->solver_tolerance,
                            impl->solver_max_iterations, true, false);
          }
      }
    else
      solve_linear_system(matrix, adjoint_rhs, adjoint,
                          LinearSolverType::sparse_direct, LinearSolverOptions{});
    if (!portable) constraints.distribute(adjoint);
    const auto cross_energies = portable ? portable->cross_energies() : std::vector<double>();
    result.stress_density_gradient.assign(index.size(), 0.);
    result.compliance_density_gradient.assign(index.size(), 0.);
    for (const auto &cell : dofs.active_cell_iterators())
      {
        const unsigned int c = index[cell->active_cell_index()];
        const double r = density[c], derivative = 3*.999*r*r;
        double energy = 0, cross_energy = 0;
        if (portable)
          {
            energy = portable_energy[cell->active_cell_index()];
            cross_energy = cross_energies[cell->active_cell_index()];
          }
        else
          {
            cell->get_dof_indices(indices);
            fe.reinit(cell);
            for (unsigned int q = 0; q < quadrature.size(); ++q)
              {
                SymmetricTensor<2,3> strain, adjoint_strain;
                for (unsigned int i = 0; i < nd; ++i)
                  {
                    const auto shape = fe[displacement].symmetric_gradient(i,q);
                    strain += solution(indices[i])*shape;
                    adjoint_strain += adjoint(indices[i])*shape;
                  }
                energy += (2*mu*scalar_product(strain,strain) +
                           lambda*trace(strain)*trace(strain))*fe.JxW(q);
                cross_energy += (2*mu*scalar_product(strain,adjoint_strain) +
                  lambda*trace(strain)*trace(adjoint_strain))*fe.JxW(q);
              }
          }
        result.compliance_density_gradient[c] = -derivative*energy;
        result.stress_density_gradient[c] = -derivative*cross_energy;
      }
    if (device_stress)
      {
        for (const auto &cell : dofs.active_cell_iterators())
          {
            const unsigned int c = index[cell->active_cell_index()];
            const double r = density[c], modulus = .001 + .999*r*r*r;
            result.stress_density_gradient[c] += device_weighted[cell->active_cell_index()] *
              (3*.999*r*r)/modulus;
          }
      }
    else
    for (unsigned int s = 0; s < samples.size(); ++s)
      {
        const unsigned int c = samples[s].cell;
        const double r = density[c], modulus = .001 + .999*r*r*r;
        result.stress_density_gradient[c] +=
          weights[s]*samples[s].value/modulus*(3*.999*r*r);
      }
    if (measure == LBracketStressMeasure::minimum_principal)
      {
        result.ks_stress *= -1.;
        result.sampled_extreme_stress *= -1.;
        for (double &g : result.stress_density_gradient) g *= -1.;
      }
    if (displacement_spec)
      {
        const auto &spec = *displacement_spec;
        double load_norm = 0.;
        for (double v : spec.resultant)
          {
            if (!std::isfinite(v)) throw std::invalid_argument("invalid transverse resultant");
            load_norm += v*v;
          }
        if (!(load_norm > 0.) ||
            !std::all_of(spec.point.begin(), spec.point.end(), [](double v) { return std::isfinite(v); }))
          throw std::invalid_argument("invalid independent bracket load or point");
        Vector<double> secondary_rhs(dofs.n_dofs()), secondary(dofs.n_dofs()),
                       response_rhs(dofs.n_dofs()), response_adjoint(dofs.n_dofs());
        for (const auto &cell : dofs.active_cell_iterators())
          for (const auto &face : cell->face_iterators())
            if (face->at_boundary() && face->boundary_id() == 2)
              {
                face_fe.reinit(cell, face);
                load = 0.;
                for (unsigned int q = 0; q < face_quadrature.size(); ++q)
                  for (unsigned int i = 0; i < nd; ++i)
                    for (unsigned int d = 0; d < 3; ++d)
                      load(i) += spec.resultant[d]/load_area *
                        face_fe[displacement].value(i,q)[d]*face_fe.JxW(q);
                cell->get_dof_indices(indices);
                constraints.distribute_local_to_global(load, indices, secondary_rhs);
              }
        const MappingQ1<3> mapping;
        const auto located = GridTools::find_active_cell_around_point(
          mapping, dofs, Point<3>(spec.point[0], spec.point[1], spec.point[2]));
        FEValues<3> point_values(mapping, element, Quadrature<3>(located.second), update_values);
        point_values.reinit(located.first);
        located.first->get_dof_indices(indices);
        auto solve = [&](const Vector<double> &rhs, Vector<double> &state) {
          if (rhs.l2_norm() == 0.) { state = 0.; return 0.; }
          if (portable)
            return portable->solve(rhs, state, impl->solver_tolerance, impl->solver_max_iterations, true);
          return solve_linear_system(matrix, rhs, state, LinearSolverType::sparse_direct,
                                     LinearSolverOptions{}).relative_residual;
        };
        result.relative_residual = std::max(result.relative_residual, solve(secondary_rhs, secondary));
        constraints.distribute(secondary);
        std::array<double, 3> components{};
        for (unsigned int i = 0; i < nd; ++i)
          for (unsigned int d = 0; d < 3; ++d)
            components[d] += secondary(indices[i])*point_values[displacement].value(i,0)[d];
        result.displacement = std::sqrt(components[0]*components[0]+components[1]*components[1]+
                                        components[2]*components[2]);
        load = 0.;
        if (result.displacement > 0.)
          for (unsigned int i = 0; i < nd; ++i)
            for (unsigned int d = 0; d < 3; ++d)
              load(i) += components[d]/result.displacement *
                point_values[displacement].value(i,0)[d];
        constraints.distribute_local_to_global(load, indices, response_rhs);
        if (response_rhs.l2_norm() == 0.)
          {
            result.displacement_density_gradient.assign(index.size(), 0.);
            return result;
          }
        if (portable) portable->save_state_strains();
        result.relative_residual = std::max(result.relative_residual, solve(response_rhs, response_adjoint));
        constraints.distribute(response_adjoint);
        const auto cross = portable ? portable->cross_energies() : std::vector<double>();
        result.displacement_density_gradient.assign(index.size(), 0.);
        for (const auto &cell : dofs.active_cell_iterators())
          {
            const unsigned int c = index[cell->active_cell_index()];
            double contraction = 0.;
            if (portable)
              contraction = cross[cell->active_cell_index()];
            else
              {
                cell->get_dof_indices(indices);
                fe.reinit(cell);
                for (unsigned int q = 0; q < quadrature.size(); ++q)
                  {
                    SymmetricTensor<2,3> a, b;
                    for (unsigned int i = 0; i < nd; ++i)
                      {
                        const auto shape = fe[displacement].symmetric_gradient(i,q);
                        a += secondary(indices[i])*shape;
                        b += response_adjoint(indices[i])*shape;
                      }
                    contraction += (2*mu*scalar_product(a,b)+lambda*trace(a)*trace(b))*fe.JxW(q);
                  }
              }
            result.displacement_density_gradient[c] = -3*.999*density[c]*density[c]*contraction;
          }
      }
    return result;
  }
}
