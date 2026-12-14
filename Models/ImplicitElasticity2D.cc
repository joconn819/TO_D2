#include "ImplicitElasticity2D.hpp"

#include "ImplicitHeat2D.hpp"
#include "../Geometry/SampledLevelSet2D.hpp"

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/table.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_nothing.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/hp/fe_collection.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/non_matching/fe_values.h>
#include <deal.II/non_matching/mesh_classifier.h>
#include <deal.II/numerics/vector_tools.h>

#include <cmath>
#include <stdexcept>
#include <vector>

namespace topd2::models
{
  namespace
  {
    using namespace dealii;
    constexpr double cx = 0.08, cy = -0.06, a = 0.72, b = 0.48;
    constexpr double young = 1.0, nu = 0.3, penalty = 40.0;
    const FEValuesExtractors::Vector displacement(0);

    class EllipseLevelSet final : public Function<2>
    {
    public:
      double value(const Point<2> &p, const unsigned int = 0) const override
      { return std::hypot((p[0]-cx)/a,(p[1]-cy)/b)-1.0; }
    };

    Tensor<2,2> exact_gradient()
    {
      Tensor<2,2> g;
      g[0][0] = 0.03; g[0][1] = 0.02;
      g[1][0] = -0.01; g[1][1] = -0.025;
      return g;
    }

    Tensor<1,2> exact_value(const Point<2> &p)
    {
      const auto g = exact_gradient();
      Tensor<1,2> u;
      u[0] = 0.04 + g[0][0]*(p[0]-cx) + g[0][1]*(p[1]-cy);
      u[1] = -0.02 + g[1][0]*(p[0]-cx) + g[1][1]*(p[1]-cy);
      return u;
    }

    SymmetricTensor<2,2> stress(const SymmetricTensor<2,2> &eps)
    {
      const double mu = young/(2.0*(1.0+nu));
      const double lambda = young*nu/((1.0+nu)*(1.0-2.0*nu));
      return 2.0*mu*eps + lambda*trace(eps)*unit_symmetric_tensor<2>();
    }
  }

  ImplicitElasticityPatchResult2D solve_implicit_elasticity_patch_2d()
  {
    Triangulation<2> tria;
    constexpr unsigned int nx = 33, ny = 29;
    GridGenerator::subdivided_hyper_rectangle(
      tria,{nx-1,ny-1},Point<2>(-1.2,-1.1),Point<2>(1.2,1.1));
    FE_Q<2> level_fe(1);
    DoFHandler<2> level_dofs(tria);
    level_dofs.distribute_dofs(level_fe);
    Vector<double> phi(level_dofs.n_dofs());
    VectorTools::interpolate(level_dofs,EllipseLevelSet(),phi);
    NonMatching::MeshClassifier<2> classifier(level_dofs,phi);
    classifier.reclassify();

    hp::FECollection<2> elements(FESystem<2>(FE_Q<2>(1),2),
                                 FESystem<2>(FE_Nothing<2>(),2));
    DoFHandler<2> dofs(tria);
    for (const auto &cell : dofs.active_cell_iterators())
      if (classifier.location_to_level_set(cell)==NonMatching::LocationToLevelSet::outside)
        cell->set_active_fe_index(1);
    dofs.distribute_dofs(elements);
    ImplicitElasticityPatchResult2D out;
    out.degrees_of_freedom=dofs.n_dofs();
    DynamicSparsityPattern dsp(dofs.n_dofs());
    Table<2,DoFTools::Coupling> coupling(2,2);
    for (unsigned int c=0;c<2;++c)
      for (unsigned int d=0;d<2;++d) coupling[c][d]=DoFTools::always;
    Table<2,DoFTools::Coupling> face_coupling(2,2);
    for (unsigned int c=0;c<2;++c)
      for (unsigned int d=0;d<2;++d) face_coupling[c][d]=DoFTools::always;
    DoFTools::make_flux_sparsity_pattern(dofs,dsp,coupling,face_coupling);
    SparsityPattern sp; sp.copy_from(dsp);
    SparseMatrix<double> matrix(sp);
    Vector<double> rhs(dofs.n_dofs()), solution(dofs.n_dofs());
    const QGauss<1> q1(2);
    NonMatching::RegionUpdateFlags flags;
    flags.inside=update_values|update_gradients|update_JxW_values|update_quadrature_points;
    flags.surface=update_values|update_gradients|update_JxW_values|update_quadrature_points|update_normal_vectors;
    NonMatching::FEValues<2> nvalues(elements,q1,flags,classifier,level_dofs,phi);
    const unsigned int nd=elements[0].n_dofs_per_cell();
    FullMatrix<double> local(nd,nd); Vector<double> load(nd);
    std::vector<types::global_dof_index> indices(nd);
    for (const auto &cell:dofs.active_cell_iterators())
      if (cell->active_fe_index()==0)
        {
          local=0.; load=0.; nvalues.reinit(cell);
          const auto &inside=nvalues.get_inside_fe_values();
          if (inside)
            for (const unsigned int q:inside->quadrature_point_indices())
              for (const unsigned int i:inside->dof_indices())
                for (const unsigned int j:inside->dof_indices())
                  local(i,j)+=(2.0*(young/(2*(1+nu))) * scalar_product(
                    inside->operator[](displacement).symmetric_gradient(i,q),
                    inside->operator[](displacement).symmetric_gradient(j,q))+
                    (young*nu/((1+nu)*(1-2*nu))) *
                    trace(inside->operator[](displacement).symmetric_gradient(i,q))*
                    trace(inside->operator[](displacement).symmetric_gradient(j,q))) * inside->JxW(q);
          const auto &surface=nvalues.get_surface_fe_values();
          if (surface)
            for (const unsigned int q:surface->quadrature_point_indices())
              {
                const auto n=surface->normal_vector(q);
                const auto g=exact_value(surface->quadrature_point(q));
                for (const unsigned int i:surface->dof_indices())
                  {
                    const auto eps_i=surface->operator[](displacement).symmetric_gradient(i,q);
                    const Tensor<1,2> traction_i=stress(eps_i)*n;
                    load(i)+=(-traction_i* g + penalty/cell->diameter()*
                      (surface->operator[](displacement).value(i,q)*g))*surface->JxW(q);
                    for (const unsigned int j:surface->dof_indices())
                      {
                        const auto eps_j=surface->operator[](displacement).symmetric_gradient(j,q);
                        const Tensor<1,2> traction_j=stress(eps_j)*n;
                        local(i,j)+=(-traction_j*surface->operator[](displacement).value(i,q)-
                          traction_i*surface->operator[](displacement).value(j,q)+
                          penalty/cell->diameter()*(surface->operator[](displacement).value(i,q)*
                          surface->operator[](displacement).value(j,q)))*surface->JxW(q);
                      }
                  }
              }
          cell->get_dof_indices(indices); matrix.add(indices,local); rhs.add(indices,load);
        }
    SparseDirectUMFPACK solver; solver.initialize(matrix); solver.vmult(solution,rhs);

    Vector<double> residual(dofs.n_dofs()); matrix.vmult(residual,solution); residual-=rhs;
    out.relative_algebraic_residual=residual.linfty_norm()/std::max(1.0,rhs.linfty_norm());
    NonMatching::RegionUpdateFlags error_flags; error_flags.inside=update_values|update_JxW_values|update_quadrature_points;
    NonMatching::FEValues<2> error_values(elements,q1,error_flags,classifier,level_dofs,phi);
    double err2=0.;
    for (const auto &cell:dofs.active_cell_iterators()) if (cell->active_fe_index()==0)
      {
        error_values.reinit(cell); const auto &inside=error_values.get_inside_fe_values();
        if (inside) for (const unsigned int q:inside->quadrature_point_indices())
          { Tensor<1,2> u; cell->get_dof_indices(indices); for (const unsigned int i:inside->dof_indices())
              u+=solution[indices[i]]*inside->operator[](displacement).value(i,q);
            const auto d=u-exact_value(inside->quadrature_point(q)); err2+=d*d*inside->JxW(q); }
      }
    out.l2_displacement_error=std::sqrt(err2);

    // Compare integrated numerical traction with the exact constant-stress resultant.
    double tdiff2=0., texact2=0.; Tensor<1,2> resultant;
    for (const auto &cell:dofs.active_cell_iterators()) if (cell->active_fe_index()==0)
      {
        nvalues.reinit(cell); const auto &surface=nvalues.get_surface_fe_values(); if (!surface) continue;
        cell->get_dof_indices(indices);
        for (const unsigned int q:surface->quadrature_point_indices())
          {
            Tensor<2,2> grad; for (const unsigned int i:surface->dof_indices())
              grad+=solution[indices[i]]*surface->operator[](displacement).gradient(i,q);
            const auto sig=stress(symmetrize(grad)); const auto n=surface->normal_vector(q);
            const auto tn=sig*n; const auto te=stress(symmetrize(exact_gradient()))*n;
            const auto delta=tn-te; tdiff2+=delta*delta*surface->JxW(q); texact2+=te*te*surface->JxW(q);
            resultant+=tn*surface->JxW(q);
          }
      }
    out.relative_traction_error=std::sqrt(tdiff2/std::max(texact2,1e-30));
    out.relative_force_imbalance=resultant.norm()/std::sqrt(texact2);
    return out;
  }
}
