#include "Elasticity.hpp"
#include "DisplacementObjective3D.hpp"
#include "PortableElasticityGmsh.hpp"

#include "../Design/DensityFilter3D.hpp"
#include "../Responses/ElasticityStress.hpp"
#include "DesignMetrics.hpp"
#include "Material.hpp"
#include "../Optimizers/OptimizerUpdate.hpp"
#include "../Optimizers/ProjectedKKT.hpp"
#include "../Optimizers/SpectralVolumeStep.hpp"
#include "../Optimizers/QuasiNewtonVolumeStep.hpp"
#include "../Solvers/ElasticityMatrixFreeQ1.hpp"
#include "../Solvers/ElasticityGeometricMultigrid3D.hpp"

#include <Kokkos_Core.hpp>

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/vector_tools.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <queue>
#include <regex>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace topd2
{
  namespace
  {
    using namespace dealii;

    struct DensityElasticityEvaluation3D
    {
      unsigned int dofs = 0;
      double compliance = 0.0;
      double displacement = 0.0;
      double stress = 0.0;
      std::vector<double> sensitivities;
      std::vector<double> compliance_sensitivities;
      LinearSolveDiagnostics state_solve;
    };

    struct ClippedFacePatch3D
    {
      double y_min = 0.0;
      double y_max = 0.0;
      double z_min = 0.0;
      double z_max = 0.0;

      double area() const
      {
        return std::max(0.0, y_max - y_min) *
          std::max(0.0, z_max - z_min);
      }
    };

    template <typename CellIterator>
    ClippedFacePatch3D clipped_face_patch_3d(
      const CellIterator &cell,
      const double patch_y_min,
      const double patch_y_max,
      const double patch_z_min,
      const double patch_z_max)
    {
      double cell_y_min = std::numeric_limits<double>::max();
      double cell_y_max = std::numeric_limits<double>::lowest();
      double cell_z_min = std::numeric_limits<double>::max();
      double cell_z_max = std::numeric_limits<double>::lowest();
      for (unsigned int vertex = 0; vertex < GeometryInfo<3>::vertices_per_cell;
           ++vertex)
        {
          cell_y_min = std::min(cell_y_min, cell->vertex(vertex)[1]);
          cell_y_max = std::max(cell_y_max, cell->vertex(vertex)[1]);
          cell_z_min = std::min(cell_z_min, cell->vertex(vertex)[2]);
          cell_z_max = std::max(cell_z_max, cell->vertex(vertex)[2]);
        }
      return {std::max(cell_y_min, patch_y_min),
              std::min(cell_y_max, patch_y_max),
              std::max(cell_z_min, patch_z_min),
              std::min(cell_z_max, patch_z_max)};
    }

    template <typename CellIterator>
    double add_clipped_traction_3d(
      const FiniteElement<3> &finite_element,
      const CellIterator &cell,
      const ClippedFacePatch3D &intersection,
      const QGauss<2> &quadrature,
      const std::array<double, 3> &traction,
      Vector<double> &cell_rhs)
    {
      const double area = intersection.area();
      if (!(area > 0.0))
        return 0.0;

      double cell_y_min = std::numeric_limits<double>::max();
      double cell_y_max = std::numeric_limits<double>::lowest();
      double cell_z_min = std::numeric_limits<double>::max();
      double cell_z_max = std::numeric_limits<double>::lowest();
      for (unsigned int vertex = 0; vertex < GeometryInfo<3>::vertices_per_cell;
           ++vertex)
        {
          cell_y_min = std::min(cell_y_min, cell->vertex(vertex)[1]);
          cell_y_max = std::max(cell_y_max, cell->vertex(vertex)[1]);
          cell_z_min = std::min(cell_z_min, cell->vertex(vertex)[2]);
          cell_z_max = std::max(cell_z_max, cell->vertex(vertex)[2]);
        }
      const double cell_y_extent = cell_y_max - cell_y_min;
      const double cell_z_extent = cell_z_max - cell_z_min;
      if (!(cell_y_extent > 0.0 && cell_z_extent > 0.0))
        throw std::logic_error("3D load face has degenerate transverse extent");

      for (unsigned int q = 0; q < quadrature.size(); ++q)
        {
          const Point<2> &quadrature_point = quadrature.point(q);
          const double y = intersection.y_min +
            (intersection.y_max - intersection.y_min) * quadrature_point[0];
          const double z = intersection.z_min +
            (intersection.z_max - intersection.z_min) * quadrature_point[1];
          const Point<3> unit_point(
            1.0, (y - cell_y_min) / cell_y_extent,
            (z - cell_z_min) / cell_z_extent);
          const double weight = area * quadrature.weight(q);
          for (unsigned int i = 0; i < cell_rhs.size(); ++i)
            for (unsigned int c = 0; c < 3; ++c)
              cell_rhs(i) += traction[c] *
                finite_element.shape_value_component(i, unit_point, c) * weight;
        }
      return area;
    }

    class ElasticityMatrixFreeOperator3D
    {
    public:
      ElasticityMatrixFreeOperator3D(
        const DoFHandler<3> &dof_handler,
        const AffineConstraints<double> &constraints,
        const QGauss<3> &quadrature,
        const std::vector<double> &cell_young_modulus,
        const double poisson_ratio)
        : dof_handler_(dof_handler)
        , constraints_(constraints)
        , quadrature_(quadrature)
        , cell_young_modulus_(cell_young_modulus)
        , lambda_unit_(poisson_ratio /
                       ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio)))
        , mu_unit_(1.0 / (2.0 * (1.0 + poisson_ratio)))
        , diagonal_(dof_handler.n_dofs())
      {
        if (cell_young_modulus_.size() !=
            dof_handler_.get_triangulation().n_active_cells())
          throw std::invalid_argument(
            "3D elasticity modulus field does not match mesh");
        if (dof_handler_.get_fe().degree == 1 && quadrature_.size() == 8)
          {
            q1_ = std::make_unique<ElasticityMatrixFreeQ1<3>>(
              dof_handler_, constraints_, quadrature_, cell_young_modulus_, poisson_ratio);
            diagonal_ = q1_->diagonal();
            return;
          }
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            {
              if (constraints_.is_inhomogeneously_constrained(i) ||
                  !constraints_.get_constraint_entries(i)->empty())
                throw std::invalid_argument(
                  "3D matrix-free elasticity supports homogeneous Dirichlet constraints only");
              diagonal_[i] = 1.0;
            }

        FEValues<3> fe_values(dof_handler_.get_fe(),
                              quadrature_,
                              update_gradients | update_JxW_values);
        const FEValuesExtractors::Vector displacement(0);
        std::vector<types::global_dof_index> dof_indices(
          dof_handler_.get_fe().n_dofs_per_cell());
        for (const auto &cell : dof_handler_.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            const double young = cell_young_modulus_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              if (!constraints_.is_constrained(dof_indices[i]))
                for (const unsigned int q : fe_values.quadrature_point_indices())
                  {
                    const auto strain =
                      fe_values[displacement].symmetric_gradient(i, q);
                    diagonal_[dof_indices[i]] += young *
                      (2.0 * mu_unit_ * scalar_product(strain, strain) +
                       lambda_unit_ * trace(strain) * trace(strain)) *
                      fe_values.JxW(q);
                  }
          }
      }

      void vmult(Vector<double> &destination,
                 const Vector<double> &source) const
      {
        if (q1_)
          {
            q1_->vmult(destination, source);
            return;
          }
        if (destination.size() != dof_handler_.n_dofs() ||
            source.size() != dof_handler_.n_dofs())
          throw std::invalid_argument(
            "3D matrix-free elasticity vector size mismatch");
        destination = 0.0;
        FEValues<3> fe_values(dof_handler_.get_fe(),
                              quadrature_,
                              update_gradients | update_JxW_values);
        const FEValuesExtractors::Vector displacement(0);
        const unsigned int dofs_per_cell =
          dof_handler_.get_fe().n_dofs_per_cell();
        Vector<double> local_source(dofs_per_cell);
        Vector<double> local_destination(dofs_per_cell);
        std::vector<types::global_dof_index> dof_indices(dofs_per_cell);
        for (const auto &cell : dof_handler_.active_cell_iterators())
          {
            fe_values.reinit(cell);
            cell->get_dof_indices(dof_indices);
            const double young = cell_young_modulus_[cell->active_cell_index()];
            for (const unsigned int i : fe_values.dof_indices())
              local_source[i] = constraints_.is_constrained(dof_indices[i]) ?
                0.0 : source[dof_indices[i]];
            local_destination = 0.0;
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                SymmetricTensor<2, 3> strain;
                for (const unsigned int j : fe_values.dof_indices())
                  strain += local_source[j] *
                    fe_values[displacement].symmetric_gradient(j, q);
                for (const unsigned int i : fe_values.dof_indices())
                  {
                    const auto test_strain =
                      fe_values[displacement].symmetric_gradient(i, q);
                    local_destination[i] += young *
                      (2.0 * mu_unit_ * scalar_product(test_strain, strain) +
                       lambda_unit_ * trace(test_strain) * trace(strain)) *
                      fe_values.JxW(q);
                  }
              }
            for (const unsigned int i : fe_values.dof_indices())
              if (!constraints_.is_constrained(dof_indices[i]))
                destination[dof_indices[i]] += local_destination[i];
          }
        for (types::global_dof_index i = 0; i < dof_handler_.n_dofs(); ++i)
          if (constraints_.is_constrained(i))
            destination[i] = source[i];
      }

      const Vector<double> &diagonal() const
      {
        return diagonal_;
      }

    private:
      const DoFHandler<3> &dof_handler_;
      const AffineConstraints<double> &constraints_;
      const QGauss<3> &quadrature_;
      const std::vector<double> &cell_young_modulus_;
      double lambda_unit_;
      double mu_unit_;
      Vector<double> diagonal_;
      std::unique_ptr<ElasticityMatrixFreeQ1<3>> q1_;
    };

    DensityElasticityEvaluation3D evaluate_cantilever_3d(
      const unsigned int nx,
      const unsigned int ny,
      const unsigned int nz,
      const double young_modulus,
      const double poisson_ratio,
      const double vertical_traction,
      const double penalty,
      const double void_fraction,
      const std::vector<double> &density,
      const LinearSolverType solver,
      const LinearSolverOptions &solver_options,
      const LinearOperatorRepresentation operator_representation,
      const MaterialInterpolation material_interpolation =
        MaterialInterpolation::simp,
      const double ramp_parameter = 3.0,
      const ElasticityLoadPatch3D &load_patch = {},
      const unsigned int polynomial_degree = 1,
      const std::vector<double> &material_scales = {},
      const std::vector<double> &poisson_ratios = {},
      const ElasticityBodyForceGrid3D *body_force = nullptr,
      const DisplacementObjective3D *objective = nullptr,
      const DomainGeometry3D &domain = {},
      const std::array<double, 3> *traction_vector = nullptr,
      const StressConstraint3D *stress_constraint = nullptr)
    {
      using namespace dealii;
      const std::size_t n_cells = static_cast<std::size_t>(nx) * ny * nz;
      const auto material_scale = [&material_scales](const std::size_t index) {
        return material_scales.empty() ? 1.0 : material_scales[index];
      };
      if (!material_scales.empty() &&
          (material_scales.size() != n_cells ||
           std::any_of(material_scales.begin(), material_scales.end(),
             [](const double value) { return !std::isfinite(value) || value <= 0.0; })))
        throw std::invalid_argument("invalid 3D elasticity material map");
      if (!poisson_ratios.empty() &&
          (poisson_ratios.size() != n_cells ||
           std::any_of(poisson_ratios.begin(), poisson_ratios.end(), [](double nu) {
             return !std::isfinite(nu) || nu <= -1.0 || nu >= 0.5;
           })))
        throw std::invalid_argument("invalid 3D regional Poisson ratios");
      const bool variable_poisson = !poisson_ratios.empty() &&
        std::any_of(poisson_ratios.begin(), poisson_ratios.end(),
          [poisson_ratio](double nu) { return nu != poisson_ratio; });
      if (variable_poisson &&
          operator_representation != LinearOperatorRepresentation::assembled &&
          operator_representation != LinearOperatorRepresentation::matrix_free_portable)
        throw std::invalid_argument("variable 3D Poisson ratios require assembled or portable elasticity");
      if (nx == 0 || ny == 0 || nz == 0 || density.size() != n_cells ||
          !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
          !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
            poisson_ratio < 0.5) || !std::isfinite(vertical_traction) ||
          !(std::isfinite(penalty) && penalty > 0.0) ||
          !(std::isfinite(void_fraction) && void_fraction > 0.0 &&
            void_fraction < 1.0) ||
          !(std::isfinite(load_patch.center_y) &&
            std::isfinite(load_patch.center_z) &&
            std::isfinite(load_patch.width_y) &&
            std::isfinite(load_patch.width_z) && load_patch.width_y > 0.0 &&
            load_patch.width_y <= 1.0 && load_patch.width_z > 0.0 &&
            load_patch.width_z <= 1.0 &&
            load_patch.center_y >= 0.5 * load_patch.width_y &&
            load_patch.center_y <= 1.0 - 0.5 * load_patch.width_y &&
            load_patch.center_z >= 0.5 * load_patch.width_z &&
            load_patch.center_z <= 1.0 - 0.5 * load_patch.width_z))
        throw std::invalid_argument("invalid 3D elasticity cantilever inputs");
      if (polynomial_degree < 1 || polynomial_degree > 2 ||
          (polynomial_degree > 1 &&
           operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
        throw std::invalid_argument(
          "Q2 3D elasticity does not support matrix_free_cpu");
      for (const double value : density)
        if (!(std::isfinite(value) && value >= 0.001 && value <= 1.0))
          throw std::invalid_argument("3D elasticity densities must be in [0.001, 1]");

      if (!domain.is_valid())
        throw std::invalid_argument("invalid 3D elasticity domain");
      const auto &[width, height, depth] = domain.extent;
      const auto &[ox, oy, oz] = domain.origin;
      if (body_force)
        {
          const auto &g = *body_force;
          if (g.nx < 2 || g.ny < 2 || g.nz < 2 ||
              static_cast<std::size_t>(g.nx) * g.ny * g.nz != g.values.size() ||
              g.values.size() > 4096 || nx % (g.nx-1) ||
              ny % (g.ny-1) || nz % (g.nz-1) ||
              std::abs(g.lower[0]-ox) > 1e-12 || std::abs(g.lower[1]-oy) > 1e-12 ||
              std::abs(g.lower[2]-oz) > 1e-12 ||
              std::abs(g.upper[0]-domain.position(0, 1.)) > 1e-12 ||
              std::abs(g.upper[1]-domain.position(1, 1.)) > 1e-12 ||
              std::abs(g.upper[2]-domain.position(2, 1.)) > 1e-12 ||
              std::any_of(g.values.begin(), g.values.end(), [](const auto &v) {
                return !std::isfinite(v[0]) || !std::isfinite(v[1]) || !std::isfinite(v[2]);
              }))
            throw std::invalid_argument("invalid aligned 3D Cartesian body-force grid");
        }
      const double tolerance = domain.tolerance();
      const bool use_mg = operator_representation ==
        LinearOperatorRepresentation::matrix_free_cpu && solver == LinearSolverType::cg_mg;
      if (use_mg && (ny < 2 || (ny & (ny - 1)) || nx != 2 * ny || nz != ny))
        throw std::invalid_argument(
          "3D CGMG requires nx=2*ny, nz=ny and power-of-two ny >= 2");
      Triangulation<3> triangulation;
      if (use_mg)
        {
          GridGenerator::subdivided_hyper_rectangle(
            triangulation, {2, 1, 1}, Point<3>(ox, oy, oz), Point<3>(ox+width, oy+height, oz+depth));
          unsigned int levels = 0;
          for (unsigned int n = ny; n > 1; n /= 2)
            ++levels;
          triangulation.refine_global(levels);
        }
      else
        GridGenerator::subdivided_hyper_rectangle(
          triangulation, {nx, ny, nz}, Point<3>(ox, oy, oz), Point<3>(ox+width, oy+height, oz+depth));
      for (const auto &cell : triangulation.cell_iterators())
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary())
            {
              if (std::abs(face->center()[0] - ox) < tolerance)
                face->set_boundary_id(1);
              else if (std::abs(face->center()[0] - (ox+width)) < tolerance)
                face->set_boundary_id(2);
            }

      FESystem<3> finite_element(FE_Q<3>(polynomial_degree), 3);
      DoFHandler<3> dof_handler(triangulation);
      dof_handler.distribute_dofs(finite_element);
      if (use_mg)
        dof_handler.distribute_mg_dofs();
      AffineConstraints<double> constraints;
      DoFTools::make_hanging_node_constraints(dof_handler, constraints);
      VectorTools::interpolate_boundary_values(
        dof_handler, 1, Functions::ZeroFunction<3>(3), constraints);
      constraints.close();

      std::unique_ptr<SparsityPattern> sparsity;
      std::unique_ptr<SparseMatrix<double>> system_matrix;
      if (operator_representation == LinearOperatorRepresentation::assembled)
        {
          DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
          DoFTools::make_sparsity_pattern(dof_handler,
                                          dynamic_sparsity,
                                          constraints,
                                          false);
          sparsity = std::make_unique<SparsityPattern>();
          sparsity->copy_from(dynamic_sparsity);
          system_matrix = std::make_unique<SparseMatrix<double>>(*sparsity);
        }
      else if (operator_representation != LinearOperatorRepresentation::matrix_free &&
               operator_representation != LinearOperatorRepresentation::matrix_free_cpu &&
               operator_representation != LinearOperatorRepresentation::matrix_free_portable)
        throw std::invalid_argument("unsupported 3D elasticity operator representation");
      if (operator_representation == LinearOperatorRepresentation::matrix_free_cpu &&
          solver != LinearSolverType::cg && solver != LinearSolverType::cg_jacobi &&
          solver != LinearSolverType::cg_mg)
        throw std::invalid_argument("3D CPU MatrixFree requires CG, CG-Jacobi or CGMG");
      if (operator_representation == LinearOperatorRepresentation::matrix_free &&
          (solver == LinearSolverType::sparse_direct ||
           solver == LinearSolverType::cg_ssor))
        throw std::invalid_argument(
          "3D matrix-free elasticity requires CG or CG-Jacobi");
      Vector<double> system_rhs(dof_handler.n_dofs());
      Vector<double> solution(dof_handler.n_dofs());
      DensityElasticityEvaluation3D evaluation;
      evaluation.dofs = dof_handler.n_dofs();

      const QGauss<3> volume_quadrature(polynomial_degree + 1);
      const QGauss<2> face_quadrature(polynomial_degree + 1);
      FEValues<3> fe_values(finite_element,
                            volume_quadrature,
                            update_gradients | update_JxW_values |
                            update_values | update_quadrature_points);
      const FEValuesExtractors::Vector displacement(0);
      const double lambda_unit = poisson_ratio /
        ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
      const double mu_unit = 1.0 / (2.0 * (1.0 + poisson_ratio));
      const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
      FullMatrix<double> unit_cell_matrix(dofs_per_cell, dofs_per_cell);
      FullMatrix<double> shear_cell_matrix(dofs_per_cell, dofs_per_cell);
      FullMatrix<double> bulk_cell_matrix(dofs_per_cell, dofs_per_cell);
      FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
      Vector<double> cell_rhs(dofs_per_cell);
      std::vector<types::global_dof_index> dof_indices(dofs_per_cell);
      const double patch_y_min = load_patch.center_y - 0.5 * load_patch.width_y;
      const double patch_y_max = load_patch.center_y + 0.5 * load_patch.width_y;
      const double patch_z_min = load_patch.center_z - 0.5 * load_patch.width_z;
      const double patch_z_max = load_patch.center_z + 0.5 * load_patch.width_z;
      double integrated_patch_area = 0.0;

      // The generated grid has congruent axis-aligned cells. Reuse its
      // unit-modulus element matrix for assembly and sensitivity evaluation.
      fe_values.reinit(dof_handler.begin_active());
      for (const unsigned int i : fe_values.dof_indices())
        for (const unsigned int j : fe_values.dof_indices())
          for (const unsigned int q : fe_values.quadrature_point_indices())
            {
              const auto strain_i = fe_values[displacement].symmetric_gradient(i, q);
              const auto strain_j = fe_values[displacement].symmetric_gradient(j, q);
              unit_cell_matrix(i, j) += young_modulus *
                (2.0 * mu_unit * scalar_product(strain_i, strain_j) +
                 lambda_unit * trace(strain_i) * trace(strain_j)) * fe_values.JxW(q);
              if (variable_poisson)
                {
                  shear_cell_matrix(i, j) += young_modulus * 2.0 *
                    scalar_product(strain_i, strain_j) * fe_values.JxW(q);
                  bulk_cell_matrix(i, j) += young_modulus *
                    trace(strain_i) * trace(strain_j) * fe_values.JxW(q);
                }
            }
      const auto select_cell_matrix = [&](const std::size_t index) {
        if (variable_poisson)
          {
            const double nu = poisson_ratios[index];
            unit_cell_matrix.equ(1.0 / (2.0 * (1.0 + nu)), shear_cell_matrix);
            unit_cell_matrix.add(nu / ((1.0 + nu) * (1.0 - 2.0 * nu)),
                                 bulk_cell_matrix);
          }
      };
      std::vector<unsigned int> design_index_by_active(n_cells);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          const auto c = cell->center();
          const unsigned int x = std::min(nx-1, unsigned((c[0] - ox) * nx / width));
          const unsigned int y = std::min(ny-1, unsigned((c[1] - oy) * ny / height));
          const unsigned int z = std::min(nz-1, unsigned((c[2] - oz) * nz / depth));
          design_index_by_active[cell->active_cell_index()] = use_mg ?
            (z * ny + y) * nx + x : cell->active_cell_index();
        }
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          cell_matrix = 0.0;
          cell_rhs = 0.0;
          const double rho = density[design_index_by_active[cell->active_cell_index()]];
          const double material = material_scale(
            design_index_by_active[cell->active_cell_index()]) * material_stiffness(
            rho, young_modulus, young_modulus * void_fraction, penalty,
            ramp_parameter, material_interpolation);
          if (system_matrix)
            {
              select_cell_matrix(design_index_by_active[cell->active_cell_index()]);
              cell_matrix.equ(material / young_modulus, unit_cell_matrix);
            }
          for (const auto &face : cell->face_iterators())
            if (face->at_boundary() && face->boundary_id() == 2)
              integrated_patch_area += add_clipped_traction_3d(
                finite_element, cell,
                clipped_face_patch_3d(cell, domain.position(1, patch_y_min),
                                      domain.position(1, patch_y_max),
                                      domain.position(2, patch_z_min),
                                      domain.position(2, patch_z_max)),
                face_quadrature, traction_vector ? *traction_vector :
                  std::array<double, 3>{{0.0, vertical_traction, 0.0}}, cell_rhs);
          if (body_force)
            {
              fe_values.reinit(cell);
              for (unsigned int q = 0; q < volume_quadrature.size(); ++q)
                {
                  const auto &point = fe_values.quadrature_point(q);
                  const auto force = body_force->evaluate(point[0], point[1], point[2]);
                  for (unsigned int i = 0; i < dofs_per_cell; ++i)
                    for (unsigned int c = 0; c < 3; ++c)
                      cell_rhs(i) += force[c] *
                        fe_values.shape_value_component(i, q, c) * fe_values.JxW(q);
                }
            }
          cell->get_dof_indices(dof_indices);
          if (system_matrix)
            constraints.distribute_local_to_global(cell_matrix,
                                                   cell_rhs,
                                                   dof_indices,
                                                   *system_matrix,
                                                   system_rhs);
          else
            constraints.distribute_local_to_global(cell_rhs,
                                                   dof_indices,
                                                   system_rhs);
        }
      const double expected_patch_area = load_patch.width_y * height *
        load_patch.width_z * depth;
      if (std::abs(integrated_patch_area - expected_patch_area) >
          1e-12 * std::max(1.0, expected_patch_area))
        throw std::logic_error(
          "3D cantilever clipped load integration did not cover the requested patch");

      if (objective && stress_constraint)
        throw std::invalid_argument("one response adjoint per 3D state is supported");
      std::vector<double> stress_direct(n_cells, 0.);
      Vector<double> response_rhs(objective || stress_constraint ? dof_handler.n_dofs() : 0);
      Vector<double> response_adjoint(objective || stress_constraint ? dof_handler.n_dofs() : 0);
      const auto prepare_response = [&]() {
        if (stress_constraint)
          {
            const auto &spec = *stress_constraint;
            if (!(std::isfinite(spec.ks_parameter) && spec.ks_parameter > 0.))
              throw std::invalid_argument("invalid 3D stress KS parameter");
            for (unsigned int axis = 0; axis < 3; ++axis)
              if (!(std::isfinite(spec.region[2*axis]) &&
                    std::isfinite(spec.region[2*axis+1]) &&
                    spec.region[2*axis] >= 0. && spec.region[2*axis+1] <= 1. &&
                    spec.region[2*axis] < spec.region[2*axis+1]))
                throw std::invalid_argument("invalid 3D stress sampling region");
            constraints.distribute(solution);
            const QGauss<3> center_quadrature(1);
            FEValues<3> center_values(finite_element, center_quadrature, update_gradients);
            struct Sample
            {
              unsigned int index;
              double value;
              double modulus;
              SymmetricTensor<2,3> strain_gradient;
            };
            std::vector<Sample> samples;
            std::vector<double> values;
            for (const auto &cell : dof_handler.active_cell_iterators())
              {
                const auto c = cell->center();
                const std::array<double,3> position{{(c[0]-ox)/width,
                  (c[1]-oy)/height, (c[2]-oz)/depth}};
                bool selected = true;
                for (unsigned int a = 0; a < 3; ++a)
                  selected = selected && position[a] >= spec.region[2*a] &&
                    position[a] <= spec.region[2*a+1];
                if (!selected) continue;
                const auto index = design_index_by_active[cell->active_cell_index()];
                const double nu = variable_poisson ? poisson_ratios[index] : poisson_ratio;
                const double mu = 1./(2.*(1.+nu));
                const double lambda = nu/((1.+nu)*(1.-2.*nu));
                const double modulus = material_scale(index) * material_stiffness(
                  density[index], young_modulus, young_modulus*void_fraction,
                  penalty, ramp_parameter, material_interpolation);
                center_values.reinit(cell);
                cell->get_dof_indices(dof_indices);
                SymmetricTensor<2,3> strain;
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  strain += solution[dof_indices[i]] *
                    center_values[displacement].symmetric_gradient(i, 0);
                SymmetricTensor<2,3> sigma = (2.*mu*modulus)*strain;
                for (unsigned int a = 0; a < 3; ++a)
                  sigma[a][a] += lambda*modulus*trace(strain);
                const auto dev = dealii::deviator(sigma);
                const double vm = std::sqrt(std::max(0., 1.5*scalar_product(dev, dev)));
                SymmetricTensor<2,3> gradient;
                if (vm > 0.) gradient = (3.*mu*modulus/vm)*dev;
                samples.push_back({index, vm, modulus, gradient});
                values.push_back(vm);
              }
            const auto ks = evaluate_ks_maximum_stress(values, spec.ks_parameter);
            evaluation.stress = ks.value;
            std::size_t sample_index = 0;
            for (const auto &cell : dof_handler.active_cell_iterators())
              {
                const auto index = design_index_by_active[cell->active_cell_index()];
                if (sample_index >= samples.size() || samples[sample_index].index != index)
                  continue;
                const auto &sample = samples[sample_index];
                const double weight = ks.sample_partials[sample_index++];
                stress_direct[index] = sample.modulus > 0. ?
                  weight*sample.value/sample.modulus : 0.;
                center_values.reinit(cell);
                cell->get_dof_indices(dof_indices);
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  if (!constraints.is_constrained(dof_indices[i]))
                    response_rhs[dof_indices[i]] += weight * scalar_product(
                      sample.strain_gradient,
                      center_values[displacement].symmetric_gradient(i, 0));
              }
            return response_rhs.l2_norm() > 0.;
          }
        if (!objective)
          return false;
        constraints.distribute(solution);
        std::array<double, 3> direction = objective->direction;
        std::array<unsigned int, 3> target{};
        const std::array<unsigned int, 3> counts{{nx, ny, nz}};
        Point<3> reference;
        for (unsigned int axis = 0; axis < 3; ++axis)
          {
            const double p = objective->point[axis];
            if (!std::isfinite(p) || p < 0.0 || p > 1.0)
              throw std::invalid_argument("invalid 3D displacement point");
            const double position = p * counts[axis];
            target[axis] = std::min(counts[axis] - 1, unsigned(std::floor(position)));
            reference[axis] = std::clamp(position - target[axis], 0.0, 1.0);
          }
        std::vector<types::global_dof_index> indices(dofs_per_cell);
        bool found = false;
        for (const auto &cell : dof_handler.active_cell_iterators())
          {
            const auto center = cell->center();
            if (std::min(nx-1, unsigned((center[0]-ox)*nx/width)) != target[0] ||
                std::min(ny-1, unsigned((center[1]-oy)*ny/height)) != target[1] ||
                std::min(nz-1, unsigned((center[2]-oz)*nz/depth)) != target[2])
              continue;
            cell->get_dof_indices(indices);
            if (objective->magnitude)
              {
                direction = {{0.0, 0.0, 0.0}};
                for (unsigned int i = 0; i < dofs_per_cell; ++i)
                  for (unsigned int c = 0; c < 3; ++c)
                    direction[c] += solution[indices[i]] *
                      finite_element.shape_value_component(i, reference, c);
              }
            const double norm = std::hypot(direction[0], direction[1], direction[2]);
            if (!std::isfinite(norm) || (!objective->magnitude && norm == 0.0))
              throw std::invalid_argument("invalid 3D displacement direction");
            for (double &v : direction)
              v = norm > 0.0 ? v / norm : 0.0;
            for (unsigned int i = 0; i < dofs_per_cell; ++i)
              if (!constraints.is_constrained(indices[i]))
                for (unsigned int c = 0; c < 3; ++c)
                  response_rhs[indices[i]] += direction[c] *
                    finite_element.shape_value_component(i, reference, c);
            found = true;
            break;
          }
        if (!found)
          throw std::runtime_error("could not locate 3D displacement point");
        evaluation.displacement = response_rhs * solution;
        return response_rhs.l2_norm() > 0.0;
      };
      if (operator_representation == LinearOperatorRepresentation::matrix_free_portable)
        {
          if (polynomial_degree != 1 ||
              (solver != LinearSolverType::cg && solver != LinearSolverType::cg_jacobi))
            throw std::invalid_argument("portable 3D elasticity requires Q1 and CG or CG-Jacobi");
          std::vector<double> cell_young_modulus(n_cells);
          for (const auto &cell : dof_handler.active_cell_iterators())
            {
              const auto active = cell->active_cell_index();
              cell_young_modulus[active] =
                material_scale(design_index_by_active[active]) * material_stiffness(
                density[design_index_by_active[active]], young_modulus,
                young_modulus * void_fraction, penalty, ramp_parameter,
                material_interpolation);
            }
          const double mu = 1. / (2. * (1. + poisson_ratio));
          const double lambda = poisson_ratio / ((1. + poisson_ratio) * (1. - 2.*poisson_ratio));
          PortableElasticityQ1<3> portable(dof_handler, constraints, mu, lambda);
          portable.set_stiffness(cell_young_modulus);
          if (variable_poisson)
            {
              std::vector<double> cell_mu(n_cells), cell_lambda(n_cells);
              for (const auto &cell : dof_handler.active_cell_iterators())
                {
                  const auto active = cell->active_cell_index();
                  const double nu = poisson_ratios[design_index_by_active[active]];
                  cell_mu[active] = 1.0 / (2.0 * (1.0 + nu));
                  cell_lambda[active] = nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
                }
              portable.set_constitutive_coefficients(cell_mu, cell_lambda);
            }
          evaluation.state_solve.relative_residual = portable.solve(
            system_rhs, solution, solver_options.relative_tolerance,
            solver_options.maximum_iterations, solver == LinearSolverType::cg_jacobi);
          evaluation.state_solve.iterations = portable.last_iterations();
          if (prepare_response())
            portable.solve(response_rhs, response_adjoint,
              solver_options.relative_tolerance, solver_options.maximum_iterations,
              solver == LinearSolverType::cg_jacobi);
        }
      else if (system_matrix)
        {
          LinearSystemSolver<SparseMatrix<double>, Vector<double>> linear_solver(
            *system_matrix, solver, solver_options);
          evaluation.state_solve = linear_solver.solve(system_rhs, solution);
          if (prepare_response())
            linear_solver.solve(response_rhs, response_adjoint);
        }
      else
        {
          if (objective || stress_constraint)
            throw std::invalid_argument("3D displacement objective requires assembled or portable operators");
          std::vector<double> cell_young_modulus(n_cells);
          for (const auto &cell : dof_handler.active_cell_iterators())
            {
              const auto active = cell->active_cell_index();
              cell_young_modulus[active] =
                material_scale(design_index_by_active[active]) * material_stiffness(
                density[design_index_by_active[active]], young_modulus,
                young_modulus * void_fraction, penalty, ramp_parameter,
                material_interpolation);
            }
          ElasticityMatrixFreeOperator3D matrix_free_operator(
            dof_handler,
            constraints,
            volume_quadrature,
            cell_young_modulus,
            poisson_ratio);
          if (use_mg)
            {
              mg3d::ElasticityGeometricMGPreconditioner3D preconditioner(
                dof_handler, volume_quadrature, poisson_ratio, cell_young_modulus);
              MatrixFreeCGSolver<ElasticityMatrixFreeOperator3D, Vector<double>,
                                 mg3d::ElasticityGeometricMGPreconditioner3D>
                linear_solver(matrix_free_operator, preconditioner, solver_options);
              evaluation.state_solve = linear_solver.solve(system_rhs, solution);
            }
          else if (solver == LinearSolverType::cg)
            {
              IdentityPreconditioner<Vector<double>> preconditioner;
              MatrixFreeCGSolver<ElasticityMatrixFreeOperator3D,
                                 Vector<double>,
                                 IdentityPreconditioner<Vector<double>>>
                linear_solver(matrix_free_operator, preconditioner, solver_options);
              evaluation.state_solve = linear_solver.solve(system_rhs, solution);
            }
          else
            {
              DiagonalPreconditioner<Vector<double>> preconditioner(
                matrix_free_operator.diagonal());
              MatrixFreeCGSolver<ElasticityMatrixFreeOperator3D,
                                 Vector<double>,
                                 DiagonalPreconditioner<Vector<double>>>
                linear_solver(matrix_free_operator, preconditioner, solver_options);
              evaluation.state_solve = linear_solver.solve(system_rhs, solution);
            }
        }
      constraints.distribute(solution);
      if (objective || stress_constraint)
        constraints.distribute(response_adjoint);

      evaluation.compliance = system_rhs * solution;
      evaluation.sensitivities.resize(n_cells);
      if ((objective && objective->constraint) || stress_constraint)
        evaluation.compliance_sensitivities.resize(n_cells);
      Vector<double> local_solution(dofs_per_cell);
      Vector<double> local_product(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          const auto design_index = design_index_by_active[cell->active_cell_index()];
          select_cell_matrix(design_index);
          cell->get_dof_indices(dof_indices);
          for (const unsigned int i : fe_values.dof_indices())
            local_solution(i) = solution(dof_indices[i]);
          unit_cell_matrix.vmult(local_product, local_solution);
          const double compliance_energy = local_solution * local_product;
          double unit_energy = compliance_energy;
          if (objective || stress_constraint)
            {
              for (const unsigned int i : fe_values.dof_indices())
                local_solution(i) = response_adjoint(dof_indices[i]);
              unit_energy = local_solution * local_product;
            }
          const double rho = density[design_index];
          const double factor = -material_scale(design_index) *
            material_stiffness_derivative(
              rho, young_modulus, young_modulus * void_fraction, penalty,
              ramp_parameter, material_interpolation) / young_modulus;
          evaluation.sensitivities[design_index] =
            factor * unit_energy;
          if (stress_constraint)
            evaluation.sensitivities[design_index] += stress_direct[design_index] *
              material_scale(design_index) * material_stiffness_derivative(
                rho, young_modulus, young_modulus*void_fraction, penalty,
                ramp_parameter, material_interpolation);
          if ((objective && objective->constraint) || stress_constraint)
            evaluation.compliance_sensitivities[design_index] = factor * compliance_energy;
        }
      return evaluation;
    }

    struct OptimizationEvaluation3D
    {
      unsigned int dofs = 0;
      double compliance = 0.0;
      double displacement = 0.0;
      std::vector<double> displacement_sensitivities;
      double stress = 0.;
      std::vector<double> stress_sensitivities;
      std::vector<double> physical_density;
      std::vector<double> volume_density;
      std::vector<double> design_sensitivities;
      LinearSolveDiagnostics state_solve;
      std::vector<ElasticityLoadCaseResponse> load_case_responses;
    };

    struct ElasticityDomainRoleMapping3D
    {
      std::vector<DomainRegionRole> roles;
      std::vector<std::size_t> active_cells;
      std::vector<double> material_scales;
      std::vector<double> poisson_ratios;
    };

    ElasticityDomainRoleMapping3D resolve_elasticity_domain_roles_3d(
      const unsigned int nx, const unsigned int ny, const unsigned int nz,
      const DomainRegions3D &regions,
      const ElasticityLoadPatch3D &load_patch,
      const double poisson_ratio, const DomainGeometry3D &domain)
    {
      ElasticityDomainRoleMapping3D mapping;
      if (regions.empty())
        return mapping;
      const std::size_t n_cells = static_cast<std::size_t>(nx) * ny * nz;
      mapping.roles.assign(n_cells, DomainRegionRole::design);
      mapping.material_scales.assign(n_cells, 1.0);
      mapping.poisson_ratios.assign(n_cells, poisson_ratio);
      std::vector<unsigned char> assigned(n_cells, 0);
      std::set<std::string> names;
      const std::array<unsigned int, 3> extent{{nx, ny, nz}};
      const auto aligned_index = [&extent, &domain](
        const double coordinate, const unsigned int axis) {
        if (!std::isfinite(coordinate) || coordinate < domain.origin[axis] - domain.tolerance() ||
            coordinate > domain.position(axis, 1.) + domain.tolerance())
          throw std::invalid_argument(
            "3D elasticity domain region bounds must lie inside the generated cantilever");
        const double position = (coordinate-domain.origin[axis]) * extent[axis] / domain.extent[axis];
        const auto index = static_cast<long long>(std::llround(position));
        if (index < 0 || index > extent[axis] ||
            std::abs(position - static_cast<double>(index)) > 1e-9)
          throw std::invalid_argument(
            "3D elasticity domain region bounds must align with generated cell faces");
        return static_cast<unsigned int>(index);
      };
      for (const auto &region : regions)
        if (!std::isfinite(region.material_scale) || region.material_scale <= 0.0 ||
            (region.role == DomainRegionRole::nondesign_void && region.material_scale != 1.0))
          throw std::invalid_argument("invalid 3D elasticity region material scale");
      for (const auto &region : regions)
        if (region.poisson_ratio != -2.0 &&
            (!std::isfinite(region.poisson_ratio) || region.poisson_ratio <= -1.0 ||
             region.poisson_ratio >= 0.5 || region.role == DomainRegionRole::nondesign_void))
          throw std::invalid_argument("invalid 3D regional Poisson ratio");
      for (const auto &region : regions)
        {
          if (region.name.empty() || !names.insert(region.name).second)
            throw std::invalid_argument(
              "3D elasticity domain region names must be nonempty and unique");
          if (region.role != DomainRegionRole::design &&
              region.role != DomainRegionRole::nondesign_solid &&
              region.role != DomainRegionRole::nondesign_void)
            throw std::invalid_argument(
              "unsupported 3D elasticity domain region role");
          std::array<unsigned int, 3> lower{}, upper{};
          for (unsigned int axis = 0; axis < 3; ++axis)
            {
              if (!std::isfinite(region.lower[axis]) ||
                  !std::isfinite(region.upper[axis]) ||
                  !(region.lower[axis] < region.upper[axis]))
                throw std::invalid_argument(
                  "3D elasticity domain region bounds must be finite increasing intervals");
              lower[axis] = aligned_index(region.lower[axis], axis);
              upper[axis] = aligned_index(region.upper[axis], axis);
              if (lower[axis] == upper[axis])
                throw std::invalid_argument(
                  "3D elasticity domain region must select at least one cell");
            }
          for (unsigned int k = lower[2]; k < upper[2]; ++k)
            for (unsigned int j = lower[1]; j < upper[1]; ++j)
              for (unsigned int i = lower[0]; i < upper[0]; ++i)
                {
                  const std::size_t cell =
                    (static_cast<std::size_t>(k) * ny + j) * nx + i;
                  if (assigned[cell])
                    throw std::invalid_argument(
                      "3D elasticity domain regions may not overlap selected cells");
                  assigned[cell] = 1;
                  mapping.roles[cell] = region.role;
                  mapping.material_scales[cell] = region.material_scale;
                  if (region.poisson_ratio != -2.0)
                    mapping.poisson_ratios[cell] = region.poisson_ratio;
                }
        }
      for (std::size_t cell = 0; cell < n_cells; ++cell)
        if (mapping.roles[cell] == DomainRegionRole::design)
          mapping.active_cells.push_back(cell);
      if (mapping.active_cells.empty())
        throw std::invalid_argument(
          "3D elasticity domain regions must leave at least one design cell");

      const double load_y_min = load_patch.center_y - 0.5 * load_patch.width_y;
      const double load_y_max = load_patch.center_y + 0.5 * load_patch.width_y;
      const double load_z_min = load_patch.center_z - 0.5 * load_patch.width_z;
      const double load_z_max = load_patch.center_z + 0.5 * load_patch.width_z;
      for (unsigned int k = 0; k < nz; ++k)
        for (unsigned int j = 0; j < ny; ++j)
          {
            const bool loaded =
              std::min(static_cast<double>(j + 1) / ny, load_y_max) >
                std::max(static_cast<double>(j) / ny, load_y_min) + 1e-12 &&
              std::min(static_cast<double>(k + 1) / nz, load_z_max) >
                std::max(static_cast<double>(k) / nz, load_z_min) + 1e-12;
            const std::size_t clamp_cell =
              (static_cast<std::size_t>(k) * ny + j) * nx;
            const std::size_t load_cell = clamp_cell + nx - 1;
            if (mapping.roles[clamp_cell] != DomainRegionRole::design ||
                (loaded && mapping.roles[load_cell] != DomainRegionRole::design))
              throw std::invalid_argument(
                "3D elasticity domain regions may not make clamp or loaded-face cells passive");
          }
      return mapping;
    }

    template <typename ExecutionSpace>
    ElasticityOptimizationResult run_optimization_3d(
      const unsigned int nx,
      const unsigned int ny,
      const unsigned int nz,
      const double young_modulus,
      const double poisson_ratio,
      const double vertical_traction,
      const double volume_fraction,
      const unsigned int iterations,
      const double filter_radius,
      const double move_limit,
      const LinearSolverType solver,
      const LinearSolverOptions &solver_options,
      const LinearOperatorRepresentation operator_representation,
      const OptimizerType optimizer_type,
      const bool sensitivity_filter,
      const double penalty,
      const double penalty_final,
      const unsigned int penalty_continuation_iterations,
      const MaterialInterpolation material_interpolation,
      const double ramp_parameter,
      const double ramp_parameter_final,
      const unsigned int ramp_parameter_continuation_iterations,
      const SmoothProjectionOptions &projection,
      const DensityRegularizationOptions &regularization,
      const ElasticityLoadPatch3D &load_patch,
      const std::vector<ElasticityLoadCase3D> &load_cases,
      const double change_tolerance,
      const double minimum_stiffness_ratio,
      const double minimum_density,
      const unsigned int polynomial_degree, const bool on_the_fly_filter,
      const DomainRegions3D &domain_regions,
      const std::vector<double> &initial_design,
      const DisplacementObjective3D *objective = nullptr,
      const DomainGeometry3D &domain = {},
      const std::string &objective_case = {},
      const StressConstraint3D *stress_constraint = nullptr,
      const bool spectral_gradient = false,
      const bool spectral_quasi_newton = false,
      const bool mma_line_search = false,
      const bool mma_scaled_regularization = false)
    {
      const auto model_setup_start = std::chrono::steady_clock::now();
      using MemorySpace = typename ExecutionSpace::memory_space;
      if ((mma_scaled_regularization && (optimizer_type != OptimizerType::moving_asymptotes ||
           spectral_gradient || sensitivity_filter || !domain_regions.empty() ||
           !load_cases.empty() || objective || stress_constraint)) ||
          (mma_line_search && (optimizer_type != OptimizerType::moving_asymptotes ||
           spectral_gradient || sensitivity_filter || !domain_regions.empty() ||
           !load_cases.empty() || objective || stress_constraint)) ||
          (spectral_quasi_newton && !spectral_gradient) ||
          (spectral_gradient &&
           (optimizer_type != OptimizerType::optimality_criteria || sensitivity_filter ||
            (regularization.type != DensityRegularizationType::none &&
             !(projection.enabled && regularization.type == DensityRegularizationType::phase_field &&
               regularization.continuation_iterations == 0)) ||
            penalty_continuation_iterations || ramp_parameter_continuation_iterations ||
            projection.continuation_iterations ||
            !domain_regions.empty() || !load_cases.empty() || objective || stress_constraint)))
        throw std::invalid_argument("unsupported 3D spectral or MMA line search configuration");
      if (optimizer_type == OptimizerType::gcmma)
        throw std::invalid_argument(
          "GCMMA currently supports 2D elasticity cantilever compliance only");
      if (polynomial_degree < 1 || polynomial_degree > 2 ||
          (polynomial_degree > 1 &&
           operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
        throw std::invalid_argument(
          "Q2 3D elasticity does not support matrix_free_cpu");
      if (is_beso_optimizer(optimizer_type))
        throw std::invalid_argument("BESO variants currently support 2D elasticity only");
      validate_optimizer_design_mapping(
        optimizer_type, filter_radius, sensitivity_filter, projection.enabled,
        regularization.type != DensityRegularizationType::none,
        minimum_density,
        (material_interpolation == MaterialInterpolation::simp &&
         penalty == 1.0 && penalty_final == 1.0) ||
          (material_interpolation == MaterialInterpolation::ramp &&
           ramp_parameter == 0.0 &&
           (ramp_parameter_final == 0.0 || ramp_parameter_final == -1.0)));
      if (nx == 0 || ny == 0 || nz == 0 ||
          !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
          !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
            poisson_ratio < 0.5) || !std::isfinite(vertical_traction) ||
          !(std::isfinite(volume_fraction) && volume_fraction > 0.001 &&
            volume_fraction <= 1.0) ||
          !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
          !(std::isfinite(move_limit) && move_limit > 0.0) ||
          !(std::isfinite(change_tolerance) && change_tolerance >= 0.0 &&
            change_tolerance < 1.0) ||
          !(std::isfinite(minimum_stiffness_ratio) &&
            minimum_stiffness_ratio > 0.0 && minimum_stiffness_ratio < 1.0) ||
          !(std::isfinite(minimum_density) && minimum_density >= 0.0 &&
            minimum_density < volume_fraction) ||
          !(std::isfinite(penalty) && penalty > 0.0) ||
          !(std::isfinite(penalty_final) && penalty_final > 0.0) ||
          !(std::isfinite(ramp_parameter) && ramp_parameter >= 0.0) ||
          !(std::isfinite(ramp_parameter_final) &&
            (ramp_parameter_final == -1.0 || ramp_parameter_final >= 0.0)))
        throw std::invalid_argument("invalid 3D elasticity optimization inputs");
      if (!Kokkos::is_initialized())
        throw std::logic_error("Kokkos must be initialized before optimization");
      double total_load_weight = 0.0;
      std::set<std::string> load_case_names;
      static const std::regex valid_load_case_name(
        "[A-Za-z0-9][A-Za-z0-9_.-]*");
      for (const auto &load_case : load_cases)
        {
          const auto &patch = load_case.patch;
          if (!std::regex_match(load_case.name, valid_load_case_name) ||
              !load_case_names.insert(load_case.name).second ||
              !(std::isfinite(load_case.weight) && load_case.weight > 0.0) ||
              !std::isfinite(load_case.vertical_traction) ||
              (load_case.traction_vector &&
               (!std::all_of(load_case.traction_vector->begin(), load_case.traction_vector->end(),
                  [](double value) { return std::isfinite(value); }) ||
                std::all_of(load_case.traction_vector->begin(), load_case.traction_vector->end(),
                  [](double value) { return value == 0.0; }))) ||
              !(std::isfinite(patch.center_y) && std::isfinite(patch.center_z) &&
                std::isfinite(patch.width_y) && std::isfinite(patch.width_z) &&
                patch.width_y > 0.0 && patch.width_y <= 1.0 &&
                patch.width_z > 0.0 && patch.width_z <= 1.0 &&
                patch.center_y >= 0.5 * patch.width_y &&
                patch.center_y <= 1.0 - 0.5 * patch.width_y &&
                patch.center_z >= 0.5 * patch.width_z &&
                patch.center_z <= 1.0 - 0.5 * patch.width_z))
            throw std::invalid_argument("invalid 3D elasticity load case");
          total_load_weight += load_case.weight;
        }
      if (!load_cases.empty() &&
          (!std::isfinite(total_load_weight) ||
           std::abs(total_load_weight - 1.0) > 1e-10))
        throw std::invalid_argument("3D elasticity load case weights must sum to one");
      std::vector<ElasticityLoadCase3D> active_load_cases = load_cases;
      if (active_load_cases.empty())
        active_load_cases.push_back(
          {"default", 1.0, vertical_traction, load_patch});
      if (!objective_case.empty() || (objective && !objective->load_case.empty()))
        {
          const auto contains = [&](const std::string &name) {
            return std::any_of(active_load_cases.begin(), active_load_cases.end(),
              [&](const auto &load) { return load.name == name; });
          };
          if (!objective || !objective->constraint || !contains(objective_case) ||
              !contains(objective->load_case) || load_cases.empty())
            throw std::invalid_argument("invalid named 3D displacement constraint or objective");
        }
      if (stress_constraint)
        {
          const auto contains = [&](const std::string &name) {
            return std::any_of(active_load_cases.begin(), active_load_cases.end(),
              [&](const auto &load) { return load.name == name; });
          };
          if (!objective || !objective->constraint || objective_case.empty() ||
              !contains(stress_constraint->load_case) ||
              optimizer_type != OptimizerType::moving_asymptotes ||
              (operator_representation != LinearOperatorRepresentation::assembled &&
               operator_representation != LinearOperatorRepresentation::matrix_free_portable) ||
              sensitivity_filter || projection.enabled || !domain_regions.empty() ||
              regularization.type != DensityRegularizationType::none ||
              !(std::isfinite(stress_constraint->scale) && stress_constraint->scale > 0. &&
                std::isfinite(stress_constraint->upper_bound)))
            throw std::invalid_argument("invalid named 3D stress constraint");
        }
      if (std::any_of(active_load_cases.begin(), active_load_cases.end(),
                      [](const auto &load) { return load.body_force.has_value(); }) &&
          (active_load_cases.size() != 1 || !domain_regions.empty() ||
           (optimizer_type != OptimizerType::optimality_criteria &&
            optimizer_type != OptimizerType::moving_asymptotes)))
        throw std::invalid_argument(
          "sampled 3D body force requires single-load OC/MMA without regions");
      if (!domain_regions.empty() &&
          (active_load_cases.size() != 1 || sensitivity_filter ||
           projection.enabled ||
           regularization.type != DensityRegularizationType::none ||
           (optimizer_type != OptimizerType::optimality_criteria &&
            optimizer_type != OptimizerType::moving_asymptotes)))
        throw std::invalid_argument(
          "3D elasticity domain roles currently require single-load OC/MMA with two-field density filtering and no projection or regularization");
      const std::size_t n_cells = static_cast<std::size_t>(nx) * ny * nz;
      if (n_cells > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("3D elasticity grid is too large");
      if (!domain.is_valid())
        throw std::invalid_argument("invalid 3D elasticity domain");
      const auto &[width, height, depth] = domain.extent;
      const double total_volume = domain.volume();
      const double void_fraction = minimum_stiffness_ratio;
      const auto role_mapping = resolve_elasticity_domain_roles_3d(
        nx, ny, nz, domain_regions, active_load_cases.front().patch, poisson_ratio, domain);
      const bool has_domain_regions = !domain_regions.empty();
      const std::size_t n_design = has_domain_regions ?
        role_mapping.active_cells.size() : n_cells;
      if (!initial_design.empty() && initial_design.size() != n_design)
        throw std::invalid_argument(
          "initial elasticity design must match the number of active 3D cells");
      for (const double density : initial_design)
        if (!std::isfinite(density) || density < minimum_density || density > 1.0)
          throw std::invalid_argument(
            "initial elasticity design values must be finite and within [minimum_density, 1]");
      const auto active_cell = [&role_mapping, has_domain_regions](
        const std::size_t i) {
        return has_domain_regions ? role_mapping.active_cells[i] : i;
      };
      const double design_domain_volume =
        static_cast<double>(n_design) * total_volume / n_cells;
      auto current_regularization = regularization;
      double current_penalty = penalty;
      const double ramp_target = ramp_parameter_final < 0.0 ?
        ramp_parameter : ramp_parameter_final;
      double current_ramp_parameter = ramp_parameter;
      double current_projection_beta = projection.beta;
      const double cell_volume = total_volume / n_cells;
      DensityFilter3D<ExecutionSpace> filter(nx, ny, nz,
                                             width / nx, height / ny,
                                             depth / nz, filter_radius, on_the_fly_filter);
      Kokkos::View<double *, MemorySpace> design("elasticity_3d_design", n_design);
      Kokkos::View<double *, MemorySpace> updated("elasticity_3d_updated", n_design);
      Kokkos::View<double *, MemorySpace> cell_volumes(
        "elasticity_3d_cell_volumes", n_cells);
      Kokkos::View<double *, MemorySpace> design_volume_gradient(
        "elasticity_3d_design_volume_gradient", n_design);
      Kokkos::View<double *, MemorySpace> full_design_volume_gradient;
      Kokkos::View<double *, MemorySpace> filter_input;
      if (has_domain_regions)
        {
          full_design_volume_gradient = Kokkos::View<double *, MemorySpace>(
            "elasticity_3d_full_design_volume_gradient", n_cells);
          filter_input = Kokkos::View<double *, MemorySpace>(
            "elasticity_3d_role_filter_input", n_cells);
        }
      Kokkos::View<double *, MemorySpace> unprojected(
        "elasticity_3d_filtered_density", n_cells);
      Kokkos::View<double *, MemorySpace> physical;
      Kokkos::View<double *, MemorySpace> reported;
      Kokkos::View<double *, MemorySpace> volume_field;
      Kokkos::View<double *, MemorySpace> physical_volume_gradient;
      if (projection.enabled)
        {
          physical = Kokkos::View<double *, MemorySpace>(
            "elasticity_3d_physical", n_cells);
          reported = Kokkos::View<double *, MemorySpace>(
            "elasticity_3d_reported_density", n_cells);
          volume_field = Kokkos::View<double *, MemorySpace>(
            "elasticity_3d_volume_density", n_cells);
          if (!sensitivity_filter)
            physical_volume_gradient = Kokkos::View<double *, MemorySpace>(
              "elasticity_3d_physical_volume_gradient", n_cells);
        }
      else
        {
          physical = unprojected;
          reported = unprojected;
          volume_field = unprojected;
        }
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "elasticity_3d_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "elasticity_3d_design_sensitivity", n_design);
      Kokkos::View<double *, MemorySpace> full_design_sensitivity;
      if (has_domain_regions)
        full_design_sensitivity = Kokkos::View<double *, MemorySpace>(
          "elasticity_3d_full_design_sensitivity", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      auto host_volumes = Kokkos::create_mirror_view(cell_volumes);
      for (std::size_t i = 0; i < n_design; ++i)
        host_design(i) = initial_design.empty() ?
          (optimizer_type == OptimizerType::bidirectional_evolution ?
             1.0 : volume_fraction) : initial_design[i];
      for (std::size_t i = 0; i < n_cells; ++i)
        {
          host_volumes(i) = !has_domain_regions || role_mapping.roles[i] ==
              DomainRegionRole::design ? cell_volume : 0.0;
        }
      Kokkos::deep_copy(design, host_design);
      Kokkos::deep_copy(cell_volumes, host_volumes);
      if (projection.enabled && sensitivity_filter)
        throw std::invalid_argument(
          "smooth projection requires density filtering, not sensitivity filtering");
      const auto thresholds = projection_thresholds(projection);
      std::vector<ElasticityLinearSolveRecord> linear_solve_history;
      unsigned int linear_solve_evaluation = 0;
      unsigned int linear_solve_optimization_iteration = 0;
      std::string linear_solve_phase = "initial_design";
      auto gather_active = [&](const auto &full_view, auto &active_view) {
        const auto host_full = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), full_view);
        auto host_active = Kokkos::create_mirror_view(active_view);
        for (std::size_t i = 0; i < n_design; ++i)
          host_active(i) = host_full(active_cell(i));
        Kokkos::deep_copy(active_view, host_active);
      };
      auto update_volume_gradient = [&]() {
        if (sensitivity_filter)
          Kokkos::deep_copy(design_volume_gradient, cell_volumes);
        else if (projection.enabled)
          {
            Kokkos::deep_copy(physical_volume_gradient, cell_volumes);
            apply_smooth_heaviside_derivative<ExecutionSpace>(
              unprojected, physical_volume_gradient, current_projection_beta,
              thresholds.dilated);
            filter.apply_transpose(physical_volume_gradient,
                                   design_volume_gradient);
          }
        else if (has_domain_regions)
          {
            filter.apply_transpose(cell_volumes,
                                   full_design_volume_gradient);
            gather_active(full_design_volume_gradient,
                          design_volume_gradient);
          }
        else
          filter.apply_transpose(cell_volumes, design_volume_gradient);
      };

      auto evaluate = [&]() {
        if (has_domain_regions)
          {
            const auto host_active_design = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), design);
            auto host_full_design = Kokkos::create_mirror_view(filter_input);
            for (std::size_t i = 0; i < n_cells; ++i)
              host_full_design(i) = role_mapping.roles[i] ==
                  DomainRegionRole::nondesign_solid ? 1.0 :
                (role_mapping.roles[i] == DomainRegionRole::nondesign_void ?
                   minimum_density : 0.0);
            for (std::size_t i = 0; i < n_design; ++i)
              host_full_design(active_cell(i)) = host_active_design(i);
            Kokkos::deep_copy(filter_input, host_full_design);
          }
        const auto &filter_design = has_domain_regions ? filter_input : design;
        if (sensitivity_filter)
          Kokkos::deep_copy(unprojected, filter_design);
        else
          filter.apply_density(filter_design, unprojected,
                               minimum_density, 1.0);
        if (projection.enabled)
          {
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, physical, current_projection_beta,
              thresholds.eroded);
            apply_density_floor<ExecutionSpace>(physical, minimum_density);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, reported, current_projection_beta,
              thresholds.intermediate);
            apply_smooth_heaviside_projection<ExecutionSpace>(
              unprojected, volume_field, current_projection_beta,
              thresholds.dilated);
          }
        const auto host_physical = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), physical);
        auto host_reported = host_physical;
        auto host_volume = host_physical;
        if (projection.enabled)
          {
            host_reported = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), reported);
            host_volume = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), volume_field);
          }
        std::vector<double> physical_density(n_cells);
        std::vector<double> reported_density(n_cells);
        std::vector<double> volume_density(n_cells);
        for (std::size_t i = 0; i < n_cells; ++i)
          {
            physical_density[i] = host_physical(i);
            reported_density[i] = reported_projection_field(
              projection.output_field, host_physical, host_reported, host_volume)(i);
            volume_density[i] = host_volume(i);
            if (has_domain_regions && role_mapping.roles[i] !=
                DomainRegionRole::design)
              {
                const double fixed_density = role_mapping.roles[i] ==
                    DomainRegionRole::nondesign_solid ? 1.0 : minimum_density;
                physical_density[i] = fixed_density;
                reported_density[i] = fixed_density;
                volume_density[i] = fixed_density;
              }
          }
        std::vector<double> aggregate_sensitivities(n_cells, 0.0);
        std::vector<double> displacement_sensitivities(
          objective && objective->constraint ? n_cells : 0, 0.0);
        std::vector<double> stress_sensitivities(stress_constraint ? n_cells : 0, 0.);
        double state_stress = 0.;
        std::vector<ElasticityLoadCaseResponse> case_responses;
        case_responses.reserve(active_load_cases.size());
        double aggregate_compliance = 0.0;
        double state_displacement = 0.0;
        LinearSolveDiagnostics representative_solve;
        unsigned int state_dofs = 0;
        for (const auto &load_case : active_load_cases)
          {
            const bool selected_response = objective &&
              (objective->load_case.empty() || objective->load_case == load_case.name);
            const auto *state_objective = selected_response ? objective : nullptr;
            const auto *state_stress_spec = stress_constraint &&
              stress_constraint->load_case == load_case.name ? stress_constraint : nullptr;
            const bool shared_stress_state = state_stress_spec && !state_objective;
            const auto state = evaluate_cantilever_3d(
              nx, ny, nz, young_modulus, poisson_ratio,
              load_case.vertical_traction, current_penalty, void_fraction,
              physical_density, solver, solver_options, operator_representation,
              material_interpolation, current_ramp_parameter, load_case.patch,
              polynomial_degree, role_mapping.material_scales,
              role_mapping.poisson_ratios,
              load_case.body_force ? &*load_case.body_force : nullptr, state_objective, domain,
              load_case.traction_vector ? &*load_case.traction_vector : nullptr,
              shared_stress_state ? state_stress_spec : nullptr);
            linear_solve_history.push_back({linear_solve_evaluation++,
                                            linear_solve_optimization_iteration,
                                            linear_solve_phase,
                                            state.state_solve});
            representative_solve = state.state_solve;
            state_dofs = state.dofs;
            if (selected_response)
              state_displacement = state.displacement;
            const double objective_weight = objective_case.empty() ? load_case.weight :
              (objective_case == load_case.name ? 1.0 : 0.0);
            aggregate_compliance += objective_weight *
              (objective && !objective->constraint ?
                 state.displacement / objective->scale : state.compliance);
            for (std::size_t i = 0; i < n_cells; ++i)
              {
                aggregate_sensitivities[i] += objective_weight *
                  ((selected_response && objective->constraint) || shared_stress_state ?
                     state.compliance_sensitivities[i] : state.sensitivities[i]) /
                  (objective && !objective->constraint ? objective->scale : 1.0);
                if (selected_response && objective->constraint)
                  displacement_sensitivities[i] = state.sensitivities[i];
              }
            ElasticityLoadCaseResponse response{load_case.name, load_case.weight, state.compliance};
            if (selected_response && objective->constraint)
              response.displacement = state.displacement;
            if (shared_stress_state)
              {
                state_stress = state.stress;
                stress_sensitivities = state.sensitivities;
                response.ks_stress = state_stress;
              }
            else if (state_stress_spec)
              {
                const auto stress_state = evaluate_cantilever_3d(
                  nx, ny, nz, young_modulus, poisson_ratio, load_case.vertical_traction,
                  current_penalty, void_fraction, physical_density, solver, solver_options,
                  operator_representation, material_interpolation, current_ramp_parameter,
                  load_case.patch, polynomial_degree, role_mapping.material_scales,
                  role_mapping.poisson_ratios,
                  load_case.body_force ? &*load_case.body_force : nullptr, nullptr, domain,
                  load_case.traction_vector ? &*load_case.traction_vector : nullptr,
                  stress_constraint);
                linear_solve_history.push_back({linear_solve_evaluation++,
                  linear_solve_optimization_iteration, linear_solve_phase,
                  stress_state.state_solve});
                state_stress = stress_state.stress;
                stress_sensitivities = stress_state.sensitivities;
                response.ks_stress = state_stress;
              }
            case_responses.push_back(std::move(response));
          }
        auto host_physical_sensitivity =
          Kokkos::create_mirror_view(physical_sensitivity);
        for (std::size_t i = 0; i < n_cells; ++i)
          host_physical_sensitivity(i) = has_domain_regions &&
              role_mapping.roles[i] != DomainRegionRole::design ?
            0.0 : aggregate_sensitivities[i];
        Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
        if (projection.enabled)
          apply_smooth_heaviside_derivative_with_floor<ExecutionSpace>(
            unprojected, physical, physical_sensitivity,
            current_projection_beta, thresholds.eroded, minimum_density);
        auto &full_sensitivity = has_domain_regions ?
          full_design_sensitivity : design_sensitivity;
        if (sensitivity_filter &&
            optimizer_type == OptimizerType::bidirectional_evolution)
          filter.apply_transpose(physical_sensitivity, full_sensitivity);
        else if (sensitivity_filter)
          filter.apply_sensitivity(design, physical_sensitivity,
                                   full_sensitivity, minimum_density);
        else
          filter.apply_transpose(physical_sensitivity, full_sensitivity);
        if (has_domain_regions)
          gather_active(full_design_sensitivity, design_sensitivity);
        const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
          Kokkos::HostSpace(), design_sensitivity);
        double regularization_value = 0.0;
        Kokkos::View<double *, MemorySpace> regularization_sensitivity(
          "elasticity_3d_regularization_sensitivity", n_cells);
        if (regularization.type != DensityRegularizationType::none)
          regularization_value =
            evaluate_density_regularization_design_gradient<ExecutionSpace>(
              filter, unprojected, reported, physical_sensitivity,
              regularization_sensitivity, nx, ny, nz, width / nx, height / ny,
              depth / nz, cell_volume, current_regularization, sensitivity_filter,
              projection.enabled, current_projection_beta,
              thresholds.intermediate);
        const auto host_regularization_sensitivity =
          Kokkos::create_mirror_view_and_copy(
            Kokkos::HostSpace(), regularization_sensitivity);
        OptimizationEvaluation3D result;
        result.compliance = aggregate_compliance + regularization_value;
        result.displacement = objective ?
          (objective->constraint ? state_displacement : aggregate_compliance * objective->scale) : 0.0;
        result.stress = state_stress;
        if (stress_constraint)
          {
            Kokkos::View<double *, MemorySpace> physical_gradient("stress_physical_gradient", n_cells);
            Kokkos::View<double *, MemorySpace> design_gradient("stress_design_gradient", n_cells);
            auto host_gradient = Kokkos::create_mirror_view(physical_gradient);
            for (std::size_t i = 0; i < n_cells; ++i)
              host_gradient(i) = stress_sensitivities[i] / stress_constraint->scale;
            Kokkos::deep_copy(physical_gradient, host_gradient);
            filter.apply_transpose(physical_gradient, design_gradient);
            const auto host_design_gradient = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), design_gradient);
            result.stress_sensitivities.resize(n_cells);
            for (std::size_t i = 0; i < n_cells; ++i)
              result.stress_sensitivities[i] = host_design_gradient(i);
          }
        if (objective && objective->constraint)
          {
            Kokkos::View<double *, MemorySpace> physical_gradient(
              "displacement_physical_gradient", n_cells);
            Kokkos::View<double *, MemorySpace> design_gradient(
              "displacement_design_gradient", n_cells);
            auto host_gradient = Kokkos::create_mirror_view(physical_gradient);
            for (std::size_t i = 0; i < n_cells; ++i)
              host_gradient(i) = displacement_sensitivities[i] / objective->scale;
            Kokkos::deep_copy(physical_gradient, host_gradient);
            filter.apply_transpose(physical_gradient, design_gradient);
            const auto host_design_gradient = Kokkos::create_mirror_view_and_copy(
              Kokkos::HostSpace(), design_gradient);
            result.displacement_sensitivities.resize(n_cells);
            for (std::size_t i = 0; i < n_cells; ++i)
              result.displacement_sensitivities[i] = host_design_gradient(i);
          }
        result.dofs = state_dofs;
        result.state_solve = representative_solve;
        result.load_case_responses = std::move(case_responses);
        result.physical_density = std::move(reported_density);
        result.volume_density = std::move(volume_density);
        result.design_sensitivities.resize(n_design);
        for (std::size_t i = 0; i < n_design; ++i)
          result.design_sensitivities[i] = host_design_sensitivity(i) +
            host_regularization_sensitivity(active_cell(i));
        return result;
      };

      double projection_volume_correction_seconds = 0.0;
      double gradient_evaluation_seconds = 0.0;
      double optimizer_update_seconds = 0.0;
      const double model_setup_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - model_setup_start).count();
      auto evaluate_timed_design = [&]() {
        const auto gradient_start = std::chrono::steady_clock::now();
        auto evaluated = evaluate();
        gradient_evaluation_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - gradient_start).count();
        return evaluated;
      };
      auto time_projection_correction = [&](auto &&...arguments) {
        ExecutionSpace().fence();
        const auto correction_start = std::chrono::steady_clock::now();
        correct_projected_design_volume<ExecutionSpace>(arguments...);
        ExecutionSpace().fence();
        projection_volume_correction_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - correction_start).count();
      };
      auto time_optimizer_update = [&](auto update) {
        ExecutionSpace().fence();
        const auto update_start = std::chrono::steady_clock::now();
        update();
        ExecutionSpace().fence();
        optimizer_update_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - update_start).count();
      };
      if (projection.enabled)
        time_projection_correction(
          filter, design, design, unprojected, physical, cell_volumes,
          volume_fraction * total_volume, 1.0, minimum_density, 1.0,
          current_projection_beta, thresholds.dilated);
      auto current = evaluate_timed_design();
      update_volume_gradient();
      ElasticityOptimizationResult result;
      result.initial_compliance = current.compliance;
      result.has_displacement_objective = objective && !objective->constraint;
      result.has_displacement_constraint = objective && objective->constraint;
      result.has_displacement_magnitude_constraint = objective && objective->magnitude;
      result.displacement_constraint_scale = objective ? objective->scale : 1.0;
      result.displacement_constraint_upper_bound = objective ? objective->upper_bound : 0.0;
      result.initial_displacement_projection = current.displacement;
      result.initial_load_case_responses = current.load_case_responses;
      // Grow on demand so long convergence runs do not allocate their entire
      // maximum history before the first solve.
      result.history.reserve(std::min(iterations, 1023u) + 1u);
      auto physical_volume_fraction = [&](const std::vector<double> &densities) {
        double volume = 0.0;
        for (std::size_t i = 0; i < n_design; ++i)
          volume += densities[active_cell(i)] * cell_volume;
        return volume / design_domain_volume;
      };
      result.history.push_back({0,
                                current.compliance,
                                physical_volume_fraction(current.volume_density),
                                0.0,
                                material_interpolation_name(material_interpolation),
                                material_parameter_value(material_interpolation,
                                                         current_penalty,
                                                         current_ramp_parameter),
                                projection.enabled ? current_projection_beta : 0.0,
                                gray_fraction(current.physical_density)});
      result.history.back().displacement_projection = current.displacement;
      if (objective && objective->constraint)
        result.history.back().displacement_constraint_residual =
          (current.displacement - objective->upper_bound) / objective->scale;
      if (stress_constraint)
        {
          result.history.back().ks_maximum_von_mises_stress = current.stress;
          result.history.back().ks_maximum_von_mises_constraint_residual =
            (current.stress - stress_constraint->upper_bound) / stress_constraint->scale;
        }
      OptimalityCriteria<ExecutionSpace> optimality_criteria;
      MovingAsymptotes<ExecutionSpace> moving_asymptotes(mma_scaled_regularization);
      ConstrainedMovingAsymptotes<ExecutionSpace> constrained_moving_asymptotes;
      BidirectionalEvolution<ExecutionSpace> bidirectional_evolution;
      SpectralVolumeStep spectral_step;
      QuasiNewtonVolumeStep quasi_newton_step;
      unsigned int completed_iterations = 0;
      std::string stop_reason = iterations == 0 ? "fixed_density_reference" :
                                                  "iteration_limit";
      const auto optimization_loop_start = std::chrono::steady_clock::now();
      for (unsigned int iteration = 0;
           iterations == std::numeric_limits<unsigned int>::max() || iteration < iterations;
           ++iteration)
        {
          if (projection.enabled)
            {
              const double previous_beta = current_projection_beta;
              current_projection_beta = projection_continuation_beta(
                projection.beta, projection.beta_final,
                projection.continuation_iterations, iteration + 1);
              if (current_projection_beta != previous_beta)
                {
                  linear_solve_optimization_iteration = iteration + 1;
                  linear_solve_phase = "pre_update_projected_design";
                  current = evaluate_timed_design();
                }
            }
          update_volume_gradient();
          double optimizer_target_volume = projection.enabled ?
            projection_linearized_volume_target<ExecutionSpace>(
              design, design_volume_gradient,
              physical_volume_fraction(current.volume_density) * total_volume,
              volume_fraction * total_volume) :
            volume_fraction * total_volume;
          if (has_domain_regions)
            {
              const auto host_active_design =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design);
              const auto host_active_volume_gradient =
                Kokkos::create_mirror_view_and_copy(
                  Kokkos::HostSpace(), design_volume_gradient);
              double linearized_design_volume = 0.0;
              for (std::size_t i = 0; i < n_design; ++i)
                linearized_design_volume += host_active_design(i) *
                  host_active_volume_gradient(i);
              const double fixed_volume_offset =
                physical_volume_fraction(current.volume_density) *
                  design_domain_volume - linearized_design_volume;
              optimizer_target_volume =
                volume_fraction * design_domain_volume -
                fixed_volume_offset;
            }
          auto host_sensitivity = Kokkos::create_mirror_view(design_sensitivity);
          for (std::size_t i = 0; i < n_design; ++i)
            host_sensitivity(i) = current.design_sensitivities[i];
          Kokkos::deep_copy(design_sensitivity, host_sensitivity);
          if (objective && objective->constraint)
            {
              using GradientView = typename ConstrainedMovingAsymptotes<
                ExecutionSpace>::ConstraintGradientView;
              GradientView gradients("elasticity_3d_constraint_gradients",
                                     stress_constraint ? 3 : 2, n_design);
              auto host_gradients = Kokkos::create_mirror_view(gradients);
              const auto host_volume = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(), design_volume_gradient);
              for (std::size_t i = 0; i < n_design; ++i)
                {
                  host_gradients(0, i) = host_volume(i);
                  host_gradients(1, i) = current.displacement_sensitivities[i];
                  if (stress_constraint)
                    host_gradients(2, i) = current.stress_sensitivities[i];
                }
              Kokkos::deep_copy(gradients, host_gradients);
              std::vector<double> residuals{
                physical_volume_fraction(current.volume_density) * total_volume -
                  optimizer_target_volume,
                (current.displacement - objective->upper_bound) / objective->scale};
              if (stress_constraint)
                residuals.push_back((current.stress - stress_constraint->upper_bound) /
                                    stress_constraint->scale);
              time_optimizer_update([&]() {
                update_design_with_constraints(optimizer_type, constrained_moving_asymptotes,
                  design, design_sensitivity, gradients, residuals, updated,
                  move_limit, minimum_density, 1.0);
              });
            }
          else if (spectral_gradient)
            {
              const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
              const auto g = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_sensitivity);
              const auto v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_volume_gradient);
              std::vector<double> xv(n_design), gv(n_design), vv(n_design);
              for (std::size_t i = 0; i < n_design; ++i)
                { xv[i] = x(i); gv[i] = g(i); vv[i] = v(i); }
              const double slack = (volume_fraction - physical_volume_fraction(current.volume_density)) * total_volume;
              const auto proposal = spectral_quasi_newton ?
                quasi_newton_step.propose(xv, gv, vv, slack, minimum_density, move_limit) :
                spectral_step.propose(xv, gv, vv, slack, minimum_density, move_limit);
              auto host_updated = Kokkos::create_mirror_view(updated);
              for (std::size_t i = 0; i < n_design; ++i) host_updated(i) = proposal[i];
              Kokkos::deep_copy(updated, host_updated);
            }
          else
            time_optimizer_update([&]() { update_design(optimizer_type,
                        optimality_criteria,
                        moving_asymptotes,
                        bidirectional_evolution,
                        design,
                        design_sensitivity,
                        design_volume_gradient,
                        updated,
                        optimizer_target_volume,
                        move_limit,
                        minimum_density,
                        1.0); });
          if (projection.enabled)
            time_projection_correction(
              filter, design, updated, unprojected, physical, cell_volumes,
              volume_fraction * total_volume, move_limit, minimum_density,
              1.0, current_projection_beta, thresholds.dilated);
          std::optional<decltype(current)> accepted;
          if (spectral_gradient || mma_line_search)
            {
              Kokkos::View<double *, MemorySpace> original("elasticity_3d_search_original", n_design);
              Kokkos::View<double *, MemorySpace> proposal("elasticity_3d_search_proposal", n_design);
              Kokkos::deep_copy(original, design);
              Kokkos::deep_copy(proposal, updated);
              const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), original);
              auto p = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), proposal);
              const auto g = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_sensitivity);
              std::vector<double> original_gradient(n_design);
              for (std::size_t i = 0; i < n_design; ++i) original_gradient[i] = g(i);
              // Projection can invalidate the reduced BFGS direction. Retry
              // with the spectral direction before reporting a failed search.
              const unsigned int attempts = spectral_quasi_newton && projection.enabled ? 2 : 1;
              for (unsigned int attempt = 0; attempt < attempts && !accepted; ++attempt)
                {
                  if (attempt)
                    {
                      std::vector<double> xv(n_design), gv(n_design), vv(n_design);
                      const auto v = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), design_volume_gradient);
                      for (std::size_t i = 0; i < n_design; ++i)
                        { xv[i] = x(i); gv[i] = g(i); vv[i] = v(i); }
                      const double slack = (volume_fraction -
                        physical_volume_fraction(current.volume_density)) * total_volume;
                      const auto fallback = spectral_step.propose(
                        xv, gv, vv, slack, minimum_density, move_limit);
                      for (std::size_t i = 0; i < n_design; ++i) p(i) = fallback[i];
                    }
                  for (unsigned int backtrack = 0; backtrack < 20; ++backtrack)
                {
                  const double step = std::ldexp(1., -static_cast<int>(backtrack));
                  auto trial = Kokkos::create_mirror_view(updated);
                  double slope = 0.;
                  for (std::size_t i = 0; i < n_design; ++i)
                    {
                      trial(i) = std::clamp(x(i) + step*(p(i)-x(i)), minimum_density, 1.);
                    }
                  Kokkos::deep_copy(updated, trial);
                  if ((mma_line_search || spectral_gradient) && projection.enabled)
                    time_projection_correction(
                      filter, original, updated, unprojected, physical, cell_volumes,
                      volume_fraction * total_volume, move_limit, minimum_density,
                      1.0, current_projection_beta, thresholds.dilated);
                  const auto corrected = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), updated);
                  for (std::size_t i = 0; i < n_design; ++i)
                    slope += original_gradient[i]*(corrected(i)-x(i));
                  if (slope >= 0.) continue;
                  Kokkos::deep_copy(design, updated);
                  linear_solve_optimization_iteration = iteration + 1;
                  linear_solve_phase = "oc_line_search_candidate";
                  auto evaluated = evaluate_timed_design();
                  if (evaluated.compliance <= current.compliance + 1e-4*slope)
                    { accepted = std::move(evaluated); break; }
                }
                  Kokkos::deep_copy(design, original);
                }
              if (!accepted)
                {
                  linear_solve_optimization_iteration = iteration;
                  linear_solve_phase = "line_search_restore";
                  current = evaluate_timed_design();
                  stop_reason = "line_search_limit";
                  break;
                }
            }
          double maximum_change = 0.0;
          Kokkos::parallel_reduce(
            "elasticity_3d_max_design_change",
            Kokkos::RangePolicy<ExecutionSpace>(0, n_design),
            KOKKOS_LAMBDA(const std::size_t i, double &maximum) {
              maximum = fmax(maximum, fabs(updated(i) - design(i)));
            },
            Kokkos::Max<double>(maximum_change));
          ExecutionSpace().fence();
          Kokkos::deep_copy(design, updated);
          const double previous_penalty = current_penalty;
          const double previous_ramp = current_ramp_parameter;
          const double previous_regularization_weight = current_regularization.weight;
          current_penalty = simp_continuation_penalty(
            penalty, penalty_final, penalty_continuation_iterations,
            iteration + 1);
          current_ramp_parameter = ramp_continuation_parameter(
            ramp_parameter, ramp_target, ramp_parameter_continuation_iterations,
            iteration + 1);
          current_regularization = regularization_at_iteration(regularization, iteration + 1);
          if (mma_line_search && (current_penalty != previous_penalty ||
              current_ramp_parameter != previous_ramp ||
              current_regularization.weight != previous_regularization_weight))
            accepted.reset();
          linear_solve_optimization_iteration = iteration + 1;
          linear_solve_phase = "updated_design";
          current = accepted ? std::move(*accepted) : evaluate_timed_design();
          result.history.push_back({iteration + 1,
                                    current.compliance,
                                    physical_volume_fraction(current.volume_density),
                                    maximum_change,
                                    material_interpolation_name(material_interpolation),
                                    material_parameter_value(material_interpolation,
                                                             current_penalty,
                                                             current_ramp_parameter),
                                    projection.enabled ? current_projection_beta : 0.0,
                                    gray_fraction(current.physical_density)});
          result.history.back().displacement_projection = current.displacement;
          if (objective && objective->constraint)
            result.history.back().displacement_constraint_residual =
              (current.displacement - objective->upper_bound) / objective->scale;
          if (stress_constraint)
            {
              result.history.back().ks_maximum_von_mises_stress = current.stress;
              result.history.back().ks_maximum_von_mises_constraint_residual =
                (current.stress - stress_constraint->upper_bound) / stress_constraint->scale;
            }
          completed_iterations = iteration + 1;
          bool stationarity_passed = true;
          if ((spectral_gradient || mma_line_search || mma_scaled_regularization) && change_tolerance > 0. && maximum_change <= change_tolerance)
            {
              if (mma_line_search || mma_scaled_regularization || projection.enabled)
                update_volume_gradient();
              const auto x = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
              const auto v = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design_volume_gradient);
              std::vector<double> xv(n_design), gv = current.design_sensitivities, vv(n_design);
              double scale = 0.;
              for (std::size_t i = 0; i < n_design; ++i)
                {
                  xv[i] = x(i);
                  vv[i] = v(i)/total_volume;
                  scale = std::max(scale, std::abs(gv[i]));
                }
              if (scale > 0.) for (double &entry : gv) entry /= scale;
              const auto kkt = fit_projected_kkt(gv,
                {{physical_volume_fraction(current.volume_density)-volume_fraction, vv}},
                xv, minimum_density, 1.);
              stationarity_passed = kkt.stationarity <= change_tolerance &&
                kkt.complementarity <= change_tolerance &&
                physical_volume_fraction(current.volume_density) <= volume_fraction+1e-8;
              if ((spectral_gradient || mma_line_search || mma_scaled_regularization) &&
                  iteration + 1 < std::max({
                    penalty_continuation_iterations, ramp_parameter_continuation_iterations,
                    projection.continuation_iterations, regularization.continuation_iterations}))
                stationarity_passed = false;
            }
          if (change_tolerance > 0.0 && maximum_change <= change_tolerance && stationarity_passed)
            {
              stop_reason = "change_tolerance";
              break;
            }
        }
      ExecutionSpace().fence();
      result.optimization_loop_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      optimization_loop_start).count();
      record_regularization_weights(result.history, regularization);
      result.linear_solve_history = std::move(linear_solve_history);
      result.optimization_dofs = current.dofs;
      result.filter_neighbor_count = filter.neighbor_count();
      result.final_compliance = current.compliance;
      result.final_displacement_projection = current.displacement;
      if (objective && objective->constraint)
        result.final_displacement_constraint_residual =
          (current.displacement - objective->upper_bound) / objective->scale;
      if (stress_constraint)
        {
          result.has_ks_maximum_von_mises_constraint = true;
          result.initial_ks_maximum_von_mises_stress =
            result.history.front().ks_maximum_von_mises_stress;
          result.final_ks_maximum_von_mises_stress = current.stress;
          result.ks_maximum_von_mises_constraint_upper_bound = stress_constraint->upper_bound;
          result.ks_maximum_von_mises_constraint_scale = stress_constraint->scale;
          result.ks_maximum_von_mises_constraint_parameter = stress_constraint->ks_parameter;
          result.final_ks_maximum_von_mises_constraint_residual =
            result.history.back().ks_maximum_von_mises_constraint_residual;
        }
      result.final_volume_fraction =
        physical_volume_fraction(current.volume_density);
      result.iterations = completed_iterations;
      result.stop_reason = stop_reason;
      result.final_density = std::move(current.physical_density);
      if (stress_constraint || spectral_gradient || mma_scaled_regularization)
        {
          const auto host_design = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), design);
          result.final_design.resize(n_design);
          for (std::size_t i = 0; i < n_design; ++i)
            result.final_design[i] = host_design(i);
        }
      result.final_load_case_responses = current.load_case_responses;
      result.model_setup_seconds = model_setup_seconds;
      result.projection_volume_correction_seconds = projection_volume_correction_seconds;
      result.gradient_evaluation_seconds = gradient_evaluation_seconds;
      result.optimizer_update_seconds = optimizer_update_seconds;
      return result;
    }

    template <typename ExecutionSpace>
    ElasticityComplianceResult evaluate_multi_load_compliance_3d(
      const unsigned int nx,
      const unsigned int ny,
      const unsigned int nz,
      const double young_modulus,
      const double poisson_ratio,
      const std::vector<ElasticityLoadCase3D> &load_cases,
      const std::vector<double> &design_density,
      const double filter_radius,
      const unsigned int polynomial_degree)
    {
      using MemorySpace = typename ExecutionSpace::memory_space;
      const std::size_t n_cells = static_cast<std::size_t>(nx) * ny * nz;
      if (nx == 0 || ny == 0 || nz == 0 || load_cases.size() < 2 ||
          design_density.size() != n_cells ||
          !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
          !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
            poisson_ratio < 0.5) ||
          !(std::isfinite(filter_radius) && filter_radius >= 0.0) ||
          polynomial_degree < 1 || polynomial_degree > 2)
        throw std::invalid_argument("invalid 3D multi-load compliance inputs");
      std::set<std::string> names;
      double weight_sum = 0.0;
      static const std::regex valid_name(
        "[A-Za-z0-9][A-Za-z0-9_.-]*");
      for (const auto &load_case : load_cases)
        {
          const auto &patch = load_case.patch;
          if (!std::regex_match(load_case.name, valid_name) ||
              !names.insert(load_case.name).second ||
              !(std::isfinite(load_case.weight) && load_case.weight > 0.0) ||
              !std::isfinite(load_case.vertical_traction) ||
              (load_case.traction_vector &&
               (!std::all_of(load_case.traction_vector->begin(), load_case.traction_vector->end(),
                  [](double value) { return std::isfinite(value); }) ||
                std::all_of(load_case.traction_vector->begin(), load_case.traction_vector->end(),
                  [](double value) { return value == 0.0; }))) ||
              !(std::isfinite(patch.center_y) && std::isfinite(patch.center_z) &&
                std::isfinite(patch.width_y) && std::isfinite(patch.width_z) &&
                patch.width_y > 0.0 && patch.width_y <= 1.0 &&
                patch.width_z > 0.0 && patch.width_z <= 1.0 &&
                patch.center_y >= 0.5 * patch.width_y &&
                patch.center_y <= 1.0 - 0.5 * patch.width_y &&
                patch.center_z >= 0.5 * patch.width_z &&
                patch.center_z <= 1.0 - 0.5 * patch.width_z))
            throw std::invalid_argument("invalid 3D elasticity load case");
          weight_sum += load_case.weight;
        }
      if (!std::isfinite(weight_sum) || std::abs(weight_sum - 1.0) > 1e-10)
        throw std::invalid_argument("3D elasticity load case weights must sum to one");
      for (const double density : design_density)
        if (!(std::isfinite(density) && density >= 1e-3 && density <= 1.0))
          throw std::invalid_argument("3D design densities must be in [1e-3, 1]");
      if (!Kokkos::is_initialized())
        throw std::logic_error("Kokkos must be initialized before evaluation");

      DensityFilter3D<ExecutionSpace> filter(
        nx, ny, nz, 2.0 / nx, 1.0 / ny, 1.0 / nz, filter_radius);
      Kokkos::View<double *, MemorySpace> design("multi_load_eval_design", n_cells);
      Kokkos::View<double *, MemorySpace> physical("multi_load_eval_physical", n_cells);
      Kokkos::View<double *, MemorySpace> physical_sensitivity(
        "multi_load_eval_physical_sensitivity", n_cells);
      Kokkos::View<double *, MemorySpace> design_sensitivity(
        "multi_load_eval_design_sensitivity", n_cells);
      auto host_design = Kokkos::create_mirror_view(design);
      for (std::size_t i = 0; i < n_cells; ++i)
        host_design(i) = design_density[i];
      Kokkos::deep_copy(design, host_design);
      filter.apply_density(design, physical, 1e-3, 1.0);
      const auto host_physical = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), physical);
      std::vector<double> physical_density(n_cells);
      for (std::size_t i = 0; i < n_cells; ++i)
        physical_density[i] = host_physical(i);

      std::vector<double> aggregate_sensitivity(n_cells, 0.0);
      ElasticityComplianceResult result;
      for (const auto &load_case : load_cases)
        {
          const auto state = evaluate_cantilever_3d(
            nx, ny, nz, young_modulus, poisson_ratio,
            load_case.vertical_traction, 3.0, 1e-3, physical_density,
            LinearSolverType::sparse_direct, {},
            LinearOperatorRepresentation::assembled,
            MaterialInterpolation::simp, 3.0, load_case.patch,
            polynomial_degree, {}, {},
            load_case.body_force ? &*load_case.body_force : nullptr, nullptr, {},
            load_case.traction_vector ? &*load_case.traction_vector : nullptr);
          result.compliance += load_case.weight * state.compliance;
          for (std::size_t i = 0; i < n_cells; ++i)
            aggregate_sensitivity[i] +=
              load_case.weight * state.sensitivities[i];
        }
      auto host_physical_sensitivity =
        Kokkos::create_mirror_view(physical_sensitivity);
      for (std::size_t i = 0; i < n_cells; ++i)
        host_physical_sensitivity(i) = aggregate_sensitivity[i];
      Kokkos::deep_copy(physical_sensitivity, host_physical_sensitivity);
      filter.apply_transpose(physical_sensitivity, design_sensitivity);
      const auto host_design_sensitivity = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), design_sensitivity);
      result.design_sensitivities.resize(n_cells);
      for (std::size_t i = 0; i < n_cells; ++i)
        result.design_sensitivities[i] = host_design_sensitivity(i);
      return result;
    }
  }

  ElasticityAnalysisResult solve_elasticity_cantilever_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const double young_modulus,
    const double poisson_ratio,
    const double vertical_traction,
    const LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const LinearOperatorRepresentation operator_representation,
    const ElasticityLoadPatch3D &load_patch)
  {
    const std::size_t n_cells = static_cast<std::size_t>(subdivisions_x) *
      subdivisions_y * subdivisions_z;
    std::vector<double> density(n_cells, 1.0);
    const auto result = evaluate_cantilever_3d(subdivisions_x,
                                               subdivisions_y,
                                               subdivisions_z,
                                               young_modulus,
                                               poisson_ratio,
                                               vertical_traction,
                                               3.0,
                                               1e-3,
                                               density,
                                               solver,
                                               solver_options,
                                               operator_representation,
                                               MaterialInterpolation::simp,
                                               3.0,
                                               load_patch);
    using namespace dealii;
    Triangulation<3> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation,
      {subdivisions_x, subdivisions_y, subdivisions_z},
      Point<3>(0.0, 0.0, 0.0), Point<3>(2.0, 1.0, 1.0));
    FESystem<3> finite_element(FE_Q<3>(1), 3);
    DoFHandler<3> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    return {static_cast<unsigned int>(dof_handler.n_dofs()), result.compliance};
  }

  ElasticitySolidReanalysis3DResult solve_elasticity_solid_mask_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const std::vector<unsigned char> &cell_mask_zyx,
    const double young_modulus,
    const double poisson_ratio,
    const double vertical_traction,
    const LinearSolverType solver_type,
    const LinearSolverOptions &solver_options,
    const ElasticityLoadPatch3D &load_patch, const DomainGeometry3D &domain)
  {
    using namespace dealii;
    const std::size_t nx = subdivisions_x;
    const std::size_t ny = subdivisions_y;
    const std::size_t nz = subdivisions_z;
    if (nx == 0 || ny == 0 || nz == 0 ||
        nx > std::numeric_limits<std::size_t>::max() / ny ||
        nx * ny > std::numeric_limits<std::size_t>::max() / nz ||
        cell_mask_zyx.size() != nx * ny * nz ||
        !(std::isfinite(young_modulus) && young_modulus > 0.0) ||
        !(std::isfinite(poisson_ratio) && poisson_ratio > -1.0 &&
          poisson_ratio < 0.5) || !std::isfinite(vertical_traction))
      throw std::invalid_argument("invalid 3D solid reanalysis mesh or material");
    if (!(std::isfinite(load_patch.center_y) &&
          std::isfinite(load_patch.center_z) &&
          std::isfinite(load_patch.width_y) &&
          std::isfinite(load_patch.width_z) && load_patch.width_y > 0.0 &&
          load_patch.width_y <= 1.0 && load_patch.width_z > 0.0 &&
          load_patch.width_z <= 1.0 &&
          load_patch.center_y >= 0.5 * load_patch.width_y &&
          load_patch.center_y <= 1.0 - 0.5 * load_patch.width_y &&
          load_patch.center_z >= 0.5 * load_patch.width_z &&
          load_patch.center_z <= 1.0 - 0.5 * load_patch.width_z))
      throw std::invalid_argument("invalid 3D solid reanalysis load patch");

    unsigned int retained_cells = 0;
    for (const unsigned char value : cell_mask_zyx)
      {
        if (value > 1)
          throw std::invalid_argument(
            "3D solid reanalysis mask must contain only 0 or 1");
        retained_cells += value;
      }
    if (retained_cells == 0)
      throw std::invalid_argument("3D solid reanalysis mask is empty");

    const auto index = [subdivisions_x, subdivisions_y](
                         const unsigned int x,
                         const unsigned int y,
                         const unsigned int z) {
      return (static_cast<std::size_t>(z) * subdivisions_y + y) *
        subdivisions_x + x;
    };
    std::vector<unsigned char> visited(cell_mask_zyx.size(), 0);
    const auto first_solid = std::find(cell_mask_zyx.begin(),
                                       cell_mask_zyx.end(),
                                       static_cast<unsigned char>(1));
    std::queue<std::array<unsigned int, 3>> pending;
    const std::size_t first_index = static_cast<std::size_t>(
      std::distance(cell_mask_zyx.begin(), first_solid));
    const unsigned int first_x = first_index % subdivisions_x;
    const unsigned int first_y =
      (first_index / subdivisions_x) % subdivisions_y;
    const unsigned int first_z =
      first_index / (static_cast<std::size_t>(subdivisions_x) * subdivisions_y);
    pending.push({{first_x, first_y, first_z}});
    visited[first_index] = 1;
    unsigned int connected_cells = 0;
    constexpr std::array<std::array<int, 3>, 6> offsets = {{
      {{-1, 0, 0}}, {{1, 0, 0}}, {{0, -1, 0}},
      {{0, 1, 0}}, {{0, 0, -1}}, {{0, 0, 1}}}};
    while (!pending.empty())
      {
        const auto cell = pending.front();
        pending.pop();
        ++connected_cells;
        for (const auto &offset : offsets)
          {
            const int x = static_cast<int>(cell[0]) + offset[0];
            const int y = static_cast<int>(cell[1]) + offset[1];
            const int z = static_cast<int>(cell[2]) + offset[2];
            if (x < 0 || y < 0 || z < 0 ||
                x >= static_cast<int>(subdivisions_x) ||
                y >= static_cast<int>(subdivisions_y) ||
                z >= static_cast<int>(subdivisions_z))
              continue;
            const std::size_t neighbor = index(
              static_cast<unsigned int>(x), static_cast<unsigned int>(y),
              static_cast<unsigned int>(z));
            if (cell_mask_zyx[neighbor] && !visited[neighbor])
              {
                visited[neighbor] = 1;
                pending.push({{static_cast<unsigned int>(x),
                               static_cast<unsigned int>(y),
                               static_cast<unsigned int>(z)}});
              }
          }
      }
    if (connected_cells != retained_cells)
      throw std::invalid_argument(
        "3D solid reanalysis mask must be face-connected");

    const double y_min = load_patch.center_y - 0.5 * load_patch.width_y;
    const double y_max = load_patch.center_y + 0.5 * load_patch.width_y;
    const double z_min = load_patch.center_z - 0.5 * load_patch.width_z;
    const double z_max = load_patch.center_z + 0.5 * load_patch.width_z;
    bool has_support = false;
    bool has_load = false;
    if (!domain.is_valid())
      throw std::invalid_argument("invalid 3D solid domain");
    const auto &[width, height, depth] = domain.extent;
    const auto &[ox, oy, oz] = domain.origin;
    const double coordinate_tolerance = domain.tolerance();
    Triangulation<3> full_grid;
    GridGenerator::subdivided_hyper_rectangle(
      full_grid,
      {subdivisions_x, subdivisions_y, subdivisions_z},
      Point<3>(ox, oy, oz), Point<3>(ox+width, oy+height, oz+depth));
    std::set<Triangulation<3>::active_cell_iterator> cells_to_remove;
    for (const auto &cell : full_grid.active_cell_iterators())
      {
        const unsigned int x = static_cast<unsigned int>(std::llround(
          (cell->center()[0] - ox) / width * subdivisions_x - 0.5));
        const unsigned int y = static_cast<unsigned int>(std::llround(
          (cell->center()[1] - oy) / height * subdivisions_y - 0.5));
        const unsigned int z = static_cast<unsigned int>(std::llround(
          (cell->center()[2] - oz) / depth * subdivisions_z - 0.5));
        if (x >= subdivisions_x || y >= subdivisions_y || z >= subdivisions_z)
          throw std::runtime_error("could not map 3D solid cell to source mask");
        if (!cell_mask_zyx[index(x, y, z)])
          cells_to_remove.insert(cell);
      }
    Triangulation<3> triangulation;
    GridGenerator::create_triangulation_with_removed_cells(
      full_grid, cells_to_remove, triangulation);
    for (const auto &cell : triangulation.active_cell_iterators())
      for (const auto &face : cell->face_iterators())
        if (face->at_boundary())
          {
            const double x = face->center()[0];
            if (std::abs(x - ox) <= coordinate_tolerance)
              {
                face->set_boundary_id(1);
                has_support = true;
              }
            else if (std::abs(x - (ox+width)) <= coordinate_tolerance)
              {
                const auto intersection = clipped_face_patch_3d(
                  cell, domain.position(1, y_min), domain.position(1, y_max),
                  domain.position(2, z_min), domain.position(2, z_max));
                if (intersection.area() > 0.0)
                  {
                    face->set_boundary_id(2);
                    has_load = true;
                  }
              }
          }
    if (!has_support || !has_load)
      throw std::invalid_argument(
        "3D solid reanalysis must retain the clamp and centered load patch");

    FESystem<3> finite_element(FE_Q<3>(1), 3);
    DoFHandler<3> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    DynamicSparsityPattern dynamic_sparsity(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dynamic_sparsity);
    SparsityPattern sparsity;
    sparsity.copy_from(dynamic_sparsity);
    SparseMatrix<double> system_matrix(sparsity);
    Vector<double> system_rhs(dof_handler.n_dofs());
    Vector<double> solution(dof_handler.n_dofs());
    const QGauss<3> volume_quadrature(2);
    const QGauss<2> face_quadrature(2);
    FEValues<3> fe_values(finite_element, volume_quadrature,
                          update_gradients | update_JxW_values);
    const FEValuesExtractors::Vector displacement(0);
    const double lambda = young_modulus * poisson_ratio /
      ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
    const double mu = young_modulus / (2.0 * (1.0 + poisson_ratio));
    const unsigned int dofs_per_cell = finite_element.n_dofs_per_cell();
    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);
    std::vector<types::global_dof_index> dof_indices(dofs_per_cell);
    double applied_vertical_force = 0.0;
    double integrated_patch_area = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators())
      {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        for (const unsigned int i : fe_values.dof_indices())
          for (const unsigned int j : fe_values.dof_indices())
            for (const unsigned int q : fe_values.quadrature_point_indices())
              {
                const auto strain_i =
                  fe_values[displacement].symmetric_gradient(i, q);
                const auto strain_j =
                  fe_values[displacement].symmetric_gradient(j, q);
                cell_matrix(i, j) +=
                  (2.0 * mu * scalar_product(strain_i, strain_j) +
                   lambda * trace(strain_i) * trace(strain_j)) *
                  fe_values.JxW(q);
              }
        for (const auto &face : cell->face_iterators())
          if (face->at_boundary() && face->boundary_id() == 2)
            {
              const auto intersection = clipped_face_patch_3d(
                cell, domain.position(1, y_min), domain.position(1, y_max),
                domain.position(2, z_min), domain.position(2, z_max));
              const double area = add_clipped_traction_3d(
                finite_element, cell, intersection, face_quadrature,
                {{0.0, vertical_traction, 0.0}}, cell_rhs);
              integrated_patch_area += area;
              applied_vertical_force += vertical_traction * area;
            }
        cell->get_dof_indices(dof_indices);
        system_matrix.add(dof_indices, cell_matrix);
        system_rhs.add(dof_indices, cell_rhs);
      }
    const double expected_patch_area = load_patch.width_y * height *
      load_patch.width_z * depth;
    if (std::abs(integrated_patch_area - expected_patch_area) >
        1e-12 * std::max(1.0, expected_patch_area))
      throw std::invalid_argument(
        "3D solid reanalysis did not retain the complete clipped load patch");
    std::map<types::global_dof_index, double> boundary_values;
    const Functions::ZeroFunction<3> zero_displacement(3);
    VectorTools::interpolate_boundary_values(
      dof_handler, 1, zero_displacement, boundary_values);
    const IndexSet y_dofs = DoFTools::extract_dofs(
      dof_handler, finite_element.component_mask(FEValuesExtractors::Scalar(1)));
    SparseMatrix<double> unconstrained_matrix(sparsity);
    unconstrained_matrix.copy_from(system_matrix);
    const Vector<double> unconstrained_rhs(system_rhs);
    MatrixTools::apply_boundary_values(boundary_values,
                                       system_matrix,
                                       solution,
                                       system_rhs);
    solve_linear_system(system_matrix, system_rhs, solution,
                        solver_type, solver_options);
    Vector<double> residual(dof_handler.n_dofs());
    unconstrained_matrix.vmult(residual, solution);
    residual -= unconstrained_rhs;
    double free_residual_squared = 0.0;
    double load_norm_squared = 0.0;
    double vertical_support_reaction = 0.0;
    for (types::global_dof_index dof = 0; dof < dof_handler.n_dofs(); ++dof)
      {
        load_norm_squared += unconstrained_rhs(dof) * unconstrained_rhs(dof);
        if (boundary_values.count(dof) == 0)
          free_residual_squared += residual(dof) * residual(dof);
        else if (y_dofs.is_element(dof))
          vertical_support_reaction += residual(dof);
      }
    const double relative_free_residual = std::sqrt(free_residual_squared) /
      std::max(1.0, std::sqrt(load_norm_squared));
    const double force_scale = std::max(1.0, std::abs(applied_vertical_force));
    return {static_cast<unsigned int>(dof_handler.n_dofs()),
            retained_cells,
            unconstrained_rhs * solution,
            solution.linfty_norm(),
            applied_vertical_force,
            vertical_support_reaction,
            relative_free_residual,
            std::abs(vertical_support_reaction + applied_vertical_force) /
              force_scale};
  }

  StressEvaluation3D evaluate_elasticity_stress_3d(
    const unsigned int nx, const unsigned int ny, const unsigned int nz,
    const std::vector<double> &density, const StressConstraint3D &stress,
    const LinearOperatorRepresentation representation)
  {
    if (representation != LinearOperatorRepresentation::assembled &&
        representation != LinearOperatorRepresentation::matrix_free_portable)
      throw std::invalid_argument("unsupported 3D stress evaluation operator");
    LinearSolverOptions options;
    options.relative_tolerance = 1e-11;
    options.maximum_iterations = 3000;
    const auto state = evaluate_cantilever_3d(
      nx, ny, nz, 1., .3, -1., 3., 1e-3, density, LinearSolverType::cg_jacobi,
      options, representation, MaterialInterpolation::simp, 3., {}, 1, {}, {},
      nullptr, nullptr, {}, nullptr, &stress);
    return {state.stress, state.sensitivities};
  }

  DisplacementEvaluation3D evaluate_elasticity_displacement_3d(
    const unsigned int nx, const unsigned int ny, const unsigned int nz,
    const std::vector<double> &density, const DisplacementObjective3D &objective,
    const LinearOperatorRepresentation representation)
  {
    if (representation != LinearOperatorRepresentation::assembled &&
        representation != LinearOperatorRepresentation::matrix_free_portable)
      throw std::invalid_argument("unsupported displacement evaluation operator");
    LinearSolverOptions options;
    options.relative_tolerance = 1e-11;
    options.maximum_iterations = 3000;
    const auto state = evaluate_cantilever_3d(
      nx, ny, nz, 1.0, 0.3, -1.0, 3.0, 1e-3, density,
      LinearSolverType::cg_jacobi, options, representation,
      MaterialInterpolation::simp, 3.0, {}, 1, {}, {}, nullptr, &objective);
    return {state.displacement, state.sensitivities};
  }

  ElasticityOptimizationResult optimize_elasticity_displacement_3d(
    const unsigned int nx, const unsigned int ny, const unsigned int nz,
    const double young_modulus, const double poisson_ratio,
    const double vertical_traction, const double volume_fraction,
    const unsigned int iterations, const double filter_radius,
    const double move_limit, const bool use_cuda, const LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const LinearOperatorRepresentation representation, const double penalty,
    const ElasticityLoadPatch3D &patch, const double change_tolerance,
    const double minimum_stiffness_ratio, const double minimum_density,
    const unsigned int polynomial_degree, const bool on_the_fly_filter,
    const DisplacementObjective3D &objective, const DomainGeometry3D &domain,
    const std::vector<ElasticityLoadCase3D> &load_cases,
    const std::string &objective_case,
    const std::optional<StressConstraint3D> &stress,
    const std::vector<double> &initial_design)
  {
    if (!std::isfinite(objective.scale) || objective.scale <= 0.0 ||
        (objective.constraint && (!std::isfinite(objective.upper_bound) ||
                                  (objective.magnitude && objective.upper_bound < 0.0))) ||
        (representation != LinearOperatorRepresentation::assembled &&
         representation != LinearOperatorRepresentation::matrix_free_portable))
      throw std::invalid_argument("invalid 3D displacement objective");
    const auto run = [&](auto execution_space) {
      using ExecutionSpace = decltype(execution_space);
      return run_optimization_3d<ExecutionSpace>(
        nx, ny, nz, young_modulus, poisson_ratio, vertical_traction,
        volume_fraction, iterations, filter_radius, move_limit, solver,
        solver_options, representation, OptimizerType::moving_asymptotes,
        false, penalty, penalty, 0, MaterialInterpolation::simp, 3.0, -1.0, 0,
        {}, {}, patch, load_cases, change_tolerance, minimum_stiffness_ratio,
        minimum_density, polynomial_degree, on_the_fly_filter, {}, initial_design, &objective, domain,
        objective_case, stress ? &*stress : nullptr);
    };
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run(Kokkos::Cuda{});
#else
        throw std::invalid_argument("CUDA optimization requested but unavailable");
#endif
      }
    return run(Kokkos::Serial{});
  }

  ElasticityOptimizationResult optimize_elasticity_cantilever_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const double young_modulus,
    const double poisson_ratio,
    const double vertical_traction,
    const double volume_fraction,
    const unsigned int iterations,
    const double filter_radius,
    const double move_limit,
    const bool use_cuda,
    const LinearSolverType solver,
    const LinearSolverOptions &solver_options,
    const LinearOperatorRepresentation operator_representation,
    const OptimizerType optimizer_type,
    const bool sensitivity_filter,
    const double penalty,
    const double penalty_final,
    const unsigned int penalty_continuation_iterations,
    const MaterialInterpolation material_interpolation,
    const double ramp_parameter,
    const double ramp_parameter_final,
    const unsigned int ramp_parameter_continuation_iterations,
    const SmoothProjectionOptions &projection,
    const DensityRegularizationOptions &regularization,
    const ElasticityLoadPatch3D &load_patch,
    const double change_tolerance,
    const double minimum_stiffness_ratio,
    const double minimum_density,
    const std::vector<ElasticityLoadCase3D> &load_cases,
    const unsigned int polynomial_degree, const bool on_the_fly_filter,
    const DomainRegions3D &domain_regions,
    const std::vector<double> &initial_design, const DomainGeometry3D &domain,
    const bool spectral_gradient, const bool spectral_quasi_newton,
    const bool mma_line_search, const bool mma_scaled_regularization)
  {
    if (polynomial_degree < 1 || polynomial_degree > 2 ||
        (polynomial_degree > 1 &&
         operator_representation == LinearOperatorRepresentation::matrix_free_cpu))
      throw std::invalid_argument(
        "Q2 3D elasticity does not support matrix_free_cpu");
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return run_optimization_3d<Kokkos::Cuda>(subdivisions_x,
                                                  subdivisions_y,
                                                  subdivisions_z,
                                                  young_modulus,
                                                  poisson_ratio,
                                                  vertical_traction,
                                                  volume_fraction,
                                                  iterations,
                                                  filter_radius,
                                                  move_limit,
                                                  solver,
                                                  solver_options,
                                                  operator_representation,
                                                  optimizer_type,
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
                                                  load_cases,
                                                  change_tolerance,
                                                  minimum_stiffness_ratio,
                                                  minimum_density,
                                                  polynomial_degree,
                                                  on_the_fly_filter,
                                                  domain_regions,
                                                  initial_design, nullptr, domain, {}, nullptr,
                                                  spectral_gradient, spectral_quasi_newton, mma_line_search, mma_scaled_regularization);
#else
        throw std::invalid_argument("CUDA optimization requested but unavailable");
#endif
      }
    return run_optimization_3d<Kokkos::Serial>(subdivisions_x,
                                                subdivisions_y,
                                                subdivisions_z,
                                                young_modulus,
                                                poisson_ratio,
                                                vertical_traction,
                                                volume_fraction,
                                                iterations,
                                                filter_radius,
                                                move_limit,
                                                solver,
                                                solver_options,
                                                operator_representation,
                                                optimizer_type,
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
                                                load_cases,
                                                change_tolerance,
                                                minimum_stiffness_ratio,
                                                minimum_density,
                                                polynomial_degree,
                                                on_the_fly_filter,
                                                domain_regions,
                                                initial_design, nullptr, domain, {}, nullptr,
                                                spectral_gradient, spectral_quasi_newton, mma_line_search, mma_scaled_regularization);
  }

  ElasticityComplianceResult
  evaluate_elasticity_cantilever_compliance_multi_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const double young_modulus,
    const double poisson_ratio,
    const std::vector<ElasticityLoadCase3D> &load_cases,
    const std::vector<double> &design_density,
    const double filter_radius,
    const bool use_cuda,
    const unsigned int polynomial_degree)
  {
    if (use_cuda)
      {
#if defined(KOKKOS_ENABLE_CUDA)
        return evaluate_multi_load_compliance_3d<Kokkos::Cuda>(
          subdivisions_x, subdivisions_y, subdivisions_z, young_modulus,
          poisson_ratio, load_cases, design_density, filter_radius,
          polynomial_degree);
#else
        throw std::invalid_argument("CUDA evaluation requested but unavailable");
#endif
      }
    return evaluate_multi_load_compliance_3d<Kokkos::Serial>(
      subdivisions_x, subdivisions_y, subdivisions_z, young_modulus,
      poisson_ratio, load_cases, design_density, filter_radius,
      polynomial_degree);
  }

  void write_elasticity_density_vtu_3d(
    const unsigned int subdivisions_x,
    const unsigned int subdivisions_y,
    const unsigned int subdivisions_z,
    const std::vector<double> &physical_density,
    const std::string &file_path, const DomainGeometry3D &domain)
  {
    using namespace dealii;
    const std::size_t n_cells = static_cast<std::size_t>(subdivisions_x) *
      subdivisions_y * subdivisions_z;
    if (subdivisions_x == 0 || subdivisions_y == 0 || subdivisions_z == 0 ||
        !domain.is_valid() || file_path.empty() || physical_density.size() != n_cells)
      throw std::invalid_argument("invalid 3D elasticity density output inputs");
    for (const double density : physical_density)
      if (!std::isfinite(density) || density < 0.0 || density > 1.0)
        throw std::invalid_argument("3D physical densities must be in [0, 1]");

    Triangulation<3> triangulation;
    GridGenerator::subdivided_hyper_rectangle(
      triangulation,
      {subdivisions_x, subdivisions_y, subdivisions_z},
      Point<3>(domain.origin[0], domain.origin[1], domain.origin[2]),
      Point<3>(domain.position(0, 1.), domain.position(1, 1.), domain.position(2, 1.)));
    FE_Q<3> finite_element(1);
    DoFHandler<3> dof_handler(triangulation);
    dof_handler.distribute_dofs(finite_element);
    Vector<double> cell_density(triangulation.n_active_cells());
    for (const auto &cell : dof_handler.active_cell_iterators())
      cell_density(cell->active_cell_index()) =
        physical_density[cell->active_cell_index()];
    DataOut<3> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(cell_density, "density", DataOut<3>::type_cell_data);
    data_out.build_patches();
    std::ofstream output(file_path);
    if (!output)
      throw std::runtime_error("could not open 3D elasticity VTU output file");
    data_out.write_vtu(output);
    if (!output)
      throw std::runtime_error("failed while writing 3D elasticity VTU output");
  }
}
