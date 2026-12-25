#pragma once

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace topd2
{
  // Center-cell energy of an overlapping, uniformly enriched Q1 patch.
  // The pilot is deliberately bounded because it solves one system per parent.
  template <int dim>
  std::vector<double> local_patch_indicators(
    const std::array<unsigned int, dim> &counts,
    const std::array<double, dim> &lengths,
    const std::vector<double> &coefficient,
    const dealii::DoFHandler<dim> &dofs,
    const dealii::Vector<double> &solution,
    const bool elasticity, const double load, const double poisson)
  {
    using namespace dealii;
    const unsigned int cells = std::accumulate(counts.begin(), counts.end(), 1u,
                                               std::multiplies<unsigned int>());
    if (cells > 512 || coefficient.size() != cells)
      throw std::invalid_argument("patch indicator requires at most 512 coarse cells");
    const unsigned int components = elasticity ? dim : 1;
    constexpr unsigned int corners = 1u << dim;
    const unsigned int nlocal = corners*components;
    std::array<double, dim> h;
    std::array<unsigned int, dim> coarse_nodes, fine_nodes, fine_counts;
    for (unsigned int d = 0; d < dim; ++d)
      {
        h[d] = lengths[d]/(2*counts[d]);
        coarse_nodes[d] = counts[d]+1;
        fine_counts[d] = 2*counts[d];
        fine_nodes[d] = fine_counts[d]+1;
      }
    const auto size = [](const auto &shape) {
      return std::accumulate(shape.begin(), shape.end(), 1u, std::multiplies<unsigned int>());
    };
    const auto flatten = [](const auto &index, const auto &shape) {
      unsigned int result = 0, stride = 1;
      for (unsigned int d = 0; d < dim; ++d)
        { result += index[d]*stride; stride *= shape[d]; }
      return result;
    };
    const auto unflatten = [](unsigned int index, const auto &shape) {
      std::array<unsigned int, dim> result;
      for (unsigned int d = 0; d < dim; ++d)
        { result[d] = index%shape[d]; index /= shape[d]; }
      return result;
    };
    std::vector<double> coarse(size(coarse_nodes)*components, 0.);
    for (const auto &cell : dofs.active_cell_iterators())
      for (unsigned int v = 0; v < corners; ++v)
        {
          std::array<unsigned int, dim> index;
          for (unsigned int d = 0; d < dim; ++d)
            index[d] = std::lround(cell->vertex(v)[d]*counts[d]/lengths[d]);
          const unsigned int node = flatten(index, coarse_nodes);
          for (unsigned int c = 0; c < components; ++c)
            coarse[node*components+c] = solution[cell->vertex_dof_index(v,c)];
        }
    std::vector<double> prolong(size(fine_nodes)*components, 0.);
    for (unsigned int node = 0; node < size(fine_nodes); ++node)
      {
        const auto index = unflatten(node, fine_nodes);
        std::array<unsigned int, dim> parent;
        std::array<double, dim> xi;
        for (unsigned int d = 0; d < dim; ++d)
          {
            parent[d] = std::min(counts[d]-1, index[d]/2);
            xi[d] = .5*(index[d]-2*parent[d]);
          }
        for (unsigned int v = 0; v < corners; ++v)
          {
            auto corner = parent;
            double w = 1.;
            for (unsigned int d = 0; d < dim; ++d)
              { corner[d] += (v>>d)&1u; w *= ((v>>d)&1u) ? xi[d] : 1.-xi[d]; }
            const unsigned int cn = flatten(corner, coarse_nodes);
            for (unsigned int c = 0; c < components; ++c)
              prolong[node*components+c] += w*coarse[cn*components+c];
          }
      }
    FullMatrix<double> ke(nlocal, nlocal);
    double volume = 1., area = 1.;
    for (unsigned int d = 0; d < dim; ++d)
      { volume *= h[d]; if (d) area *= h[d]; }
    const double mu = 1./(2*(1+poisson));
    const double lambda = poisson/((1+poisson)*(1-2*poisson));
    for (unsigned int q = 0; q < corners; ++q)
      {
        std::array<double, dim> point;
        for (unsigned int d = 0; d < dim; ++d)
          point[d] = .5 + (((q>>d)&1u) ? 1. : -1.)*.5/std::sqrt(3.);
        std::array<std::array<double, dim>, corners> grad;
        for (unsigned int v = 0; v < corners; ++v)
          for (unsigned int d = 0; d < dim; ++d)
            {
              double g = (((v>>d)&1u) ? 1. : -1.)/h[d];
              for (unsigned int a = 0; a < dim; ++a)
                if (a != d) g *= ((v>>a)&1u) ? point[a] : 1.-point[a];
              grad[v][d] = g;
            }
        for (unsigned int a = 0; a < corners; ++a)
          for (unsigned int b = 0; b < corners; ++b)
            {
              double dot = 0.;
              for (unsigned int d = 0; d < dim; ++d) dot += grad[a][d]*grad[b][d];
              for (unsigned int i = 0; i < components; ++i)
                for (unsigned int j = 0; j < components; ++j)
                  ke(a*components+i,b*components+j) += volume/corners *
                    (elasticity ? mu*((i==j ? dot : 0.) + grad[a][j]*grad[b][i]) +
                                      lambda*grad[a][i]*grad[b][j] : dot);
            }
      }
    std::vector<double> indicators(cells, 0.);
    for (unsigned int p = 0; p < cells; ++p)
      {
        const auto parent = unflatten(p, counts);
        std::array<unsigned int, dim> lo, hi, patch_nodes;
        for (unsigned int d = 0; d < dim; ++d)
          {
            lo[d] = 2*(parent[d] ? parent[d]-1 : 0);
            hi[d] = 2*std::min(counts[d], parent[d]+2);
            patch_nodes[d] = hi[d]-lo[d]+1;
          }
        std::vector<int> map(size(patch_nodes)*components, -1);
        unsigned int free = 0;
        for (unsigned int n = 0; n < size(patch_nodes); ++n)
          {
            auto index = unflatten(n, patch_nodes);
            bool fixed = false;
            for (unsigned int d = 0; d < dim; ++d)
              {
                index[d] += lo[d];
                fixed |= (index[d] == lo[d] && lo[d] > 0) ||
                         (index[d] == hi[d] && hi[d] < fine_counts[d]);
              }
            fixed |= index[0] == 0;
            if (!fixed)
              for (unsigned int c = 0; c < components; ++c)
                map[n*components+c] = free++;
          }
        if (!free) continue;
        DynamicSparsityPattern dynamic(free);
        Vector<double> rhs(free), correction(free);
        struct Entry { unsigned int coefficient; std::vector<int> local; std::vector<unsigned int> global; };
        std::vector<Entry> entries;
        std::array<unsigned int, dim> patch_cells;
        for (unsigned int d = 0; d < dim; ++d) patch_cells[d] = hi[d]-lo[d];
        for (unsigned int c = 0; c < size(patch_cells); ++c)
          {
            auto index = unflatten(c, patch_cells);
            for (unsigned int d = 0; d < dim; ++d) index[d] += lo[d];
            auto cp = index;
            for (auto &v : cp) v /= 2;
            Entry entry{flatten(cp, counts), {}, {}};
            for (unsigned int v = 0; v < corners; ++v)
              {
                auto node = index, pn = index;
                for (unsigned int d = 0; d < dim; ++d)
                  { node[d] += (v>>d)&1u; pn[d] = node[d]-lo[d]; }
                const auto global = flatten(node, fine_nodes);
                const auto local = flatten(pn, patch_nodes);
                for (unsigned int a = 0; a < components; ++a)
                  { entry.local.push_back(map[local*components+a]);
                    entry.global.push_back(global*components+a); }
              }
            for (unsigned int i = 0; i < nlocal; ++i)
              if (entry.local[i] >= 0)
                {
                  double r = 0.;
                  for (unsigned int j = 0; j < nlocal; ++j)
                    {
                      r -= coefficient[entry.coefficient]*ke(i,j)*prolong[entry.global[j]];
                      if (entry.local[j] >= 0) dynamic.add(entry.local[i],entry.local[j]);
                    }
                  if (!elasticity) r += load*volume/corners;
                  else if (index[0]+1 == fine_counts[0] && ((i/components)&1u) &&
                           i%components == 1)
                    r += load*area/(corners/2);
                  rhs(entry.local[i]) += r;
                }
            entries.push_back(std::move(entry));
          }
        SparsityPattern pattern;
        pattern.copy_from(dynamic);
        SparseMatrix<double> matrix(pattern);
        for (const auto &entry : entries)
          for (unsigned int i = 0; i < nlocal; ++i)
            if (entry.local[i] >= 0)
              for (unsigned int j = 0; j < nlocal; ++j)
                if (entry.local[j] >= 0)
                  matrix.add(entry.local[i],entry.local[j],
                             coefficient[entry.coefficient]*ke(i,j));
        SparseDirectUMFPACK solver;
        solver.initialize(matrix);
        solver.vmult(correction, rhs);
        for (const auto &entry : entries)
          if (entry.coefficient == p)
            for (unsigned int i = 0; i < nlocal; ++i)
              if (entry.local[i] >= 0)
                for (unsigned int j = 0; j < nlocal; ++j)
                  if (entry.local[j] >= 0)
                    indicators[p] += coefficient[p]*ke(i,j)*
                      correction(entry.local[i])*correction(entry.local[j]);
        indicators[p] = std::max(0., indicators[p]);
      }
    return indicators;
  }
}
