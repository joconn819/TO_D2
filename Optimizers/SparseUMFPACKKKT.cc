#include "SparseUMFPACKKKT.hpp"

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <cmath>
#include <stdexcept>
#include <string>

namespace topd2::optimizers
{
  DenseVector sparse_umfpack_kkt_solve(
    const DenseMatrix &matrix,
    const DenseVector &right_hand_side)
  {
    const std::size_t size = right_hand_side.size();
    if (matrix.size() != size)
      throw std::invalid_argument(
        "sparse UMFPACK KKT system is not square");
    for (const auto &row : matrix)
      if (row.size() != size)
        throw std::invalid_argument(
          "sparse UMFPACK KKT system is not square");
    for (const double value : right_hand_side)
      if (!std::isfinite(value))
        throw std::invalid_argument(
          "sparse UMFPACK KKT right-hand side must be finite");
    if (size == 0)
      return {};

    try
      {
        dealii::DynamicSparsityPattern dynamic_pattern(size, size);
        for (std::size_t row = 0; row < size; ++row)
          for (std::size_t column = 0; column < size; ++column)
            {
              const double value = matrix[row][column];
              if (!std::isfinite(value))
                throw std::invalid_argument(
                  "sparse UMFPACK KKT matrix must be finite");
              if (value != 0.0)
                dynamic_pattern.add(row, column);
            }

        dealii::SparsityPattern sparsity_pattern;
        sparsity_pattern.copy_from(dynamic_pattern);
        dealii::SparseMatrix<double> sparse_matrix(sparsity_pattern);
        for (std::size_t row = 0; row < size; ++row)
          for (std::size_t column = 0; column < size; ++column)
            if (matrix[row][column] != 0.0)
              sparse_matrix.set(row, column, matrix[row][column]);

        dealii::Vector<double> rhs(size);
        dealii::Vector<double> solution(size);
        for (std::size_t i = 0; i < size; ++i)
          rhs[i] = right_hand_side[i];

        dealii::SparseDirectUMFPACK solver;
        solver.initialize(sparse_matrix);
        solver.vmult(solution, rhs);

        DenseVector result(size);
        for (std::size_t i = 0; i < size; ++i)
          result[i] = solution[i];
        return result;
      }
    catch (const std::invalid_argument &)
      {
        throw;
      }
    catch (const std::exception &error)
      {
        throw std::runtime_error(
          std::string("sparse UMFPACK KKT solve failed: ") + error.what());
      }
  }
}
