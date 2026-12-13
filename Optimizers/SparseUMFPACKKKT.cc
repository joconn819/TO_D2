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
  DenseVector sparse_umfpack_solve(const std::size_t dimension,
                                   const SparseRows &matrix,
                                   const DenseVector &right_hand_side)
  {
    auto solutions = sparse_umfpack_solve(
      dimension, matrix, std::vector<DenseVector>{right_hand_side});
    return std::move(solutions.front());
  }

  std::vector<DenseVector> sparse_umfpack_solve(
    const std::size_t dimension, const SparseRows &matrix,
    const std::vector<DenseVector> &right_hand_sides)
  {
    if (matrix.size() != dimension)
      throw std::invalid_argument("sparse UMFPACK system dimensions do not agree");
    for (const auto &rhs : right_hand_sides)
      {
        if (rhs.size() != dimension)
          throw std::invalid_argument("sparse UMFPACK system dimensions do not agree");
        for (const double value : rhs)
          if (!std::isfinite(value))
            throw std::invalid_argument("sparse UMFPACK right-hand side must be finite");
      }
    if (dimension == 0)
      return std::vector<DenseVector>(right_hand_sides.size());
    if (right_hand_sides.empty())
      return {};
    try
      {
        dealii::DynamicSparsityPattern dynamic_pattern(dimension, dimension);
        for (std::size_t row = 0; row < dimension; ++row)
          for (const auto &[column, value] : matrix[row])
            {
              if (column >= dimension || !std::isfinite(value))
                throw std::invalid_argument("sparse UMFPACK matrix entry is invalid");
              if (value != 0.0)
                dynamic_pattern.add(row, column);
            }

        dealii::SparsityPattern sparsity_pattern;
        sparsity_pattern.copy_from(dynamic_pattern);
        dealii::SparseMatrix<double> sparse_matrix(sparsity_pattern);
        for (std::size_t row = 0; row < dimension; ++row)
          for (const auto &[column, value] : matrix[row])
            if (value != 0.0)
              sparse_matrix.add(row, column, value);

        dealii::SparseDirectUMFPACK solver;
        solver.initialize(sparse_matrix);
        std::vector<DenseVector> results;
        results.reserve(right_hand_sides.size());
        dealii::Vector<double> rhs(dimension), solution(dimension);
        for (const auto &right_hand_side : right_hand_sides)
          {
            for (std::size_t i = 0; i < dimension; ++i)
              rhs[i] = right_hand_side[i];
            solver.vmult(solution, rhs);
            DenseVector result(dimension);
            for (std::size_t i = 0; i < dimension; ++i)
              result[i] = solution[i];
            results.push_back(std::move(result));
          }
        return results;
      }
    catch (const std::invalid_argument &)
      {
        throw;
      }
    catch (const std::exception &error)
      {
        throw std::runtime_error(
          std::string("sparse UMFPACK solve failed: ") + error.what());
      }
  }

  DenseVector sparse_umfpack_sparse_kkt_solve(
    const DenseMatrix &hessian, const SparseRows &constraints,
    const DenseVector &right_hand_side, const double regularization)
  {
    const std::size_t n = hessian.size();
    const std::size_t m = constraints.size();
    const std::size_t size = n + m;
    if (right_hand_side.size() != size ||
        !(std::isfinite(regularization) && regularization >= 0.0))
      throw std::invalid_argument("sparse UMFPACK KKT dimensions or regularization are invalid");
    for (const auto &row : hessian)
      if (row.size() != n)
        throw std::invalid_argument("sparse UMFPACK Hessian is not square");
    for (const double value : right_hand_side)
      if (!std::isfinite(value))
        throw std::invalid_argument("sparse UMFPACK KKT right-hand side must be finite");
    try
      {
        dealii::DynamicSparsityPattern dynamic_pattern(size, size);
        for (std::size_t i = 0; i < n; ++i)
          for (std::size_t j = 0; j < n; ++j)
            {
              if (!std::isfinite(hessian[i][j]))
                throw std::invalid_argument("sparse UMFPACK Hessian must be finite");
              if (hessian[i][j] != 0.0)
                dynamic_pattern.add(i, j);
            }
        for (std::size_t r = 0; r < m; ++r)
          {
            for (const auto &[column, value] : constraints[r])
              {
                if (column >= n || !std::isfinite(value))
                  throw std::invalid_argument("sparse UMFPACK constraint entry is invalid");
                if (value != 0.0)
                  {
                    dynamic_pattern.add(column, n + r);
                    dynamic_pattern.add(n + r, column);
                  }
              }
            dynamic_pattern.add(n + r, n + r);
          }

        dealii::SparsityPattern sparsity_pattern;
        sparsity_pattern.copy_from(dynamic_pattern);
        dealii::SparseMatrix<double> sparse_matrix(sparsity_pattern);
        for (std::size_t i = 0; i < n; ++i)
          for (std::size_t j = 0; j < n; ++j)
            if (hessian[i][j] != 0.0)
              sparse_matrix.set(i, j, hessian[i][j]);
        for (std::size_t r = 0; r < m; ++r)
          {
            for (const auto &[column, value] : constraints[r])
              if (value != 0.0)
                {
                  sparse_matrix.set(column, n + r, value);
                  sparse_matrix.set(n + r, column, value);
                }
            sparse_matrix.set(n + r, n + r, -regularization);
          }

        dealii::Vector<double> rhs(size), solution(size);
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
