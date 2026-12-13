#include "SparseUMFPACKKKT.hpp"

#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>

#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

namespace topd2::optimizers
{
  namespace
  {
    struct SparseSchurFactorization
    {
      explicit SparseSchurFactorization(
        const std::vector<std::map<std::size_t, double>> &entries,
        const std::size_t dimension)
        : dimension(dimension)
      {
        dealii::DynamicSparsityPattern dynamic_pattern(dimension, dimension);
        for (std::size_t row = 0; row < dimension; ++row)
          {
            dynamic_pattern.add(row, row);
            for (const auto &[column, value] : entries[row])
              if (value != 0.0)
                dynamic_pattern.add(row, column);
          }
        sparsity.copy_from(dynamic_pattern);
        matrix.reinit(sparsity);
        for (std::size_t row = 0; row < dimension; ++row)
          for (const auto &[column, value] : entries[row])
            matrix.set(row, column, value);
        solver.initialize(matrix);
      }

      DenseVector solve(const DenseVector &right_hand_side)
      {
        if (right_hand_side.size() != dimension)
          throw std::invalid_argument("sparse Schur right-hand side has wrong size");
        for (const double value : right_hand_side)
          if (!std::isfinite(value))
            throw std::invalid_argument("sparse Schur right-hand side must be finite");
        dealii::Vector<double> rhs(dimension), solution(dimension);
        for (std::size_t i = 0; i < dimension; ++i)
          rhs[i] = right_hand_side[i];
        try
          {
            solver.vmult(solution, rhs);
          }
        catch (const std::exception &error)
          {
            throw std::runtime_error(
              std::string("sparse UMFPACK Schur solve failed: ") + error.what());
          }
        DenseVector result(dimension);
        for (std::size_t i = 0; i < dimension; ++i)
          result[i] = solution[i];
        return result;
      }

      std::size_t dimension;
      dealii::SparsityPattern sparsity;
      dealii::SparseMatrix<double> matrix;
      dealii::SparseDirectUMFPACK solver;
    };
  }

  SparseSchurSolve make_sparse_umfpack_schur_preconditioner(
    const SparseRows &constraints, const DenseVector &hessian_diagonal,
    const double regularization)
  {
    return make_sparse_umfpack_schur_preconditioner(
      constraints, hessian_diagonal, regularization, {});
  }

  SparseSchurSolve make_sparse_umfpack_schur_preconditioner(
    const SparseRows &constraints, const DenseVector &hessian_diagonal,
    const double regularization,
    const std::function<DenseVector(const DenseVector &)> &apply_inverse_hessian)
  {
    if (!(std::isfinite(regularization) && regularization >= 0.0))
      throw std::invalid_argument("sparse Schur regularization must be finite and nonnegative");
    for (const double value : hessian_diagonal)
      if (!(std::isfinite(value) && value > 0.0))
        throw std::invalid_argument("sparse Schur Hessian diagonal must be finite and positive");
    const std::size_t n = hessian_diagonal.size();
    const std::size_t m = constraints.size();
    if (m == 0)
      return [](const DenseVector &rhs) {
        if (!rhs.empty())
          throw std::invalid_argument("empty sparse Schur right-hand side must be empty");
        return DenseVector{};
      };

    std::vector<std::vector<std::pair<std::size_t, double>>> by_column(n);
    for (std::size_t row = 0; row < m; ++row)
      {
        std::size_t previous = 0;
        bool first = true;
        for (const auto &[column, value] : constraints[row])
          {
            if (column >= n || !std::isfinite(value) ||
                (!first && column <= previous))
              throw std::invalid_argument(
                "sparse Schur rows must be finite, sorted, unique, and in range");
            previous = column;
            first = false;
            if (value != 0.0)
              by_column[column].emplace_back(row, value);
          }
      }

    std::vector<std::map<std::size_t, double>> schur_entries(m);
    if (apply_inverse_hessian)
      {
        std::vector<DenseVector> inverse_constraint_rows;
        inverse_constraint_rows.reserve(m);
        for (std::size_t row = 0; row < m; ++row)
          {
            DenseVector transpose_row(n, 0.0);
            for (const auto &[column, value] : constraints[row])
              transpose_row[column] = value;
            auto response = apply_inverse_hessian(transpose_row);
            if (response.size() != n)
              throw std::runtime_error(
                "inverse Hessian operator returned the wrong size for Schur assembly");
            for (const double value : response)
              if (!std::isfinite(value))
                throw std::runtime_error(
                  "inverse Hessian operator returned a non-finite Schur column");
            inverse_constraint_rows.push_back(std::move(response));
          }
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t j = i; j < m; ++j)
            {
              double ij = 0.0, ji = 0.0;
              for (const auto &[column, value] : constraints[i])
                ij += value * inverse_constraint_rows[j][column];
              for (const auto &[column, value] : constraints[j])
                ji += value * inverse_constraint_rows[i][column];
              const double contribution = 0.5 * (ij + ji);
              if (!std::isfinite(contribution))
                throw std::invalid_argument("sparse Schur contribution is non-finite");
              if (contribution != 0.0)
                {
                  schur_entries[i][j] = contribution;
                  if (i != j)
                    schur_entries[j][i] = contribution;
                }
            }
      }
    else
      for (std::size_t column = 0; column < n; ++column)
        {
          const auto &column_entries = by_column[column];
          for (std::size_t i = 0; i < column_entries.size(); ++i)
            for (std::size_t j = i; j < column_entries.size(); ++j)
              {
                const auto [row_i, value_i] = column_entries[i];
                const auto [row_j, value_j] = column_entries[j];
                const double contribution = value_i * value_j /
                  hessian_diagonal[column];
                if (!std::isfinite(contribution))
                  throw std::invalid_argument("sparse Schur contribution is non-finite");
                schur_entries[row_i][row_j] += contribution;
                if (row_i != row_j)
                  schur_entries[row_j][row_i] += contribution;
              }
        }
    for (std::size_t row = 0; row < m; ++row)
      schur_entries[row][row] += regularization;
    for (const auto &row : schur_entries)
      for (const auto &[column, value] : row)
        {
          (void)column;
          if (!std::isfinite(value))
            throw std::invalid_argument("assembled sparse Schur matrix is non-finite");
        }
    auto factorization = std::make_shared<SparseSchurFactorization>(
      schur_entries, m);
    return [factorization = std::move(factorization)](
             const DenseVector &rhs) {
      return factorization->solve(rhs);
    };
  }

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
