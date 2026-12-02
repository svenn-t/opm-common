// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 NORCE.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 * \copydoc Opm::LDLSolve
 */
#ifndef OPM_MATERIAL_LDL_SOLVE_HPP
#define OPM_MATERIAL_LDL_SOLVE_HPP

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <cmath>
#include <type_traits>

namespace Opm {

/*!
 * \brief Factorises a small, dense, symmetric positive-definite \f$B\f$ in
 *        place as \f$B = L D L^T\f$.
 *
 * \f$L\f$ is unit lower triangular and \f$D\f$ diagonal. Only the lower
 * triangle of \p matrix is read; afterwards its strict lower triangle holds
 * \f$L\f$ and its diagonal holds \f$D\f$, as LDLSubstitute() expects. The
 * cost is about half that of Gaussian elimination, and no square roots are
 * taken, unlike in a Cholesky factorisation.
 *
 * There is no pivoting: a pivot \f$D_{kk}\f$ that is not finite, or not above
 * \p pivotTolerance times \f$|B_{kk}|\f$, means that \f$B\f$ is not
 * (numerically) positive definite, and the factorisation stops.
 *
 * \param[in,out] matrix The symmetric matrix \f$B\f$, then its factors;
 *                       partly overwritten when the factorisation fails.
 * \param pivotTolerance The smallest accepted pivot, relative to its diagonal entry.
 *
 * \return Whether \f$B\f$ was positive definite.
 */
template <class Scalar, int size>
bool LDLFactor(Dune::FieldMatrix<Scalar, size, size>& matrix,
               const Scalar pivotTolerance = 1e-12)
{
    for (int colIdx = 0; colIdx < size; ++colIdx) {
        const Scalar diagonal = matrix[colIdx][colIdx];
        Scalar pivot = diagonal;
        for (int k = 0; k < colIdx; ++k) {
            pivot -= matrix[colIdx][k] * matrix[colIdx][k] * matrix[k][k];
        }
        if (!std::isfinite(pivot) || !(pivot > pivotTolerance * std::abs(diagonal))) {
            return false;
        }
        matrix[colIdx][colIdx] = pivot;
        for (int rowIdx = colIdx + 1; rowIdx < size; ++rowIdx) {
            Scalar entry = matrix[rowIdx][colIdx];
            for (int k = 0; k < colIdx; ++k) {
                entry -= matrix[rowIdx][k] * matrix[colIdx][k] * matrix[k][k];
            }
            matrix[rowIdx][colIdx] = entry / pivot;
        }
    }
    return true;
}

/*!
 * \brief Solves \f$L D L^T w = r\f$ in place, with the factors from
 *        LDLFactor().
 *
 * \param factor The output of a successful LDLFactor().
 * \param[in,out] rhs \f$r\f$, then \f$w\f$: a
 *        `Dune::FieldVector<Scalar, size>`, or a
 *        `Dune::FieldMatrix<Scalar, size, m>` whose \f$m\f$ columns are solved
 *        together.
 */
template <class Scalar, int size, class RightHandSide>
void LDLSubstitute(const Dune::FieldMatrix<Scalar, size, size>& factor, RightHandSide& rhs)
{
    // rhs[row] is a number for a vector and a row for a matrix.
    const auto subtract = [&rhs](const int rowIdx, const int k, const Scalar coefficient) {
        if constexpr (std::is_same_v<RightHandSide, Dune::FieldVector<Scalar, size>>) {
            rhs[rowIdx] -= coefficient * rhs[k];
        } else {
            rhs[rowIdx].axpy(-coefficient, rhs[k]);
        }
    };
    // L z = r, then D L^T w = z.
    for (int rowIdx = 0; rowIdx < size; ++rowIdx) {
        for (int k = 0; k < rowIdx; ++k) {
            subtract(rowIdx, k, factor[rowIdx][k]);
        }
    }
    for (int rowIdx = size - 1; rowIdx >= 0; --rowIdx) {
        rhs[rowIdx] /= factor[rowIdx][rowIdx];
        for (int k = rowIdx + 1; k < size; ++k) {
            subtract(rowIdx, k, factor[k][rowIdx]);
        }
    }
}

/*!
 * \brief Solves \f$B w = r\f$ for a small, dense, symmetric positive-definite
 *        \f$B\f$ by LDLFactor() and LDLSubstitute().
 *
 * \param matrix The symmetric matrix \f$B\f$, taken by value as the
 *               factorisation overwrites it. Only its lower triangle is read.
 * \param[out] solution \f$w\f$; unchanged when the solve fails.
 * \param rhs The right-hand side \f$r\f$.
 * \param pivotTolerance The smallest accepted pivot, relative to its diagonal entry.
 *
 * \return Whether \f$B\f$ was positive definite and \p solution was set.
 */
template <class Scalar, int size>
bool LDLSolve(Dune::FieldMatrix<Scalar, size, size> matrix,
              Dune::FieldVector<Scalar, size>& solution,
              const Dune::FieldVector<Scalar, size>& rhs,
              const Scalar pivotTolerance = 1e-12)
{
    if (!LDLFactor(matrix, pivotTolerance)) {
        return false;
    }
    solution = rhs;
    LDLSubstitute(matrix, solution);
    return true;
}

/*!
 * \brief Solves \f$B W = R\f$ for several right-hand sides with one
 *        factorisation of \f$B\f$.
 *
 * As the vector LDLSolve(), with the \f$m\f$ columns of \p rhs solved
 * together; \p solution is unchanged when the solve fails.
 */
template <class Scalar, int size, int numRhs>
bool LDLSolve(Dune::FieldMatrix<Scalar, size, size> matrix,
              Dune::FieldMatrix<Scalar, size, numRhs>& solution,
              const Dune::FieldMatrix<Scalar, size, numRhs>& rhs,
              const Scalar pivotTolerance = 1e-12)
{
    if (!LDLFactor(matrix, pivotTolerance)) {
        return false;
    }
    solution = rhs;
    LDLSubstitute(matrix, solution);
    return true;
}

} // namespace Opm

#endif // OPM_MATERIAL_LDL_SOLVE_HPP
