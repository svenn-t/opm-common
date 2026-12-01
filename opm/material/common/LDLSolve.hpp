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

namespace Opm {

/*!
 * \brief Solves \f$B w = r\f$ for a small, dense, symmetric positive-definite
 *        \f$B\f$ by the factorisation \f$B = L D L^T\f$.
 *
 * \f$L\f$ is unit lower triangular and \f$D\f$ diagonal. Only the lower
 * triangle of \p matrix is read. The cost is about half that of Gaussian
 * elimination, and no square roots are taken, unlike in a Cholesky
 * factorisation.
 *
 * There is no pivoting: a pivot \f$D_{kk}\f$ that is not finite, or not above
 * \p pivotTolerance times \f$|B_{kk}|\f$, means that \f$B\f$ is not
 * (numerically) positive definite, and the solve stops.
 *
 * \param matrix The symmetric matrix \f$B\f$, taken by value as the
 *               factorisation overwrites it.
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
    // Overwrite the strict lower triangle of matrix with L and its diagonal with D.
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

    // L z = r, then D L^T w = z.
    Dune::FieldVector<Scalar, size> work = rhs;
    for (int rowIdx = 0; rowIdx < size; ++rowIdx) {
        for (int k = 0; k < rowIdx; ++k) {
            work[rowIdx] -= matrix[rowIdx][k] * work[k];
        }
    }
    for (int rowIdx = size - 1; rowIdx >= 0; --rowIdx) {
        work[rowIdx] /= matrix[rowIdx][rowIdx];
        for (int k = rowIdx + 1; k < size; ++k) {
            work[rowIdx] -= matrix[k][rowIdx] * work[k];
        }
    }
    solution = work;
    return true;
}

} // namespace Opm

#endif // OPM_MATERIAL_LDL_SOLVE_HPP
