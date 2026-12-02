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
 *
 * \brief The \f$L D L^T\f$ solve of a small symmetric positive-definite
 *        system, for one or several right-hand sides, which reports a
 *        matrix that is not positive definite.
 */
#include "config.h"

#define BOOST_TEST_MODULE LDLSolve
#include <boost/test/unit_test.hpp>

#include <opm/material/common/LDLSolve.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

using Scalar = double;

BOOST_AUTO_TEST_CASE(MatchesGaussianElimination)
{
    using Matrix = Dune::FieldMatrix<Scalar, 4, 4>;
    using Vector = Dune::FieldVector<Scalar, 4>;
    // G^T G + I is symmetric positive definite.
    const Matrix factor{{2., -1., 0.5, 3.},
                        {0., 1.5, -2., 1.},
                        {1., 0., 4., -0.5},
                        {-3., 2., 1., 0.25}};
    Matrix matrix(0.);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            for (int k = 0; k < 4; ++k) {
                matrix[i][j] += factor[k][i] * factor[k][j];
            }
        }
        matrix[i][i] += 1.;
    }
    const Vector rhs{1., -2., 0.5, 3.};

    Vector ldlt(0.);
    BOOST_REQUIRE(Opm::LDLSolve(matrix, ldlt, rhs));
    Vector gauss(0.);
    matrix.solve(gauss, rhs);
    for (int i = 0; i < 4; ++i) {
        BOOST_CHECK_CLOSE(ldlt[i], gauss[i], 1e-10);
    }
}

// Only the lower triangle is read.
BOOST_AUTO_TEST_CASE(ReadsTheLowerTriangle)
{
    using Matrix = Dune::FieldMatrix<Scalar, 3, 3>;
    using Vector = Dune::FieldVector<Scalar, 3>;
    const Matrix symmetric{{4., 1., -1.}, {1., 3., 0.5}, {-1., 0.5, 2.}};
    Matrix lower = symmetric;
    lower[0][1] = lower[0][2] = lower[1][2] = 1e30;
    const Vector rhs{1., 2., 3.};

    Vector fromSymmetric(0.);
    Vector fromLower(0.);
    BOOST_REQUIRE(Opm::LDLSolve(symmetric, fromSymmetric, rhs));
    BOOST_REQUIRE(Opm::LDLSolve(lower, fromLower, rhs));
    for (int i = 0; i < 3; ++i) {
        BOOST_CHECK_EQUAL(fromLower[i], fromSymmetric[i]);
    }
}

BOOST_AUTO_TEST_CASE(ReportsAMatrixThatIsNotPositiveDefinite)
{
    using Matrix = Dune::FieldMatrix<Scalar, 2, 2>;
    using Vector = Dune::FieldVector<Scalar, 2>;
    const Vector rhs{1., 1.};
    // Eigenvalues 3 and -1.
    const Matrix indefinite{{1., 2.}, {2., 1.}};
    // Eigenvalues 2 and 0.
    const Matrix singular{{1., 1.}, {1., 1.}};
    // Eigenvalues -1 and -2.
    const Matrix negativeDefinite{{-1., 0.}, {0., -2.}};
    for (const auto& matrix : {indefinite, singular, negativeDefinite}) {
        Vector solution{7., 7.};
        BOOST_CHECK(!Opm::LDLSolve(matrix, solution, rhs));
        BOOST_CHECK_EQUAL(solution[0], 7.);
        BOOST_CHECK_EQUAL(solution[1], 7.);
    }
}

// One factorisation for several right-hand sides gives the solves of the
// columns one by one.
BOOST_AUTO_TEST_CASE(SeveralRightHandSidesMatchColumnSolves)
{
    using Matrix = Dune::FieldMatrix<Scalar, 3, 3>;
    using Vector = Dune::FieldVector<Scalar, 3>;
    using RightHandSides = Dune::FieldMatrix<Scalar, 3, 4>;
    const Matrix matrix{{4., 1., -1.}, {1., 3., 0.5}, {-1., 0.5, 2.}};
    const RightHandSides rhs{{1., 0., -2., 0.5}, {2., 1., 0., -1.}, {3., -1., 1., 0.}};

    RightHandSides solution(0.);
    BOOST_REQUIRE(Opm::LDLSolve(matrix, solution, rhs));
    for (int colIdx = 0; colIdx < 4; ++colIdx) {
        Vector column;
        for (int rowIdx = 0; rowIdx < 3; ++rowIdx) {
            column[rowIdx] = rhs[rowIdx][colIdx];
        }
        Vector expected(0.);
        BOOST_REQUIRE(Opm::LDLSolve(matrix, expected, column));
        for (int rowIdx = 0; rowIdx < 3; ++rowIdx) {
            BOOST_CHECK_CLOSE(solution[rowIdx][colIdx], expected[rowIdx], 1e-12);
        }
    }
}

BOOST_AUTO_TEST_CASE(SeveralRightHandSidesReportAMatrixThatIsNotPositiveDefinite)
{
    using Matrix = Dune::FieldMatrix<Scalar, 2, 2>;
    using RightHandSides = Dune::FieldMatrix<Scalar, 2, 3>;
    const Matrix indefinite{{1., 2.}, {2., 1.}};
    const RightHandSides rhs{{1., 0., 2.}, {0., 1., 3.}};
    RightHandSides solution(7.);
    BOOST_CHECK(!Opm::LDLSolve(indefinite, solution, rhs));
    for (int rowIdx = 0; rowIdx < 2; ++rowIdx) {
        for (int colIdx = 0; colIdx < 3; ++colIdx) {
            BOOST_CHECK_EQUAL(solution[rowIdx][colIdx], 7.);
        }
    }
}

// A factorisation kept for later solves gives the same result as LDLSolve().
BOOST_AUTO_TEST_CASE(FactorThenSubstitute)
{
    using Matrix = Dune::FieldMatrix<Scalar, 3, 3>;
    using Vector = Dune::FieldVector<Scalar, 3>;
    const Matrix matrix{{4., 1., -1.}, {1., 3., 0.5}, {-1., 0.5, 2.}};
    const Vector rhs{1., -2., 0.5};
    Matrix factor = matrix;
    BOOST_REQUIRE(Opm::LDLFactor(factor));
    Vector substituted = rhs;
    Opm::LDLSubstitute(factor, substituted);
    Vector solved(0.);
    BOOST_REQUIRE(Opm::LDLSolve(matrix, solved, rhs));
    for (int i = 0; i < 3; ++i) {
        BOOST_CHECK_EQUAL(substituted[i], solved[i]);
    }
}
