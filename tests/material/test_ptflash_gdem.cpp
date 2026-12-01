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
 * \brief The GDEM promotion of successive substitution in PTFlash.
 *
 *        Near its fixed point successive substitution in ln K is a linear
 *        iteration u <- u* + A (u - u*). When A has at most two nonzero
 *        eigenvalues, three consecutive steps determine them, and one
 *        promotion lands on u*. The tests check this on synthetic linear
 *        iterations with two real eigenvalues, a complex pair and one
 *        eigenvalue (Aitken), that further eigenvalues only reduce the
 *        gain, and that a fit which does not converge is not promoted.
 *
 *        On a near-critical CO2, methane and decane feed, where plain
 *        successive substitution does not converge within its iteration
 *        limit, the gdem flash method converges to the split of ssi+newton.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashGdem
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/common/Exceptions.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <array>
#include <cmath>

namespace {

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;

class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::gdemPromotion_;
};

constexpr int size = 4;
using Vector = Dune::FieldVector<Scalar, size>;
using Matrix = Dune::FieldMatrix<Scalar, size, size>;

// u <- u* + A (u - u*), with A = V B V^-1 for a nonsymmetric, well-conditioned
// V, so the eigenvectors are not orthogonal.
class LinearIteration
{
public:
    explicit LinearIteration(const Matrix& eigenblocks)
        : fixed_point_{0.3, -1.2, 2.0, 0.7}
    {
        const Matrix eigenvectors{{1.0, 0.4, -0.2, 0.1},
                                  {0.3, 1.0, 0.5, -0.3},
                                  {-0.1, 0.2, 1.0, 0.4},
                                  {0.2, -0.3, 0.1, 1.0}};
        Matrix inverse = eigenvectors;
        inverse.invert();
        matrix_ = eigenvectors;
        matrix_.rightmultiply(eigenblocks);
        matrix_.rightmultiply(inverse);
    }

    const Vector& fixedPoint() const
    {
        return fixed_point_;
    }

    // The substitution step from u.
    Vector step(const Vector& u) const
    {
        Vector error = u - fixed_point_;
        Vector next = fixed_point_;
        matrix_.umv(error, next);
        return next - u;
    }

private:
    Vector fixed_point_;
    Matrix matrix_;
};

Matrix diagonal(const Scalar l0, const Scalar l1, const Scalar l2, const Scalar l3)
{
    Matrix blocks(0.0);
    blocks[0][0] = l0;
    blocks[1][1] = l1;
    blocks[2][2] = l2;
    blocks[3][3] = l3;
    return blocks;
}

// Three consecutive steps after warm-up steps. One warm-up step leaves the
// error in the span of the eigenvectors of the nonzero eigenvalues.
struct History
{
    Vector u; // the newest iterate, u^(n)
    Vector du0; // its step
    Vector du1;
    Vector du2;
};

History history(const LinearIteration& iteration, const int warmup_steps = 1)
{
    Vector u{1.0, 1.0, 1.0, 1.0};
    for (int step = 0; step < warmup_steps; ++step) {
        u += iteration.step(u);
    }
    History h;
    h.du2 = iteration.step(u);
    u += h.du2;
    h.du1 = iteration.step(u);
    u += h.du1;
    h.du0 = iteration.step(u);
    h.u = u;
    return h;
}

Scalar distance(const Vector& a, const Vector& b)
{
    return (a - b).two_norm();
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(TwoRealEigenvaluesExtrapolateToTheFixedPoint)
{
    const LinearIteration iteration(diagonal(0.95, 0.8, 0.0, 0.0));
    const auto h = history(iteration);
    const auto promotion = ExposedPtFlash::gdemPromotion_(h.du0, h.du1, h.du2);
    BOOST_REQUIRE(promotion.has_value());
    BOOST_CHECK(!promotion->single_eigenvalue);
    // lambda^2 + mu1 lambda + mu2 = (lambda - 0.95)(lambda - 0.8)
    BOOST_CHECK_CLOSE(promotion->mu1, -1.75, 1e-8);
    BOOST_CHECK_CLOSE(promotion->mu2, 0.76, 1e-8);

    const Vector promoted = h.u + promotion->log_k_step;
    BOOST_CHECK_SMALL(distance(promoted, iteration.fixedPoint()),
                      1e-10 * distance(h.u, iteration.fixedPoint()));
}

BOOST_AUTO_TEST_CASE(ComplexPairExtrapolatesToTheFixedPoint)
{
    // An oscillating iteration, eigenvalues 0.6 +- 0.7i.
    Matrix blocks(0.0);
    blocks[0][0] = 0.6;
    blocks[0][1] = -0.7;
    blocks[1][0] = 0.7;
    blocks[1][1] = 0.6;
    const LinearIteration iteration(blocks);
    const auto h = history(iteration);
    const auto promotion = ExposedPtFlash::gdemPromotion_(h.du0, h.du1, h.du2);
    BOOST_REQUIRE(promotion.has_value());
    BOOST_CHECK(!promotion->single_eigenvalue);
    BOOST_CHECK_CLOSE(promotion->mu1, -1.2, 1e-8);
    BOOST_CHECK_CLOSE(promotion->mu2, 0.85, 1e-8);

    const Vector promoted = h.u + promotion->log_k_step;
    BOOST_CHECK_SMALL(distance(promoted, iteration.fixedPoint()),
                      1e-10 * distance(h.u, iteration.fixedPoint()));
}

BOOST_AUTO_TEST_CASE(OneEigenvalueIsAitkenExtrapolation)
{
    // Parallel steps leave mu2 undetermined; the fit keeps one eigenvalue.
    const LinearIteration iteration(diagonal(0.9, 0.0, 0.0, 0.0));
    const auto h = history(iteration);
    const auto promotion = ExposedPtFlash::gdemPromotion_(h.du0, h.du1, h.du2);
    BOOST_REQUIRE(promotion.has_value());
    BOOST_CHECK(promotion->single_eigenvalue);
    BOOST_CHECK_CLOSE(promotion->mu1, -0.9, 1e-8);
    BOOST_CHECK_EQUAL(promotion->mu2, 0.0);

    const Vector promoted = h.u + promotion->log_k_step;
    BOOST_CHECK_SMALL(distance(promoted, iteration.fixedPoint()),
                      1e-10 * distance(h.u, iteration.fixedPoint()));
}

BOOST_AUTO_TEST_CASE(SmallerEigenvaluesReduceTheGain)
{
    // With two more, smaller eigenvalues the promotion is no longer exact.
    // Its error is the fit error times 1/(1 + mu1 + mu2), here 100, so it
    // gains only once the smaller eigenvalues have decayed; then one promotion
    // gains more than 20 substitution steps.
    const LinearIteration iteration(diagonal(0.95, 0.8, 0.1, 0.02));
    const auto h = history(iteration, /*warmup_steps=*/4);
    const auto promotion = ExposedPtFlash::gdemPromotion_(h.du0, h.du1, h.du2);
    BOOST_REQUIRE(promotion.has_value());

    const Vector promoted = h.u + promotion->log_k_step;
    Vector substituted = h.u;
    for (int step = 0; step < 20; ++step) {
        substituted += iteration.step(substituted);
    }
    const Scalar promoted_error = distance(promoted, iteration.fixedPoint());
    BOOST_TEST_MESSAGE("error before " << distance(h.u, iteration.fixedPoint())
                                       << ", after one promotion " << promoted_error
                                       << ", after 20 substitution steps "
                                       << distance(substituted, iteration.fixedPoint()));
    BOOST_CHECK_LT(promoted_error, distance(substituted, iteration.fixedPoint()));
}

BOOST_AUTO_TEST_CASE(DivergentFitIsNotPromoted)
{
    // (1 - 1.2)(1 - 0.5) < 0: the fitted iteration diverges.
    {
        const auto h = history(LinearIteration(diagonal(1.2, 0.5, 0.0, 0.0)));
        BOOST_CHECK(!ExposedPtFlash::gdemPromotion_(h.du0, h.du1, h.du2).has_value());
    }
    // Equal steps: the iteration drifts without converging (an eigenvalue
    // of one, mu1 = -1).
    {
        const Vector du{1e-3, -2e-3, 0.5e-3, 1e-3};
        BOOST_CHECK(!ExposedPtFlash::gdemPromotion_(du, du, du).has_value());
    }
}

BOOST_AUTO_TEST_CASE(VanishingStepsAreNotPromoted)
{
    const Vector zero(0.0);
    const Vector du0{1e-3, 0.0, -2e-3, 0.0};
    BOOST_CHECK(!ExposedPtFlash::gdemPromotion_(du0, zero, zero).has_value());
    BOOST_CHECK(!ExposedPtFlash::gdemPromotion_(zero, zero, zero).has_value());
}

BOOST_AUTO_TEST_CASE(ComponentsWithoutStepsStayPut)
{
    // Components absent from the feed keep K = 1, so their steps are zero.
    const LinearIteration iteration(diagonal(0.95, 0.8, 0.0, 0.0));
    auto h = history(iteration);
    for (auto* du : {&h.du0, &h.du1, &h.du2}) {
        (*du)[2] = 0.0;
    }
    const auto promotion = ExposedPtFlash::gdemPromotion_(h.du0, h.du1, h.du2);
    BOOST_REQUIRE(promotion.has_value());
    BOOST_CHECK_EQUAL(promotion->log_k_step[2], 0.0);
}

namespace {

using ScalarFluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using Flash = Opm::PTFlash<Scalar, FluidSystem>;
constexpr int numComponents = FluidSystem::numComponents;
constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;

// CO2, methane and decane with the data of the simple compositional decks.
void addCo2MethaneDecane()
{
    using CompParam = typename FluidSystem::ComponentParam;
    FluidSystem::init();
    FluidSystem::addComponent(CompParam{"CO2", 44.0, 304.128, 73.773e5, 0.09412, 0.22394});
    FluidSystem::addComponent(CompParam{"C1", 16.04, 190.564, 45.992e5, 0.09863, 0.01142});
    FluidSystem::addComponent(CompParam{"C10", 142.28, 617.7, 21.03e5, 0.6098, 0.4884});
}

// A cold start: no previous split, Wilson ratios.
ScalarFluidState coldStart(const Scalar pressure,
                           const Scalar temperature,
                           const std::array<Scalar, numComponents>& z)
{
    ScalarFluidState fs;
    fs.setTemperature(temperature);
    fs.setPressure(oilPhaseIdx, pressure);
    fs.setPressure(gasPhaseIdx, pressure);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, /*eosRegionIdx=*/0));
    }
    fs.setLvalue(-1.0);
    return fs;
}

} // anonymous namespace

// Close to the critical point of this feed the substitution steps shrink by
// a factor close to one; plain substitution needs more than its 100
// iterations, and GDEM promotion gets there in a few tens.
BOOST_AUTO_TEST_CASE(GdemConvergesWhereSubstitutionStalls)
{
    addCo2MethaneDecane();
    constexpr Scalar pressure = 220e5;
    constexpr Scalar temperature = 350.0;
    constexpr std::array<Scalar, numComponents> z = {0.4, 0.5, 0.1};
    constexpr Scalar flashTolerance = 1e-8;
    constexpr Scalar parityTolerance = 1e-6;

    {
        auto fs = coldStart(pressure, temperature, z);
        BOOST_CHECK_THROW(Flash::flash_solve_scalar(
                              fs, Opm::PTFlashMethod::Ssi, flashTolerance, /*eosRegionIdx=*/0),
                          Opm::NumericalProblem);
    }

    auto reference = coldStart(pressure, temperature, z);
    BOOST_REQUIRE(!Flash::flash_solve_scalar(
        reference, Opm::PTFlashMethod::SsiNewton, flashTolerance, /*eosRegionIdx=*/0));

    auto fs = coldStart(pressure, temperature, z);
    bool singlePhase = true;
    BOOST_REQUIRE_NO_THROW(singlePhase = Flash::flash_solve_scalar(
                               fs, Opm::PTFlashMethod::Gdem, flashTolerance, /*eosRegionIdx=*/0));
    BOOST_REQUIRE(!singlePhase);

    const Scalar L = fs.L();
    BOOST_CHECK(L > 0.0 && L < 1.0);
    BOOST_CHECK_SMALL(L - reference.L(), parityTolerance);
    Scalar sumX = 0.0;
    Scalar sumY = 0.0;
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        BOOST_TEST_CONTEXT("component " << compIdx)
        {
            const Scalar x = fs.moleFraction(oilPhaseIdx, compIdx);
            const Scalar y = fs.moleFraction(gasPhaseIdx, compIdx);
            sumX += x;
            sumY += y;
            BOOST_CHECK_SMALL(x - reference.moleFraction(oilPhaseIdx, compIdx), parityTolerance);
            BOOST_CHECK_SMALL(y - reference.moleFraction(gasPhaseIdx, compIdx), parityTolerance);
            // Mass balance and equal fugacities, from the stored coefficients.
            BOOST_CHECK_SMALL(L * x + (1.0 - L) * y - z[compIdx], 1e-10);
            const Scalar fugacityRatio = x * fs.fugacityCoefficient(oilPhaseIdx, compIdx)
                / (y * fs.fugacityCoefficient(gasPhaseIdx, compIdx));
            BOOST_CHECK_SMALL(fugacityRatio - 1.0, 10 * flashTolerance);
        }
    }
    BOOST_CHECK_SMALL(sumX - 1.0, 1e-12);
    BOOST_CHECK_SMALL(sumY - 1.0, 1e-12);
}
