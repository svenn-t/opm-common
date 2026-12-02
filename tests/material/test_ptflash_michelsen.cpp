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
 * \brief Michelsen's Newton method for the two-phase flash, in the
 *        logarithms of the equilibrium ratios. Its Jacobian is
 *        \f$J = B A^{-1}\f$ with a symmetric \f$B\f$ built from the
 *        derivatives of \f$\ln \phi\f$ in the phase mole numbers, and the
 *        step solves \f$B\f$ by an \f$L D L^T\f$ factorisation.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashMichelsen
#include <boost/test/unit_test.hpp>

#include <opm/common/Exceptions.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/RachfordRice.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <algorithm>
#include <array>
#include <cmath>

namespace {

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using ScalarFluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using Composition = std::array<Scalar, numComponents>;
using ComponentVector = Dune::FieldVector<Scalar, numComponents>;
using ComponentMatrix = Dune::FieldMatrix<Scalar, numComponents, numComponents>;
using PTFlashMethod = Opm::PTFlashMethod;

class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::assembleMichelsen_;
    using Base::computeLiquidVapor_;
    using Base::lnFugacityCoefficients_;
    using Base::michelsenNewtonComposition_;
};

// Methane, propane and eicosane from their pure-component data.
struct Fixture
{
    Fixture()
    {
        using CompParam = typename FluidSystem::ComponentParam;
        FluidSystem::init();
        FluidSystem::addComponent(CompParam{"C1", 16.043, 190.56, 45.99e5, 0.0986, 0.0115});
        FluidSystem::addComponent(CompParam{"C3", 44.097, 369.83, 42.48e5, 0.2000, 0.1523});
        FluidSystem::addComponent(CompParam{"C20", 282.55, 768.0, 11.6e5, 1.17, 0.907});
    }
};

constexpr Scalar pressure = 100.e5;
constexpr Scalar temperature = 350.;
constexpr Composition liquid{0.4, 0.3, 0.3};
constexpr Composition vapour{0.9, 0.08, 0.02};

ScalarFluidState makeState(const Composition& x, const Composition& y)
{
    ScalarFluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, pressure);
    fs.setPressure(FluidSystem::gasPhaseIdx, pressure);
    fs.setTemperature(temperature);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, x[compIdx]);
        fs.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, y[compIdx]);
    }
    return fs;
}

// ln(phi) of a phase whose mole numbers are n, normalised to mole fractions.
Composition lnPhiOfMoleNumbers(const unsigned phaseIdx, const Composition& n)
{
    Scalar total = 0.;
    for (const auto moles : n) {
        total += moles;
    }
    Composition fractions;
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fractions[compIdx] = n[compIdx] / total;
    }
    const auto fs = phaseIdx == FluidSystem::oilPhaseIdx ? makeState(fractions, vapour)
                                                         : makeState(liquid, fractions);
    const auto lnPhi = ExposedPtFlash::lnFugacityCoefficients_(fs, phaseIdx, /*eosRegionIdx=*/0);
    Composition result;
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        result[compIdx] = lnPhi.value[compIdx];
    }
    return result;
}


// A feed that splits into a methane-rich vapour and an eicosane-rich liquid.
constexpr Composition feed{0.7, 0.2, 0.1};

ComponentVector toVector(const Composition& values)
{
    ComponentVector result;
    std::copy(values.begin(), values.end(), result.begin());
    return result;
}

// A state without a previous split, so the flash starts with stability analysis.
ScalarFluidState makeFeedState(const Composition& z,
                               const Scalar oilPressure,
                               const Scalar gasPressure,
                               const Scalar T)
{
    ScalarFluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, oilPressure);
    fs.setPressure(FluidSystem::gasPhaseIdx, gasPressure);
    fs.setTemperature(T);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
    }
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, /*eosRegionIdx=*/0));
    }
    fs.setLvalue(-1.);
    return fs;
}

struct Split
{
    bool singlePhase;
    Scalar L;
    Composition x;
    Composition y;
    Composition K;
};

Split flash(ScalarFluidState fs, const PTFlashMethod method, const Scalar tolerance = 1e-8)
{
    Split split;
    split.singlePhase = ExposedPtFlash::flash_solve_scalar(fs, method, tolerance, 0);
    split.L = fs.L();
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        split.x[compIdx] = fs.moleFraction(FluidSystem::oilPhaseIdx, compIdx);
        split.y[compIdx] = fs.moleFraction(FluidSystem::gasPhaseIdx, compIdx);
        split.K[compIdx] = fs.K(compIdx);
    }
    return split;
}

void checkSameSplit(const Split& split, const Split& reference, const Scalar tolerance)
{
    BOOST_CHECK_EQUAL(split.singlePhase, reference.singlePhase);
    BOOST_CHECK_SMALL(split.L - reference.L, tolerance);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        BOOST_CHECK_SMALL(split.x[compIdx] - reference.x[compIdx], tolerance);
        BOOST_CHECK_SMALL(split.y[compIdx] - reference.y[compIdx], tolerance);
    }
}

// The Michelsen residual at ln K, with the split and compositions it implies.
ComponentVector michelsenResidual(const ComponentVector& lnK,
                                  const ComponentVector& z,
                                  ScalarFluidState fs)
{
    ComponentVector K;
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        K[compIdx] = std::exp(lnK[compIdx]);
    }
    Scalar L = Opm::RachfordRice::solve(K, z);
    ExposedPtFlash::computeLiquidVapor_(fs, L, K, z);
    return ExposedPtFlash::assembleMichelsen_(L, fs, z, 0).residual;
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(LnFugacityCoefficientsMatchTheFluidSystem)
{
    auto fs = makeState(liquid, vapour);
    using ParamCache = FluidSystem::ParameterCache<Scalar>;
    for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        ParamCache paramCache(/*eosRegionIdx=*/0);
        paramCache.updatePhase(fs, phaseIdx);
        const auto lnPhi = ExposedPtFlash::lnFugacityCoefficients_(fs, phaseIdx, 0);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            BOOST_TEST_CONTEXT("phase " << phaseIdx << ", component " << compIdx) {
                const Scalar expected
                    = std::log(FluidSystem::fugacityCoefficient(fs, paramCache, phaseIdx, compIdx));
                BOOST_CHECK_CLOSE(lnPhi.value[compIdx], expected, 1e-10);
            }
        }
    }
}

// sum_i x_i dln(phi_i)/dn_j = 0 at constant pressure and temperature.
BOOST_AUTO_TEST_CASE(MoleDerivativesSatisfyGibbsDuhem)
{
    const auto fs = makeState(liquid, vapour);
    for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        const auto& x = phaseIdx == FluidSystem::oilPhaseIdx ? liquid : vapour;
        const auto lnPhi = ExposedPtFlash::lnFugacityCoefficients_(fs, phaseIdx, 0);
        for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
            Scalar weighted = 0.;
            Scalar scale = 0.;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                weighted += x[compIdx] * lnPhi.mole_derivative[compIdx][compJIdx];
                scale += std::abs(x[compIdx] * lnPhi.mole_derivative[compIdx][compJIdx]);
            }
            BOOST_TEST_CONTEXT("phase " << phaseIdx << ", component " << compJIdx) {
                BOOST_CHECK_SMALL(weighted, 1e-10 * (1. + scale));
            }
        }
    }
}

// Central differences in the mole numbers, which are not symmetrised, agree
// with the symmetrised AD derivatives, which shows that the AD derivatives were
// symmetric already.
BOOST_AUTO_TEST_CASE(MoleDerivativesMatchFiniteDifferences)
{
    const auto fs = makeState(liquid, vapour);
    constexpr Scalar step = 1e-6;
    for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        const auto& x = phaseIdx == FluidSystem::oilPhaseIdx ? liquid : vapour;
        const auto lnPhi = ExposedPtFlash::lnFugacityCoefficients_(fs, phaseIdx, 0);
        for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
            Composition plus = x;
            Composition minus = x;
            plus[compJIdx] += step;
            minus[compJIdx] -= step;
            const auto lnPhiPlus = lnPhiOfMoleNumbers(phaseIdx, plus);
            const auto lnPhiMinus = lnPhiOfMoleNumbers(phaseIdx, minus);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar finiteDifference
                    = (lnPhiPlus[compIdx] - lnPhiMinus[compIdx]) / (2 * step);
                const Scalar derivative = lnPhi.mole_derivative[compIdx][compJIdx];
                BOOST_TEST_CONTEXT("phase " << phaseIdx << ", d ln(phi_" << compIdx << ")/dn_"
                                            << compJIdx) {
                    BOOST_CHECK_SMALL(derivative - finiteDifference,
                                      1e-6 * (1. + std::abs(derivative)));
                }
            }
        }
    }
}

// The Jacobian of Eq. 4.56, J = B A^{-1}, against central differences of the
// residual in ln K, away from the solution so that it is tested in general.
BOOST_AUTO_TEST_CASE(JacobianIsBTimesAInverse)
{
    const auto fs = makeFeedState(feed, pressure, pressure, temperature);
    const auto converged = flash(fs, PTFlashMethod::Ssi);
    BOOST_REQUIRE(!converged.singlePhase);

    const ComponentVector z = toVector(feed);
    constexpr Composition perturbation{1.1, 0.95, 1.05};
    ComponentVector K;
    ComponentVector lnK;
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        K[compIdx] = converged.K[compIdx] * perturbation[compIdx];
        lnK[compIdx] = std::log(K[compIdx]);
    }
    auto state = fs;
    Scalar L = Opm::RachfordRice::solve(K, z);
    BOOST_REQUIRE(L > 0. && L < 1.);
    ExposedPtFlash::computeLiquidVapor_(state, L, K, z);
    const auto system = ExposedPtFlash::assembleMichelsen_(L, state, z, 0);

    ComponentMatrix inverseA(-1.);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        inverseA[compIdx][compIdx] += system.diagonal[compIdx];
    }
    inverseA.invert();
    ComponentMatrix jacobian = system.matrix;
    jacobian.rightmultiply(inverseA);

    constexpr Scalar step = 1e-5;
    for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
        ComponentVector plus = lnK;
        ComponentVector minus = lnK;
        plus[compJIdx] += step;
        minus[compJIdx] -= step;
        const auto residualPlus = michelsenResidual(plus, z, fs);
        const auto residualMinus = michelsenResidual(minus, z, fs);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar finiteDifference
                = (residualPlus[compIdx] - residualMinus[compIdx]) / (2 * step);
            BOOST_TEST_CONTEXT("J[" << compIdx << "][" << compJIdx << "]") {
                BOOST_CHECK_SMALL(jacobian[compIdx][compJIdx] - finiteDifference,
                                  1e-5 * (1. + std::abs(finiteDifference)));
            }
        }
    }
}

// The Newton methods find the split successive substitution finds.
BOOST_AUTO_TEST_CASE(MatchesSuccessiveSubstitution)
{
    int twoPhaseStates = 0;
    for (const Scalar pBar : {50., 100., 150., 200.}) {
        for (const Scalar T : {320., 350., 380.}) {
            const auto fs = makeFeedState(feed, pBar * 1e5, pBar * 1e5, T);
            const auto reference = flash(fs, PTFlashMethod::Ssi);
            if (reference.singlePhase) {
                continue;
            }
            ++twoPhaseStates;
            for (const auto method : {PTFlashMethod::Michelsen, PTFlashMethod::SsiMichelsen,
                                      PTFlashMethod::Newton}) {
                BOOST_TEST_CONTEXT("p = " << pBar << " bar, T = " << T << " K, "
                                          << Opm::ptFlashMethodToString(method)) {
                    checkSameSplit(flash(fs, method), reference, 1e-6);
                }
            }
        }
    }
    BOOST_CHECK_GE(twoPhaseStates, 6);
}

// Once close, each Newton step roughly squares the residual. From Wilson
// ratios at this state the residual norm falls as about 1e-2, 1e-4, 1e-8 and
// 1e-16, so eight more orders of magnitude cost two steps, where a linearly
// convergent method would need many.
BOOST_AUTO_TEST_CASE(ConvergesQuadratically)
{
    const auto fs = makeFeedState(feed, pressure, pressure, temperature);
    const ComponentVector z = toVector(feed);
    ComponentVector K;
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        K[compIdx] = fs.K(compIdx);
    }
    const Scalar L = Opm::RachfordRice::solve(K, z);
    BOOST_REQUIRE(L > 0. && L < 1.);

    const auto iterations = [&](const Scalar tolerance) {
        auto newtonK = K;
        Scalar newtonL = L;
        auto newtonState = fs;
        return ExposedPtFlash::michelsenNewtonComposition_(
            newtonK, newtonL, newtonState, z, tolerance, 0, 0);
    };
    const int loose = iterations(1e-4);
    const int tight = iterations(1e-12);
    BOOST_TEST_MESSAGE("Newton steps to 1e-4: " << loose << ", to 1e-12: " << tight);
    BOOST_CHECK_LE(tight, 5);
    BOOST_CHECK_LE(tight - loose, 2);
}

// A component absent from the feed keeps K = 1 and stays out of both phases.
BOOST_AUTO_TEST_CASE(AbsentComponent)
{
    constexpr Composition withoutPropane{0.75, 0., 0.25};
    const auto fs = makeFeedState(withoutPropane, pressure, pressure, temperature);
    const auto reference = flash(fs, PTFlashMethod::Ssi);
    BOOST_REQUIRE(!reference.singlePhase);
    for (const auto method : {PTFlashMethod::Michelsen, PTFlashMethod::SsiMichelsen}) {
        BOOST_TEST_CONTEXT(Opm::ptFlashMethodToString(method)) {
            const auto split = flash(fs, method);
            checkSameSplit(split, reference, 1e-6);
            BOOST_CHECK_EQUAL(split.K[1], 1.);
            BOOST_CHECK_EQUAL(split.x[1], 0.);
            BOOST_CHECK_EQUAL(split.y[1], 0.);
        }
    }
}

// Each phase at its own pressure, as with a capillary pressure.
BOOST_AUTO_TEST_CASE(UnequalPhasePressures)
{
    const auto fs = makeFeedState(feed, pressure, 1.05 * pressure, temperature);
    const auto reference = flash(fs, PTFlashMethod::Newton);
    BOOST_REQUIRE(!reference.singlePhase);
    for (const auto method : {PTFlashMethod::Michelsen, PTFlashMethod::SsiMichelsen}) {
        BOOST_TEST_CONTEXT(Opm::ptFlashMethodToString(method)) {
            checkSameSplit(flash(fs, method), reference, 1e-6);
        }
    }
}

// The derivative pass gives the same derivatives whichever Newton method
// converged the split.
BOOST_AUTO_TEST_CASE(DerivativesMatchNewton)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents + 1>;
    using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
    using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;
    const auto makeState = [] {
        FluidState fs;
        // The pressure is variable 0 and z_i variable i + 1.
        fs.setPressure(FluidSystem::oilPhaseIdx, Evaluation(pressure, 0));
        fs.setPressure(FluidSystem::gasPhaseIdx, Evaluation(pressure, 0));
        fs.setTemperature(temperature);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fs.setMoleFraction(compIdx, Evaluation(feed[compIdx], compIdx + 1));
        }
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
        }
        fs.setLvalue(-1.);
        return fs;
    };
    auto newton = makeState();
    auto michelsen = makeState();
    BOOST_REQUIRE(!PtFlash::solve(newton, PTFlashMethod::Newton, 1e-10, 0));
    BOOST_REQUIRE(!PtFlash::solve(michelsen, PTFlashMethod::Michelsen, 1e-10, 0));

    const auto checkSame = [](const Evaluation& value, const Evaluation& reference) {
        BOOST_CHECK_SMALL(value.value() - reference.value(), 1e-8);
        for (int varIdx = 0; varIdx < Evaluation::numVars; ++varIdx) {
            BOOST_TEST_CONTEXT("derivative " << varIdx) {
                BOOST_CHECK_SMALL(value.derivative(varIdx) - reference.derivative(varIdx),
                                  1e-6 * (1. + std::abs(reference.derivative(varIdx))));
            }
        }
    };
    BOOST_TEST_CONTEXT("L") {
        checkSame(michelsen.L(), newton.L());
    }
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
            BOOST_TEST_CONTEXT("phase " << phaseIdx << ", component " << compIdx) {
                checkSame(michelsen.moleFraction(phaseIdx, compIdx),
                          newton.moleFraction(phaseIdx, compIdx));
            }
        }
    }
}

// A lean gas whose trace of eicosane drops out as a liquid fraction of about
// 1e-3. Every method converges and finds the split of the (x, y, L) Newton
// method, which carries L as an unknown. Successive substitution and
// Michelsen's method get L from the Rachford-Rice equation, which is steep
// at these states, and used to stall just above the tolerance when its
// root was found by bisection alone.
BOOST_AUTO_TEST_CASE(LeanGasConverges)
{
    constexpr Composition leanGas{0.98, 0.0195, 0.0005};
    constexpr Scalar T = 360.;
    int twoPhaseStates = 0;
    for (Scalar pBar = 10.; pBar <= 200.; pBar += 5.) {
        const auto fs = makeFeedState(leanGas, pBar * 1e5, pBar * 1e5, T);
        const auto reference = flash(fs, PTFlashMethod::Newton);
        twoPhaseStates += reference.singlePhase ? 0 : 1;
        for (const auto method : {PTFlashMethod::Ssi, PTFlashMethod::SsiNewton,
                                  PTFlashMethod::Michelsen, PTFlashMethod::SsiMichelsen}) {
            BOOST_TEST_CONTEXT("p = " << pBar << " bar, " << Opm::ptFlashMethodToString(method)) {
                Split split;
                BOOST_REQUIRE_NO_THROW(split = flash(fs, method));
                checkSameSplit(split, reference, 1e-6);
            }
        }
    }
    BOOST_CHECK_GE(twoPhaseStates, 20);
}

// Ratios with no interior Rachford-Rice root leave the two-phase region,
// which Michelsen's method reports without changing the caller's K and L.
BOOST_AUTO_TEST_CASE(LeavingTheTwoPhaseRegionThrows)
{
    auto fs = makeFeedState(feed, pressure, pressure, temperature);
    const ComponentVector z = toVector(feed);
    const ComponentVector allAboveOne{3., 2., 1.5};
    auto K = allAboveOne;
    Scalar L = 0.5;
    BOOST_CHECK_THROW(ExposedPtFlash::michelsenNewtonComposition_(K, L, fs, z, 1e-8, 0, 0),
                      Opm::NumericalProblem);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        BOOST_CHECK_EQUAL(K[compIdx], allAboveOne[compIdx]);
    }
    BOOST_CHECK_EQUAL(L, 0.5);
}
