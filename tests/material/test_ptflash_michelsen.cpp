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

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>

namespace {

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using ScalarFluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using Composition = std::array<Scalar, numComponents>;

class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::lnFugacityCoefficients_;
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
