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
 * \brief Successive substitution in the two-phase PT flash: the
 *        Rachford-Rice root it takes the liquid fraction from, and the
 *        derivatives of \f$\ln \phi\f$ that the derivatives of its split
 *        are built from.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashSubstitution
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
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
using PTFlashMethod = Opm::PTFlashMethod;

class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::lnFugacityCoefficients_;
};

class ExposedThermalPtFlash : public Opm::PTFlash<Scalar, FluidSystem, true>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem, true>;

public:
    using Base::lnFugacityCoefficients_;
};

// Methane, propane and eicosane from their pure-component data, with an
// optional volume shift of propane.
void addComponents(const Scalar propaneVolumeShift = 0.)
{
    using CompParam = typename FluidSystem::ComponentParam;
    FluidSystem::init();
    FluidSystem::addComponent(CompParam{"C1", 16.043, 190.56, 45.99e5, 0.0986, 0.0115});
    FluidSystem::addComponent(
        CompParam{"C3", 44.097, 369.83, 42.48e5, 0.2000, 0.1523, propaneVolumeShift});
    FluidSystem::addComponent(CompParam{"C20", 282.55, 768.0, 11.6e5, 1.17, 0.907});
}

struct Fixture
{
    Fixture()
    {
        addComponents();
    }
};

// The fluid with a volume shift of propane, for the length of one test.
struct ShiftedPropane
{
    ShiftedPropane()
    {
        addComponents(0.1);
    }
    ~ShiftedPropane()
    {
        addComponents();
    }
};

constexpr Scalar pressure = 100.e5;
constexpr Scalar temperature = 350.;
constexpr Composition liquid{0.4, 0.3, 0.3};
constexpr Composition vapour{0.9, 0.08, 0.02};

// Given phase compositions, not a split.
ScalarFluidState makeState(const Composition& x, const Composition& y,
                           const Scalar T = temperature)
{
    ScalarFluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, pressure);
    fs.setPressure(FluidSystem::gasPhaseIdx, pressure);
    fs.setTemperature(T);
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
};

Split flash(ScalarFluidState fs, const PTFlashMethod method, const Scalar tolerance = 1e-8)
{
    Split split;
    split.singlePhase = ExposedPtFlash::flash_solve_scalar(fs, method, tolerance, 0);
    split.L = fs.L();
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        split.x[compIdx] = fs.moleFraction(FluidSystem::oilPhaseIdx, compIdx);
        split.y[compIdx] = fs.moleFraction(FluidSystem::gasPhaseIdx, compIdx);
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

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

// A lean gas whose trace of eicosane drops out as a liquid fraction of about
// 1e-3. Every method converges and finds the split of the (x, y, L) Newton
// method, which carries L as an unknown. Successive substitution gets L from
// the Rachford-Rice equation, which is steep at these states, and used to
// stall just above the tolerance when its root was found by bisection alone.
BOOST_AUTO_TEST_CASE(LeanGasConverges)
{
    constexpr Composition leanGas{0.98, 0.0195, 0.0005};
    constexpr Scalar T = 360.;
    int twoPhaseStates = 0;
    for (Scalar pBar = 10.; pBar <= 200.; pBar += 5.) {
        const auto fs = makeFeedState(leanGas, pBar * 1e5, pBar * 1e5, T);
        const auto reference = flash(fs, PTFlashMethod::Newton);
        twoPhaseStates += reference.singlePhase ? 0 : 1;
        for (const auto method : {PTFlashMethod::Ssi, PTFlashMethod::SsiNewton}) {
            BOOST_TEST_CONTEXT("p = " << pBar << " bar, " << Opm::ptFlashMethodToString(method)) {
                Split split;
                BOOST_REQUIRE_NO_THROW(split = flash(fs, method));
                checkSameSplit(split, reference, 1e-6);
            }
        }
    }
    BOOST_CHECK_GE(twoPhaseStates, 20);
}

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

// With the state derivatives requested, d ln(phi)/dp in the phase's own pressure
// matches central differences, including the volume shift, and the values and
// mole derivatives are those of the default.
BOOST_FIXTURE_TEST_CASE(PressureDerivativesMatchFiniteDifferences, ShiftedPropane)
{
    BOOST_REQUIRE(FluidSystem::volumeShift(1, 0) != 0.);
    // Unequal phase pressures: each phase depends on its own only.
    auto fs = makeState(liquid, vapour);
    fs.setPressure(FluidSystem::gasPhaseIdx, 1.01 * pressure);
    for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        const auto plain = ExposedPtFlash::lnFugacityCoefficients_(fs, phaseIdx, 0);
        const auto withState = ExposedPtFlash::lnFugacityCoefficients_<true>(fs, phaseIdx, 0);
        const Scalar phasePressure = fs.pressure(phaseIdx);
        const Scalar step = 1e-6 * phasePressure;
        auto plus = fs;
        auto minus = fs;
        plus.setPressure(phaseIdx, phasePressure + step);
        minus.setPressure(phaseIdx, phasePressure - step);
        const auto lnPhiPlus = ExposedPtFlash::lnFugacityCoefficients_(plus, phaseIdx, 0);
        const auto lnPhiMinus = ExposedPtFlash::lnFugacityCoefficients_(minus, phaseIdx, 0);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            BOOST_TEST_CONTEXT("phase " << phaseIdx << ", component " << compIdx) {
                const Scalar finiteDifference
                    = (lnPhiPlus.value[compIdx] - lnPhiMinus.value[compIdx]) / (2 * step);
                const Scalar derivative = withState.pressure_derivative[compIdx];
                // Relative to the scale of 1/p, the size of d ln(f)/dp.
                BOOST_CHECK_SMALL((derivative - finiteDifference) * phasePressure, 1e-7);
                BOOST_CHECK_CLOSE(withState.value[compIdx], plain.value[compIdx], 1e-12);
                BOOST_CHECK_EQUAL(withState.temperature_derivative[compIdx], 0.);
                BOOST_CHECK_EQUAL(plain.pressure_derivative[compIdx], 0.);
                for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                    const Scalar expected = plain.mole_derivative[compIdx][compJIdx];
                    BOOST_CHECK_SMALL(withState.mole_derivative[compIdx][compJIdx] - expected,
                                      1e-12 * (1. + std::abs(expected)));
                }
            }
        }
    }
}

// A thermal flash also gets d ln(phi)/dT, which matches central differences.
BOOST_FIXTURE_TEST_CASE(TemperatureDerivativesMatchFiniteDifferences, ShiftedPropane)
{
    const auto fs = makeState(liquid, vapour);
    constexpr Scalar step = 1e-6 * temperature;
    auto plus = fs;
    auto minus = fs;
    plus.setTemperature(temperature + step);
    minus.setTemperature(temperature - step);
    for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        const auto withState
            = ExposedThermalPtFlash::lnFugacityCoefficients_<true>(fs, phaseIdx, 0);
        const auto isothermal = ExposedPtFlash::lnFugacityCoefficients_<true>(fs, phaseIdx, 0);
        const auto lnPhiPlus = ExposedThermalPtFlash::lnFugacityCoefficients_(plus, phaseIdx, 0);
        const auto lnPhiMinus = ExposedThermalPtFlash::lnFugacityCoefficients_(minus, phaseIdx, 0);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            BOOST_TEST_CONTEXT("phase " << phaseIdx << ", component " << compIdx) {
                const Scalar finiteDifference
                    = (lnPhiPlus.value[compIdx] - lnPhiMinus.value[compIdx]) / (2 * step);
                const Scalar derivative = withState.temperature_derivative[compIdx];
                // Relative to the scale of 1/T.
                BOOST_CHECK_SMALL((derivative - finiteDifference) * temperature, 1e-7);
                BOOST_CHECK_CLOSE(withState.pressure_derivative[compIdx],
                                  isothermal.pressure_derivative[compIdx], 1e-10);
            }
        }
    }
}


// Phi-hat is symmetric up to round-off, except where CubicEOS clamps a
// fugacity coefficient to its lower bound of 1e-10, as for eicosane in a cold
// liquid: the clamped ln(phi) has no composition derivatives.
BOOST_AUTO_TEST_CASE(AsymmetryReportsAClampedFugacityCoefficient)
{
    for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        const auto lnPhi
            = ExposedPtFlash::lnFugacityCoefficients_(makeState(liquid, vapour), phaseIdx, 0);
        BOOST_CHECK_SMALL(lnPhi.relative_asymmetry, 1e-12);
    }
    using ParamCache = FluidSystem::ParameterCache<Scalar>;
    bool clamped = false;
    for (Scalar T = temperature; T >= 150. && !clamped; T -= 10.) {
        const auto fs = makeState(liquid, vapour, T);
        ParamCache paramCache(0);
        paramCache.updatePhase(fs, FluidSystem::oilPhaseIdx);
        clamped = FluidSystem::fugacityCoefficient(fs, paramCache, FluidSystem::oilPhaseIdx, 2)
            == 1e-10;
        if (clamped) {
            BOOST_TEST_CONTEXT("T = " << T << " K") {
                const auto lnPhi
                    = ExposedPtFlash::lnFugacityCoefficients_(fs, FluidSystem::oilPhaseIdx, 0);
                BOOST_CHECK_GT(lnPhi.relative_asymmetry, 1e-3);
            }
        }
    }
    BOOST_CHECK(clamped);
}
