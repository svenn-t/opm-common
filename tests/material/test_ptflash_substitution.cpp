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
 *        Rachford-Rice root it takes the liquid fraction from, the
 *        derivatives of its split, from Michelsen's equations with the
 *        derivatives of \f$\ln \phi\f$, and its handover to Newton in
 *        ssi+newton when it converges slowly.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashSubstitution
#include <boost/test/unit_test.hpp>

#include <opm/common/Exceptions.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/OpmLog/StreamLog.hpp>
#include <opm/material/common/LDLSolve.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/RachfordRice.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <dune/common/fvector.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using ScalarFluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using Composition = std::array<Scalar, numComponents>;
using ComponentVector = Dune::FieldVector<Scalar, numComponents>;
using PTFlashMethod = Opm::PTFlashMethod;

class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::lnFugacityCoefficients_;
    using Base::Sensitivities;
    using Base::compositionVarOffset;
    using Base::computeLiquidVapor_;
    using Base::currentSensitivities_;
    using Base::gasPressureVarIdx;
    using Base::michelsenMatrix_;
    using Base::michelsenSensitivities_;
    using Base::michelsenSymmetryTolerance;
    using Base::numStateVariables;
    using Base::oilPressureVarIdx;
    using Base::temperatureVarIdx;
    using Base::transferSensitivities_;
    using Base::updateDerivativesTwoPhase_;
    using Base::HandoverReason;
    using Base::flashScalar_;
    using Base::substitutionHandover_;
    using Base::substitutionHandoverCap;
    using Base::substitutionMaxRemaining;
    using Base::substitutionMinIterations;
    using Base::substitutionSlowRatio;
};

class ExposedThermalPtFlash : public Opm::PTFlash<Scalar, FluidSystem, true>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem, true>;

public:
    using Base::lnFugacityCoefficients_;
    using Base::Sensitivities;
    using Base::compositionVarOffset;
    using Base::currentSensitivities_;
    using Base::gasPressureVarIdx;
    using Base::michelsenSensitivities_;
    using Base::numStateVariables;
    using Base::oilPressureVarIdx;
    using Base::temperatureVarIdx;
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

// A feed that splits into a methane-rich vapour and an eicosane-rich liquid.
constexpr Composition feed{0.7, 0.2, 0.1};

ComponentVector toVector(const Composition& values)
{
    ComponentVector result;
    std::copy(values.begin(), values.end(), result.begin());
    return result;
}

// Wilson ratios raised to a power: below one they approach the trivial
// solution, above one they overshoot.
ComponentVector wilsonRatiosToThePower(const ScalarFluidState& fs, const Scalar power)
{
    ComponentVector K;
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        K[compIdx] = std::pow(fs.wilsonK_(compIdx, 0), power);
    }
    return K;
}

// The scalar flash converged tightly, so that two exact derivative routes
// agree far below the flash tolerance.
template <class Flash = ExposedPtFlash>
ScalarFluidState convergedSplit(ScalarFluidState fs,
                                const PTFlashMethod method = PTFlashMethod::SsiNewton)
{
    BOOST_REQUIRE(!Flash::flash_solve_scalar(fs, method, 1e-12, 0));
    return fs;
}

ComponentVector overallComposition(const ScalarFluidState& fs)
{
    ComponentVector z;
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        z[compIdx] = fs.moleFraction(compIdx);
    }
    return z;
}

// Two sensitivity matrices agree along the directions the callers use: the
// pressures (scaled by their values), the temperature of a thermal flash
// (scaled by its value), and z_j - z_{N-1}, which keep sum(z) = 1.
template <class Flash>
void checkSameSensitivities(const typename Flash::Sensitivities& value,
                            const typename Flash::Sensitivities& reference,
                            const ScalarFluidState& fs,
                            const Scalar tolerance)
{
    constexpr int numVars = Flash::numStateVariables;
    constexpr int offset = Flash::compositionVarOffset;
    using Direction = std::array<Scalar, numVars>;
    const auto unit = [](const int varIdx, const Scalar scale) {
        Direction direction{};
        direction[varIdx] = scale;
        return direction;
    };
    std::vector<std::pair<std::string, Direction>> directions;
    directions.emplace_back("p_o", unit(Flash::oilPressureVarIdx,
                                        fs.pressure(FluidSystem::oilPhaseIdx)));
    directions.emplace_back("p_g", unit(Flash::gasPressureVarIdx,
                                        fs.pressure(FluidSystem::gasPhaseIdx)));
    if constexpr (offset > static_cast<int>(Flash::temperatureVarIdx)) {
        directions.emplace_back("T", unit(Flash::temperatureVarIdx, fs.temperature(0)));
    }
    for (int compIdx = 0; compIdx + 1 < numComponents; ++compIdx) {
        auto direction = unit(offset + compIdx, 1.);
        direction[offset + numComponents - 1] = -1.;
        directions.emplace_back("z_" + std::to_string(compIdx) + " - z_last", direction);
    }
    for (int row = 0; row < 2 * numComponents + 1; ++row) {
        for (const auto& [name, direction] : directions) {
            Scalar a = 0.;
            Scalar b = 0.;
            for (int varIdx = 0; varIdx < numVars; ++varIdx) {
                a += value[row][varIdx] * direction[varIdx];
                b += reference[row][varIdx] * direction[varIdx];
            }
            BOOST_TEST_CONTEXT("row " << row << " (x, y, L), direction " << name) {
                BOOST_CHECK_SMALL(a - b, tolerance * (1. + std::abs(b)));
            }
        }
    }
}

// michelsenSensitivities_() gives nothing at the scalar state, and the
// derivative pass gives the (x, y, L) residuals' derivatives, to the bit.
void checkFallsBackToCurrentPass(const ScalarFluidState& scalar)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 1>;
    using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
    const auto z = overallComposition(scalar);
    BOOST_CHECK(!ExposedPtFlash::michelsenSensitivities_(scalar, z, 0).has_value());

    // The caller's state: derivatives in the pressure.
    FluidState fs;
    for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        fs.setPressure(phaseIdx, Evaluation(scalar.pressure(phaseIdx), 0));
    }
    fs.setTemperature(scalar.temperature(0));
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
    }
    auto dispatched = fs;
    ExposedPtFlash::updateDerivativesTwoPhase_(scalar, dispatched, 0, std::nullopt);
    auto expected = fs;
    ExposedPtFlash::transferSensitivities_(
        scalar, ExposedPtFlash::currentSensitivities_(scalar, z, 0, std::nullopt), expected);
    BOOST_CHECK_EQUAL(dispatched.L().derivative(0), expected.L().derivative(0));
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
            BOOST_CHECK_EQUAL(dispatched.moleFraction(phaseIdx, compIdx).derivative(0),
                              expected.moleFraction(phaseIdx, compIdx).derivative(0));
        }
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

// The derivatives from Michelsen's equations are those of the (x, y, L)
// residuals along sum(dz) = 0, at equal and unequal phase pressures, and in
// the temperature of a thermal flash.
BOOST_AUTO_TEST_CASE(MichelsenSensitivitiesMatchCurrentPass)
{
    for (const Scalar gasPressure : {pressure, 1.05 * pressure}) {
        BOOST_TEST_CONTEXT("p_g / p_o = " << gasPressure / pressure) {
            const auto fs
                = convergedSplit(makeFeedState(feed, pressure, gasPressure, temperature));
            const auto z = overallComposition(fs);
            const auto michelsen = ExposedPtFlash::michelsenSensitivities_(fs, z, 0);
            BOOST_REQUIRE(michelsen.has_value());
            const auto current = ExposedPtFlash::currentSensitivities_(fs, z, 0, std::nullopt);
            checkSameSensitivities<ExposedPtFlash>(*michelsen, current, fs, 1e-8);
        }
    }
    BOOST_TEST_CONTEXT("thermal") {
        const auto fs = convergedSplit<ExposedThermalPtFlash>(
            makeFeedState(feed, pressure, pressure, temperature));
        const auto z = overallComposition(fs);
        const auto michelsen = ExposedThermalPtFlash::michelsenSensitivities_(fs, z, 0);
        BOOST_REQUIRE(michelsen.has_value());
        const auto current
            = ExposedThermalPtFlash::currentSensitivities_(fs, z, 0, std::nullopt);
        checkSameSensitivities<ExposedThermalPtFlash>(*michelsen, current, fs, 1e-8);
    }
}

// solve() after a flash without a Newton Jacobian takes Michelsen's route; its
// derivatives match central differences of tight scalar flashes in p, and in
// z_0 and z_1 with z_2 dependent.
BOOST_AUTO_TEST_CASE(MichelsenDerivativesMatchFiniteDifferences)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents>;
    using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
    constexpr Scalar tolerance = 1e-12;
    FluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, Evaluation(pressure, 0));
    fs.setPressure(FluidSystem::gasPhaseIdx, Evaluation(pressure, 0));
    fs.setTemperature(temperature);
    Evaluation last = 1.;
    for (unsigned compIdx = 0; compIdx + 1 < numComponents; ++compIdx) {
        const Evaluation z(feed[compIdx], compIdx + 1);
        fs.setMoleFraction(compIdx, z);
        last -= z;
    }
    last.setValue(feed[numComponents - 1]);
    fs.setMoleFraction(numComponents - 1, last);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
    }
    fs.setLvalue(-1.);
    using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;
    BOOST_REQUIRE(!PtFlash::solve(fs, PTFlashMethod::Ssi, tolerance, 0));

    // Variable 0 is p, scaled by its value; variables 1 and 2 move z_0 or z_1
    // against z_2.
    for (int varIdx = 0; varIdx < Evaluation::numVars; ++varIdx) {
        const Scalar step = varIdx == 0 ? 1e-5 * pressure : 1e-5;
        const Scalar scale = varIdx == 0 ? pressure : 1.;
        const auto shifted = [&](const Scalar sign) {
            Composition z = feed;
            Scalar p = pressure;
            if (varIdx == 0) {
                p += sign * step;
            } else {
                z[varIdx - 1] += sign * step;
                z[numComponents - 1] -= sign * step;
            }
            return flash(makeFeedState(z, p, p, temperature), PTFlashMethod::SsiNewton,
                         tolerance);
        };
        const auto plus = shifted(1.);
        const auto minus = shifted(-1.);
        BOOST_REQUIRE(!plus.singlePhase && !minus.singlePhase);
        const auto check = [&](const Evaluation& value, const Scalar valuePlus,
                               const Scalar valueMinus) {
            const Scalar finiteDifference = (valuePlus - valueMinus) / (2 * step) * scale;
            const Scalar derivative = value.derivative(varIdx) * scale;
            BOOST_CHECK_SMALL(derivative - finiteDifference, 1e-6 * (1. + std::abs(derivative)));
        };
        BOOST_TEST_CONTEXT("variable " << varIdx) {
            BOOST_TEST_CONTEXT("L") {
                check(fs.L(), plus.L, minus.L);
            }
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                BOOST_TEST_CONTEXT("component " << compIdx) {
                    check(fs.moleFraction(FluidSystem::oilPhaseIdx, compIdx), plus.x[compIdx],
                          minus.x[compIdx]);
                    check(fs.moleFraction(FluidSystem::gasPhaseIdx, compIdx), plus.y[compIdx],
                          minus.y[compIdx]);
                }
            }
        }
    }
}

// A component absent from the feed: Michelsen's route, which eliminates its
// known row, agrees with the (x, y, L) residuals, and a trace of it splits by
// K = phi^L p_o / (phi^V p_g).
BOOST_AUTO_TEST_CASE(AbsentComponentDerivatives)
{
    constexpr Composition withoutPropane{0.75, 0., 0.25};
    const auto fs = convergedSplit(makeFeedState(withoutPropane, pressure, pressure, temperature),
                                   PTFlashMethod::Ssi);
    const auto z = overallComposition(fs);
    const auto michelsen = ExposedPtFlash::michelsenSensitivities_(fs, z, 0);
    BOOST_REQUIRE(michelsen.has_value());
    const auto current = ExposedPtFlash::currentSensitivities_(fs, z, 0, std::nullopt);
    checkSameSensitivities<ExposedPtFlash>(*michelsen, current, fs, 1e-8);

    const Scalar L = fs.L();
    const Scalar K = std::exp(
        ExposedPtFlash::lnFugacityCoefficients_(fs, FluidSystem::oilPhaseIdx, 0).value[1]
        - ExposedPtFlash::lnFugacityCoefficients_(fs, FluidSystem::gasPhaseIdx, 0).value[1]);
    const unsigned propaneColumn = ExposedPtFlash::compositionVarOffset + 1;
    BOOST_CHECK_CLOSE((*michelsen)[1][propaneColumn], 1. / (L + (1 - L) * K), 1e-10);
    BOOST_CHECK_CLOSE((*michelsen)[numComponents + 1][propaneColumn], K / (L + (1 - L) * K),
                      1e-10);
}

// Where B is not positive definite, as at a near-trivial split of an unstable
// feed, Michelsen's route gives nothing and the derivative pass uses the
// (x, y, L) residuals instead.
BOOST_AUTO_TEST_CASE(FallsBackWhereBIsNotPositiveDefinite)
{
    std::optional<ScalarFluidState> indefinite;
    for (Scalar T = 280.; T <= 520. && !indefinite; T += 40.) {
        for (Scalar pBar = 10.; pBar <= 400. && !indefinite; pBar += 20.) {
            auto fs = makeFeedState(feed, pBar * 1e5, pBar * 1e5, T);
            auto K = wilsonRatiosToThePower(fs, 0.05);
            const ComponentVector z = toVector(feed);
            Scalar L = Opm::RachfordRice::solve(K, z);
            if (!(L > 0. && L < 1.)) {
                continue;
            }
            ExposedPtFlash::computeLiquidVapor_(fs, L, K, z);
            fs.setLvalue(L);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fs.setKvalue(compIdx, K[compIdx]);
            }
            const auto liquid
                = ExposedPtFlash::lnFugacityCoefficients_(fs, FluidSystem::oilPhaseIdx, 0);
            const auto vapour
                = ExposedPtFlash::lnFugacityCoefficients_(fs, FluidSystem::gasPhaseIdx, 0);
            auto matrix = ExposedPtFlash::michelsenMatrix_(L, fs, z, liquid, vapour).matrix;
            // Not positive definite, with symmetric Phi-hat.
            if (std::max(liquid.relative_asymmetry, vapour.relative_asymmetry) < 1e-12
                && !Opm::LDLFactor(matrix)) {
                indefinite = fs;
            }
        }
    }
    BOOST_REQUIRE(indefinite.has_value());
    checkFallsBackToCurrentPass(*indefinite);
}

// A heavy component in a cold liquid reaches the lower bound CubicEOS clamps
// the fugacity coefficient to, so Phi-hat is not symmetric, and symmetrising
// it would change the derivatives: the derivative pass uses the (x, y, L)
// residuals, which the flash solved, clamp included.
BOOST_AUTO_TEST_CASE(FallsBackWhereAFugacityCoefficientIsClamped)
{
    std::optional<ScalarFluidState> clamped;
    for (Scalar T = 300.; T >= 200. && !clamped; T -= 10.) {
        for (Scalar pBar = 10.; pBar <= 100. && !clamped; pBar += 10.) {
            auto fs = makeFeedState(feed, pBar * 1e5, pBar * 1e5, T);
            if (ExposedPtFlash::flash_solve_scalar(fs, PTFlashMethod::SsiNewton, 1e-10, 0)) {
                continue;
            }
            const auto liquid
                = ExposedPtFlash::lnFugacityCoefficients_(fs, FluidSystem::oilPhaseIdx, 0);
            if (liquid.relative_asymmetry > ExposedPtFlash::michelsenSymmetryTolerance) {
                clamped = fs;
            }
        }
    }
    BOOST_REQUIRE(clamped.has_value());
    // The clamp is the cause: eicosane's liquid fugacity coefficient sits at
    // the lower bound of CubicEOS, 1e-10 (no volume shift in this fluid).
    using ParamCache = FluidSystem::ParameterCache<Scalar>;
    ParamCache paramCache(0);
    paramCache.updatePhase(*clamped, FluidSystem::oilPhaseIdx);
    BOOST_CHECK_EQUAL(
        FluidSystem::fugacityCoefficient(*clamped, paramCache, FluidSystem::oilPhaseIdx, 2),
        1e-10);
    checkFallsBackToCurrentPass(*clamped);
}

// The rule of the adaptive handover, in terms of its constants so that it
// holds for any tuning of them.
BOOST_AUTO_TEST_CASE(SubstitutionHandoverRule)
{
    using Reason = ExposedPtFlash::HandoverReason;
    constexpr Scalar tolerance = 1e-8;
    const int minimum = ExposedPtFlash::substitutionMinIterations;
    const int iteration = minimum + 1;
    const int interior = minimum + 1;
    const Scalar slow = ExposedPtFlash::substitutionSlowRatio;
    const Scalar maxRemaining = ExposedPtFlash::substitutionMaxRemaining;
    const auto rule = [&](int it, int in, Scalar previous, Scalar residual) {
        return ExposedPtFlash::substitutionHandover_(it, in, previous, residual, tolerance);
    };

    // A stalling rate hands over, but not before the minimum interior iterations,
    // and not across an endpoint iterate.
    BOOST_CHECK(rule(iteration, interior, 1e-2, slow * 1e-2) == Reason::Stalling);
    BOOST_CHECK(rule(iteration, minimum, 1e-2, slow * 1e-2) == Reason::None);
    BOOST_CHECK(rule(iteration, interior, -1., slow * 1e-2) == Reason::None);
    BOOST_CHECK(rule(iteration, interior, 1e-2, -1.) == Reason::None);

    // A converging rate hands over when it predicts more remaining iterations
    // than allowed: r = tol / q^n predicts n.
    const Scalar ratio = slow / 2;
    const auto residualPredicting = [&](Scalar n) { return tolerance / std::pow(ratio, n); };
    BOOST_CHECK(rule(iteration, interior, residualPredicting(maxRemaining + 1) / ratio,
                     residualPredicting(maxRemaining + 1))
                == Reason::TooManyRemaining);
    BOOST_CHECK(rule(iteration, interior, residualPredicting(maxRemaining / 2) / ratio,
                     residualPredicting(maxRemaining / 2))
                == Reason::None);

    // The cap, whatever the rate.
    const int last = ExposedPtFlash::substitutionHandoverCap - 1;
    BOOST_CHECK(rule(last, 0, -1., -1.) == Reason::Cap);
    BOOST_CHECK(rule(last - 1, 0, -1., -1.) == Reason::None);
}

namespace {

// The verbosity-1 log of one flash, and whether Newton finished it.
template <class Flash, class FluidState>
std::pair<std::string, bool> flashLog(FluidState& fs, const PTFlashMethod method)
{
    auto buffer = std::make_shared<std::ostringstream>();
    Opm::OpmLog::addBackend("HANDOVER_LOG",
                            std::make_shared<Opm::StreamLog>(*buffer, Opm::Log::MessageType::Debug));
    bool endedInNewton = false;
    try {
        endedInNewton = Flash::flashScalar_(fs, method, 1e-8, 0, 1).newton_jacobian.has_value();
    }
    catch (...) {
        Opm::OpmLog::removeBackend("HANDOVER_LOG");
        throw;
    }
    Opm::OpmLog::removeBackend("HANDOVER_LOG");
    return {buffer->str(), endedInNewton};
}

} // anonymous namespace

// Far from critical, from the split at a slightly lower pressure, substitution
// converges before its rate is even used, and ssi+newton never starts Newton.
BOOST_AUTO_TEST_CASE(FastSubstitutionNeedsNoNewton)
{
    constexpr Scalar lowPressure = 20e5;
    const auto neighbour = flash(makeFeedState(feed, 0.98 * lowPressure, 0.98 * lowPressure,
                                               temperature),
                                 PTFlashMethod::SsiNewton, 1e-10);
    BOOST_REQUIRE(!neighbour.singlePhase);
    auto fs = makeFeedState(feed, lowPressure, lowPressure, temperature);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, neighbour.y[compIdx] / neighbour.x[compIdx]);
    }
    fs.setLvalue(neighbour.L);
    const auto [log, endedInNewton] = flashLog<ExposedPtFlash>(fs, PTFlashMethod::SsiNewton);
    BOOST_TEST_MESSAGE(log);
    BOOST_CHECK(log.find("hands over") == std::string::npos);
    BOOST_CHECK(!endedInNewton);

    Split split;
    split.singlePhase = false;
    split.L = fs.L();
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        split.x[compIdx] = fs.moleFraction(FluidSystem::oilPhaseIdx, compIdx);
        split.y[compIdx] = fs.moleFraction(FluidSystem::gasPhaseIdx, compIdx);
    }
    checkSameSplit(split, flash(makeFeedState(feed, lowPressure, lowPressure, temperature),
                                PTFlashMethod::Ssi), 1e-6);
}

namespace {

// Methane and decane with the interaction coefficient of opmflash's example;
// the methane-rich feed has a critical point near 400 bar.
using BinarySystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 2, false>;
using BinaryState = Opm::CompositionalFluidState<Scalar, BinarySystem>;

class ExposedBinaryFlash : public Opm::PTFlash<Scalar, BinarySystem>
{
    using Base = Opm::PTFlash<Scalar, BinarySystem>;

public:
    using Base::flashScalar_;
};

void setUpBinary()
{
    using CompParam = typename BinarySystem::ComponentParam;
    BinarySystem::init();
    BinarySystem::addComponent(CompParam{"C1", 16.0, 190.6, 46.0e5, 0.0986, 0.011});
    BinarySystem::addComponent(CompParam{"C10", 142.0, 617.7, 21.0e5, 0.6098, 0.488});
    BinarySystem::setInteractionCoefficients({0.0411});
}

BinaryState makeBinaryState(const Scalar p, const Scalar T, const Scalar methane)
{
    BinaryState fs;
    fs.setPressure(BinarySystem::oilPhaseIdx, p);
    fs.setPressure(BinarySystem::gasPhaseIdx, p);
    fs.setTemperature(T);
    fs.setMoleFraction(0, methane);
    fs.setMoleFraction(1, 1 - methane);
    for (unsigned compIdx = 0; compIdx < 2; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
    }
    fs.setLvalue(-1.);
    return fs;
}

} // anonymous namespace

// Near the critical point substitution converges too slowly to finish (ssi
// alone fails here); ssi+newton hands over by its rate, long before the cap,
// Newton finishes, and the split is that of a tighter solve.
BOOST_AUTO_TEST_CASE(SlowSubstitutionHandsOverEarly)
{
    setUpBinary();
    constexpr Scalar nearCriticalPressure = 380e5;
    constexpr Scalar T = 300.;
    constexpr Scalar methane = 0.9;

    auto ssiState = makeBinaryState(nearCriticalPressure, T, methane);
    BOOST_CHECK_THROW(
        ExposedBinaryFlash::flash_solve_scalar(ssiState, PTFlashMethod::Ssi, 1e-8, 0),
        Opm::NumericalProblem);

    auto reference = makeBinaryState(nearCriticalPressure, T, methane);
    BOOST_REQUIRE(
        !ExposedBinaryFlash::flash_solve_scalar(reference, PTFlashMethod::SsiNewton, 1e-12, 0));

    auto fs = makeBinaryState(nearCriticalPressure, T, methane);
    const auto [log, endedInNewton]
        = flashLog<ExposedBinaryFlash>(fs, PTFlashMethod::SsiNewton);
    BOOST_TEST_MESSAGE(log);
    BOOST_CHECK(endedInNewton);

    // "hands over after N iterations: stalling" or "...: too slow", with N below the cap.
    const auto at = log.find("hands over after ");
    BOOST_REQUIRE(at != std::string::npos);
    const int iterations = std::stoi(log.substr(at + 17));
    BOOST_CHECK_LT(iterations, ExposedPtFlash::substitutionHandoverCap);
    BOOST_CHECK(log.find("iteration cap", at) == std::string::npos);
    BOOST_CHECK_SMALL(fs.L() - reference.L(), 1e-6);
    for (unsigned compIdx = 0; compIdx < 2; ++compIdx) {
        BOOST_CHECK_SMALL(fs.moleFraction(BinarySystem::oilPhaseIdx, compIdx)
                              - reference.moleFraction(BinarySystem::oilPhaseIdx, compIdx),
                          1e-6);
        BOOST_CHECK_SMALL(fs.moleFraction(BinarySystem::gasPhaseIdx, compIdx)
                              - reference.moleFraction(BinarySystem::gasPhaseIdx, compIdx),
                          1e-6);
    }
}

// The two cold starts of the methane-rich binary near its critical point that
// failed with five fixed substitution steps before Newton: Newton started too
// far from the split, and substitution, the fallback, cannot finish there.
// The minimum of interior iterations before an adaptive handover gives Newton
// a closer start.
BOOST_AUTO_TEST_CASE(NearCriticalColdStartsConverge)
{
    setUpBinary();
    constexpr Scalar methane = 0.9;
    for (const auto& [pBar, T] : {std::pair{350., 390.}, std::pair{380., 260.}}) {
        BOOST_TEST_CONTEXT("p = " << pBar << " bar, T = " << T << " K") {
            auto fs = makeBinaryState(pBar * 1e5, T, methane);
            bool singlePhase = true;
            BOOST_CHECK_NO_THROW(singlePhase = ExposedBinaryFlash::flash_solve_scalar(
                                     fs, PTFlashMethod::SsiNewton, 1e-8, 0));
            BOOST_CHECK(!singlePhase);
        }
    }
}
