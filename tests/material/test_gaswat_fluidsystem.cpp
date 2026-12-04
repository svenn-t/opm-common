// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 NORCE Research AS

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
 * \brief The GASWAT mode of GenericOilGasWaterFluidSystem: the aqueous
 *        liquid phase, and the Ezrokhi density and viscosity of DENAQA and
 *        VISCAQA.
 */
#include "config.h"

#define BOOST_TEST_MODULE GasWatFluidSystem
#include <boost/test/unit_test.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Tables/EzrokhiTable.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/material/components/SimpleHuDuanH2O.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/Co2BrineFluidSystem.hh>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

constexpr double tolerance = 1.e-10; // percent

using FS = Opm::GenericOilGasWaterFluidSystem<double, 3, /*enableWater=*/false>;
using FSWithWater = Opm::GenericOilGasWaterFluidSystem<double, 3, /*enableWater=*/true>;
using EOSType = Opm::CompositionalConfig::EOSType;
using GasWatProps = Opm::CompositionalConfig::GasWatProps;
using H2O = Opm::SimpleHuDuanH2O<double>;

enum Component : unsigned { C1, CO2, H2O_ };
constexpr unsigned numComponents = 3;

constexpr std::array<const char*, numComponents> names {"C1", "CO2", "H2O"};
constexpr std::array<double, numComponents> molarMass {0.016043, 0.044010, 0.018015};
constexpr std::array<double, numComponents> Tc {190.6, 304.2, 647.3};
constexpr std::array<double, numComponents> Pc {46.0e5, 73.8e5, 221.2e5};
constexpr std::array<double, numComponents> Vc {0.099, 0.094, 0.056};
constexpr std::array<double, numComponents> omega {0.0108, 0.225, 0.344};

// The Ezrokhi coefficients; those of H2O are not used.
constexpr std::array<std::array<double, 3>, numComponents> densityCoefficients {{
    {-0.15, 1.0e-3, -2.0e-6},
    {0.24, -1.5e-3, 3.0e-6},
    {5.0, 5.0, 5.0},
}};
constexpr std::array<std::array<double, 3>, numComponents> viscosityCoefficients {{
    {0.3, -2.0e-3, 1.0e-5},
    {0.5, -1.0e-3, 2.0e-6},
    {7.0, 7.0, 7.0},
}};

constexpr double temperature = 330.0;
constexpr double pressure = 150.0e5;
constexpr std::array<double, numComponents> aqueous {0.002, 0.02, 0.978};
constexpr std::array<double, numComponents> vapour {0.85, 0.14, 0.01};

template <class FluidSystem>
void addComponents()
{
    FluidSystem::init();
    for (unsigned c = 0; c < numComponents; ++c) {
        FluidSystem::addComponent(typename FluidSystem::ComponentParam(names[c], molarMass[c], Tc[c],
                                                                       Pc[c], Vc[c], omega[c]));
    }
    FluidSystem::setInteractionCoefficients({0.02, 0.0, 0.1});
}

Opm::EzrokhiTable
ezrokhiTable(const std::array<std::array<double, 3>, numComponents>& coefficients)
{
    std::unordered_map<std::string, Opm::EzrokhiRecord> records;
    for (unsigned c = 0; c < numComponents; ++c) {
        records[names[c]] = Opm::EzrokhiRecord(coefficients[c][0], coefficients[c][1],
                                               coefficients[c][2]);
    }
    return Opm::EzrokhiTable(records);
}

GasWatProps gasWatProps(const bool withEzrokhi)
{
    GasWatProps props;
    props.water_component = H2O_;
    props.carbon_dioxide_component = CO2;
    if (withEzrokhi) {
        props.density_coefficients = {ezrokhiTable(densityCoefficients)};
        props.viscosity_coefficients = {ezrokhiTable(viscosityCoefficients)};
    }
    return props;
}

void setUp(const bool withEzrokhi)
{
    addComponents<FS>();
    FS::setEosType(EOSType::PRSW);
    FS::setGasWat(gasWatProps(withEzrokhi));
}

template <class Evaluation>
Opm::CompositionalFluidState<Evaluation, FS> fluidState(const Evaluation& p)
{
    Opm::CompositionalFluidState<Evaluation, FS> fs;
    fs.setTemperature(Evaluation(temperature));
    fs.setPressure(FS::oilPhaseIdx, p);
    fs.setPressure(FS::gasPhaseIdx, p);
    for (unsigned c = 0; c < numComponents; ++c) {
        fs.setMoleFraction(FS::oilPhaseIdx, c, Evaluation(aqueous[c]));
        fs.setMoleFraction(FS::gasPhaseIdx, c, Evaluation(vapour[c]));
    }
    return fs;
}

//! 10 to the power sum_i (c0 + c1 T + c2 T^2) w_i over C1 and CO2, T in Celsius.
double ezrokhiFactor(const std::array<std::array<double, 3>, numComponents>& coefficients)
{
    double M = 0.0;
    for (unsigned c = 0; c < numComponents; ++c) {
        M += aqueous[c] * molarMass[c];
    }
    const double T = temperature - 273.15;
    double exponent = 0.0;
    for (const unsigned c : {C1, CO2}) {
        const auto& [c0, c1, c2] = coefficients[c];
        exponent += (c0 + c1 * T + c2 * T * T) * aqueous[c] * molarMass[c] / M;
    }
    return std::pow(10.0, exponent);
}

Opm::Deck gasWatDeck()
{
    return Opm::Parser{}.parseString(R"(
RUNSPEC
METRIC
DIMENS
 1 1 1 /
GASWAT
COMPS
 3 /
TABDIMS
 1 /
GRID
DXV
 1 /
DYV
 1 /
DZV
 1 /
DEPTHZ
 4*2000 /
PROPS
CNAMES
 C1 CO2 H2O /
TCRIT
 190.6 304.2 647.3 /
PCRIT
 46.0 73.8 221.2 /
VCRIT
 0.099 0.094 0.056 /
MW
 16.043 44.010 18.015 /
ACF
 0.0108 0.225 0.344 /
BIC
 0.02 0.0 0.1 /
DENAQA
 -0.15 1.0e-3 -2.0e-6  0.24 -1.5e-3 3.0e-6  5.0 5.0 5.0 /
VISCAQA
 0.3 -2.0e-3 1.0e-5  0.5 -1.0e-3 2.0e-6  7.0 7.0 7.0 /
SOLUTION
SCHEDULE
END
)");
}

} // namespace

BOOST_AUTO_TEST_CASE(GasWatModeAndPhaseNames)
{
    addComponents<FS>();
    BOOST_CHECK(!FS::isGasWat());
    BOOST_CHECK_EQUAL(FS::phaseName(FS::oilPhaseIdx), "o");
    BOOST_CHECK_EQUAL(FS::phaseName(FS::gasPhaseIdx), "g");

    FS::setGasWat(gasWatProps(/*withEzrokhi=*/false));
    BOOST_CHECK(FS::isGasWat());
    BOOST_CHECK_EQUAL(FS::phaseName(FS::oilPhaseIdx), "w");
    BOOST_CHECK_EQUAL(FS::phaseName(FS::gasPhaseIdx), "g");

    // init() discards the GASWAT input.
    addComponents<FS>();
    BOOST_CHECK(!FS::isGasWat());
}

BOOST_AUTO_TEST_CASE(WaterPhaseRejectsGasWat)
{
    addComponents<FSWithWater>();
    BOOST_CHECK_THROW(FSWithWater::setGasWat(gasWatProps(/*withEzrokhi=*/false)),
                      std::logic_error);
    BOOST_CHECK(!FSWithWater::isGasWat());

    const auto deck = gasWatDeck();
    const Opm::EclipseState eclState {deck};
    const Opm::Schedule schedule {deck, eclState};
    BOOST_CHECK_THROW(FSWithWater::initFromState(eclState, schedule), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(TooManyEzrokhiTablesWithoutDeck)
{
    addComponents<FS>();
    auto props = gasWatProps(/*withEzrokhi=*/true);
    props.density_coefficients.push_back(ezrokhiTable(densityCoefficients));
    BOOST_CHECK_THROW(FS::setGasWat(props), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(EzrokhiDensityAndViscosity)
{
    setUp(/*withEzrokhi=*/true);
    const auto fs = fluidState(pressure);
    FS::ParameterCache<double> paramCache(/*eosRegionIdx=*/0);

    const double density = FS::density(fs, paramCache, FS::oilPhaseIdx);
    const double expectedDensity = H2O::liquidDensity(temperature, pressure, true)
        * ezrokhiFactor(densityCoefficients);
    BOOST_CHECK_CLOSE(density, expectedDensity, tolerance);

    BOOST_CHECK_CLOSE(FS::viscosity(fs, paramCache, FS::oilPhaseIdx),
                      H2O::liquidViscosity(temperature, pressure, true)
                          * ezrokhiFactor(viscosityCoefficients),
                      tolerance);

    // The molar volume agrees with the Ezrokhi density.
    BOOST_CHECK_CLOSE(FS::phaseMolarVolume(fs, paramCache, FS::oilPhaseIdx),
                      fs.averageMolarMass(FS::oilPhaseIdx) / density, tolerance);

    // Pure water has the density and viscosity of the water model.
    auto pure = fs;
    pure.setMoleFraction(FS::oilPhaseIdx, C1, 0.0);
    pure.setMoleFraction(FS::oilPhaseIdx, CO2, 0.0);
    pure.setMoleFraction(FS::oilPhaseIdx, H2O_, 1.0);
    BOOST_CHECK_CLOSE(FS::density(pure, paramCache, FS::oilPhaseIdx),
                      H2O::liquidDensity(temperature, pressure, true), tolerance);
    BOOST_CHECK_CLOSE(FS::viscosity(pure, paramCache, FS::oilPhaseIdx),
                      H2O::liquidViscosity(temperature, pressure, true), tolerance);
}

BOOST_AUTO_TEST_CASE(EzrokhiDensityWithAutomaticDifferentiation)
{
    setUp(/*withEzrokhi=*/true);
    using Evaluation = Opm::DenseAd::Evaluation<double, 1>;
    const auto fs = fluidState(Evaluation::createVariable(pressure, 0));
    FS::ParameterCache<Evaluation> paramCache(/*eosRegionIdx=*/0);

    // With fixed composition, the factor does not depend on pressure.
    const auto rho0 = H2O::liquidDensity(Evaluation(temperature),
                                         Evaluation::createVariable(pressure, 0), true);
    const Evaluation density = FS::density(fs, paramCache, FS::oilPhaseIdx);
    const double factor = ezrokhiFactor(densityCoefficients);
    BOOST_CHECK_CLOSE(density.value(), rho0.value() * factor, tolerance);
    BOOST_CHECK_CLOSE(density.derivative(0), rho0.derivative(0) * factor, 1.e-8);
}

BOOST_AUTO_TEST_CASE(WithoutEzrokhiTheEquationOfStateApplies)
{
    setUp(/*withEzrokhi=*/false);
    const auto fs = fluidState(pressure);
    FS::ParameterCache<double> paramCache(/*eosRegionIdx=*/0);
    paramCache.updatePhase(fs, FS::oilPhaseIdx);
    paramCache.updatePhase(fs, FS::gasPhaseIdx);

    for (const unsigned phaseIdx : {FS::oilPhaseIdx, FS::gasPhaseIdx}) {
        BOOST_TEST_CONTEXT("phase " << phaseIdx)
        {
            const double Vm = paramCache.correctedMolarVolume(phaseIdx);
            BOOST_CHECK_EQUAL(FS::phaseMolarVolume(fs, paramCache, phaseIdx), Vm);
            BOOST_CHECK_CLOSE(FS::density(fs, paramCache, phaseIdx),
                              fs.averageMolarMass(phaseIdx) / Vm, tolerance);
        }
    }
}

BOOST_AUTO_TEST_CASE(EzrokhiLeavesTheGasPhaseAlone)
{
    const auto gasProperties = [](const bool withEzrokhi) {
        setUp(withEzrokhi);
        const auto fs = fluidState(pressure);
        FS::ParameterCache<double> paramCache(/*eosRegionIdx=*/0);
        paramCache.updatePhase(fs, FS::gasPhaseIdx);
        return std::array {FS::density(fs, paramCache, FS::gasPhaseIdx),
                           FS::viscosity(fs, paramCache, FS::gasPhaseIdx),
                           FS::phaseMolarVolume(fs, paramCache, FS::gasPhaseIdx)};
    };

    const auto withEzrokhi = gasProperties(true);
    const auto without = gasProperties(false);
    for (std::size_t i = 0; i < withEzrokhi.size(); ++i) {
        BOOST_CHECK_EQUAL(withEzrokhi[i], without[i]);
    }
}

BOOST_AUTO_TEST_CASE(EzrokhiCoefficientsFromDeck)
{
    const auto deck = gasWatDeck();
    const Opm::EclipseState eclState {deck};
    const Opm::Schedule schedule {deck, eclState};
    BOOST_REQUIRE_NO_THROW(FS::initFromState(eclState, schedule));
    BOOST_CHECK(FS::isGasWat());

    const auto fs = fluidState(pressure);
    FS::ParameterCache<double> paramCache(/*eosRegionIdx=*/0);
    BOOST_CHECK_CLOSE(FS::density(fs, paramCache, FS::oilPhaseIdx),
                      H2O::liquidDensity(temperature, pressure, true)
                          * ezrokhiFactor(densityCoefficients),
                      tolerance);
    BOOST_CHECK_CLOSE(FS::viscosity(fs, paramCache, FS::oilPhaseIdx),
                      H2O::liquidViscosity(temperature, pressure, true)
                          * ezrokhiFactor(viscosityCoefficients),
                      tolerance);
}

BOOST_AUTO_TEST_CASE(PhaseMolarVolumeDefault)
{
    // A fluid system without its own phaseMolarVolume() uses the molar volume
    // of the equation of state.
    using Co2Brine = Opm::Co2BrineFluidSystem<double>;
    Opm::CompositionalFluidState<double, Co2Brine> fs;
    fs.setTemperature(temperature);
    for (const unsigned phaseIdx : {Co2Brine::oilPhaseIdx, Co2Brine::gasPhaseIdx}) {
        fs.setPressure(phaseIdx, pressure);
        fs.setMoleFraction(phaseIdx, 0, 0.5);
        fs.setMoleFraction(phaseIdx, 1, 0.5);
    }
    Co2Brine::ParameterCache<double> paramCache(/*eosRegionIdx=*/0);
    for (const unsigned phaseIdx : {Co2Brine::oilPhaseIdx, Co2Brine::gasPhaseIdx}) {
        paramCache.updatePhase(fs, phaseIdx);
        BOOST_CHECK_EQUAL(Co2Brine::phaseMolarVolume(fs, paramCache, phaseIdx),
                          paramCache.correctedMolarVolume(phaseIdx));
    }
}
