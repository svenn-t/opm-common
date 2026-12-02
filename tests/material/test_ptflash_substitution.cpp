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
 *        Rachford-Rice root it takes the liquid fraction from.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashSubstitution
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>

namespace {

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using ScalarFluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using Composition = std::array<Scalar, numComponents>;
using PTFlashMethod = Opm::PTFlashMethod;
using Flash = Opm::PTFlash<Scalar, FluidSystem>;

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
    split.singlePhase = Flash::flash_solve_scalar(fs, method, tolerance, 0);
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
