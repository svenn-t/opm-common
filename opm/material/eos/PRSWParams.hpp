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
#ifndef PRSW_PARAMS_HPP
#define PRSW_PARAMS_HPP

#include <opm/material/Constants.hpp>
#include <opm/material/common/Valgrind.hpp>

#include <cmath>

namespace Opm {

/*!
 * \brief The Peng-Robinson equation of state with the modifications of Soreide
 *        and Whitson for gas-brine systems, used by the GASWAT option.
 *
 * Søreide, I. and Whitson, C. H. (1992): Peng-Robinson predictions for
 * hydrocarbons, CO2, N2, and H2S with pure water and NaCl brine. Fluid Phase
 * Equilibria 77, 217-240.
 *
 * The modifications are:
 * - an alpha function of H2O fitted to its vapour pressure,
 *   \f[ \alpha^{1/2} = 1 + a_1 (1 - a_2 T_r) + a_3 (T_r^{-3} - 1), \f]
 *   whose coefficients come from FluidSystem::waterAlphaCoefficients(); every
 *   other component keeps the Peng-Robinson alpha function; and
 * - interaction coefficients that apply in the aqueous phase only, which
 *   CubicEOSParams takes from FluidSystem::aqueousInteractionCoefficient() in
 *   the liquid phase; the vapour phase keeps those of
 *   FluidSystem::interactionCoefficient().
 *
 * FluidSystem::isWaterComponent() tells which component is H2O.
 */
template <class Scalar, class FluidSystem>
class PRSWParams
{
public:
    //! The equation's own \f$\Omega_a\f$, which OMEGAA replaces per component.
    static constexpr double omegaA()
    {
        return 0.457235529;
    }

    static Scalar calcOmegaA(Scalar temperature, unsigned compIdx, unsigned eosRegionIdx)
    {
        const Scalar Tr = temperature / FluidSystem::criticalTemperature(compIdx, eosRegionIdx);
        const Scalar sqrtAlpha = FluidSystem::isWaterComponent(compIdx)
            ? waterSqrtAlpha_(Tr)
            : pengRobinsonSqrtAlpha_(Tr, FluidSystem::acentricFactor(compIdx, eosRegionIdx));
        Valgrind::CheckDefined(sqrtAlpha);

        return omegaA() * sqrtAlpha * sqrtAlpha;
    }

    static Scalar calcOmegaB()
    {
        return Scalar(0.077796074);
    }

    static Scalar calcm1()
    {
        return Scalar(1 + std::sqrt(2));
    }

    static Scalar calcm2()
    {
        return Scalar(1 - std::sqrt(2));
    }

private:
    static Scalar pengRobinsonSqrtAlpha_(Scalar Tr, Scalar omega)
    {
        using std::sqrt;
        const Scalar f_omega = 0.37464 + omega * (1.54226 + omega * (-0.26992));
        return 1 + f_omega * (1 - sqrt(Tr));
    }

    static Scalar waterSqrtAlpha_(Scalar Tr)
    {
        const auto& [a1, a2, a3] = FluidSystem::waterAlphaCoefficients();
        return 1 + a1 * (1 - a2 * Tr) + a3 * (1.0 / (Tr * Tr * Tr) - 1);
    }

};  // class PRSWParams

}  // namespace Opm

#endif
