// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2022 NORCE.
  Copyright 2022 SINTEF Digital, Mathematics and Cybernetics.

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
 * \copydoc Opm::PTFlash
 */
#ifndef OPM_PT_FLASH_HPP
#define OPM_PT_FLASH_HPP

#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/RachfordRice.hpp>
#include <opm/material/fluidmatrixinteractions/NullMaterial.hpp>
#include <opm/material/fluidmatrixinteractions/MaterialTraits.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/common/LDLSolve.hpp>
#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/Valgrind.hpp>
#include <opm/material/Constants.hpp>
#include <opm/material/eos/CubicEOS.hpp>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <dune/common/fvector.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/classname.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>

#include <fmt/format.h>
#include <fmt/ranges.h>

namespace Opm {

/*!
 * \brief Determines the phase compositions, pressures and saturations
 *        given the total mass of all components for the chiwoms problem.
 *
 */
template <class Scalar, class FluidSystem, bool isThermal = false>
class PTFlash
{
    static constexpr int numPhases = FluidSystem::numPhases;
    static constexpr int numComponents = FluidSystem::numComponents;
    enum { oilPhaseIdx = FluidSystem::oilPhaseIdx};
    enum { gasPhaseIdx = FluidSystem::gasPhaseIdx};
    enum { waterPhaseIdx = FluidSystem::waterPhaseIdx};
    static constexpr int numMiscibleComponents = FluidSystem::numMiscibleComponents;
    static constexpr int numMisciblePhases = FluidSystem::numMisciblePhases; //oil, gas
    static constexpr int numEq = numMisciblePhases + numMisciblePhases * numMiscibleComponents;


    // Tangent-plane distance below which a trial phase does not split off.
    // Close to a critical point an unstable feed lowers it by as little as
    // 1e-7 well inside the two-phase region.
    static constexpr Scalar stabilityTolerance = 1e-8;
    // Successive substitution has converged, or has collapsed onto the
    // trivial solution with all equilibrium ratios at one.
    static constexpr Scalar substitutionTolerance = 1e-10;
    static constexpr Scalar trivialSolutionTolerance = 1e-5;

public:
    /*!
     * \brief Calculates the fluid state from the global mole fractions of the components and the phase pressures
     *
     */
    template <class FluidState>
    static bool solve(FluidState& fluid_state,
                      PTFlashMethod twoPhaseMethod,
                      Scalar flash_tolerance,
                      const unsigned eosRegionIdx,
                      int verbosity = 0)
    {
        using ScalarFluidState = CompositionalFluidState<Scalar, FluidSystem>;
        // Solve on a value-only copy; derivatives are reconstructed on the
        // caller's state after the scalar flash has converged.
        ScalarFluidState scalar_state;

        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            scalar_state.setKvalue(compIdx, Opm::getValue(fluid_state.K(compIdx)));
            scalar_state.setMoleFraction(compIdx, Opm::getValue(fluid_state.moleFraction(compIdx)));
        }

        scalar_state.setLvalue(Opm::getValue(fluid_state.L()));
        scalar_state.setPressure(FluidSystem::oilPhaseIdx,
                                 Opm::getValue(fluid_state.pressure(FluidSystem::oilPhaseIdx)));
        scalar_state.setPressure(FluidSystem::gasPhaseIdx,
                                 Opm::getValue(fluid_state.pressure(FluidSystem::gasPhaseIdx)));

        scalar_state.setTemperature(Opm::getValue(fluid_state.temperature(0)));

        const auto [is_single_phase, newton_jacobian]
            = flashScalar_(scalar_state, twoPhaseMethod, flash_tolerance, eosRegionIdx, verbosity);

        // Transfer the converged values before reconstructing their derivatives.
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            const auto liquid_mole_fraction = scalar_state.moleFraction(oilPhaseIdx, compIdx);
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx, liquid_mole_fraction);
            const auto vapour_mole_fraction = scalar_state.moleFraction(gasPhaseIdx, compIdx);
            fluid_state.setMoleFraction(gasPhaseIdx, compIdx, vapour_mole_fraction);
        }

        updateDerivatives_(scalar_state, fluid_state, eosRegionIdx, is_single_phase,
                           newton_jacobian);

        return is_single_phase;
    } //end solve

    /*!
     * \brief Calculates the chemical equilibrium from the component
     *        fugacities in a phase.
     *
     * This is a convenience method which assumes that the capillary pressure is
     * zero...
     */
    template <class FluidState, class ComponentVector>
    static void solve(FluidState& fluid_state,
                      const ComponentVector& globalMolarities,
                      Scalar tolerance = 0.0)
    {
        using MaterialTraits = NullMaterialTraits<Scalar, numPhases>;
        using MaterialLaw = NullMaterial<MaterialTraits>;
        using MaterialLawParams = typename MaterialLaw::Params;

        MaterialLawParams matParams;
        solve<MaterialLaw>(fluid_state, matParams, globalMolarities, tolerance);
    }

    /*!
     * \brief The isothermal flash on a scalar fluid state, without derivatives.
     *
     * The stages are:
     * -# a stability test when the state does not already carry a two-phase
     *    split (\f$L \le 0\f$ or \f$L \ge 1\f$), which either declares the
     *    mixture single-phase or returns starting equilibrium ratios; each
     *    trial phase is evaluated at the pressure of the phase it is tested against;
     * -# for a two-phase mixture, the Rachford-Rice equation for the
     *    starting liquid fraction, then the phase compositions from
     *    equality of fugacities by successive substitution and/or Newton;
     * -# a split whose gas phase has the higher Li pseudo-critical temperature
     *    is relabelled, and solved again when the phase pressures differ;
     * -# a finite negative-flash liquid fraction, or substitution that ends at
     *    a Rachford-Rice endpoint, is labelled single-phase: liquid for
     *    \f$L \ge 1\f$ and vapour for \f$L \le 0\f$;
     * -# a rejected split, or coincident phases from a warm start, triggers a
     *    new stability test from Wilson estimates and at most one retry; and
     * -# for a mixture the stability test finds single-phase, Li's phase label.
     *
     * The state also receives the fugacity coefficients of the phase
     * compositions it returns, which are the feed for a single phase.
     *
     * \return Whether the mixture is single-phase.
     */
    template <typename FluidState>
    static bool flash_solve_scalar(FluidState& fluid_state,
                                   PTFlashMethod twoPhaseMethod,
                                   const Scalar flash_tolerance,
                                   const unsigned eosRegionIdx,
                                   const int verbosity = 0)
    {
        const bool is_single_phase
            = flashScalar_(fluid_state, twoPhaseMethod, flash_tolerance, eosRegionIdx, verbosity)
                  .single_phase;
        // The solve leaves those of its last evaluation, which need not be the result.
        using ParamCache =
            typename FluidSystem::template ParameterCache<typename FluidState::ValueType>;
        ParamCache param_cache(eosRegionIdx);
        for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
            param_cache.updatePhase(fluid_state, phaseIdx);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fluid_state.setFugacityCoefficient(
                    phaseIdx,
                    compIdx,
                    FluidSystem::fugacityCoefficient(fluid_state, param_cache, phaseIdx, compIdx));
            }
        }
        return is_single_phase;
    }

protected:
    static constexpr std::size_t numFlashUnknowns = numMisciblePhases * numMiscibleComponents + 1;
    // x, y and L, then both phase pressures and the temperature.
    using JacobianState = std::array<Scalar, numFlashUnknowns + 3>;

    //! The composition Jacobian dF/d(x, y, L) where newtonComposition_()
    //! converged, and the state it was assembled at.
    struct NewtonJacobian
    {
        Dune::FieldMatrix<Scalar, numFlashUnknowns, numFlashUnknowns> jacobian;
        JacobianState state;
    };

    //! A scalar flash result, with the composition Jacobian when Newton
    //! finished the split.
    struct ScalarFlashResult
    {
        bool single_phase;
        std::optional<NewtonJacobian> newton_jacobian;
    };

    //! flash_solve_scalar(), also returning the composition Jacobian when
    //! Newton finished the split.
    template <typename FluidState>
    static ScalarFlashResult flashScalar_(FluidState& fluid_state,
                                          PTFlashMethod twoPhaseMethod,
                                          const Scalar flash_tolerance,
                                          const unsigned eosRegionIdx,
                                          const int verbosity)
    {
        std::optional<NewtonJacobian> newton_jacobian;
        // States without a physical two-phase fraction require stability
        // analysis. Every completed split is classified below.
        bool is_single_phase = false;
        bool is_negative_flash = false;
        auto L_scalar = fluid_state.L();
        using ScalarVector = Dune::FieldVector<Scalar, numComponents>;
        ScalarVector K_scalar, z_scalar;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            K_scalar[compIdx] = fluid_state.K(compIdx);
            z_scalar[compIdx] = fluid_state.moleFraction(compIdx);
        }

        // Here, a cold start means there is no usable previous two-phase split
        // (L is outside (0, 1)); a warm start reuses previous K and L values.
        const bool is_cold_start = L_scalar <= 0 || L_scalar >= 1;
        if (is_cold_start) {
            if (verbosity >= 1) {
                OpmLog::debug("Perform stability test (L <= 0 or L >= 1)!");
            }
            phaseStabilityTest_(
                is_single_phase, K_scalar, fluid_state, z_scalar, eosRegionIdx, verbosity);
        }
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("Inputs after stability test are K = [{}], L = [{}], z = [{}], P = {}, and T = {}",
                                     fmt::join(K_scalar, " "), L_scalar, fmt::join(z_scalar, " "),
                                     fluid_state.pressure(0), fluid_state.temperature(0)));
        }
        // Update the composition if cell is two-phase
        if (!is_single_phase) {
            const auto try_solve_split = [&](const auto& on_failure) {
                newton_jacobian.reset();
                try {
                    L_scalar = RachfordRice::solve(K_scalar, z_scalar, verbosity);
                    newton_jacobian = flash_2ph(z_scalar, twoPhaseMethod, K_scalar, L_scalar,
                                                fluid_state, flash_tolerance, eosRegionIdx,
                                                verbosity);
                    keepHeavierPhaseInOilSlot_(z_scalar,
                                               twoPhaseMethod,
                                               K_scalar,
                                               L_scalar,
                                               fluid_state,
                                               flash_tolerance,
                                               eosRegionIdx,
                                               verbosity,
                                               newton_jacobian);
                    return true;
                }
                catch (const NumericalProblem& error) {
                    on_failure(error);
                }
                catch (const Dune::FMatrixError& error) {
                    on_failure(error);
                }
                return false;
            };
            const auto classify_negative_flash = [&]() {
                const Scalar liquid_fraction = Opm::getValue(L_scalar);
                is_negative_flash = liquid_fraction <= 0. || liquid_fraction >= 1.;
                is_single_phase = is_negative_flash;
                if (is_negative_flash) {
                    L_scalar = liquid_fraction <= 0. ? 0. : 1.;
                }
            };

            // Rachford Rice equation to get initial L for composition solver
            const bool split_succeeded = try_solve_split([&](const auto& error) {
                if (verbosity >= 1) {
                    OpmLog::debug(fmt::format(
                        "The two-phase flash was rejected ({}); reassessing phase stability.",
                        error.what()));
                }
            });

            // Substitution ends exactly at L = 0 or 1 when it collapses the trial
            // phase. Take this before the classification below clamps L.
            const bool at_endpoint = split_succeeded && (L_scalar == 0 || L_scalar == 1);

            // A finite negative-flash root outside [0, 1] is the single-phase
            // criterion, not a failed composition solve.
            if (split_succeeded) {
                classify_negative_flash();
            }

            const bool phases_coincide = split_succeeded && phasesCoincide_(fluid_state);
            // A cold start follows an instability result; coincident phases
            // contradict it unless the split ended at an exact endpoint.
            if (phases_coincide && is_cold_start && !at_endpoint) {
                OPM_THROW_NOLOG(NumericalProblem,
                                "The two-phase flash converged to coincident phases after "
                                "stability analysis identified an unstable mixture");
            }
            // A warm start must be reassessed from Wilson estimates because its
            // stored K may be a trivial fixed point.
            if (!split_succeeded || (phases_coincide && !is_cold_start)) {
                // A coincident trial has no phase direction to preserve.
                is_negative_flash = false;
                if (phases_coincide && verbosity >= 1) {
                    OpmLog::debug("The two-phase flash converged to coincident phases; "
                                  "reassessing phase stability.");
                }

                // A uniform K vector also represents coincident normalised
                // compositions and can be a trivial fixed point of the
                // stability trials. Restart from Wilson estimates to obtain an
                // independent test.
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    K_scalar[compIdx] = fluid_state.wilsonK_(compIdx, eosRegionIdx);
                }
                phaseStabilityTest_(
                    is_single_phase, K_scalar, fluid_state, z_scalar, eosRegionIdx, verbosity);
                if (!is_single_phase) {
                    // Stability found a distinct trial phase and returned a
                    // fresh K estimate. Retry the split once from that state.
                    try_solve_split([](const auto& error) {
                        OPM_THROW_NOLOG(
                            NumericalProblem,
                            fmt::format("Two-phase flash retry failed after stability "
                                        "analysis: {}",
                                        error.what()));
                    });
                    const bool retry_at_endpoint = L_scalar == 0 || L_scalar == 1;
                    classify_negative_flash();
                    if (!retry_at_endpoint && phasesCoincide_(fluid_state)) {
                        OPM_THROW_NOLOG(NumericalProblem,
                                        "The two-phase flash retry converged to coincident phases "
                                        "after stability analysis identified an unstable mixture");
                    }
                }
            }
        }
        if (is_single_phase) {
            newton_jacobian.reset();
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                fluid_state.setMoleFraction(gasPhaseIdx, compIdx, z_scalar[compIdx]);
                fluid_state.setMoleFraction(oilPhaseIdx, compIdx, z_scalar[compIdx]);
            }
            if (!is_negative_flash) {
                // Cell is one-phase. Use Li's phase labeling method to see if it's liquid or vapor
                L_scalar = li_single_phase_label_(fluid_state, z_scalar, eosRegionIdx, verbosity);
            }
        }
        fluid_state.setLvalue(L_scalar);
        return {is_single_phase, newton_jacobian};
    }

    //! \brief Li's pseudo-critical temperature, the critical temperatures
    //!        weighted by the critical volume each component contributes.
    template <class Composition>
    static Scalar liPseudoCriticalTemperature_(const unsigned eosRegionIdx,
                                               const Composition& composition)
    {
        Scalar volume = 0;
        Scalar weightedTemperature = 0;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar share = FluidSystem::criticalVolume(compIdx, eosRegionIdx)
                * Opm::getValue(composition(compIdx));
            volume += share;
            weightedTemperature += share * FluidSystem::criticalTemperature(compIdx, eosRegionIdx);
        }
        return weightedTemperature / volume;
    }

    /*!
     * \brief Put the liquid-like phase of a two-phase split in the oil slot.
     *
     * Substitution from ratios near one can converge to the split with its
     * phases in the opposite slots. The liquid-like phase is the one with the
     * higher Li pseudo-critical temperature, which also labels single phases.
     * With unequal phase pressures the swapped phases were in equilibrium at
     * each other's pressure, so the split is solved again from them.
     * \p newton_jacobian is cleared when the phases are swapped and replaced by
     * the Jacobian of the solve that follows. Only a two-phase split with
     * distinct phases is relabelled.
     *
     * \throws NumericalProblem when the split solved again is not two-phase
     *         with the liquid-like phase in the oil slot, so the caller can
     *         reassess phase stability.
     */
    template <class FlashFluidState, class ComponentVector>
    static void keepHeavierPhaseInOilSlot_(const ComponentVector& z,
                                           PTFlashMethod method,
                                           ComponentVector& K,
                                           typename FlashFluidState::ValueType& L,
                                           FlashFluidState& fluid_state,
                                           const Scalar flash_tolerance,
                                           const unsigned eosRegionIdx,
                                           int verbosity,
                                           std::optional<NewtonJacobian>& newton_jacobian)
    {
        const auto phaseTemperature = [&fluid_state, eosRegionIdx](int phaseIdx) {
            return liPseudoCriticalTemperature_(
                eosRegionIdx, [&fluid_state, phaseIdx](int compIdx) {
                    return fluid_state.moleFraction(phaseIdx, compIdx);
                });
        };
        const auto phasesSwapped = [&phaseTemperature] {
            return phaseTemperature(gasPhaseIdx) > phaseTemperature(oilPhaseIdx);
        };
        if (!(L > 0 && L < 1) || phasesCoincide_(fluid_state) || !phasesSwapped()) {
            return;
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const auto liquid_mole_fraction = fluid_state.moleFraction(gasPhaseIdx, compIdx);
            fluid_state.setMoleFraction(
                gasPhaseIdx, compIdx, fluid_state.moleFraction(oilPhaseIdx, compIdx));
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx, liquid_mole_fraction);
        }
        L = 1 - L;
        newton_jacobian.reset();
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const auto liquid_mole_fraction = fluid_state.moleFraction(oilPhaseIdx, compIdx);
            K[compIdx] = liquid_mole_fraction > 0
                ? fluid_state.moleFraction(gasPhaseIdx, compIdx) / liquid_mole_fraction
                : 1.0;
            fluid_state.setKvalue(compIdx, K[compIdx]);
        }
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("The split converged with its phases swapped; relabelled "
                                      "it to L = {}",
                                      L));
        }
        if (fluid_state.pressure(oilPhaseIdx) == fluid_state.pressure(gasPhaseIdx)) {
            return;
        }
        newton_jacobian = flash_2ph(z, method, K, L, fluid_state, flash_tolerance, eosRegionIdx,
                                    verbosity);
        // Newton can return to the swapped split; swapping again would not end.
        if (!(L > 0 && L < 1) || phasesCoincide_(fluid_state) || phasesSwapped()) {
            OPM_THROW_NOLOG(NumericalProblem,
                            "The relabelled split did not stay two-phase with the liquid-like "
                            "phase as oil when solved again at the phase pressures");
        }
    }

    template <class Vector, class FlashFluidState>
    static typename Vector::field_type li_single_phase_label_(const FlashFluidState& fluid_state, const Vector& z, const unsigned eosRegionIdx, int verbosity)
    {
        const auto Tc_est
            = liPseudoCriticalTemperature_(eosRegionIdx, [&z](int compIdx) { return z[compIdx]; });

        // Get temperature
        const auto& T = fluid_state.temperature(0);

        // If temperature is below estimated critical temperature --> phase = liquid; else vapor
        typename Vector::field_type L;
        if (T < Tc_est) {
            // Liquid
            L = 1.0;

            // Print
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format("Cell is single-phase, liquid (L = 1.0) due to Li's phase labeling method giving T < Tc_est ({} < {})!",
                                         T, Tc_est));
            }
        }
        else {
            // Vapor
            L = 0.0;

            // Print
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format("Cell is single-phase, vapor (L = 0.0) due to Li's phase labeling method giving T >= Tc_est ({} >= {})!",
                                         T, Tc_est));
            }
        }

        return L;
    }

    /*!
     * \brief Michelsen's stability analysis of the mixture.
     *
     * A vapour-like and a liquid-like trial phase are each grown from the
     * mixture with checkStability_(). The mixture is stable, and so single
     * phase, when neither trial ends with a mole number sum above one. When
     * it is not, the trial compositions give the starting equilibrium ratios
     * \f$K_i = y_i / x_i\f$ for the two-phase flash.
     *
     * \param[out] isStable Whether the mixture stays in one phase.
     * \param[in,out] K Starting ratios in, refined ratios out for a two-phase mixture.
     * \param[in,out] fluid_state The mixture; a stable one gets \f$z\f$ as both phase compositions.
     * \param z The mixture composition.
     * \param eosRegionIdx The reservoir EOS region of the equation of state.
     * \param verbosity Level of debug logging.
     */
    template <class FlashFluidState, class ComponentVector>
    static void phaseStabilityTest_(bool& isStable, ComponentVector& K, FlashFluidState& fluid_state, const ComponentVector& z, const unsigned eosRegionIdx, int verbosity)
    {
        bool liquid_trial_is_trivial, vapour_trial_is_trivial;
        ComponentVector liquid_trial_composition, vapour_trial_composition;
        typename FlashFluidState::ValueType liquid_trial_sum, vapour_trial_sum;
        ComponentVector vapour_trial_k = K;
        ComponentVector liquid_trial_k = K;

        // Grow a vapour-like trial from a liquid reference state.
        if (verbosity == 3 || verbosity == 4) {
            OpmLog::debug("Stability test for vapor phase:");
        }
        checkStability_(fluid_state,
                        vapour_trial_is_trivial,
                        vapour_trial_k,
                        vapour_trial_composition,
                        vapour_trial_sum,
                        z,
                        /*is_vapour_trial=*/true,
                        eosRegionIdx,
                        verbosity);
        const bool vapour_trial_finds_no_instability
            = (vapour_trial_sum < (1.0 + stabilityTolerance)) || vapour_trial_is_trivial;

        // Grow a liquid-like trial from a vapour reference state.
        if (verbosity == 3 || verbosity == 4) {
            OpmLog::debug("Stability test for liquid phase:");
        }
        checkStability_(fluid_state,
                        liquid_trial_is_trivial,
                        liquid_trial_k,
                        liquid_trial_composition,
                        liquid_trial_sum,
                        z,
                        /*is_vapour_trial=*/false,
                        eosRegionIdx,
                        verbosity);
        const bool liquid_trial_finds_no_instability
            = (liquid_trial_sum < (1.0 + stabilityTolerance)) || liquid_trial_is_trivial;

        // Neither trial phase found a negative tangent-plane distance.
        isStable = liquid_trial_finds_no_instability && vapour_trial_finds_no_instability;
        if (isStable) {
            // A single phase has the feed composition under either phase label.
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                fluid_state.setMoleFraction(gasPhaseIdx, compIdx, z[compIdx]);
                fluid_state.setMoleFraction(oilPhaseIdx, compIdx, z[compIdx]);
            }
        }
        // The two stationary trial compositions seed the equilibrium ratios.
        else {
            for (int compIdx = 0; compIdx<numComponents; ++compIdx) {
                if (Opm::getValue(z[compIdx]) > 0.) {
                    K[compIdx]
                        = vapour_trial_composition[compIdx] / liquid_trial_composition[compIdx];
                } else {
                    K[compIdx] = 1.;
                }
            }
        }
    }

    template <class ComponentVector>
    static Scalar trivialSolutionMeasure_(const ComponentVector& equilibrium_ratios)
    {
        Scalar measure = 0.;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar equilibrium_ratio = Opm::getValue(equilibrium_ratios[compIdx]);
            if (!(equilibrium_ratio > 0.) || !std::isfinite(equilibrium_ratio)) {
                return std::numeric_limits<Scalar>::infinity();
            }
            const Scalar log_ratio = std::log(equilibrium_ratio);
            measure += log_ratio * log_ratio;
        }
        return measure;
    }

    /*!
     * \brief One trial phase of Michelsen's stability analysis.
     *
     * A trial phase with mole numbers \f$W_i = K_i z_i\f$ (vapour-like) or
     * \f$W_i = z_i / K_i\f$ (liquid-like) is driven to a stationary point of
     * the tangent-plane-distance function by successive substitution,
     *
     * \f[ K_i \leftarrow K_i R_i, \qquad
     *     R_i = \frac{f_i(\mathbf z)}{S f_i(\mathbf W / S)} \text{ (vapour)}, \quad
     *     R_i = \frac{S f_i(\mathbf W / S)}{f_i(\mathbf z)} \text{ (liquid)}, \f]
     *
     * with \f$S = \sum_i W_i\f$. The iteration has converged when
     * \f$\sum_i (R_i - 1)^2\f$ is small. It has collapsed onto the mixture
     * itself, the trivial solution, when \f$\sum_i \ln^2 K_i\f$ is small. At a
     * stationary point the tangent-plane distance of the normalised trial
     * composition is \f$-\ln S\f$, so a trial that ends with \f$S > 1\f$
     * establishes that the mixture is unstable.
     *
     * \param fluid_state The mixture at the pressure and temperature of the flash.
     * \param[out] isTrivial Whether the trial collapsed onto the mixture.
     * \param[in,out] K Starting ratios in, the trial's converged ratios out.
     * \param[out] trial_composition The normalised trial composition.
     * \param[out] trial_sum The mole number sum \f$S\f$ of the trial phase.
     * \param z The mixture composition.
     * \param is_vapour_trial Whether to grow a vapour-like or liquid-like trial.
     * \param eosRegionIdx The reservoir EOS region of the equation of state.
     * \param verbosity Level of debug logging.
     */
    template <class FlashFluidState, class ComponentVector>
    static void checkStability_(const FlashFluidState& fluid_state,
                                bool& isTrivial,
                                ComponentVector& K,
                                ComponentVector& trial_composition,
                                typename FlashFluidState::ValueType& trial_sum,
                                const ComponentVector& z,
                                bool is_vapour_trial,
                                const unsigned eosRegionIdx,
                                int verbosity)
    {
        using FlashEval = typename FlashFluidState::ValueType;
        using CubicEOS = typename Opm::CubicEOS<Scalar, FluidSystem>;
        using ParamCache = typename FluidSystem::template ParameterCache<FlashEval>;

        // The trial composition is evaluated on its candidate phase root. The
        // feed composition supplies the reference fugacities on the opposite
        // root: liquid for a vapour-like trial, and vapour for a liquid-like one.
        // This opposite-root choice is an implementation convention, not a
        // consequence of the tangent-plane equations.
        FlashFluidState trial_state = fluid_state;
        FlashFluidState reference_state = fluid_state;
        const int trial_phase_idx
            = is_vapour_trial ? static_cast<int>(gasPhaseIdx) : static_cast<int>(oilPhaseIdx);
        const int reference_phase_idx
            = is_vapour_trial ? static_cast<int>(oilPhaseIdx) : static_cast<int>(gasPhaseIdx);
        // Stability is a property of the mixture at its own pressure. A trial
        // at the other phase pressure would see the feed's fugacities shifted
        // by the pressure ratio, so its collapse onto the feed would end with
        // a mole number sum away from one and look like an instability.
        trial_state.setPressure(trial_phase_idx, fluid_state.pressure(reference_phase_idx));

        // An absent component has no fugacity ratio. Setting its undefined K
        // to one excludes it from both convergence measures below.
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(Opm::getValue(z[compIdx]) > 0.)) {
                K[compIdx] = 1.;
            }
        }

        // The reference state is the feed: its fugacities do not change while
        // the trial phase grows, so they are evaluated once.
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            reference_state.setMoleFraction(reference_phase_idx, compIdx, z[compIdx]);
        }
        ParamCache reference_param_cache(eosRegionIdx);
        reference_param_cache.updatePhase(reference_state, reference_phase_idx);
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            const auto reference_fugacity_coefficient = CubicEOS::computeFugacityCoefficient(
                reference_state, reference_param_cache, reference_phase_idx, compIdx);
            reference_state.setFugacityCoefficient(
                reference_phase_idx, compIdx, reference_fugacity_coefficient);
        }

        // Setup output
        if (verbosity >= 3) {
            OpmLog::debug(fmt::format("{:>10}{:>16}{:>16}", "Iteration", "K-Norm", "R-Norm"));
        }

        // Grow the trial phase out of the mixture and find a stationary point
        // of the tangent-plane-distance function.
        constexpr int max_iterations = 20000;
        for (int iteration = 0; iteration < max_iterations; ++iteration) {
            // Mole numbers of the trial phase, then its normalised composition.
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                trial_composition[compIdx]
                    = is_vapour_trial ? K[compIdx] * z[compIdx] : z[compIdx] / K[compIdx];
            }
            trial_sum = std::accumulate(
                trial_composition.begin(), trial_composition.end(), FlashEval(0.0));
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                trial_composition[compIdx] /= trial_sum;
                trial_state.setMoleFraction(trial_phase_idx, compIdx, trial_composition[compIdx]);
            }

            ParamCache trial_param_cache(eosRegionIdx);
            trial_param_cache.updatePhase(trial_state, trial_phase_idx);

            // Fugacity coefficients of the trial phase.
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                const auto trial_fugacity_coefficient = CubicEOS::computeFugacityCoefficient(
                    trial_state, trial_param_cache, trial_phase_idx, compIdx);
                trial_state.setFugacityCoefficient(
                    trial_phase_idx, compIdx, trial_fugacity_coefficient);
            }

            // The substitution factors R_i of the brief.
            ComponentVector substitution_factor;
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                if (!(Opm::getValue(z[compIdx]) > 0.)) {
                    substitution_factor[compIdx] = 1.;
                    continue;
                }
                const auto trial_fugacity = trial_state.fugacity(trial_phase_idx, compIdx);
                const auto reference_fugacity
                    = reference_state.fugacity(reference_phase_idx, compIdx);
                substitution_factor[compIdx] = is_vapour_trial
                    ? reference_fugacity / trial_fugacity / trial_sum
                    : trial_fugacity / reference_fugacity * trial_sum;
            }

            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                K[compIdx] *= substitution_factor[compIdx];
            }
            Scalar substitution_residual = 0.0;
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                if (!(Opm::getValue(z[compIdx]) > 0.)) {
                    continue;
                }
                const auto substitution_error = Opm::getValue(substitution_factor[compIdx]) - 1.0;
                substitution_residual += substitution_error * substitution_error;
            }
            const Scalar trivial_residual = trivialSolutionMeasure_(K);

            // Print iteration info
            if (verbosity >= 3) {
                OpmLog::debug(fmt::format(
                    "{:>10}{:>16}{:>16}", iteration, trivial_residual, substitution_residual));
            }

            // Check convergence
            isTrivial = (trivial_residual < trivialSolutionTolerance);
            if (isTrivial || substitution_residual < substitutionTolerance) {
                return;
            }
            //todo: make sure that no mole fraction is smaller than 1e-8 ?
            //todo: take care of water!
        }
        OPM_THROW_NOLOG(NumericalProblem, " Stability test did not converge");
    }//end checkStability

    /*!
     * \brief The phase compositions from the equilibrium ratios and the
     *        liquid fraction,
     *
     * \f[ x_i = \frac{z_i}{L + (1 - L) K_i}, \qquad y_i = K_i x_i, \f]
     *
     * each renormalised to sum to one.
     */
    template <class FlashFluidState, class ComponentVector>
    static void computeLiquidVapor_(FlashFluidState& fluid_state, typename FlashFluidState::ValueType& L, ComponentVector& K, const ComponentVector& z)
    {
        // Calculate x and y, and normalize
        ComponentVector x;
        ComponentVector y;
        typename FlashFluidState::ValueType sumx=0;
        typename FlashFluidState::ValueType sumy=0;
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            x[compIdx] = z[compIdx]/(L + (1-L)*K[compIdx]);
            sumx += x[compIdx];
            y[compIdx] = (K[compIdx]*z[compIdx])/(L + (1-L)*K[compIdx]);
            sumy += y[compIdx];
        }
        x /= sumx;
        y /= sumy;

        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx, x[compIdx]);
            fluid_state.setMoleFraction(gasPhaseIdx, compIdx, y[compIdx]);
        }
    }

    /*!
     * \brief The two-phase compositions by the requested method.
     *
     * \return The composition Jacobian when the (x, y, L) Newton method
     *         finished the solve; Michelsen's method returns none.
     */
    template <class FluidState, class ComponentVector>
    static auto flash_2ph(const ComponentVector& z_scalar,
                          PTFlashMethod flash_2p_method,
                          ComponentVector& K_scalar,
                          typename FluidState::ValueType& L_scalar,
                          FluidState& fluid_state_scalar,
                          const Scalar flash_tolerance,
                          const unsigned eosRegionIdx,
                          int verbosity = 0) -> std::optional<NewtonJacobian> {
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("Solve the phase compositions from K = [{}] and L = {}",
                                      fmt::join(K_scalar, " "),
                                      L_scalar));
        }

        // Calculate composition using nonlinear solver
        bool converged = false;
        std::optional<NewtonJacobian> newton_jacobian;
        // An endpoint only classifies the current K estimate, and Newton has no
        // split to refine from it. Use substitution to grow or reject the
        // absent trial phase before accepting the split.
        const auto at_endpoint = [&L_scalar] { return L_scalar == 0 || L_scalar == 1; };
        const bool is_pure_newton = flash_2p_method == PTFlashMethod::Newton
            || flash_2p_method == PTFlashMethod::Michelsen;
        const auto composition_method
            = (at_endpoint() && is_pure_newton) ? PTFlashMethod::Ssi : flash_2p_method;
        // Michelsen's method returns no composition Jacobian; the derivative
        // pass then assembles it, as after substitution.
        const auto run_newton = [&](const bool use_michelsen) {
            if (use_michelsen) {
                michelsenNewtonComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar,
                                            flash_tolerance, eosRegionIdx, verbosity);
            } else {
                newton_jacobian = newtonComposition_(K_scalar, L_scalar, fluid_state_scalar,
                                                     z_scalar, flash_tolerance, eosRegionIdx,
                                                     verbosity);
            }
        };
        switch (composition_method) {
        case PTFlashMethod::Newton:
        case PTFlashMethod::Michelsen:
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format("Calculate composition using {}.",
                                          ptFlashMethodToString(composition_method)));
            }
            run_newton(composition_method == PTFlashMethod::Michelsen);
            converged = true;
            break;

        case PTFlashMethod::Ssi:
            if (verbosity >= 1) {
                OpmLog::debug("Calculate composition using Successive Substitution.");
            }
            converged = successiveSubstitutionComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar, SubstitutionHandover::None, flash_tolerance, eosRegionIdx, verbosity);
            break;

        case PTFlashMethod::SsiNewton:
        case PTFlashMethod::SsiMichelsen:
            // ssi+michelsen hands over when substitution slows down; ssi+newton
            // keeps its fixed conditioning steps.
            converged = successiveSubstitutionComposition_(
                K_scalar, L_scalar, fluid_state_scalar, z_scalar,
                composition_method == PTFlashMethod::SsiMichelsen
                    ? SubstitutionHandover::Adaptive
                    : SubstitutionHandover::AfterFixedSteps,
                flash_tolerance, eosRegionIdx, verbosity);
            if (!converged && at_endpoint()) {
                if (verbosity >= 1) {
                    OpmLog::debug("Successive substitution is still at a Rachford-Rice "
                                  "endpoint; continuing it instead of starting Newton.");
                }
                converged = successiveSubstitutionComposition_(K_scalar,
                                                               L_scalar,
                                                               fluid_state_scalar,
                                                               z_scalar,
                                                               SubstitutionHandover::None,
                                                               flash_tolerance,
                                                               eosRegionIdx,
                                                               verbosity);
            } else if (!converged) {
                // In this method Newton is an accelerator, not the
                // guarantee: when its composition update fails to converge —
                // or a diverged iterate makes the EoS report non-finite
                // mixing parameters — switch back to plain successive
                // substitution and finish the solve with the method that is
                // robust on these states, instead of failing the whole
                // solve. Newton throws rather than returning a bad result;
                // it may already have mutated some fluid state (e.g. via
                // computeLiquidVapor_()) before throwing, but the successive-
                // substitution fallback re-derives the composition from K and
                // L and overwrites that state, so restarting it here is safe.
                const auto fall_back_to_ssi = [&](const auto& error) {
                    if (verbosity >= 1) {
                        OpmLog::debug(fmt::format(
                            "Newton did not finish the composition update ({}); "
                            "switching back to successive substitution.", error.what()));
                    }
                    converged = successiveSubstitutionComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar, SubstitutionHandover::None, flash_tolerance, eosRegionIdx, verbosity);
                };
                try {
                    run_newton(composition_method == PTFlashMethod::SsiMichelsen);
                    converged = true;
                }
                catch (const NumericalProblem& error) {
                    fall_back_to_ssi(error);
                }
                catch (const Dune::FMatrixError& error) {
                    // FieldMatrix::solve reports a singular Jacobian with
                    // FMatrixError, which is outside the std::runtime_error hierarchy.
                    fall_back_to_ssi(error);
                }
            }
            break;
        }

        if (!converged) {
            OPM_THROW_NOLOG(NumericalProblem,
                            fmt::format("flash calculation did not get converged with {}",
                                        ptFlashMethodToString(flash_2p_method)));
        }

        // A finite L outside [0, 1] is a valid negative-flash result and is
        // classified as single-phase by flashScalar_().
        if (!std::isfinite(Opm::getValue(L_scalar))
            || !phaseCompositionsArePhysical_(fluid_state_scalar)) {
            OPM_THROW_NOLOG(
                NumericalProblem,
                fmt::format("Two-phase flash converged to a non-physical composition "
                            "with L = {} using {}",
                            Opm::getValue(L_scalar),
                            ptFlashMethodToString(flash_2p_method)));
        }
        return newton_jacobian;
    }

    template <class FlashFluidState>
    static bool phaseCompositionsArePhysical_(const FlashFluidState& fluid_state)
    {
        // Keep the variable bound independent of the fugacity-residual tolerance.
        const Scalar bound_slack
            = std::max(Scalar{1.e-8}, std::numeric_limits<Scalar>::epsilon());
        const auto is_out_of_range = [bound_slack](const Scalar value) {
            return !std::isfinite(value) || value < -bound_slack
                || value > Scalar{1} + bound_slack;
        };

        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const auto liquid_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            const auto vapour_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            if (is_out_of_range(liquid_mole_fraction)
                || is_out_of_range(vapour_mole_fraction)) {
                return false;
            }
        }
        return true;
    }

    /*!
     * \brief Whether a candidate two-phase state has coincident phases.
     *
     * \f$\mathbf x = \mathbf y\f$ solves the fugacity and closure equations for
     * any \f$L\f$, so the component balance \f$z_i - L x_i - (1 - L) y_i\f$ loses
     * its dependence on \f$L\f$ and makes the Newton Jacobian singular in the
     * liquid-fraction direction. Round-off can then produce a small residual at
     * an unbounded, non-physical value of \f$L\f$.
     *
     * For each active component, the measure
     * \f$\sum_i (\ln(y_i/x_i))^2\f$ approaches zero as the phases coincide.
     * Computing the ratio from the phase compositions is important because
     * SSI may retain a uniformly scaled \f$K\f$ vector after normalising both
     * phases. A component whose ratio is undefined is omitted from this measure;
     * final-state bounds validation independently rejects non-physical mole
     * fractions. At least two defined ratios are required because normalising a
     * single active component makes its phase compositions equal for every K.
     */
    template <class FlashFluidState>
    static bool phasesCoincide_(const FlashFluidState& fluid_state)
    {
        Dune::FieldVector<Scalar, numComponents> equilibrium_ratios(1.);
        unsigned active_components = 0;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar liquid_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            const Scalar vapour_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            if (!(liquid_mole_fraction > 0.) || !(vapour_mole_fraction > 0.)) {
                continue;
            }
            ++active_components;
            equilibrium_ratios[compIdx] = vapour_mole_fraction / liquid_mole_fraction;
        }
        return active_components >= 2
            && trivialSolutionMeasure_(equilibrium_ratios) < trivialSolutionTolerance;
    }

    using ComponentScalarVector = Dune::FieldVector<Scalar, numComponents>;
    using ComponentScalarMatrix = Dune::FieldMatrix<Scalar, numComponents, numComponents>;

    //! The logarithmic fugacity coefficients of one phase and their
    //! derivatives in the phase mole numbers, and optionally in the state.
    struct LnFugacityCoefficients
    {
        //! \f$\ln \phi_i\f$.
        ComponentScalarVector value;
        //! \f$\hat\Phi_{ij} = \partial \ln \phi_i / \partial n_j\f$ for one mole of phase.
        ComponentScalarMatrix mole_derivative;
        //! \f$\partial \ln \phi_i / \partial p\f$ in the phase's own pressure, at
        //! fixed composition; zero unless requested.
        ComponentScalarVector pressure_derivative{};
        //! \f$\partial \ln \phi_i / \partial T\f$ at fixed composition; zero
        //! unless requested from a thermal flash.
        ComponentScalarVector temperature_derivative{};
        //! \f$\max_{ij} |\hat\Phi_{ij} - \hat\Phi_{ji}| / (1 + \max_{ij} |\hat\Phi_{ij}|)\f$
        //! before symmetrisation: round-off for a cubic equation of state, but
        //! of order one where a fugacity coefficient is clamped to its bounds.
        Scalar relative_asymmetry = 0.;
    };

    /*!
     * \brief \f$\ln \phi_i\f$ of one phase and its derivatives in the phase
     *        mole numbers, at the phase's pressure and composition.
     *
     * Automatic differentiation in the mole fractions gives
     * \f$g_{ij} = \partial \ln \phi_i / \partial x_j\f$, all \f$x_j\f$ taken as
     * independent. With \f$x = n / N\f$, the derivative in the mole numbers of
     * one mole of phase (\f$N = 1\f$) is
     *
     * \f[ \hat\Phi_{ij} = \frac{\partial \ln \phi_i}{\partial n_j}
     *   = g_{ij} - \sum_k x_k g_{ik}. \f]
     *
     * This requires that the equation of state does not renormalise the mole
     * fractions it is given, which holds for CubicEOS. The volume shift
     * multiplies \f$\phi_i\f$ by a factor that does not depend on composition,
     * so it does not change \f$\hat\Phi\f$. \f$\hat\Phi\f$ is the Hessian of
     * the reduced residual Gibbs energy and so is symmetric; the result is
     * symmetrised to remove round-off. CubicEOS clamps \f$\phi_i\f$ to a
     * range, which a heavy component in a cold liquid can reach; the clamped
     * \f$\ln \phi_i\f$ has no composition derivatives, \f$\hat\Phi\f$ is
     * then not symmetric, and relative_asymmetry reports it. For a phase of \f$N\f$ moles the
     * derivatives are \f$\hat\Phi / N\f$.
     *
     * With \p withStateDerivatives, the phase's pressure (and, in a thermal
     * flash, the temperature) are further variables, which gives
     * \f$\partial \ln \phi_i / \partial p\f$ (and \f$\partial T\f$) at
     * fixed composition, including the volume shift. Michelsen's iteration
     * does without them.
     */
    template <bool withStateDerivatives = false, class FlashFluidState>
    static LnFugacityCoefficients lnFugacityCoefficients_(const FlashFluidState& fluid_state,
                                                          const unsigned phaseIdx,
                                                          const unsigned eosRegionIdx)
    {
        constexpr bool withTemperature = withStateDerivatives && isThermal;
        // The mole fractions, then the phase pressure and the temperature.
        constexpr int pressureIdx = numComponents;
        constexpr int temperatureIdx = numComponents + 1;
        constexpr int numVariables
            = numComponents + (withStateDerivatives ? 1 : 0) + (withTemperature ? 1 : 0);
        using CompositionEval = DenseAd::Evaluation<Scalar, numVariables>;
        CompositionalFluidState<CompositionEval, FluidSystem> composition_state;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            for (unsigned misciblePhaseIdx = 0; misciblePhaseIdx < numMisciblePhases;
                 ++misciblePhaseIdx) {
                const Scalar mole_fraction
                    = Opm::getValue(fluid_state.moleFraction(misciblePhaseIdx, compIdx));
                // Only the mole fractions of the requested phase are variables.
                composition_state.setMoleFraction(misciblePhaseIdx,
                                                  compIdx,
                                                  misciblePhaseIdx == phaseIdx
                                                      ? CompositionEval(mole_fraction, compIdx)
                                                      : CompositionEval(mole_fraction));
            }
        }
        for (unsigned misciblePhaseIdx = 0; misciblePhaseIdx < numMisciblePhases;
             ++misciblePhaseIdx) {
            const Scalar phase_pressure = Opm::getValue(fluid_state.pressure(misciblePhaseIdx));
            if constexpr (withStateDerivatives) {
                composition_state.setPressure(misciblePhaseIdx,
                                              misciblePhaseIdx == phaseIdx
                                                  ? CompositionEval(phase_pressure, pressureIdx)
                                                  : CompositionEval(phase_pressure));
            } else {
                composition_state.setPressure(misciblePhaseIdx, phase_pressure);
            }
        }
        const Scalar state_temperature = Opm::getValue(fluid_state.temperature(0));
        if constexpr (withTemperature) {
            composition_state.setTemperature(CompositionEval(state_temperature, temperatureIdx));
        } else {
            composition_state.setTemperature(state_temperature);
        }

        using ParamCache = typename FluidSystem::template ParameterCache<CompositionEval>;
        ParamCache param_cache(eosRegionIdx);
        param_cache.updatePhase(composition_state, phaseIdx);

        LnFugacityCoefficients result;
        ComponentScalarMatrix mole_fraction_derivative;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const CompositionEval ln_fugacity_coefficient = log(FluidSystem::fugacityCoefficient(
                composition_state, param_cache, phaseIdx, compIdx));
            result.value[compIdx] = ln_fugacity_coefficient.value();
            for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                mole_fraction_derivative[compIdx][compJIdx]
                    = ln_fugacity_coefficient.derivative(compJIdx);
            }
            if constexpr (withStateDerivatives) {
                result.pressure_derivative[compIdx]
                    = ln_fugacity_coefficient.derivative(pressureIdx);
            }
            if constexpr (withTemperature) {
                result.temperature_derivative[compIdx]
                    = ln_fugacity_coefficient.derivative(temperatureIdx);
            }
        }

        // Project the mole-fraction derivatives onto the mole numbers.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            Scalar composition_weighted = 0.;
            for (unsigned compKIdx = 0; compKIdx < numComponents; ++compKIdx) {
                composition_weighted += Opm::getValue(fluid_state.moleFraction(phaseIdx, compKIdx))
                    * mole_fraction_derivative[compIdx][compKIdx];
            }
            for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                result.mole_derivative[compIdx][compJIdx]
                    = mole_fraction_derivative[compIdx][compJIdx] - composition_weighted;
            }
        }
        Scalar asymmetry = 0.;
        Scalar largest = 0.;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            largest = std::max(largest, std::abs(result.mole_derivative[compIdx][compIdx]));
            for (unsigned compJIdx = compIdx + 1; compJIdx < numComponents; ++compJIdx) {
                const Scalar upper = result.mole_derivative[compIdx][compJIdx];
                const Scalar lower = result.mole_derivative[compJIdx][compIdx];
                asymmetry = std::max(asymmetry, std::abs(upper - lower));
                largest = std::max({largest, std::abs(upper), std::abs(lower)});
                const Scalar symmetric = 0.5 * (upper + lower);
                result.mole_derivative[compIdx][compJIdx] = symmetric;
                result.mole_derivative[compJIdx][compIdx] = symmetric;
            }
        }
        result.relative_asymmetry = asymmetry / (1. + largest);
        return result;
    }

    //! Limit on the accepted steps of michelsenNewtonComposition_().
    static constexpr int michelsenMaxIterations = 50;
    //! Trial points per line search, at step fractions 1, 1/2, ..., 1/32.
    static constexpr int michelsenMaxTrials = 6;
    //! Substitution steps in a row, taken where \f$B\f$ is not positive
    //! definite or the Newton direction has no acceptable step, before
    //! michelsenNewtonComposition_() gives up.
    static constexpr int michelsenMaxSubstitutionSteps = 10;
    //! Rise in the reduced Gibbs energy, relative to \f$1 + |G|\f$, that a
    //! trial point may show and still be accepted. Near the solution the
    //! decrease of a full step, about \f$\|e\|^2\f$, is below the round-off
    //! in \f$G\f$.
    static constexpr Scalar michelsenGibbsAllowance = 1e-12;

    //! The linear system of one iteration of michelsenNewtonComposition_().
    struct MichelsenSystem
    {
        //! \f$e_i = \ln f_i^V - \ln f_i^L\f$.
        ComponentScalarVector residual;
        //! The symmetric matrix \f$B\f$ of the Jacobian \f$J = B A^{-1}\f$.
        ComponentScalarMatrix matrix;
        //! \f$a_i = z_i / (x_i y_i)\f$, so that \f$A = \mathrm{diag}(a) - \mathbf 1 \mathbf 1^T\f$.
        ComponentScalarVector diagonal;
        //! Whether a component is in the feed; the others keep \f$K_i = 1\f$.
        std::array<bool, numComponents> active;
        //! The reduced Gibbs energy of the split, \f$G / RT\f$ per mole of feed.
        Scalar gibbs_energy;
    };

    /*!
     * \brief The residual and the matrices of Michelsen's Newton method at
     *        the phase compositions in \p fluid_state.
     *
     * With the feed split into \f$L\f$ moles of liquid and \f$V = 1 - L\f$
     * moles of vapour, the residual is the difference of the logarithmic
     * fugacities, each phase at its own pressure,
     *
     * \f[ e_i = \ln \frac{y_i \phi_i^V p^V}{x_i \phi_i^L p^L}, \f]
     *
     * and its Jacobian in \f$\ln K\f$ is \f$J = B A^{-1}\f$ with
     *
     * \f[ B_{ij} = \frac{z_i}{x_i y_i} \delta_{ij} - 1
     *     + L \hat\Phi^V_{ij} + V \hat\Phi^L_{ij}, \qquad
     *     A_{ij} = \frac{z_i}{x_i y_i} \delta_{ij} - 1, \f]
     *
     * where \f$\hat\Phi\f$ are the derivatives of lnFugacityCoefficients_()
     * for one mole of phase. Whitson and Brulé (2000, Eq. 4.57) write the last
     * term as \f$\frac{n_V n_L}{n_V + n_L}\f$ times the derivatives in the
     * actual phase mole numbers, \f$\hat\Phi^V / V\f$ and \f$\hat\Phi^L / L\f$.
     * \f$B\f$ is \f$L V\f$ times the Hessian of the Gibbs energy in the liquid
     * mole numbers, and so symmetric. The fixed pressure ratio does not enter
     * \f$J\f$.
     *
     * A component absent from the feed has \f$x_i = y_i = 0\f$; it gets
     * \f$e_i = 0\f$, a unit row and column in \f$B\f$, and \f$a_i = 1\f$, so
     * that the system keeps its size and the step leaves it alone.
     *
     * The reduced Gibbs energy, relative to the pure components at the
     * liquid pressure,
     *
     * \f[ \frac{G}{RT} = \sum_i \left[ L x_i \ln(x_i \phi_i^L)
     *     + V y_i \ln\frac{y_i \phi_i^V p^V}{p^L} \right], \f]
     *
     * has the gradient \f$-e\f$ in the liquid mole numbers. The reference
     * keeps it of order one, so its round-off stays small.
     *
     * \pre The compositions in \p fluid_state are those computeLiquidVapor_()
     *      gives for \p L, at an interior Rachford-Rice root.
     */
    template <class FlashFluidState, class ComponentVector>
    static MichelsenSystem assembleMichelsen_(const Scalar L,
                                              const FlashFluidState& fluid_state,
                                              const ComponentVector& z,
                                              const unsigned eosRegionIdx)
    {
        const auto liquid = lnFugacityCoefficients_(fluid_state, oilPhaseIdx, eosRegionIdx);
        const auto vapour = lnFugacityCoefficients_(fluid_state, gasPhaseIdx, eosRegionIdx);
        const Scalar ln_pressure_ratio
            = std::log(Opm::getValue(fluid_state.pressure(gasPhaseIdx))
                       / Opm::getValue(fluid_state.pressure(oilPhaseIdx)));

        MichelsenSystem system;
        michelsenMatrix_(L, fluid_state, z, liquid, vapour, system);
        system.gibbs_energy = 0.;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!system.active[compIdx]) {
                system.residual[compIdx] = 0.;
                continue;
            }
            const Scalar x = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            const Scalar y = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            const Scalar ln_liquid_fugacity = std::log(x) + liquid.value[compIdx];
            const Scalar ln_vapour_fugacity
                = std::log(y) + vapour.value[compIdx] + ln_pressure_ratio;
            system.residual[compIdx] = ln_vapour_fugacity - ln_liquid_fugacity;
            system.gibbs_energy
                += L * x * ln_liquid_fugacity + (1 - L) * y * ln_vapour_fugacity;
        }
        return system;
    }

    /*!
     * \brief The symmetric matrix \f$B\f$ of assembleMichelsen_(), with its
     *        diagonal part \f$a_i = z_i / (x_i y_i)\f$ and the components in
     *        the feed, from the \f$\ln \phi\f$ derivatives of both phases.
     *
     * Michelsen's iteration and the derivatives of its converged split
     * (michelsenSensitivities_()) build \f$B\f$ here. A component absent from
     * the feed gets a unit row and column.
     */
    template <class FlashFluidState, class ComponentVector>
    static void michelsenMatrix_(const Scalar L,
                                 const FlashFluidState& fluid_state,
                                 const ComponentVector& z,
                                 const LnFugacityCoefficients& liquid,
                                 const LnFugacityCoefficients& vapour,
                                 MichelsenSystem& system)
    {
        system.matrix = 0.;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            system.active[compIdx] = Opm::getValue(z[compIdx]) > 0.;
            if (!system.active[compIdx]) {
                system.diagonal[compIdx] = 1.;
                continue;
            }
            const Scalar x = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            const Scalar y = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            system.diagonal[compIdx] = Opm::getValue(z[compIdx]) / (x * y);
        }
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!system.active[compIdx]) {
                system.matrix[compIdx][compIdx] = 1.;
                continue;
            }
            for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                if (!system.active[compJIdx]) {
                    continue;
                }
                system.matrix[compIdx][compJIdx] = -1.
                    + L * vapour.mole_derivative[compIdx][compJIdx]
                    + (1 - L) * liquid.mole_derivative[compIdx][compJIdx];
            }
            system.matrix[compIdx][compIdx] += system.diagonal[compIdx];
        }
    }

    //! An iterate of michelsenNewtonComposition_(): the liquid fraction and
    //! the system at it.
    struct MichelsenPoint
    {
        Scalar L;
        MichelsenSystem system;
    };

    /*!
     * \brief The split of \p K and the system of Michelsen's method there,
     *        with the phase compositions written to \p fluid_state.
     *
     * \return Nothing, with the reason in \p rejection, when \p K has no
     *         interior Rachford-Rice root, the phases coincide, or the
     *         equation of state or the residual is not finite there.
     */
    template <class FlashFluidState, class ComponentVector>
    static std::optional<MichelsenPoint> evaluateMichelsen_(const ComponentVector& K,
                                                            FlashFluidState& fluid_state,
                                                            const ComponentVector& z,
                                                            const unsigned eosRegionIdx,
                                                            std::string& rejection)
    {
        try {
            ComponentVector ratios = K;
            const Scalar L = Opm::getValue(RachfordRice::solve(ratios, z, 0));
            if (!(L > 0. && L < 1.)) {
                rejection = fmt::format("no interior Rachford-Rice root (L = {})", L);
                return std::nullopt;
            }
            typename FlashFluidState::ValueType composition_L = L;
            computeLiquidVapor_(fluid_state, composition_L, ratios, z);
            if (phasesCoincide_(fluid_state)) {
                rejection = "the phases coincide";
                return std::nullopt;
            }
            auto system = assembleMichelsen_(L, fluid_state, z, eosRegionIdx);
            if (!std::isfinite(system.residual.two_norm())
                || !std::isfinite(system.gibbs_energy)) {
                rejection = "the residual or the Gibbs energy is not finite";
                return std::nullopt;
            }
            return MichelsenPoint{L, system};
        }
        catch (const NumericalProblem& error) {
            rejection = error.what();
            return std::nullopt;
        }
    }

    /*!
     * \brief Michelsen's Newton method for the two-phase compositions, in the
     *        logarithms of the equilibrium ratios.
     *
     * Following Michelsen (1982) as given by Whitson and Brulé (2000,
     * Eqs. 4.52-4.60), each iterate solves the Rachford-Rice equation for
     * \f$L\f$ at the current \f$K\f$, computes the phase compositions, and
     * assembles \f$e\f$, \f$B\f$ and the reduced Gibbs energy \f$G\f$ with
     * assembleMichelsen_(). It stops when \f$\|e\|_2\f$ is below \p tolerance.
     * Otherwise the Newton step \f$J \beta = -e\f$ with \f$J = B A^{-1}\f$ is
     *
     * \f[ \beta = \Delta \ln K = -A B^{-1} e, \f]
     *
     * with \f$B^{-1} e\f$ from an \f$L D L^T\f$ factorisation, and \f$A\f$
     * applied as \f$(A w)_i = a_i w_i - \sum_j w_j\f$, so it is never inverted.
     *
     * The precautions that Whitson and Brulé call for near phase boundaries:
     * - \f$B\f$ is \f$L V\f$ times the Hessian of \f$G\f$ in the liquid mole
     *   numbers, so the Newton step lowers \f$G\f$ where \f$B\f$ is positive
     *   definite. A line search tries the step fractions 1, 1/2, ..., 1/32 and
     *   accepts the first trial point with an interior Rachford-Rice root,
     *   distinct phases and a \f$G\f$ that has not risen by more than
     *   michelsenGibbsAllowance. Steps that overshoot the two-phase region,
     *   as near a phase boundary, are shortened.
     * - Where \f$B\f$ is not positive definite, as near the trivial solution,
     *   or no step fraction along the Newton direction is acceptable, the
     *   method takes the substitution step \f$\beta = -e\f$ through the same
     *   line search. With \f$A\f$ positive definite inside the two-phase
     *   region, that step also lowers \f$G\f$.
     *
     * It throws when the start has no interior root or coincident phases,
     * after michelsenMaxSubstitutionSteps substitution steps in a row, when
     * neither direction has an acceptable trial point, and after
     * michelsenMaxIterations steps. The caller's \p K and \p L change only on convergence, so a
     * fallback can restart from them.
     *
     * \return The number of accepted steps.
     * \throws NumericalProblem when the method fails.
     */
    template <class FlashFluidState, class ComponentVector>
    static int michelsenNewtonComposition_(ComponentVector& K,
                                           typename FlashFluidState::ValueType& L,
                                           FlashFluidState& fluid_state,
                                           const ComponentVector& z,
                                           const Scalar tolerance,
                                           const unsigned eosRegionIdx,
                                           const int verbosity)
    {
        ComponentVector current_K = K;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(Opm::getValue(z[compIdx]) > 0.)) {
                current_K[compIdx] = 1.;
            }
        }
        std::string rejection;
        auto current = evaluateMichelsen_(current_K, fluid_state, z, eosRegionIdx, rejection);
        if (!current) {
            OPM_THROW_NOLOG(NumericalProblem,
                            fmt::format("Michelsen's Newton method cannot start: {}", rejection));
        }
        const bool log_iterations = verbosity == 2 || verbosity == 4;
        if (log_iterations) {
            OpmLog::debug(fmt::format("{:>10}{:>16}{:>16}{:>18}{:>16}{:>10}{:>6}",
                                      "Iteration", "Norm2(step)", "Norm2(Residual)",
                                      "G", "L", "alpha", "type"));
        }

        int substitution_steps = 0;
        int rejected_trials = 0;
        Scalar step_norm = 0.;
        Scalar alpha = 0.;
        char step_type = '-';
        for (int iteration = 0; iteration <= michelsenMaxIterations; ++iteration) {
            const Scalar residual_norm = current->system.residual.two_norm();
            const Scalar gibbs_energy = current->system.gibbs_energy;
            if (log_iterations) {
                OpmLog::debug(fmt::format("{:>10}{:>16.6e}{:>16.6e}{:>18.10e}{:>16.10g}{:>10.4g}{:>6}",
                                          iteration, step_norm, residual_norm,
                                          gibbs_energy, current->L, alpha, step_type));
            }
            if (residual_norm < tolerance) {
                if (!phaseCompositionsArePhysical_(fluid_state)) {
                    OPM_THROW_NOLOG(NumericalProblem,
                                    fmt::format("Michelsen's Newton method converged to a "
                                                "non-physical composition with L = {}",
                                                current->L));
                }
                K = current_K;
                L = current->L;
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    fluid_state.setKvalue(compIdx, K[compIdx]);
                }
                fluid_state.setLvalue(L);
                if (verbosity >= 1) {
                    OpmLog::debug(fmt::format("Michelsen's Newton method converged in {} steps "
                                              "with {} rejected trial points",
                                              iteration, rejected_trials));
                }
                return iteration;
            }
            if (iteration == michelsenMaxIterations) {
                break;
            }

            // Line search on the reduced Gibbs energy along a direction in ln K.
            const Scalar allowance = michelsenGibbsAllowance * (1 + std::abs(gibbs_energy));
            std::optional<MichelsenPoint> trial;
            ComponentVector trial_K = current_K;
            ComponentScalarVector direction(0.);
            const auto line_search = [&](const ComponentScalarVector& search_direction) {
                alpha = 1.;
                for (int trialIdx = 0; trialIdx < michelsenMaxTrials; ++trialIdx) {
                    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                        trial_K[compIdx]
                            = current_K[compIdx] * std::exp(alpha * search_direction[compIdx]);
                    }
                    trial = evaluateMichelsen_(trial_K, fluid_state, z, eosRegionIdx, rejection);
                    if (trial && trial->system.gibbs_energy <= gibbs_energy + allowance) {
                        return true;
                    }
                    if (trial) {
                        rejection = fmt::format("the Gibbs energy rose from {} to {}",
                                                gibbs_energy, trial->system.gibbs_energy);
                        trial.reset();
                    }
                    ++rejected_trials;
                    if (verbosity >= 3) {
                        OpmLog::debug(fmt::format("Michelsen trial point at alpha = {} "
                                                  "rejected: {}",
                                                  alpha, rejection));
                    }
                    alpha /= 2;
                }
                return false;
            };
            const auto take_substitution_step = [&]() {
                if (++substitution_steps > michelsenMaxSubstitutionSteps) {
                    OPM_THROW_NOLOG(NumericalProblem,
                                    fmt::format("Michelsen's Newton method needed more than {} "
                                                "substitution steps in a row, at iteration {} "
                                                "with L = {}",
                                                michelsenMaxSubstitutionSteps,
                                                iteration,
                                                current->L));
                }
                step_type = 'S';
                direction = current->system.residual;
                direction *= -1.;
                return line_search(direction);
            };

            // The Newton direction where B is positive definite. Where it is
            // not, or where no step fraction along it is acceptable, the
            // substitution direction, which lowers G as well.
            const auto& system = current->system;
            ComponentScalarVector solution;
            bool accepted = false;
            if (LDLSolve(system.matrix, solution, system.residual)) {
                Scalar solution_sum = 0.;
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    if (system.active[compIdx]) {
                        solution_sum += solution[compIdx];
                    }
                }
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    if (system.active[compIdx]) {
                        direction[compIdx]
                            = -(system.diagonal[compIdx] * solution[compIdx] - solution_sum);
                    }
                }
                step_type = 'N';
                accepted = line_search(direction);
                if (accepted) {
                    substitution_steps = 0;
                }
            }
            if (!accepted) {
                accepted = take_substitution_step();
            }
            if (!accepted) {
                OPM_THROW_NOLOG(NumericalProblem,
                                fmt::format("Michelsen's Newton method found no acceptable "
                                            "trial point at iteration {}: {}",
                                            iteration,
                                            rejection));
            }
            step_norm = alpha * direction.two_norm();
            current_K = trial_K;
            current = std::move(trial);
        }
        OPM_THROW_NOLOG(NumericalProblem,
                        fmt::format("Michelsen's Newton method did not converge within {} "
                                    "iterations",
                                    michelsenMaxIterations));
    }

    /*!
     * \brief Newton's method for the two-phase compositions.
     *
     * The unknowns are \f$(\mathbf x, \mathbf y, L)\f$ and the residuals,
     * assembled by assembleNewton_(), are the component balances, equal
     * fugacities and the closure
     *
     * \f[ z_i - L x_i - (1 - L) y_i = 0, \qquad
     *     f_i^{L} - f_i^{V} = 0, \qquad
     *     \sum_i x_i - \sum_i y_i = 0. \f]
     *
     * The Jacobian comes from automatic differentiation of the residuals in
     * the unknowns. The convergence test follows its assembly, so the
     * Jacobian returned belongs to the converged state.
     *
     * \throws NumericalProblem when Newton does not converge.
     */
    template <class FlashFluidState, class ComponentVector>
    static auto newtonComposition_(ComponentVector& K,
                                   typename FlashFluidState::ValueType& L,
                                   FlashFluidState& fluid_state,
                                   const ComponentVector& z,
                                   const Scalar tolerance,
                                   const unsigned eosRegionIdx,
                                   int verbosity) -> NewtonJacobian
    {
        constexpr std::size_t num_equations = numMisciblePhases * numMiscibleComponents + 1;
        constexpr std::size_t num_unknowns = numMisciblePhases * numMiscibleComponents + 1;
        using NewtonVector = Dune::FieldVector<Scalar, num_equations>;
        using NewtonMatrix = Dune::FieldMatrix<Scalar, num_equations, num_unknowns>;

        NewtonVector newton_step(0.);
        NewtonVector residual(0.);
        NewtonMatrix jacobian(0.);

        // Compute x and y from K, L and Z
        computeLiquidVapor_(fluid_state, L, K, z);

        // Print initial condition
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format(" the current L is {}", Opm::getValue(L)));
            std::vector<Scalar> liquid_composition_values(numComponents);
            std::vector<Scalar> vapour_composition_values(numComponents);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                liquid_composition_values[compIdx]
                    = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
                vapour_composition_values[compIdx]
                    = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            }
            OpmLog::debug(fmt::format("Initial guess: x = [{}], y = [{}], and L = {}",
                                      fmt::join(liquid_composition_values, " "),
                                      fmt::join(vapour_composition_values, " "),
                                      Opm::getValue(L)));
        }

        // Print header
        if (verbosity == 2 || verbosity == 4) {
            OpmLog::debug(fmt::format("{:>10}{:>16}{:>16}", "Iteration", "Norm2(step)", "Norm2(Residual)"));
        }

        // Each flash unknown is an independent automatic-differentiation variable.
        using NewtonEval = DenseAd::Evaluation<Scalar, num_unknowns>;
        std::vector<NewtonEval> liquid_composition(numComponents);
        std::vector<NewtonEval> vapour_composition(numComponents);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            liquid_composition[compIdx]
                = NewtonEval(fluid_state.moleFraction(oilPhaseIdx, compIdx), compIdx);
            const unsigned idx = compIdx + numComponents;
            vapour_composition[compIdx]
                = NewtonEval(fluid_state.moleFraction(gasPhaseIdx, compIdx), idx);
        }
        auto liquid_fraction = NewtonEval(L, num_unknowns - 1);

        // This state carries derivatives with respect to the Newton unknowns.
        CompositionalFluidState<NewtonEval, FluidSystem> newton_state;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            newton_state.setMoleFraction(
                FluidSystem::oilPhaseIdx, compIdx, liquid_composition[compIdx]);
            newton_state.setMoleFraction(
                FluidSystem::gasPhaseIdx, compIdx, vapour_composition[compIdx]);
            newton_state.setKvalue(compIdx,
                                   vapour_composition[compIdx] / liquid_composition[compIdx]);
        }
        newton_state.setLvalue(liquid_fraction);
        newton_state.setPressure(FluidSystem::oilPhaseIdx,
                                 fluid_state.pressure(FluidSystem::oilPhaseIdx));
        newton_state.setPressure(FluidSystem::gasPhaseIdx,
                                 fluid_state.pressure(FluidSystem::gasPhaseIdx));

        // Preserve the caller's saturations, although they do not enter the
        // current flash residual.
        newton_state.setSaturation(FluidSystem::gasPhaseIdx,
                                   fluid_state.saturation(FluidSystem::gasPhaseIdx));
        newton_state.setSaturation(FluidSystem::oilPhaseIdx,
                                   fluid_state.saturation(FluidSystem::oilPhaseIdx));
        newton_state.setTemperature(fluid_state.temperature(0));

        // Reject the degenerate root before assembling its singular Jacobian.
        // The hybrid method can recover by returning to successive substitution.
        if (phasesCoincide_(newton_state)) {
            OPM_THROW_NOLOG(NumericalProblem,
                            " Newton was started from the trivial solution, where the "
                            "composition Jacobian is singular in the liquid fraction");
        }

        using ParamCache = typename FluidSystem::template ParameterCache<NewtonEval>;
        ParamCache paramCache(eosRegionIdx);

        for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
            paramCache.updatePhase(newton_state, phaseIdx);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                NewtonEval fugacity_coefficient
                    = FluidSystem::fugacityCoefficient(newton_state, paramCache, phaseIdx, compIdx);
                newton_state.setFugacityCoefficient(phaseIdx, compIdx, fugacity_coefficient);
            }
        }
        bool converged = false;
        unsigned iteration = 0;
        constexpr unsigned max_iterations = 1000;
        while (iteration < max_iterations) {
            assembleNewton_<CompositionalFluidState<NewtonEval, FluidSystem>,
                            ComponentVector,
                            num_unknowns,
                            num_equations>(newton_state, z, jacobian, residual);
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format(" newton residual is {}", residual.two_norm()));
            }
            converged = residual.two_norm() < tolerance;
            if (converged) {
                break;
            }

            jacobian.solve(newton_step, residual);
            constexpr Scalar damping_factor = 1.0;
            // updating x and y
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                liquid_composition[compIdx] -= newton_step[compIdx] * damping_factor;
                vapour_composition[compIdx]
                    -= newton_step[compIdx + numComponents] * damping_factor;
            }
            liquid_fraction -= newton_step[num_equations - 1] * damping_factor;

            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                newton_state.setMoleFraction(
                    FluidSystem::oilPhaseIdx, compIdx, liquid_composition[compIdx]);
                newton_state.setMoleFraction(
                    FluidSystem::gasPhaseIdx, compIdx, vapour_composition[compIdx]);
                newton_state.setKvalue(compIdx,
                                       vapour_composition[compIdx] / liquid_composition[compIdx]);
            }
            newton_state.setLvalue(liquid_fraction);

            for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
                paramCache.updatePhase(newton_state, phaseIdx);
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    NewtonEval fugacity_coefficient = FluidSystem::fugacityCoefficient(
                        newton_state, paramCache, phaseIdx, compIdx);
                    newton_state.setFugacityCoefficient(phaseIdx, compIdx, fugacity_coefficient);
                }
            }
            ++iteration;
        }
        if (verbosity >= 1) {
            fmt::memory_buffer buf;
            for (unsigned equation_idx = 0; equation_idx < num_equations; ++equation_idx) {
                for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
                    fmt::format_to(
                        std::back_inserter(buf), " {}", jacobian[equation_idx][unknown_idx]);
                }
                fmt::format_to(std::back_inserter(buf), "\n");
            }
            OpmLog::debug(fmt::to_string(buf));
        }
        if (!converged) {
            OPM_THROW_NOLOG(NumericalProblem,
                            fmt::format(" Newton composition update did not converge "
                                        "within {} iterations",
                                        max_iterations));
        }

        // A small equation residual does not enforce composition bounds. A
        // finite L outside [0, 1] remains a valid negative-flash result.
        if (!std::isfinite(Opm::getValue(liquid_fraction))
            || !phaseCompositionsArePhysical_(newton_state)) {
            OPM_THROW_NOLOG(
                NumericalProblem,
                fmt::format(" Newton composition update converged to a non-physical "
                            "composition with L = {}",
                            Opm::getValue(liquid_fraction)));
        }

        // Copy the converged unknowns to the caller and the explicit K/L outputs.
        for (unsigned idx = 0; idx < numComponents; ++idx) {
            const auto liquid_mole_fraction
                = Opm::getValue(newton_state.moleFraction(oilPhaseIdx, idx));
            fluid_state.setMoleFraction(FluidSystem::oilPhaseIdx, idx, liquid_mole_fraction);
            const auto vapour_mole_fraction
                = Opm::getValue(newton_state.moleFraction(gasPhaseIdx, idx));
            fluid_state.setMoleFraction(FluidSystem::gasPhaseIdx, idx, vapour_mole_fraction);
            const auto equilibrium_ratio = Opm::getValue(newton_state.K(idx));
            fluid_state.setKvalue(idx, equilibrium_ratio);
            K[idx] = equilibrium_ratio;
        }
        L = Opm::getValue(liquid_fraction);
        fluid_state.setLvalue(L);
        return {jacobian, jacobianState_(fluid_state)};
    }

    /*!
     * \brief The residual and Jacobian of newtonComposition_() at the current
     *        state, whose values carry derivatives in the unknowns.
     */
    template <typename FlashFluidState,
              typename ComponentVector,
              std::size_t num_unknowns,
              std::size_t num_equations>
    static void assembleNewton_(const FlashFluidState& fluid_state,
                                const ComponentVector& overall_composition,
                                Dune::FieldMatrix<double, num_equations, num_unknowns>& jacobian,
                                Dune::FieldVector<double, num_equations>& residual)
    {
        using Eval = DenseAd::Evaluation<double, num_unknowns>;
        std::vector<Eval> liquid_composition(numComponents);
        std::vector<Eval> vapour_composition(numComponents);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            liquid_composition[compIdx] = fluid_state.moleFraction(oilPhaseIdx, compIdx);
            vapour_composition[compIdx] = fluid_state.moleFraction(gasPhaseIdx, compIdx);
        }
        const Eval& liquid_fraction = fluid_state.L();
        jacobian = 0.;
        residual = 0.;
        // Fugacities are of the order of the pressure, so their rows are
        // scaled by it: an absolute tolerance on raw differences sits at the
        // round-off floor of the EoS at reservoir pressure.
        const double pref = Opm::getValue(fluid_state.pressure(oilPhaseIdx));
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            {
                // z - L*x - (1-L) * y
                const auto component_balance = -overall_composition[compIdx]
                    + liquid_fraction * liquid_composition[compIdx]
                    + (1 - liquid_fraction) * vapour_composition[compIdx];
                residual[compIdx] = Opm::getValue(component_balance);
                for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
                    jacobian[compIdx][unknown_idx] = component_balance.derivative(unknown_idx);
                }
            }

            {
                // (f_liquid - f_vapor) / p = 0
                const auto fugacity_difference = (fluid_state.fugacity(oilPhaseIdx, compIdx)
                    - fluid_state.fugacity(gasPhaseIdx, compIdx)) / pref;
                residual[compIdx + numComponents] = Opm::getValue(fugacity_difference);
                for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
                    jacobian[compIdx + numComponents][unknown_idx]
                        = fugacity_difference.derivative(unknown_idx);
                }
            }
        }
        // sum(x) - sum(y) = 0
        Eval liquid_composition_sum = 0.;
        Eval vapour_composition_sum = 0.;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            liquid_composition_sum += liquid_composition[compIdx];
            vapour_composition_sum += vapour_composition[compIdx];
        }
        const auto composition_closure = liquid_composition_sum - vapour_composition_sum;
        residual[num_equations - 1] = Opm::getValue(composition_closure);
        for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
            jacobian[num_equations - 1][unknown_idx] = composition_closure.derivative(unknown_idx);
        }
    }

    //! The values the composition Jacobian depends on.
    template <class FlashFluidState>
    static JacobianState jacobianState_(const FlashFluidState& fluid_state)
    {
        JacobianState state{};
        for (unsigned compIdx = 0; compIdx < numMiscibleComponents; ++compIdx) {
            state[compIdx] = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            state[compIdx + numMiscibleComponents]
                = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
        }
        // L is the last flash unknown, as in newtonComposition_().
        constexpr std::size_t liquid_fraction_idx = numFlashUnknowns - 1;
        state[liquid_fraction_idx] = Opm::getValue(fluid_state.L());
        state[liquid_fraction_idx + 1] = Opm::getValue(fluid_state.pressure(oilPhaseIdx));
        state[liquid_fraction_idx + 2] = Opm::getValue(fluid_state.pressure(gasPhaseIdx));
        state[liquid_fraction_idx + 3] = Opm::getValue(fluid_state.temperature(0));
        return state;
    }

    /*!
     * \brief The Jacobian of the newtonComposition_() residuals in
     *        \f$\mathbf u = (\mathbf x, \mathbf y, L)\f$ at a scalar state.
     */
    template <typename FlashFluidStateScalar>
    static Dune::FieldMatrix<Scalar, numFlashUnknowns, numFlashUnknowns>
    compositionJacobian_(const FlashFluidStateScalar& fluid_state_scalar,
                         const unsigned eosRegionIdx)
    {
        constexpr std::size_t num_equations = numFlashUnknowns;
        constexpr std::size_t num_flash_unknowns = numFlashUnknowns;
        using UnknownEval = Opm::DenseAd::Evaluation<double, num_flash_unknowns>;
        using ScalarComponentVector = Dune::FieldVector<double, numComponents>;
        using UnknownFluidState = Opm::CompositionalFluidState<UnknownEval, FluidSystem>;

        UnknownFluidState unknown_derivative_state;
        // The overall composition enters the residual but not its Jacobian.
        ScalarComponentVector overall_composition;
        for (unsigned  comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
            overall_composition[comp_idx]
                = Opm::getValue(fluid_state_scalar.moleFraction(comp_idx));
        }
        for (unsigned comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
            const auto liquid_mole_fraction
                = UnknownEval(fluid_state_scalar.moleFraction(oilPhaseIdx, comp_idx), comp_idx);
            unknown_derivative_state.setMoleFraction(oilPhaseIdx, comp_idx, liquid_mole_fraction);
            const unsigned idx = comp_idx + numComponents;
            const auto vapour_mole_fraction
                = UnknownEval(fluid_state_scalar.moleFraction(gasPhaseIdx, comp_idx), idx);
            unknown_derivative_state.setMoleFraction(gasPhaseIdx, comp_idx, vapour_mole_fraction);
            unknown_derivative_state.setKvalue(comp_idx,
                                               vapour_mole_fraction / liquid_mole_fraction);
        }
        const auto liquid_fraction = UnknownEval(fluid_state_scalar.L(), num_flash_unknowns - 1);
        unknown_derivative_state.setLvalue(liquid_fraction);
        unknown_derivative_state.setPressure(oilPhaseIdx, fluid_state_scalar.pressure(oilPhaseIdx));
        unknown_derivative_state.setPressure(gasPhaseIdx, fluid_state_scalar.pressure(gasPhaseIdx));
        unknown_derivative_state.setTemperature(fluid_state_scalar.temperature(0));

        using UnknownParamCache = typename FluidSystem::template ParameterCache<UnknownEval>;
        UnknownParamCache unknown_param_cache(eosRegionIdx);
        for (unsigned phase_idx = 0; phase_idx < numMisciblePhases; ++phase_idx) {
            unknown_param_cache.updatePhase(unknown_derivative_state, phase_idx);
            for (unsigned comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
                UnknownEval fugacity_coefficient = FluidSystem::fugacityCoefficient(
                    unknown_derivative_state, unknown_param_cache, phase_idx, comp_idx);
                unknown_derivative_state.setFugacityCoefficient(
                    phase_idx, comp_idx, fugacity_coefficient);
            }
        }

        using UnknownResidual = Dune::FieldVector<Scalar, num_equations>;
        using UnknownJacobian = Dune::FieldMatrix<Scalar, num_equations, num_flash_unknowns>;
        UnknownResidual unknown_residual;
        UnknownJacobian unknown_jacobian;

        assembleNewton_<UnknownFluidState,
                        ScalarComponentVector,
                        num_flash_unknowns,
                        num_equations>(
            unknown_derivative_state, overall_composition, unknown_jacobian, unknown_residual);
        return unknown_jacobian;
    }

    /*!
     * \brief Gives the converged flash result the derivatives of the caller.
     *
     * The flash is solved on scalars; the compositions it returns are then
     * functions of the caller's variables through the equations they
     * satisfy. Single-phase results need no work, as \f$x = y = z\f$.
     */
    template <typename FlashFluidStateScalar, typename FluidState>
    static void updateDerivatives_(const FlashFluidStateScalar& fluid_state_scalar,
                                   FluidState& fluid_state,
                                   const unsigned eosRegionIdx,
                                   bool is_single_phase,
                                   const std::optional<NewtonJacobian>& newton_jacobian)
    {
        if (!is_single_phase) {
            updateDerivativesTwoPhase_(fluid_state_scalar, fluid_state, eosRegionIdx,
                                       newton_jacobian);
        } else {
            updateDerivativesSinglePhase_(fluid_state_scalar, fluid_state);
        }
    }

    //! The state variables of the derivative pass: the oil and gas pressures,
    //! the temperature of a thermal flash, then the overall composition.
    static constexpr unsigned oilPressureVarIdx = 0;
    static constexpr unsigned gasPressureVarIdx = 1;
    static constexpr unsigned temperatureVarIdx = 2;
    static constexpr unsigned compositionVarOffset = temperatureVarIdx + (isThermal ? 1 : 0);
    static constexpr std::size_t numStateVariables = compositionVarOffset + numComponents;
    //! \f$\partial \mathbf u / \partial \mathbf s\f$ of a two-phase result, with
    //! the rows \f$\mathbf u = (\mathbf x, \mathbf y, L)\f$ and the columns
    //! \f$\mathbf s = (p_o, p_g, [T,] \mathbf z)\f$.
    using Sensitivities = Dune::FieldMatrix<Scalar, numFlashUnknowns, numStateVariables>;

    /*!
     * \brief Derivatives of a two-phase result by the implicit function theorem.
     *
     * The sensitivities \f$\partial \mathbf u / \partial \mathbf s\f$ of the
     * converged split come from
     * - currentSensitivities_() when a Newton solve converged at exactly this
     *   state, so that its Jacobian is reused;
     * - otherwise michelsenSensitivities_(), and currentSensitivities_() where
     *   that gives nothing: for a matrix \f$B\f$ that is not positive
     *   definite, or a clamped fugacity coefficient.
     *
     * The chain rule through the caller's derivatives of \f$\mathbf s\f$ then
     * gives those of \f$\mathbf u\f$. Each phase is at its own pressure, and
     * the two pressures are separate state variables: a capillary pressure
     * makes their values differ, and their derivatives need not agree.
     */
    template <typename FlashFluidStateScalar, typename FluidState>
    static void updateDerivativesTwoPhase_(const FlashFluidStateScalar& fluid_state_scalar,
                                           FluidState& fluid_state,
                                           const unsigned eosRegionIdx,
                                           const std::optional<NewtonJacobian>& newton_jacobian)
    {
        Dune::FieldVector<Scalar, numComponents> z;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            z[compIdx] = Opm::getValue(fluid_state.moleFraction(compIdx));
        }
        const bool reuse_newton_jacobian
            = newton_jacobian && newton_jacobian->state == jacobianState_(fluid_state_scalar);
        std::optional<Sensitivities> sensitivities;
        if (!reuse_newton_jacobian) {
            sensitivities = michelsenSensitivities_(fluid_state_scalar, z, eosRegionIdx);
        }
        if (!sensitivities) {
            sensitivities
                = currentSensitivities_(fluid_state_scalar, z, eosRegionIdx, newton_jacobian);
        }
        transferSensitivities_(fluid_state_scalar, *sensitivities, fluid_state);
    }

    /*!
     * \brief The sensitivities of a two-phase result from the residuals of
     *        newtonComposition_().
     *
     * With the flash residuals \f$F(\mathbf u, \mathbf s) = 0\f$ in the
     * unknowns \f$\mathbf u = (\mathbf x, \mathbf y, L)\f$ and the state
     * variables \f$\mathbf s = (p_o, p_g, [T,] \mathbf z)\f$,
     *
     * \f[ \frac{\partial \mathbf u}{\partial \mathbf s}
     *   = - \left( \frac{\partial F}{\partial \mathbf u} \right)^{-1}
     *       \frac{\partial F}{\partial \mathbf s}. \f]
     *
     * A Newton solve that converged at exactly this state already assembled
     * \f$\partial F / \partial \mathbf u\f$; otherwise compositionJacobian_()
     * does.
     */
    template <typename FlashFluidStateScalar>
    static Sensitivities currentSensitivities_(const FlashFluidStateScalar& fluid_state_scalar,
                                               const Dune::FieldVector<Scalar, numComponents>& z,
                                               const unsigned eosRegionIdx,
                                               const std::optional<NewtonJacobian>& newton_jacobian)
    {
        constexpr std::size_t num_equations = numMisciblePhases * numMiscibleComponents + 1;
        using StateEval = Opm::DenseAd::Evaluation<double, numStateVariables>;
        using StateComponentVector = Dune::FieldVector<StateEval, numComponents>;
        using StateFluidState = Opm::CompositionalFluidState<StateEval, FluidSystem>;

        // Evaluate F with s = (p_o, p_g, [T], z) as independent AD variables while
        // holding the converged flash unknowns u = (x, y, L) fixed.
        StateFluidState state_derivative_state;
        StateComponentVector state_composition;
        state_derivative_state.setPressure(
            FluidSystem::oilPhaseIdx,
            StateEval(fluid_state_scalar.pressure(FluidSystem::oilPhaseIdx), oilPressureVarIdx));
        state_derivative_state.setPressure(
            FluidSystem::gasPhaseIdx,
            StateEval(fluid_state_scalar.pressure(FluidSystem::gasPhaseIdx), gasPressureVarIdx));

        if constexpr (isThermal) {
            // set the temperature with derivatives
            const StateEval state_temperature
                = StateEval(fluid_state_scalar.temperature(0), temperatureVarIdx);
            state_derivative_state.setTemperature(state_temperature);
        } else {
            // set the temperature as a scalar
            state_derivative_state.setTemperature(Opm::getValue(fluid_state_scalar.temperature(0)));
        }

        for (unsigned idx = 0; idx < numComponents; ++idx) {
            state_composition[idx] = StateEval(z[idx], idx + compositionVarOffset);
        }
        // The converged flash unknowns are constants in this derivative pass.
        for (unsigned idx = 0; idx < numComponents; ++idx) {
            const auto liquid_mole_fraction = fluid_state_scalar.moleFraction(oilPhaseIdx, idx);
            state_derivative_state.setMoleFraction(
                FluidSystem::oilPhaseIdx, idx, liquid_mole_fraction);
            const auto vapour_mole_fraction = fluid_state_scalar.moleFraction(gasPhaseIdx, idx);
            state_derivative_state.setMoleFraction(
                FluidSystem::gasPhaseIdx, idx, vapour_mole_fraction);
            const auto equilibrium_ratio = fluid_state_scalar.K(idx);
            state_derivative_state.setKvalue(idx, equilibrium_ratio);
        }
        state_derivative_state.setLvalue(fluid_state_scalar.L());
        // Saturations do not enter the flash residual and remain unset here.
        using StateParamCache = typename FluidSystem::template ParameterCache<StateEval>;
        StateParamCache state_param_cache(eosRegionIdx);
        for (unsigned phase_idx = 0; phase_idx < numMisciblePhases; ++phase_idx) {
            state_param_cache.updatePhase(state_derivative_state, phase_idx);
            for (unsigned comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
                StateEval fugacity_coefficient = FluidSystem::fugacityCoefficient(
                    state_derivative_state, state_param_cache, phase_idx, comp_idx);
                state_derivative_state.setFugacityCoefficient(
                    phase_idx, comp_idx, fugacity_coefficient);
            }
        }

        using StateResidual = Dune::FieldVector<Scalar, num_equations>;
        Sensitivities state_jacobian;
        StateResidual state_residual;

        // This gives the state-variable Jacobian dF/ds.
        assembleNewton_<StateFluidState, StateComponentVector, numStateVariables, num_equations>(
            state_derivative_state, state_composition, state_jacobian, state_residual);

        // dF/du, from the Newton solve if it converged at exactly this state.
        using UnknownJacobian = Dune::FieldMatrix<Scalar, num_equations, numFlashUnknowns>;
        UnknownJacobian unknown_jacobian
            = (newton_jacobian && newton_jacobian->state == jacobianState_(fluid_state_scalar))
            ? newton_jacobian->jacobian
            : compositionJacobian_(fluid_state_scalar, eosRegionIdx);

        // DUNE 2.6 cannot solve directly with a matrix right-hand side, so form
        // the inverse explicitly before multiplying the state Jacobian.
        unknown_jacobian.invert();
        state_jacobian.template leftmultiply<UnknownJacobian>(unknown_jacobian);
        // du/ds = -(dF/du)^-1 dF/ds.
        state_jacobian *= -1.;
        return state_jacobian;
    }

    //! The relative asymmetry of \f$\hat\Phi\f$ (lnFugacityCoefficients_())
    //! above which michelsenSensitivities_() leaves the derivatives to
    //! currentSensitivities_().
    static constexpr Scalar michelsenSymmetryTolerance = 1e-8;

    /*!
     * \brief The sensitivities of a two-phase result from Michelsen's
     *        equations, or nothing where \f$B\f$ is not positive definite or
     *        \f$\hat\Phi\f$ is not symmetric.
     *
     * With the liquid mole numbers \f$\mathbf n_L\f$ as unknowns,
     * \f$\mathbf n_V = \mathbf z - \mathbf n_L\f$, and the residual
     * \f$e_i = \ln f_i^V(\mathbf n_V; p_g, T) - \ln f_i^L(\mathbf n_L; p_o, T)\f$
     * of assembleMichelsen_(), \f$\partial e / \partial \mathbf n_L = -B / (V L)\f$.
     * So
     *
     * \f[ \frac{\partial \mathbf n_L}{\partial \mathbf s} = B^{-1} R, \qquad
     *     R = V L \frac{\partial e}{\partial \mathbf s}, \f]
     *
     * which takes one \f$L D L^T\f$ factorisation of the \f$N \times N\f$
     * matrix \f$B\f$, and \f$\ln \phi\f$ with its derivatives in each phase's
     * own composition and pressure (and the temperature). The columns of
     * \f$R\f$, for a component \f$i\f$ in the feed, are
     * - \f$p_o\f$: \f$-V L (\partial \ln \phi_i^L / \partial p + 1 / p_o)\f$;
     * - \f$p_g\f$: \f$V L (\partial \ln \phi_i^V / \partial p + 1 / p_g)\f$;
     * - \f$T\f$: \f$V L (\partial \ln \phi_i^V / \partial T - \partial \ln \phi_i^L / \partial T)\f$;
     * - \f$z_j\f$: \f$L (\delta_{ij} / y_i - 1 + \hat\Phi^V_{ij})\f$.
     *
     * Then \f$dL = \sum_i dn_{L,i}\f$, \f$dx_i = (dn_{L,i} - x_i\, dL) / L\f$ and
     * \f$dy_i = (dz_i - dn_{L,i} - y_i (\sum_j dz_j - dL)) / V\f$.
     *
     * A component absent from the feed splits, in a trace amount, by
     * \f$K_i = \phi_i^L p_o / (\phi_i^V p_g)\f$, so
     * \f$\partial n_{L,i} / \partial z_i = L / (L + V K_i)\f$; it enters the
     * rows of the other components through \f$B\f$, and is eliminated from them.
     *
     * Along \f$\sum_j dz_j = 0\f$ these are the derivatives of
     * currentSensitivities_(), up to the flash tolerance; off it they differ,
     * as here \f$\sum_i x_i = 1\f$ is kept. Callers vary \f$\mathbf z\f$ on the
     * simplex.
     *
     * The symmetric \f$B\f$ needs \f$\hat\Phi\f$ to be the Hessian of a Gibbs
     * energy. Where CubicEOS clamps a fugacity coefficient, as for a heavy
     * component in a cold liquid, the flash solves the clamped equations, whose
     * derivatives only currentSensitivities_() reproduces.
     */
    template <typename FlashFluidStateScalar>
    static std::optional<Sensitivities>
    michelsenSensitivities_(const FlashFluidStateScalar& fluid_state_scalar,
                            const Dune::FieldVector<Scalar, numComponents>& z,
                            const unsigned eosRegionIdx)
    {
        const auto liquid
            = lnFugacityCoefficients_<true>(fluid_state_scalar, oilPhaseIdx, eosRegionIdx);
        const auto vapour
            = lnFugacityCoefficients_<true>(fluid_state_scalar, gasPhaseIdx, eosRegionIdx);
        // Symmetrising a clamped phase's derivatives would change them by up to
        // half their asymmetry.
        if (std::max(liquid.relative_asymmetry, vapour.relative_asymmetry)
            > michelsenSymmetryTolerance) {
            return std::nullopt;
        }
        const Scalar L = Opm::getValue(fluid_state_scalar.L());
        const Scalar V = 1 - L;
        const Scalar oil_pressure = Opm::getValue(fluid_state_scalar.pressure(oilPhaseIdx));
        const Scalar gas_pressure = Opm::getValue(fluid_state_scalar.pressure(gasPhaseIdx));
        std::array<Scalar, numComponents> x;
        std::array<Scalar, numComponents> y;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            x[compIdx] = Opm::getValue(fluid_state_scalar.moleFraction(oilPhaseIdx, compIdx));
            y[compIdx] = Opm::getValue(fluid_state_scalar.moleFraction(gasPhaseIdx, compIdx));
        }

        MichelsenSystem system;
        michelsenMatrix_(L, fluid_state_scalar, z, liquid, vapour, system);

        using StateMatrix = Dune::FieldMatrix<Scalar, numComponents, numStateVariables>;
        StateMatrix rhs(0.);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!system.active[compIdx]) {
                continue;
            }
            auto& row = rhs[compIdx];
            row[oilPressureVarIdx]
                = -V * L * (liquid.pressure_derivative[compIdx] + 1 / oil_pressure);
            row[gasPressureVarIdx]
                = V * L * (vapour.pressure_derivative[compIdx] + 1 / gas_pressure);
            if constexpr (isThermal) {
                row[temperatureVarIdx] = V * L
                    * (vapour.temperature_derivative[compIdx]
                       - liquid.temperature_derivative[compIdx]);
            }
            for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                row[compositionVarOffset + compJIdx]
                    = L * (-1. + vapour.mole_derivative[compIdx][compJIdx]);
            }
            row[compositionVarOffset + compIdx] += L / y[compIdx];
        }
        // An absent component's own row is known; eliminate it from the others,
        // where B has the entries the unit row and column of michelsenMatrix_()
        // leave out.
        for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
            if (system.active[compJIdx]) {
                continue;
            }
            const Scalar equilibrium_ratio
                = std::exp(liquid.value[compJIdx] - vapour.value[compJIdx]) * oil_pressure
                / gas_pressure;
            const Scalar liquid_share = L / (L + V * equilibrium_ratio);
            rhs[compJIdx][compositionVarOffset + compJIdx] = liquid_share;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (!system.active[compIdx]) {
                    continue;
                }
                const Scalar coupling = -1. + L * vapour.mole_derivative[compIdx][compJIdx]
                    + V * liquid.mole_derivative[compIdx][compJIdx];
                rhs[compIdx][compositionVarOffset + compJIdx] -= coupling * liquid_share;
            }
        }

        StateMatrix liquid_moles;
        if (!LDLSolve(system.matrix, liquid_moles, rhs)) {
            return std::nullopt;
        }

        Sensitivities sensitivities;
        constexpr unsigned liquid_fraction_row = 2 * numComponents;
        for (unsigned varIdx = 0; varIdx < numStateVariables; ++varIdx) {
            const bool is_composition = varIdx >= compositionVarOffset;
            Scalar dL = 0.;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                dL += liquid_moles[compIdx][varIdx];
            }
            sensitivities[liquid_fraction_row][varIdx] = dL;
            // The feed grows by one mole in the direction of a composition variable.
            const Scalar d_feed = is_composition ? 1. : 0.;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar dz = varIdx == compositionVarOffset + compIdx ? 1. : 0.;
                const Scalar dn = liquid_moles[compIdx][varIdx];
                sensitivities[compIdx][varIdx] = (dn - x[compIdx] * dL) / L;
                sensitivities[numComponents + compIdx][varIdx]
                    = (dz - dn - y[compIdx] * (d_feed - dL)) / V;
            }
        }
        return sensitivities;
    }

    /*!
     * \brief Sets \f$\mathbf x\f$, \f$\mathbf y\f$ and \f$L\f$ of the caller's
     *        state, with the derivatives that \p sensitivities and the caller's
     *        derivatives of \f$\mathbf s\f$ give by the chain rule.
     */
    template <typename FlashFluidStateScalar, typename FluidState>
    static void transferSensitivities_(const FlashFluidStateScalar& fluid_state_scalar,
                                       const Sensitivities& sensitivities,
                                       FluidState& fluid_state)
    {
        using InputEval = typename FluidState::ValueType;
        const auto& oil_pressure = fluid_state.pressure(FluidSystem::oilPhaseIdx);
        const auto& gas_pressure = fluid_state.pressure(FluidSystem::gasPhaseIdx);
        // at the moment, the temperature is the same for both phases
        // input_temperature is not used for non-thermal case
        [[maybe_unused]] const auto& input_temperature = fluid_state.temperature(0);
        std::array<InputEval, numComponents> z;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            z[compIdx] = fluid_state.moleFraction(compIdx);
        }
        const auto with_derivatives = [&](const Scalar value, const unsigned unknown_idx) {
            const auto& sensitivity = sensitivities[unknown_idx];
            InputEval result = value;
            for (unsigned idx = 0; idx < InputEval::numVars; ++idx) {
                double derivative = sensitivity[oilPressureVarIdx] * oil_pressure.derivative(idx)
                    + sensitivity[gasPressureVarIdx] * gas_pressure.derivative(idx);
                if constexpr (isThermal) {
                    derivative += sensitivity[temperatureVarIdx] * input_temperature.derivative(idx);
                }
                for (unsigned cIdx = 0; cIdx < numComponents; ++cIdx) {
                    derivative += sensitivity[cIdx + compositionVarOffset] * z[cIdx].derivative(idx);
                }
                result.setDerivative(idx, derivative);
            }
            return result;
        };

        // u is ordered as x, y, then L.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluid_state.setMoleFraction(
                FluidSystem::oilPhaseIdx,
                compIdx,
                with_derivatives(fluid_state_scalar.moleFraction(FluidSystem::oilPhaseIdx, compIdx),
                                 compIdx));
            fluid_state.setMoleFraction(
                FluidSystem::gasPhaseIdx,
                compIdx,
                with_derivatives(fluid_state_scalar.moleFraction(FluidSystem::gasPhaseIdx, compIdx),
                                 compIdx + numComponents));
        }
        fluid_state.setLvalue(with_derivatives(fluid_state_scalar.L(), 2 * numComponents));
    }

    /*!
     * \brief A single-phase result: both phases take the mixture composition,
     *        and the liquid fraction carries no derivatives.
     */
    template <typename FlashFluidStateScalar, typename FluidState>
    static void updateDerivativesSinglePhase_(const FlashFluidStateScalar& fluid_state_scalar,
                                              FluidState& fluid_state)
    {
        using InputEval = typename FluidState::ValueType;
        // Conversion from the scalar result gives the phase label zero derivatives.
        InputEval liquid_fraction = fluid_state_scalar.L();

        // A single phase uses the overall composition under both phase labels.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluid_state.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, fluid_state.moleFraction(compIdx) );
            fluid_state.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, fluid_state.moleFraction(compIdx) );
        }
        fluid_state.setLvalue(liquid_fraction);
    } //end updateDerivativesSinglePhase

    //! How successive substitution ends when it has not converged.
    enum class SubstitutionHandover {
        //! Substitution alone: up to 100 iterations, then the solve fails.
        None,
        //! Hand over to a Newton method after substitutionFixedSteps iterations.
        AfterFixedSteps,
        //! Hand over to a Newton method once the convergence rate says that it
        //! is cheaper than more substitution; see substitutionHandover_().
        Adaptive,
    };

    //! Conditioning iterations before an AfterFixedSteps handover.
    static constexpr int substitutionFixedSteps = 5;
    //! Interior iterations before the rate of an Adaptive handover is used;
    //! the first ones can still be dominated by the start.
    static constexpr int substitutionMinIterations = 2;
    // The next three are tuned with a standalone flash benchmark of seven fluids
    // (two to seven components), cold and warm starts: the time depended mostly
    // on the remaining-steps limit, with a flat optimum from about 20 up, and
    // little on the ratio; caps below 20 were slower.
    //! Residual ratio \f$q_k = r_k / r_{k-1}\f$ at or above which substitution
    //! counts as stalling.
    static constexpr Scalar substitutionSlowRatio = 0.9;
    //! Predicted remaining substitution iterations above which a few
    //! quadratically converging Newton steps are cheaper.
    static constexpr Scalar substitutionMaxRemaining = 20;
    //! Iterations after which an Adaptive handover happens in any case.
    static constexpr int substitutionHandoverCap = 30;

    //! Why substitution hands over to a Newton method.
    enum class HandoverReason { None, Stalling, TooManyRemaining, Cap };

    //! The handover reason, as logged.
    static std::string_view handoverReasonText_(const HandoverReason reason)
    {
        switch (reason) {
        case HandoverReason::Stalling:
            return "stalling";
        case HandoverReason::TooManyRemaining:
            return "too slow";
        case HandoverReason::Cap:
            return "iteration cap";
        case HandoverReason::None:
            break;
        }
        return "none";
    }

    /*!
     * \brief The rule of an Adaptive handover, after iteration \p iteration.
     *
     * With the residuals \f$r_k\f$ of the interior iterates (L in (0, 1)),
     * the rate \f$q_k = r_k / r_{k-1}\f$ predicts
     * \f$n = \ln(\mathrm{tol} / r_k) / \ln q_k\f$ more substitution iterations.
     * Substitution hands over when \f$q_k \ge\f$ substitutionSlowRatio
     * (stalling), when \f$n >\f$ substitutionMaxRemaining (converging, but
     * slower than a few Newton steps would), or once substitutionHandoverCap
     * iterations are done. The rate is used only after
     * substitutionMinIterations interior iterations, and not at a
     * Rachford-Rice endpoint, where a Newton method cannot start and the
     * residual measures the update of K instead.
     *
     * \param iteration The iteration just done, counted from zero.
     * \param interior_iterations The interior iterations so far, this one included.
     * \param previous_residual \f$r_{k-1}\f$, or a non-positive value when the
     *        previous iterate was not interior.
     * \param residual \f$r_k\f$, or a non-positive value at an endpoint.
     */
    static HandoverReason substitutionHandover_(const int iteration,
                                                const int interior_iterations,
                                                const Scalar previous_residual,
                                                const Scalar residual,
                                                const Scalar tolerance)
    {
        if (iteration + 1 >= substitutionHandoverCap) {
            return HandoverReason::Cap;
        }
        if (interior_iterations <= substitutionMinIterations || !(previous_residual > 0.)
            || !(residual > 0.)) {
            return HandoverReason::None;
        }
        const Scalar ratio = residual / previous_residual;
        if (ratio >= substitutionSlowRatio) {
            return HandoverReason::Stalling;
        }
        const Scalar remaining = std::log(tolerance / residual) / std::log(ratio);
        if (remaining > substitutionMaxRemaining) {
            return HandoverReason::TooManyRemaining;
        }
        return HandoverReason::None;
    }

    /*!
     * \brief Successive substitution for the two-phase compositions.
     *
     * Each step recomputes the compositions from the current ratios, then
     * updates the ratios by the fugacity ratio,
     *
     * \f[ K_i \leftarrow K_i \frac{f_i^{L}}{f_i^{V}}, \f]
     *
     * until \f$\| f^{L} / f^{V} - 1 \|\f$ is below tolerance. On its own
     * (\p handover None) it may take many steps and fails after 100. Before a
     * Newton method it hands over after a fixed number of steps or, with
     * \p handover Adaptive, when substitutionHandover_() finds the convergence
     * too slow; it then returns false with the last accepted K and L.
     *
     * At a Rachford-Rice endpoint the absent phase is normalised separately,
     * so \f$y_i = K_i x_i\f$ no longer holds. There we update
     * \f$K_i = \phi_i^L p^L / (\phi_i^V p^V)\f$ directly and require the
     * relative K update to converge. An intermediate endpoint is not a
     * single-phase result: subsequent updates can recover an interior split.
     */
    template <class FlashFluidState, class ComponentVector>
    static bool successiveSubstitutionComposition_(ComponentVector& K,
                                                   typename ComponentVector::field_type& L,
                                                   FlashFluidState& fluid_state,
                                                   const ComponentVector& z,
                                                   const SubstitutionHandover handover,
                                                   const Scalar flash_tolerance,
                                                   const unsigned eosRegionIdx,
                                                   const int verbosity)
    {
        // Standalone substitution runs longest; before Newton it hands over.
        const int max_iterations = [handover] {
            switch (handover) {
            case SubstitutionHandover::AfterFixedSteps:
                return substitutionFixedSteps;
            case SubstitutionHandover::Adaptive:
                return substitutionHandoverCap;
            case SubstitutionHandover::None:
                break;
            }
            return 100;
        }();

        // Print initial guess
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("Initial guess: K = [{}] and L = {}", fmt::join(K, " "), L));
        }

        if (verbosity == 2 || verbosity == 4) {
            // Print header
            const int fugacity_width = (numComponents * 12) / 2;
            const int convergence_width = fugacity_width + 7;
            OpmLog::debug(fmt::format("{:>10}{:>{}}{:>{}}",
                                      "Iteration",
                                      "fL/fV",
                                      fugacity_width,
                                      "norm2(update-1)",
                                      convergence_width));
        }
        //
        // Successive substitution loop
        //
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(Opm::getValue(z[compIdx]) > 0.)) {
                K[compIdx] = 1.;
            }
        }
        std::string rejection;
        // Residuals of the interior iterates, for an Adaptive handover.
        int interior_iterations = 0;
        Scalar previous_residual = -1.;
        for (int iteration = 0; iteration < max_iterations; ++iteration) {
            // Compute (normalized) liquid and vapor mole fractions
            computeLiquidVapor_(fluid_state, L, K, z);

            // Calculate fugacity coefficient
            using ParamCache = typename FluidSystem::template ParameterCache<typename FlashFluidState::ValueType>;
            ParamCache paramCache(eosRegionIdx);
            for (int phaseIdx=0; phaseIdx<numMisciblePhases; ++phaseIdx){
                paramCache.updatePhase(fluid_state, phaseIdx);
                for (int compIdx=0; compIdx<numComponents; ++compIdx){
                    const auto fugacity_coefficient = FluidSystem::fugacityCoefficient(
                        fluid_state, paramCache, phaseIdx, compIdx);
                    fluid_state.setFugacityCoefficient(phaseIdx, compIdx, fugacity_coefficient);
                }
            }

            // Calculate fugacity ratio
            ComponentVector fugacity_ratio;
            ComponentVector substitution_residual;
            ComponentVector next_K;
            const bool at_endpoint = L == 0 || L == 1;
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                if (!(Opm::getValue(z[compIdx]) > 0.)) {
                    fugacity_ratio[compIdx] = 1.;
                    substitution_residual[compIdx] = 0.;
                    next_K[compIdx] = 1.;
                    continue;
                }
                fugacity_ratio[compIdx] = fluid_state.fugacity(oilPhaseIdx, compIdx)
                    / fluid_state.fugacity(gasPhaseIdx, compIdx);
                if (at_endpoint) {
                    // Normalising the absent phase breaks y_i = K_i*x_i.
                    // Update from the coefficients themselves so the trial
                    // converges without an arbitrary scale factor in K.
                    next_K[compIdx] = fluid_state.fugacityCoefficient(oilPhaseIdx, compIdx)
                        * fluid_state.pressure(oilPhaseIdx)
                        / (fluid_state.fugacityCoefficient(gasPhaseIdx, compIdx)
                           * fluid_state.pressure(gasPhaseIdx));
                    substitution_residual[compIdx] = next_K[compIdx] / K[compIdx] - 1.0;
                } else {
                    next_K[compIdx] = K[compIdx] * fugacity_ratio[compIdx];
                    substitution_residual[compIdx] = fugacity_ratio[compIdx] - 1.0;
                }
            }

            // Print iteration info
            if (verbosity >= 2) {
                constexpr int precision = 5;
                constexpr int fugacity_width = precision + 3;
                constexpr int convergence_width = precision + 9;
                OpmLog::debug(fmt::format("{:>5}{:>{}.{}f}{:>{}.{}e}",
                                          iteration,
                                          fmt::join(fugacity_ratio, " "),
                                          fugacity_width,
                                          precision,
                                          substitution_residual.two_norm(),
                                          convergence_width,
                                          precision));
            }

            // Check convergence
            if (substitution_residual.two_norm() < flash_tolerance) {
                // Print info
                if (verbosity >= 1) {
                    std::vector<typename ComponentVector::field_type> liquid_composition(
                        numComponents),
                        vapour_composition(numComponents);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        liquid_composition[compIdx]
                            = fluid_state.moleFraction(oilPhaseIdx, compIdx);
                        vapour_composition[compIdx]
                            = fluid_state.moleFraction(gasPhaseIdx, compIdx);
                    }
                    OpmLog::debug(fmt::format("Solution converged to the following result :\n"
                                              "x = [{}]\n"
                                              "y = [{}]\n"
                                              "K = [{}]\n"
                                              "L = {}",
                                              fmt::join(liquid_composition, " "),
                                              fmt::join(vapour_composition, " "),
                                              fmt::join(K, " "),
                                              L));
                }
                return true;
            }
            //  If convergence is not met, K is updated in a successive substitution manner
            else {
                // Accept the new K only with its phase split, so a rejected
                // iterate leaves the last consistent K and L for the caller.
                try {
                    L = RachfordRice::solve(next_K, z, 0);
                }
                catch (const NumericalProblem& error) {
                    rejection = fmt::format("Rachford-Rice rejected successive substitution "
                                            "iterate {}: {}",
                                            iteration,
                                            error.what());
                    break;
                }
                K = next_K;

                if (handover == SubstitutionHandover::Adaptive) {
                    const Scalar residual
                        = at_endpoint ? -1. : Opm::getValue(substitution_residual.two_norm());
                    interior_iterations += at_endpoint ? 0 : 1;
                    const auto reason = substitutionHandover_(
                        iteration, interior_iterations, previous_residual, residual,
                        flash_tolerance);
                    if (reason != HandoverReason::None) {
                        if (verbosity >= 1) {
                            OpmLog::debug(fmt::format(
                                "Successive substitution hands over after {} iterations: {} "
                                "(residual {}, previous {})",
                                iteration + 1,
                                handoverReasonText_(reason),
                                residual,
                                previous_residual));
                        }
                        return false;
                    }
                    previous_residual = residual;
                }
            }
        }
        // did not get converged. check whether we will do more newton later afterward
        {
            const std::string message = !rejection.empty()
                ? rejection
                : fmt::format("Successive substitution composition update did not "
                              "converge within {} iterations.",
                              max_iterations);
            // At an endpoint the caller could only continue substitution from
            // this K, which would reject the same iterate again.
            const bool rejected_at_endpoint = !rejection.empty() && (L == 0 || L == 1);
            if (handover == SubstitutionHandover::None || rejected_at_endpoint) {
                OPM_THROW_NOLOG(NumericalProblem, message);
            } else if (verbosity > 0) {
                OpmLog::debug(message);
            }
        }

        return false;
    }

};//end PTFlash

} // namespace Opm

#endif // OPM_PT_FLASH_HPP
