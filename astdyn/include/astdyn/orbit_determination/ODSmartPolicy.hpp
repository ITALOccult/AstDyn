/**
 * @file ODSmartPolicy.hpp
 * @brief Intelligent OD policy engine — OrbFit-style automatic decisions.
 *
 * Encodes 4 physics-driven rules that make the OD pipeline self-configuring:
 *
 *  Rule 1 — Force Model Selection
 *    • PPN relativity if perihelion q < 0.5 AU
 *    • Yarkovsky as free parameter if NEO AND observational arc > 10 years
 *    • Reduced integrator step near planetary close approaches (MOID < 0.1 AU)
 *
 *  Rule 2 — Arc Admissibility
 *    • Block unconstrained 6-param fit if N < 10 obs or ΔT < 60 days
 *    • Energy Barrier: reject DC solution if semi-major axis drifts > 50%
 *
 *  Rule 3 — Dynamic Statistical Weighting
 *    • σ = 0.5" for modern sky surveys (Pan-STARRS, Catalina, WISE, Gaia)
 *    • σ = 0.8" for post-2000 CCD observations at generic observatories
 *    • σ = 2.0" for pre-2000 / photographic-era observations
 *    • Single-worst-outlier rejection when first-iteration RMS > 3"
 *
 *  Rule 4 — Frame / Timescale Consistency
 *    • Enforced structurally: UTC→TDB conversion happens inside
 *      ResidualCalculator via time::to_tdb(); frame rotations are
 *      performed automatically by the typed Vector3/CartesianStateTyped system.
 *
 * @note The caller is responsible for rebuilding the propagator after
 *       ForceModelPolicy changes (use PropagatorSettings returned by
 * analyze()).
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_OD_SMART_POLICY_HPP
#define ASTDYN_ORBIT_DETERMINATION_OD_SMART_POLICY_HPP

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/time/epoch.hpp"
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace astdyn::orbit_determination {

/// Elements that decide the class of an orbit.
struct OrbitSizeAndShape {
    double a_au = 0.0;   ///< Semi-major axis [AU]
    double e = 0.0;      ///< Eccentricity
    double i_deg = 0.0;  ///< Inclination [deg]
    double q_au = 0.0;   ///< Perihelion distance [AU]
    double Q_au = 0.0;   ///< Aphelion distance [AU]
};

// ---------------------------------------------------------------------------
// Keplerian element summary derived from a Cartesian state
// ---------------------------------------------------------------------------
struct KeplerianElements : OrbitSizeAndShape {
    bool is_neo = false;    ///< Near-Earth Object: q < 1.3 AU
    bool is_mba = false;    ///< Main-belt asteroid: 2.0 < a < 3.3 AU
    bool is_comet = false;  ///< e >= 1 or q < 0.3 AU
};

// ---------------------------------------------------------------------------
// Arc geometry summary
// ---------------------------------------------------------------------------
struct ArcInfo {
    int n_obs = 0;
    double arc_days = 0.0;
    double arc_years = 0.0;

    /// True if arc is long enough for unconstrained 6-param DC
    bool is_admissible = true;
    /// Human-readable reason when not admissible
    std::string rejection_reason;
};

// ---------------------------------------------------------------------------
// Force model recommendation
// ---------------------------------------------------------------------------
struct ForceModelPolicy {
    bool use_relativity = false;    ///< Activate PPN correction
    bool fit_yarkovsky = false;     ///< Treat A₂ as free parameter in DC
    bool use_reduced_step = false;  ///< Reduce integrator step (close approach)
    double suggested_step_days = 0.5;  ///< Recommended initial integrator step

    /// Summary string for diagnostics
    std::string rationale;
};

// ---------------------------------------------------------------------------
// Combined policy analysis result
// ---------------------------------------------------------------------------
struct ODPolicyAnalysis {
    KeplerianElements elements;
    ArcInfo arc;
    ForceModelPolicy force;

    /// PropagatorSettings patched according to the force model policy
    propagation::PropagatorSettings propagator_settings;

    /// Print the orbital class, arc and force model to standard output.
    void print() const;
};

// ---------------------------------------------------------------------------
// ODPolicyEngine
// ---------------------------------------------------------------------------
class ODPolicyEngine {
public:
    // -----------------------------------------------------------------------
    // Rule 1+2 — Orbital analysis
    // -----------------------------------------------------------------------

    /// Compute Keplerian elements from a heliocentric Cartesian state in
    /// unified AU/day units.
    static KeplerianElements compute_keplerian(
        const physics::CartesianStateTyped<core::GCRF>& state);

    /// Compute semi-major axis [AU] from a state (fast path for energy
    /// barrier).
    static double compute_sma_au(
        const physics::CartesianStateTyped<core::GCRF>& state);

    /// Analyze the observational arc geometry.
    static ArcInfo analyze_arc(
        const std::vector<observations::OpticalObservation>& obs);

    // -----------------------------------------------------------------------
    // Rule 1 — Force model selection
    // -----------------------------------------------------------------------

    /// Select force model based on orbital class and arc length.
    static ForceModelPolicy select_force_model(
        const KeplerianElements& el, const ArcInfo& arc,
        const propagation::PropagatorSettings& base =
            propagation::PropagatorSettings{});

    // -----------------------------------------------------------------------
    // Full combined analysis
    // -----------------------------------------------------------------------

    /// Elements, arc and force model of an IOD state, with the propagator
    /// settings patched accordingly.
    static ODPolicyAnalysis analyze(
        const physics::CartesianStateTyped<core::GCRF>& iod_state,
        const std::vector<observations::OpticalObservation>& obs,
        const propagation::PropagatorSettings& base_settings =
            propagation::PropagatorSettings{});

    // -----------------------------------------------------------------------
    // Rule 3 — Dynamic observation weighting
    // -----------------------------------------------------------------------

    /**
     * @brief Apply automatic MPC-style weights to observations.
     *
     * Follows the Vereš et al. (2017) weighting scheme:
     *  - Modern survey observatories (Pan-STARRS, Catalina, MLS, WISE, Gaia): σ
     * = 0.5"
     *  - Post-2000 CCD generic:  σ = 0.8"
     *  - Pre-2000 / photographic: σ = 2.0"
     *
     * Only modifies sigma if it still holds the MPC default value (≤ 0.5").
     */
    static void apply_auto_weights(
        std::vector<observations::OpticalObservation>& obs);
};

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_OD_SMART_POLICY_HPP
