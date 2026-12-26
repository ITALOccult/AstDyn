/**
 * @file OrbFitAPI.hpp
 * @brief Simple API for OrbFit-style orbit fitting workflow
 * @author ITALOccult AstDyn Team
 * @date 2025-12-13
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_ORBFITAPI_HPP
#define ASTDYN_ORBIT_DETERMINATION_ORBFITAPI_HPP

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/core/units.hpp"
#include "astdyn/types/orbital_state.hpp"
#include <string>
#include <optional>

namespace astdyn {
namespace orbit_determination {

/// State and RMS of a fit.
struct OrbFitOutcome {
    bool success = false;
    std::string message;

    // Fitted Orbit (GCRF / Equatorial J2000)
    std::optional<types::OrbitalState<core::GCRF, types::KeplerianTag>>
        fitted_state;

    // Statistics
    core::MilliArcSecond rms_ra = core::MilliArcSecond(0.0);
    core::MilliArcSecond rms_dec = core::MilliArcSecond(0.0);
    int iterations = 0;
};

/**
 * @brief Result structure for OrbFitAPI
 */
struct OrbFitResult : OrbFitOutcome {
    int num_observations = 0;
    int num_outliers = 0;
    bool converged = false;

    // Comparison metrics
    double delta_a_km = 0.0;
    double delta_e = 0.0;

    OrbFitResult() = default;
};

/**
 * @brief Simplified API for performing orbit fits using OrbFit file formats
 */
/// What OrbFitAPI::run_fit fits and how.
struct OrbFitRequest {
    std::string eq1_file;     ///< AstDyS .eq1 with the starting orbit
    std::string rwo_file;     ///< AstDyS .rwo with the observations
    std::string config_file;  ///< Engine configuration; empty: defaults
    std::string de441_path;   ///< Planetary SPK; empty: configured one
    bool is_verbose = true;   ///< Print progress to standard output
};

/**
 * @brief Fits an AstDyS orbit to its observations with AstDynEngine.
 */
class OrbFitAPI {
public:
    /// Fits the orbit of @p request; errors are reported in the result.
    static OrbFitResult run_fit(const OrbFitRequest& request);

    /// Equinoctial elements and epoch read from an AstDyS .eq1 file.
    static propagation::EquinoctialElements parse_eq1(
        const std::string& filepath);

    /// Keplerian elements in GCRF of the ecliptic @p mean_equ.
    static types::OrbitalState<core::GCRF, types::KeplerianTag>
    prepare_initial_state(const propagation::EquinoctialElements& mean_equ);
};

}  // namespace orbit_determination
}  // namespace astdyn

#endif  // ASTDYN_ORBIT_DETERMINATION_ORBFITAPI_HPP
