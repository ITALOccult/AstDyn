#pragma once
/**
 * @file Orbit.hpp
 * @brief Phase 3 of the occultation pipeline: the orbit of each asteroid.
 *
 * The orbit comes from an AstDyS .eq1 (with covariance and H, G when the file
 * carries them) or, when allowed, from JPL Horizons. It can then be refined
 * by a differential-correction fit on the asteroid's observations.
 *
 * @code
 * using namespace astdyn::pipeline;
 * LoadedOrbit orbit = load_orbit_eq1("9091.eq1");
 * if (auto refined = refine_orbit(orbit, "obs/9091.rwo", session.config()))
 *     orbit = *refined;
 * @endcode
 */

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/io/HorizonsClient.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/astrometry/OccultationEvent.hpp"

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace astdyn::pipeline {

/// Heliocentric ecliptic J2000 Keplerian elements.
using KeplerianElements = physics::KeplerianStateTyped<core::ECLIPJ2000>;

/// Source written in the occelmnt, XML and JSON outputs: an orbit used as it
/// was given or refitted to its own .rwo, and an AstDyS orbit refitted with
/// MPC observations that AstDyS did not have yet (refine_orbit()).
inline constexpr const char* DEFAULT_ORBIT_SOURCE = "AstDyn";
inline constexpr const char* ITALOCCULT_ORBIT_SOURCE = "ITALOccult";

/// Non-gravitational acceleration of an orbit, in the Marsden form of
/// PropagatorSettings: a = g(r) (A1 r + A2 t + A3 n).
struct NongravParameters {
    Eigen::Vector3d a_au_d2 = Eigen::Vector3d::Zero();  ///< A1, A2, A3
    std::vector<int> fitted;  ///< which A_k were fitted (1, 2, 3)
    /// With fitted A_k: covariance of the Cartesian state (AU, AU/day, as
    /// covariance_au_day) and of the fitted A_k [au/day^2], in this order.
    Eigen::MatrixXd covariance;
};

/// Orbit of one asteroid and what came with it.
struct LoadedOrbit {
    KeplerianElements elements;
    /// Cartesian ECLIPJ2000 covariance in AU and AU/day at the elements' epoch.
    std::optional<astdyn::Matrix6d> covariance_au_day;
    /// H and G from the .eq1 MAG record.
    std::optional<std::pair<double, double>> h_and_g;
    std::string source = DEFAULT_ORBIT_SOURCE;
    /// Fitted without the Gaia FPR it wanted (off line, not cached).
    bool is_gaia_fpr_missing = false;
    /// What the orbit fit did (its source field is left empty: see source).
    astrometry::OrbitUsed fit;
    /// Yarkovsky A2 of an OrbFit file (NGR) or the A_k of our fit; absent:
    /// the orbit has no non-gravitational acceleration.
    std::optional<NongravParameters> nongrav;
};

/**
 * @brief Reads one AstDyS .eq1 file (OEF2.0).
 *
 * The COV records, when present, become covariance_au_day through the
 * Jacobian of the equinoctial elements; the MAG record becomes h_and_g.
 * @throws std::runtime_error when the file cannot be read or parsed.
 */
[[nodiscard]] LoadedOrbit load_orbit_eq1(const std::string& path);

/**
 * @brief .eq1 covariance as Cartesian ECLIPJ2000 in AU and days.
 * @param orbit raw .eq1 content (AstDyS units), as io::CovarianceIO::read_eq1
 * gives it.
 */
[[nodiscard]] astdyn::Matrix6d eq1_cartesian_covariance(io::AstDysOrbit orbit);

/// d(Cartesian AU, AU/day) / d(.eq1 elements: a AU, lambda deg) at @p orbit.
[[nodiscard]] astdyn::Matrix6d eq1_cartesian_jacobian(io::AstDysOrbit orbit);

/// Where local orbits are found: one .eq1 for a single asteroid, or
/// <dir>/<id>.eq1.
struct OrbitFiles {
    std::string single_eq1;    ///< used for every id when set
    std::string elements_dir;  ///< directory of <id>.eq1 files
    bool is_offline = false;

    /// Path of the .eq1 of @p id, empty when no local source is configured.
    [[nodiscard]] std::string path_for(const std::string& id) const;
    /// A missing or unreadable .eq1 is an error, never a silent Horizons
    /// fallback.
    [[nodiscard]] bool is_eq1_mandatory() const {
        return is_offline || !single_eq1.empty();
    }
};

/**
 * @brief The local .eq1 orbit of @p id, or nullopt when Horizons may be used.
 * @throws std::runtime_error when is_eq1_mandatory() and the file is missing
 *         or unreadable.
 */
[[nodiscard]] std::optional<LoadedOrbit> load_local_orbit(
    const std::string& id, const OrbitFiles& files);

/**
 * @brief Osculating elements of @p id at @p epoch from JPL Horizons.
 * @return nullopt when Horizons gave no elements.
 * @throws io::OfflineModeError in off-line mode.
 */
[[nodiscard]] std::optional<LoadedOrbit> load_orbit_horizons(
    const std::string& id, const time::EpochTDB& epoch,
    io::HorizonsClient& horizons);

/**
 * @brief Local .eq1 first, then Horizons; nullopt when neither gave an orbit.
 * @throws as load_local_orbit() and load_orbit_horizons().
 */
[[nodiscard]] std::optional<LoadedOrbit> load_orbit(
    const std::string& id, const OrbitFiles& files, const time::EpochTDB& epoch,
    io::HorizonsClient& horizons);

/**
 * @brief Refines @p orbit by least squares on its observations.
 *
 * Reads @p rwo_file (AstDyS/MPC .rwo) and, when present next to it,
 * <stem>_gaia_fpr.csv with the Gaia FPR astrometry and <stem>.mpc with the MPC
 * 80-column records (io::MPCClient::save_observations()). Of the latter only
 * those later than the last observation of the .rwo are used: the others are
 * already there, with the weights of AstDyS. When there are any, the refined
 * orbit is no longer the AstDyS one and its source is
 * ITALOCCULT_ORBIT_SOURCE. The refined orbit and the
 * fit covariance replace the input only when the fit converges: a failed fit
 * must not spoil a good orbit.
 *
 * @return the refined orbit (H, G kept from @p orbit), or nullopt when the
 *         observations are missing, unreadable, or the fit did not converge.
 */
[[nodiscard]] std::optional<LoadedOrbit> refine_orbit(
    const LoadedOrbit& orbit, const std::string& rwo_file,
    const AstDynConfig& engine_config);

/**
 * @brief The orbit refine_orbit() gives, or @p orbit itself when the fit
 *        fails, with LoadedOrbit::fit saying which and why.
 */
[[nodiscard]] LoadedOrbit fitted_or_given_orbit(
    const LoadedOrbit& orbit, const std::string& rwo_file,
    const AstDynConfig& engine_config);

/**
 * @brief The observations refine_orbit() fits: those of @p rwo_file, the
 *        newer ones of <stem>.mpc and the Gaia FPR astrometry that
 *        engine_config.fit_gaia_fpr asks for, without duplicates.
 *
 * For a program that runs the fit itself (the app's bridge): the same list
 * gives the same orbit as refine_orbit().
 */
[[nodiscard]] std::vector<observations::OpticalObservation> fit_observations(
    const std::string& rwo_file, const AstDynConfig& engine_config);

}  // namespace astdyn::pipeline
