#pragma once
/**
 * @file Session.hpp
 * @brief Phase 1 of the occultation pipeline: the computing session.
 *
 * A Session owns what every later phase shares: the AstDyn engine with its
 * configuration and the planetary ephemeris (DE440/DE441). It also switches
 * the process-wide off-line mode, under which any network access (Horizons,
 * Gaia archive, AstDyS, MPC) throws io::OfflineModeError.
 *
 * @code
 * using namespace astdyn::pipeline;
 * SessionOptions options;
 * options.planetary_ephemeris_file = "~/.ioccultcalc/ephemerides/de440s.bsp";
 * options.is_offline = true;
 * Session session(options);
 * @endcode
 *
 * See docs/API_PIPELINE.md for the full walk-through.
 */

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/pipeline/FitOptions.hpp"
#include "astdyn/star/StarOptions.hpp"

#include <memory>
#include <optional>
#include <string>

namespace astdyn::pipeline {

/// What a Session is built from. Empty strings mean "use the default".
struct SessionOptions {
    /// AstDyn YAML/JSON configuration; when set it is loaded first and the
    /// other fields only override what they name.
    std::string config_file;
    /// Planetary SPK (DE440s/DE440/DE441). Default:
    /// default_planetary_ephemeris_path().
    std::string planetary_ephemeris_file;
    /// Asteroid perturber SPK (e.g. sb441-n16.bsp). Default: the engine's.
    std::string asteroid_ephemeris_file;
    /// Star catalogue preferred by the engine (only used without config_file).
    std::string preferred_catalog = "gaia_dr3";
    /// Never go on line: every network access becomes io::OfflineModeError.
    bool is_offline = false;
    bool is_verbose = true;
    /// Choices of the orbit fit; when set they replace those of the
    /// configuration file (fit.profile and the diffcorr.* keys).
    std::optional<FitOptions> fit;
};

/** @brief The engine and the ephemerides opened for the session. */
class SessionEngine {
public:
    explicit SessionEngine(const SessionOptions& options);

    [[nodiscard]] AstDynEngine& engine() { return engine_; }
    [[nodiscard]] const AstDynConfig& config() const {
        return engine_.config();
    }
    [[nodiscard]] std::shared_ptr<ephemeris::PlanetaryEphemeris>
    planetary_ephemeris() const {
        return planetary_ephemeris_;
    }
    [[nodiscard]] bool is_offline() const { return is_offline_; }

protected:
    AstDynEngine engine_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris_;
    bool is_offline_ = false;
};

/**
 * @brief Engine, configuration and planetary ephemeris shared by all phases.
 *
 * Construction installs the planetary ephemeris as the process-wide provider
 * (ephemeris::PlanetaryEphemeris::setGlobalProvider) and sets the off-line
 * mode (io::set_offline_mode): there should be one Session per process.
 *
 * @throws std::runtime_error in off-line mode when the planetary ephemeris
 *         file or the Earth orientation file (time::require_eop_file) is
 *         missing or unreadable, or when the ephemeris cannot be opened.
 */
class Session : public SessionEngine {
public:
    using SessionEngine::SessionEngine;

    /// Replaces every choice of the orbit fit (see FitOptions).
    void set_fit_options(const FitOptions& options);
    [[nodiscard]] FitOptions fit_options() const {
        return fit_options_of(engine_.config());
    }
    /// Replaces the corrections of the occulted star (keys star.*).
    void set_star_options(const star::StarAnalysisOptions& options);
};

/**
 * @brief First planetary ephemeris present in ~/.ioccultcalc/ephemerides.
 *
 * Order: de441.bsp (widest span), de440_full.bsp, de440s.bsp. When none is
 * present the de440s.bsp path is returned anyway, so the error names the file
 * that tools/ioccultcalc_setup.py would install.
 */
[[nodiscard]] std::string default_planetary_ephemeris_path();

/**
 * @brief Loads the MPC observatory codes (ObsCodes.txt).
 *
 * Without them observations are reduced from the geocentre and the
 * topocentric parallax is lost (~4" at 2.2 AU), which matters only to the
 * orbit fit (phase 3).
 *
 * @param file  ObsCodes.txt; empty means: look in
 *              ~/.ioccultcalc/observatories/, ~/.ioccultcalc/, current dir.
 * @return number of codes loaded, 0 when no catalogue was found or readable.
 */
std::size_t load_observatory_codes(const std::string& file = std::string{});

/// Throws std::runtime_error naming @p what when @p path cannot be read.
void require_readable_file(const std::string& path, const std::string& what);

}  // namespace astdyn::pipeline
