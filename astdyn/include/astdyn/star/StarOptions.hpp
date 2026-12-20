/**
 * @file StarOptions.hpp
 * @brief How the occulted star is placed and judged: one switch per
 * correction, shared by the predictions and by star::analyze (keys star.*).
 *
 * The defaults reproduce ioccultcalc 4.3.1.
 */

#ifndef ASTDYN_STAR_STAR_OPTIONS_HPP
#define ASTDYN_STAR_STAR_OPTIONS_HPP

#include <string>

namespace astdyn::core {
class IOCConfig;
}

namespace astdyn::star {

/// How the Sun's light deflection enters the star-asteroid geometry.
enum class LightDeflectionModel {
    none,          ///< no deflection
    star,          ///< the star only, as a source at infinity
    differential,  ///< the star minus the asteroid, a source at its distance
    /// The share of the star's deflection found in OccultWatcher's J2000
    /// star (StarAnalysisConstants.hpp): empirical, to compare with OWC.
    owc,
    /// As Occult4: the star minus the asteroid (a source at its distance),
    /// and the asteroid's own place left undeflected.
    occult,
};

/// Where the star's apparent diameter comes from.
enum class DiameterSource {
    automatic,  ///< diameter_mas, else radius_flame, else radius_gspphot
    csv,        ///< the diameter_mas column only
    flame,      ///< Gaia DR3 radius_flame and the parallax
    gspphot,    ///< Gaia DR3 radius_gspphot and the parallax
    none,       ///< no diameter: the shadow is the asteroid's
};

/// The switches of the star's corrections (keys star.* of ioccultcalc).
struct StarAnalysisOptions {
    /// Gaia DR3 bright-star frame spin, Cantat-Gaudin & Brandt 2021.
    bool rotation_correction = true;
    /// occult, the physical geometry; star (4.3.1) in the legacy profile.
    LightDeflectionModel light_deflection = LightDeflectionModel::occult;
    /// El-Badry et al. 2021 f(G) on the Gaia errors of every star.
    bool gaia_error_inflation = false;
    /// The same inflation, only for the stars judged unreliable.
    bool inflate_unreliable = true;
    DiameterSource diameter_source = DiameterSource::automatic;
    /// Hipparcos-2, Tycho-2 and UCAC4 places against Gaia (network).
    bool catalog_comparison = false;
};

/// Whether the asteroid's geocentric place carries the deflection of a
/// source at infinity, as it always did: every model but `occult`.
[[nodiscard]] bool is_asteroid_place_deflected(LightDeflectionModel model);

/// "none", "star", "differential", "owc" or "occult"; any other name throws
/// std::invalid_argument, so that a typing error is not a silent default.
[[nodiscard]] LightDeflectionModel light_deflection_model_named(
    const std::string& name);

/// The configuration name of @p model.
[[nodiscard]] std::string name_of(LightDeflectionModel model);

/// "auto", "csv", "flame", "gspphot" or "none"; others throw.
[[nodiscard]] DiameterSource diameter_source_named(const std::string& name);

/// The configuration name of @p source.
[[nodiscard]] std::string name_of(DiameterSource source);

/// The options of the keys star.* of @p config; absent keys keep the
/// defaults, unknown names throw std::invalid_argument.
[[nodiscard]] StarAnalysisOptions star_options_from(
    const core::IOCConfig& config);

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_OPTIONS_HPP
