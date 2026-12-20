/**
 * @file StarDataProvider.hpp
 * @brief What star::analyze needs from outside: the Earth and the Sun, the
 * Gaia errors of a star and other catalogues' places. Injected, so that the
 * analysis is a pure function and the tests need no network.
 */

#ifndef ASTDYN_STAR_STAR_DATA_PROVIDER_HPP
#define ASTDYN_STAR_STAR_DATA_PROVIDER_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/time/epoch.hpp"

#include <Eigen/Dense>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::ephemeris {
class PlanetaryEphemeris;
}

namespace astdyn::star {

/// Barycentric positions [m] of the Earth and the Sun at the epoch.
struct ObserverGeometry {
    Eigen::Vector3d earth_ssb_m;
    Eigen::Vector3d sun_ssb_m;
};

/// Proper motion of a catalogue star and its error per axis [mas/yr].
struct CatalogMotion {
    double pmra_mas_yr = 0.0;
    double pmdec_mas_yr = 0.0;
    double sigma_mas_yr = 0.0;
};

/// A star of another catalogue: place at its epoch, motion, errors.
struct ReferenceStar {
    std::string name;  ///< e.g. "Hipparcos-2 HIP 93024"
    double ra_deg = 0.0;
    double dec_deg = 0.0;
    double epoch_jyear = 0.0;
    /// Place error per axis at the catalogue epoch [mas].
    double sigma_mas = 0.0;
    CatalogMotion motion;
};

/// The data star::analyze takes from outside.
class StarDataProvider {
public:
    virtual ~StarDataProvider() = default;
    /// Earth and Sun at @p t; nothing without an ephemeris.
    [[nodiscard]] virtual std::optional<ObserverGeometry> geometry(
        time::EpochTDB t) const = 0;
    /// @p star with its Gaia formal errors when it has none.
    [[nodiscard]] virtual catalog::Star with_formal_errors(
        const catalog::Star& star) const = 0;
    /// Places of the same star in other catalogues (may be empty).
    [[nodiscard]] virtual std::vector<ReferenceStar> reference_stars(
        const catalog::Star& star) const = 0;
};

/**
 * @brief The provider of ioccultcalc: a planetary ephemeris, the Gaia DR3
 * catalogue (error cache, then archive) and VizieR for Hipparcos-2,
 * Tycho-2 and UCAC4. Off line only the ephemeris and the cache are used.
 */
class EphemerisStarDataProvider final : public StarDataProvider {
public:
    explicit EphemerisStarDataProvider(
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris);
    [[nodiscard]] std::optional<ObserverGeometry> geometry(
        time::EpochTDB t) const override;
    [[nodiscard]] catalog::Star with_formal_errors(
        const catalog::Star& star) const override;
    [[nodiscard]] std::vector<ReferenceStar> reference_stars(
        const catalog::Star& star) const override;

private:
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
};

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_DATA_PROVIDER_HPP
