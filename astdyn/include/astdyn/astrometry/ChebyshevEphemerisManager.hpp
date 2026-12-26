#ifndef ASTDYN_ASTROMETRY_CHEBYSHEV_EPHEMERIS_MANAGER_HPP
#define ASTDYN_ASTROMETRY_CHEBYSHEV_EPHEMERIS_MANAGER_HPP

#include "astdyn/astrometry/ChebyshevDefaults.hpp"
#include "astdyn/astrometry/IChebyshevEphemeris.hpp"
#include "astdyn/astrometry/AsteroidChebyshevEphemeris.hpp"
#include "astdyn/astrometry/SPKChebyshevEphemeris.hpp"
#include "astdyn/astrometry/OrbitingChebyshevEphemeris.hpp"
#include <map>
#include <string>
#include <memory>
#include <vector>

namespace astdyn::astrometry {

/** @brief The segments of the bodies already prepared, by identifier. */
class ChebyshevEphemerisStore {
public:
    ChebyshevEphemerisStore(const AstDynConfig& config) : config_(config) {}

    /**
     * @brief Evaluate position and velocity for a specific body.
     */
    std::pair<std::tuple<double, double, double>,
              std::tuple<double, double, double>>
    evaluate_full(const std::string& id, time::EpochTDB t) const;

    /**
     * @brief Check if a body is managed.
     */
    bool has_body(const std::string& id) const {
        return ephemerides_.find(id) != ephemerides_.end();
    }

    void clear() { ephemerides_.clear(); }
    size_t size() const { return ephemerides_.size(); }

    /**
     * @brief Get underlying ephemeris.
     */
    const IChebyshevEphemeris& get_ephemeris(const std::string& id) const;

protected:
    const AstDynConfig& config_;
    std::map<std::string, std::unique_ptr<IChebyshevEphemeris>> ephemerides_;
};

/**
 * @brief High-level manager to handle Chebyshev polynomials for a collection of
 * asteroids.
 *
 * This class coordinates the pre-calculation and retrieval of ephemerides for
 * multiple bodies (from Keplerian elements or SPK files), optimizing the
 * transition from numerical propagation to analytical interpolation.
 */
class ChebyshevEphemerisManager : public ChebyshevEphemerisStore {
public:
    using ChebyshevEphemerisStore::ChebyshevEphemerisStore;

    /// The configuration every body is propagated with, unless its own.
    const AstDynConfig& config() const { return config_; }

    /**
     * @brief Add an asteroid to the managed list using Keplerian elements.
     */
    void add_asteroid(
        const std::string& id,
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial_elements,
        const ChebyshevWindow& window,
        const AstDynConfig* own_config = nullptr);

    /**
     * @brief Add a body from an SPK file.
     *
     * @param id Human-readable ID.
     * @param naif_id NAIF integer ID.
     * @param reader Initialized SPKReader.
     * @param window Interval and polynomial degree.
     */
    void add_system_body(const std::string& id, int naif_id,
                         io::SPKReader& reader, const ChebyshevWindow& window);

    /**
     * @brief Aggiunge un satellite descritto dalla sua orbita attorno al
     * primario.
     *
     * Da usare quando non esiste un kernel SPK per il satellite — il caso della
     * gran parte dei binari noti, per i quali la letteratura pubblica soltanto
     * i parametri dell'orbita mutua.
     *
     * @param id               identificativo del satellite
     * @param primary_elements elementi eliocentrici del primario
     * @param orbita           parametri dell'orbita mutua
     */
    void add_orbiting_body(
        const std::string& id,
        const physics::KeplerianStateTyped<core::ECLIPJ2000>& primary_elements,
        const OrbitingChebyshevEphemeris::OrbitaMutua& orbita,
        const ChebyshevWindow& window);

    /**
     * @brief Set body diameter.
     */
    void set_diameter(const std::string& id, double diameter_km) {
        diameters_km_[id] = diameter_km;
    }

    /**
     * @brief Get body diameter (defaults to 100km if unknown).
     */
    double get_diameter(const std::string& id) const {
        auto it = diameters_km_.find(id);
        return (it != diameters_km_.end()) ? it->second
                                           : DEFAULT_BODY_DIAMETER_KM;
    }

private:
    std::map<std::string, double> diameters_km_;
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_CHEBYSHEV_EPHEMERIS_MANAGER_HPP
