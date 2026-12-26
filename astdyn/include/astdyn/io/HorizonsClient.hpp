#ifndef ASTDYN_IO_HORIZONS_CLIENT_HPP
#define ASTDYN_IO_HORIZONS_CLIENT_HPP

#include "astdyn/io/NetworkDefaults.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/astrometry/AstrometricTypes.hpp"
#include <string>
#include <expected>
#include <vector>

namespace astdyn::io {

enum class HorizonsError {
    NetworkError,
    InvalidResponse,
    TargetNotFound,
    ParsingError,
    Timeout
};

struct PhysicalProperties {
    /// Designation as Horizons prints it, e.g. "2015 BK290". Empty when the
    /// header could not be parsed: the number is then the only handle, which is
    /// what the occelmnt <Object> record shows.
    std::string name;
    double h_mag = 0.0;
    double diameter_km = 0.0;
    double mass_kg = 0.0;
};

/** @brief Addresses of the requests to JPL Horizons and their download. */
class HorizonsRequests {
public:
    struct Config {
        std::string base_url;
        int timeout_seconds;

        Config()
            : base_url("https://ssd.jpl.nasa.gov/api/horizons.api"),
              timeout_seconds(DEFAULT_REQUEST_TIMEOUT_SECONDS) {}
    };

    explicit HorizonsRequests(const Config& config = Config());
    ~HorizonsRequests();

    /**
     * @brief Julian date as sent to Horizons ("JD2461200.500800741").
     *
     * Nine decimals = 86 us. With six (86 ms) an epoch at integer MJD TDB,
     * converted to UTC, was moved by ~22 ms: ~0.4 mas along track for a
     * main-belt asteroid, the same order as the residuals being measured.
     */
    static std::string format_julian_date(double julian_date);

protected:
    Config config_;

    // Internal helper to perform HTTP GET
    std::expected<std::string, HorizonsError> fetch_url(const std::string& url);

    // URL Builders
    std::string build_elements_url(const std::string& target,
                                   const time::EpochTDB& epoch);
    std::string build_vectors_url(const std::string& target,
                                  const time::EpochTDB& epoch,
                                  const std::string& center);
    std::string build_observer_url(const std::string& target,
                                   const time::EpochTDB& epoch,
                                   const std::string& center);
};

/**
 * @brief JPL Horizons REST API Client
 *
 * Provides high-level access to JPL Horizons data (Vectors, Elements,
 * Observer). Adheres to CTFYH standard: Type-safe, functional, immutable
 * results.
 */
class HorizonsClient : public HorizonsRequests {
public:
    using HorizonsRequests::HorizonsRequests;

    /**
     * @brief Query orbital elements for a specific target and epoch
     * @return Strongly-typed KeplerianState in ECLIPJ2000 frame
     */
    std::expected<physics::KeplerianStateTyped<core::ECLIPJ2000>, HorizonsError>
    query_elements(const std::string& target, const time::EpochTDB& epoch);

    /**
     * @brief Query state vectors for a specific target and epoch.
     * @return Strongly-typed CartesianState in GCRF/ICRF frame.
     */
    std::expected<physics::CartesianStateTyped<core::GCRF>, HorizonsError>
    query_vectors(const std::string& target, const time::EpochTDB& epoch,
                  const std::string& center = "500");

    /**
     * @brief Query observed position (RA/Dec) for a specific target and epoch
     * @return AstrometricObservation
     */
    std::expected<astrometry::AstrometricObservation, HorizonsError>
    query_observation(const std::string& target, const time::EpochTDB& epoch,
                      const std::string& observer = "500@399");

    /**
     * @brief Query physical properties like H magnitude and diameter.
     */
    std::expected<PhysicalProperties, HorizonsError> query_physical_properties(
        const std::string& target);
};

}  // namespace astdyn::io

#endif  // ASTDYN_IO_HORIZONS_CLIENT_HPP
