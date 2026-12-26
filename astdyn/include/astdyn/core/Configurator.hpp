#ifndef ASTDYN_CORE_CONFIGURATOR_HPP
#define ASTDYN_CORE_CONFIGURATOR_HPP

#include <string>
#include <istream>
#include <nlohmann/json.hpp>
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/orbit_determination/DifferentialCorrector.hpp"
#include "astdyn/orbit_determination/GaussIOD.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/close_approach/CloseApproach.hpp"
#include "astdyn/orbit_determination/GoodingIOD.hpp"
#include "astdyn/orbit_determination/ExtendedKalmanFilter.hpp"
#include "astdyn/astrometry/AstrometricTypes.hpp"
#include <memory>

namespace astdyn::core {

/// The settings loadFromStream and loadFromString fill.
struct ConfiguredSettings {
    propagation::PropagatorSettings propagator;
    orbit_determination::DifferentialCorrectorSettings corrector;
    orbit_determination::GaussIODSettings gauss_iod;
    orbit_determination::STMSettings stm;
};

/** @brief Settings and objects of the propagation, read from JSON. */
class DynamicsConfigurator {
public:
    /**
     * @brief Parse JSON to specific settings structures
     */
    static propagation::PropagatorSettings parsePropagatorSettings(
        const nlohmann::json& j);
    static close_approach::CloseApproachSettings parseCloseApproachSettings(
        const nlohmann::json& j);
    static orbit_determination::STMSettings parseSTMSettings(
        const nlohmann::json& j);

    /**
     * @brief Create an Integrator instance from JSON configuration
     */
    static std::shared_ptr<propagation::Integrator> createIntegrator(
        const nlohmann::json& j);

    /**
     * @brief Create a Propagator instance from JSON configuration
     */
    static std::shared_ptr<propagation::Propagator> createPropagator(
        const nlohmann::json& j,
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem);
};

/** @brief Settings of the orbit determination, read from JSON. */
class OrbitFitConfigurator {
public:
    static orbit_determination::DifferentialCorrectorSettings
    parseDifferentialCorrectorSettings(const nlohmann::json& j);
    static orbit_determination::GaussIODSettings parseGaussIODSettings(
        const nlohmann::json& j);
    static orbit_determination::GoodingIOD::Settings parseGoodingIODSettings(
        const nlohmann::json& j);
    static orbit_determination::ExtendedKalmanFilter::Settings parseEKFSettings(
        const nlohmann::json& j);
};

/**
 * @brief Configuration manager for AstDyn
 *
 * Capable of parsing standard JSON input to automatically set up
 * library parameters such as integrators, propagators, and OD configurations.
 */
class Configurator : public DynamicsConfigurator, public OrbitFitConfigurator {
public:
    static astrometry::AstrometricSettings parseAstrometricSettings(
        const nlohmann::json& j);

    /**
     * @brief Load from standard stream
     */
    /// Fills settings from a JSON stream; on a parse error prints it and
    /// leaves settings unchanged.
    static void loadFromStream(std::istream& is, ConfiguredSettings& settings);

    /// Fills settings from a JSON string; on a parse error prints it and
    /// leaves settings unchanged.
    static void loadFromString(const std::string& json_string,
                               ConfiguredSettings& settings);

private:
    static void assign_settings(const nlohmann::json& j,
                                ConfiguredSettings& settings);
};

}  // namespace astdyn::core

#endif  // ASTDYN_CORE_CONFIGURATOR_HPP
