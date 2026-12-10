/**
 * @file DE441Provider.cpp
 * @brief Implementation of JPL DE441 ephemeris provider (Native Reader)
 * @author AstDyn Team
 * @date 2025-12-09
 */

#include "astdyn/ephemeris/DE441Provider.hpp"
#include "astdyn/io/SPKReader.hpp"
#include <cmath>
#include <iostream>
#include "astdyn/core/Constants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"

namespace astdyn::ephemeris {

namespace {

/// SPK vectors are in km and km/s; the typed vectors are SI.
template <typename Quantity>
math::Vector3<core::GCRF, Quantity> from_km(const Eigen::Vector3d& value_km) {
    return math::Vector3<core::GCRF, Quantity>::from_si(
        value_km.x() * constants::METERS_PER_KM,
        value_km.y() * constants::METERS_PER_KM,
        value_km.z() * constants::METERS_PER_KM);
}

}  // namespace

int DE441Provider::bodyToNAIFId(CelestialBody body) const {
    const int code = static_cast<int>(body);
    const bool is_barycentre =
        code >= NAIF_MERCURY_BARYCENTER && code <= NAIF_SUN_CODE;
    if (body == CelestialBody::EARTH) return NAIF_EARTH;
    if (is_barycentre || code == NAIF_MOON) return code;
    throw std::invalid_argument("Unknown celestial body ID: " +
                                std::to_string(code));
}

DE441Provider::DE441Provider(const std::string& bsp_file)
    : bsp_file_(bsp_file) {
    try {
        reader_ = std::make_unique<io::SPKReader>(bsp_file);
        loaded_ = true;
    } catch (const std::exception& e) {
        loaded_ = false;
        throw std::runtime_error("Failed to load DE441: " +
                                 std::string(e.what()));
    }
}

DE441Provider::~DE441Provider() = default;

Eigen::Matrix<double, STATE_SIZE, 1> DE441Provider::readState(
    CelestialBody body, time::EpochTDB t) const {
    if (!loaded_) throw std::runtime_error("DE441 not loaded");
    const int target = bodyToNAIFId(body);
    const double et_s =
        (t.jd() - constants::JD2000) * constants::SECONDS_PER_DAY;
    try {
        if (target == NAIF_EARTH || target == NAIF_MOON)
            return barycentre_relative_state(target, et_s);
        return reader_->getState(target, et_s);
    } catch (const std::exception& e) {
        throw std::runtime_error("Native SPK Error: " + std::string(e.what()));
    }
}

Eigen::Matrix<double, STATE_SIZE, 1> DE441Provider::barycentre_relative_state(
    int target, double et_s) const {
    // Without the body's segment the code used to return the EMB itself: the
    // Earth ~4700 km off, the Moon ~380000 km off, and no message.
    Eigen::VectorXd relative_km;
    try {
        relative_km = reader_->getState(target, et_s);
    } catch (const std::exception& e) {
        throw std::runtime_error(
            "SPK has no segment for NAIF " + std::to_string(target) +
            " relative to the Earth-Moon barycentre (" + e.what() +
            "); the EMB is not used in its place");
    }
    return relative_km + reader_->getState(NAIF_EARTH_MOON_BARYCENTER, et_s);
}

math::Vector3<core::GCRF, physics::Distance> DE441Provider::getPosition(
    CelestialBody body, time::EpochTDB t) {
    const Eigen::Matrix<double, STATE_SIZE, 1> state_km = readState(body, t);
    return from_km<physics::Distance>(state_km.head<SPACE_DIMENSIONS>());
}

math::Vector3<core::GCRF, physics::Velocity> DE441Provider::getVelocity(
    CelestialBody body, time::EpochTDB t) {
    const Eigen::Matrix<double, STATE_SIZE, 1> state_km = readState(body, t);
    return from_km<physics::Velocity>(state_km.tail<SPACE_DIMENSIONS>());
}

physics::CartesianStateTyped<core::GCRF> DE441Provider::getState(
    CelestialBody body, time::EpochTDB t) {
    const Eigen::Matrix<double, STATE_SIZE, 1> state_km = readState(body, t);
    return physics::CartesianStateTyped<core::GCRF>::from_si(
        t, from_km<physics::Distance>(state_km.head<SPACE_DIMENSIONS>()),
        from_km<physics::Velocity>(state_km.tail<SPACE_DIMENSIONS>()));
}

}  // namespace astdyn::ephemeris
