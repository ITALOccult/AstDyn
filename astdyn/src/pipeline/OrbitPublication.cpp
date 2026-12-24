/**
 * @file OrbitPublication.cpp
 * @brief ITALOccult orbits as .eq1 files, with what changed since the last.
 */
#include "astdyn/pipeline/OrbitPublication.hpp"

#include <cmath>
#include <cstdio>

#include "OrbitPublicationConstants.hpp"
#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/io/Eq1Writer.hpp"
#include "astdyn/pipeline/OrbitNongrav.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::pipeline {
namespace {

using Vector6d = Eigen::Matrix<double, STATE_SIZE, 1>;

using namespace orbit_publication;

double degrees_in_turn(double angle_rad) {
    const double deg = std::fmod(angle_rad * constants::RAD_TO_DEG,
                                 FULL_TURN_DEG);
    return deg < 0.0 ? deg + FULL_TURN_DEG : deg;
}

/// a [AU], h, k, p, q, lambda [deg]: the EQU record.
Vector6d equinoctial_values(const KeplerianElements& kepler) {
    const double node = kepler.node.to_rad();
    const double perihelion = node + kepler.omega.to_rad();
    const double tan_half_i = std::tan(kepler.i.to_rad() / 2.0);
    Vector6d values;
    values << kepler.a.to_au(), kepler.e * std::sin(perihelion),
        kepler.e * std::cos(perihelion), tan_half_i * std::sin(node),
        tan_half_i * std::cos(node),
        degrees_in_turn(kepler.M.to_rad() + perihelion);
    return values;
}

/// The inverse of eq1_cartesian_covariance().
astdyn::Matrix6d equinoctial_covariance(const io::AstDysOrbit& orbit,
                                        const astdyn::Matrix6d& cartesian) {
    const astdyn::Matrix6d inverse = eq1_cartesian_jacobian(orbit).inverse();
    return inverse * cartesian * inverse.transpose();
}

/// Empty when the photocentre was not asked for (profile legacy).
std::string photocentre_summary(const astrometry::OrbitUsed& fit) {
    if (fit.is_gaia_diameter_missing)
        return ", Gaia photocentre no (diameter not measured)";
    if (fit.gaia_photocentre_diameter_km <= 0.0) return {};
    char text[LINE_BUFFER_SIZE];
    std::snprintf(text, sizeof text, ", Gaia photocentre for %.1f km",
                  fit.gaia_photocentre_diameter_km);
    return text;
}

}  // namespace

std::string fit_summary(const astrometry::OrbitUsed& fit) {
    const auto yes_no = [](bool value) { return value ? "yes" : "no"; };
    char text[LINE_BUFFER_SIZE];
    std::snprintf(text, sizeof text,
                  "observations %d, rejected %d, RMS %.3f arcsec, Gaia FPR %s",
                  fit.observation_count, fit.rejected_count, fit.rms_arcsec,
                  yes_no(fit.has_gaia_fpr));
    return text + photocentre_summary(fit);
}

io::AstDysOrbit astdys_orbit_of(const LoadedOrbit& orbit) {
    io::AstDysOrbit out;
    out.elements = equinoctial_values(orbit.elements);
    out.epoch_mjd_tt = time::tdb_to_tt(orbit.elements.epoch.mjd());
    if (orbit.h_and_g) {
        out.has_magnitude = true;
        out.h_mag = orbit.h_and_g->first;
        out.g_slope = orbit.h_and_g->second;
    }
    if (orbit.covariance_au_day)
        out.covariance = equinoctial_covariance(out, *orbit.covariance_au_day);
    if (orbit.nongrav) set_nongrav_records(out, *orbit.nongrav);
    return out;
}

std::string published_eq1(const std::string& name, const LoadedOrbit& orbit,
                          const PublicationHeader& header) {
    std::vector<std::string> comments{
        orbit.source + " orbit, fitted " + header.fit_date_utc +
            " (fit.profile " + header.profile + ")",
        fit_summary(orbit.fit)};
    if (orbit.nongrav && !orbit.nongrav->fitted.empty())
        comments.push_back("fitted " + nongrav_summary(*orbit.nongrav));
    return io::format_eq1(name, astdys_orbit_of(orbit), comments);
}

}  // namespace astdyn::pipeline
