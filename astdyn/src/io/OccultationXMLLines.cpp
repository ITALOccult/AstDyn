/**
 * @file OccultationXMLLines.cpp
 * @brief The lines of an occelmnt <Event>, as Occult4 writes them.
 */
#include "OccultationXMLLines.hpp"

#include "OccultationXMLFields.hpp"
#include "OccultationXMLLayout.hpp"

#include <cmath>
#include <iomanip>
#include <sstream>

namespace astdyn::io::occelmnt {
namespace {

std::string fixed(double value, int decimals) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(decimals) << value;
    return out.str();
}

std::string integer(int value) { return std::to_string(value); }

/// Star magnitudes as Occult4 writes them: always a number. A missing B or R
/// is derived from the other with Occult4's own relation; with neither, 0.00
/// -- the value its reader treats as "unknown". An empty field would be read
/// as 25 by Occult4 but is not guaranteed to be accepted by every reader.
struct MagnitudesBVR {
    double b, v, r;
};

/// A magnitude outside the usable range becomes 0, Occult4's "unknown".
double usable_or_zero(double mag) {
    const bool is_usable =
        mag > MIN_USABLE_MAG && mag < MAX_USABLE_MAG && mag != 0.0;
    return is_usable ? mag : 0.0;
}

MagnitudesBVR occult4_magnitudes(const OccultationEvent& event) {
    MagnitudesBVR mags{usable_or_zero(event.mag_b), usable_or_zero(event.mag_v),
                       usable_or_zero(event.mag_r)};
    const bool has_b = mags.b != 0.0, has_r = mags.r != 0.0;
    if (mags.v == 0.0 || has_b == has_r) return mags;
    if (has_r)
        mags.b = (BVR_V_FACTOR * mags.v - mags.r) / BVR_B_FACTOR;
    else
        mags.r = BVR_V_FACTOR * mags.v - BVR_B_FACTOR * mags.b;
    return mags;
}

/// Angle brought into [0, 360). Occult4 writes the mean anomaly from
/// radians already normalised; ours may be negative after a fit.
double within_full_turn(double angle_deg) {
    const double reduced_deg = std::fmod(angle_deg, FULL_TURN_DEG);
    return (reduced_deg < 0.0) ? reduced_deg + FULL_TURN_DEG : reduced_deg;
}

}  // namespace

std::string elements_line(const OccultationEvent& event) {
    const auto element = [](double value) {
        return fixed(value, ELEMENTS_DECIMALS);
    };
    return "    <Elements>" + event.elements_source + "," +
           fixed(event.duration_s, DURATION_DECIMALS) + "," +
           integer(event.year) + "," + integer(event.month) + "," +
           integer(event.day) + "," + element(event.ut_closest_h) + "," +
           element(event.x) + "," + element(event.y) + "," + element(event.dx) +
           "," + element(event.dy) + "," + element(event.d2x) + "," +
           element(event.d2y) + "," + element(event.d3x) + "," +
           element(event.d3y) + "</Elements>" + EOL;
}

std::string earth_line(const OccultationEvent& event) {
    return "    <Earth>" +
           fixed(event.substellar_lon_deg, SUBSTELLAR_DECIMALS) + "," +
           fixed(event.substellar_lat_deg, SUBSTELLAR_DECIMALS) + "," +
           fixed(event.subsolar_lon_deg, SUBSOLAR_DECIMALS) + "," +
           fixed(event.subsolar_lat_deg, SUBSOLAR_DECIMALS) + "," +
           (event.jwst ? "True" : "False") + "</Earth>" + EOL;
}

std::string star_line(const OccultationEvent& event) {
    const auto mags = occult4_magnitudes(event);
    return "    <Star>" + event.star_id + "," +
           fixed(event.star_ra_h, STAR_RA_DECIMALS) + "," +
           fixed(event.star_dec_deg, STAR_DEC_DECIMALS) + "," +
           fixed(mags.b, MAG_DECIMALS) + "," + fixed(mags.v, MAG_DECIMALS) +
           "," + fixed(mags.r, MAG_DECIMALS) + "," +
           fixed(event.star_diameter_mas, STAR_DIAMETER_DECIMALS) + "," +
           integer(event.double_star_code) + "," + event.k2_flag + "," +
           fixed(event.star_app_ra_h, STAR_RA_DECIMALS) + "," +
           fixed(event.star_app_dec_deg, STAR_DEC_DECIMALS) + "," +
           fixed(event.mag_drop_v, MAG_DECIMALS) + "," +
           fixed(event.mag_drop_r, MAG_DECIMALS) + "," +
           integer(event.mag_drops_adjusted) + "," +
           integer(event.bright_nearby_count) + "," +
           integer(event.total_nearby_count) + "</Star>" + EOL;
}

std::string object_line(const OccultationEvent& event) {
    // The trailing comma after MagR is Occult4's: it writes "{0:f2}," for both.
    return "    <Object>" + event.object_number + "," + event.object_name +
           "," + fixed(event.object_mag, MAG_DECIMALS) + "," +
           fixed(event.diameter_km, OBJECT_DIAMETER_DECIMALS) + "," +
           fixed(event.distance_au, DISTANCE_DECIMALS) + "," +
           integer(event.n_rings) + "," + integer(event.n_moons) + "," +
           fixed(event.d_ra_s_hr, RA_RATE_DECIMALS) + "," +
           fixed(event.d_dec_as_hr, DEC_RATE_DECIMALS) + "," + event.taxonomy +
           "," +
           fixed(event.diameter_uncertainty_km, DIAMETER_UNCERTAINTY_DECIMALS) +
           "," + integer(event.moon_in_planet_shadow) + "," +
           fixed(event.mag_v_asteroid, MAG_DECIMALS) + "," +
           fixed(event.mag_r_asteroid, MAG_DECIMALS) + ",</Object>" + EOL;
}

std::string orbit_line(const OccultationEvent& event) {
    const auto angle = [](double angle_deg) {
        return fixed(angle_deg, ORBIT_ANGLE_DECIMALS);
    };
    const auto shape = [](double value) {
        return fixed(value, ORBIT_SHAPE_DECIMALS);
    };
    return "    <Orbit>" + integer(static_cast<int>(event.equinox)) + "," +
           angle(within_full_turn(event.mean_anomaly_deg)) + "," +
           integer(event.epoch_year) + "," + integer(event.epoch_month) + "," +
           integer(event.epoch_day) + "," + angle(event.peri_deg) + "," +
           angle(event.node_deg) + "," + angle(event.inclination_deg) + "," +
           shape(event.eccentricity) + "," + shape(event.semi_major_axis_au) +
           "," + shape(event.perihelion_au) + "," +
           fixed(event.h0, H0_DECIMALS) + "," +
           fixed(event.coeff_log_r, LOG_R_DECIMALS) + "," +
           fixed(event.g_param, SLOPE_G_DECIMALS) + "</Orbit>" + EOL;
}

std::string errors_line(const OccultationEvent& event) {
    return "    <Errors>" +
           fixed(path_widths_record(event.err_path_widths),
                 PATH_WIDTH_DECIMALS) +
           "," + fixed(event.err_major_as, ELLIPSE_DECIMALS) + "," +
           fixed(event.err_minor_as, ELLIPSE_DECIMALS) + "," +
           fixed(event.err_pa_deg, POSITION_ANGLE_DECIMALS) + "," +
           fixed(event.err_1sigma_as, ELLIPSE_DECIMALS) + "," +
           event.error_basis + "," +
           fixed(event.reliability, RELIABILITY_DECIMALS) + "," +
           integer(event.duplicate_source) + "," + integer(event.non_gaia_pm) +
           "," + integer(event.pm_added_from_ucac4) + "</Errors>" + EOL;
}

std::string id_line(const OccultationEvent& event) {
    return "    <ID>" + event.event_id + "," +
           fixed(event.prediction_mjd, PREDICTION_MJD_DECIMALS) + "</ID>" + EOL;
}

}  // namespace astdyn::io::occelmnt
