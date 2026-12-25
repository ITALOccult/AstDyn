/**
 * @file OccultationXMLLayout.hpp
 * @brief Field layout, fallbacks and decimals of Occult4's occelmnt XML.
 *
 * Field order follows Occult4's published specification; see
 * OccultationEvent.hpp. A field missing or unparsable on reading takes the
 * fallback listed next to it.
 */
#ifndef ASTDYN_IO_OCCULTATION_XML_LAYOUT_HPP
#define ASTDYN_IO_OCCULTATION_XML_LAYOUT_HPP

#include "astdyn/astrometry/OccultationEvent.hpp"
#include "astdyn/core/MemberPointer.hpp"

#include <span>
#include <string>
#include <variant>

namespace astdyn::io::occelmnt {

using astdyn::astrometry::OccultationEvent;

/// The event member a comma-separated field is read into.
using EventMember = std::variant<MemberPointer<OccultationEvent, double>,
                                 MemberPointer<OccultationEvent, int>,
                                 MemberPointer<OccultationEvent, std::string>,
                                 MemberPointer<OccultationEvent, bool>>;

/// One field of a tag: where it goes and its value when missing.
struct FieldSpec {
    EventMember member;
    double fallback = 0.0;
};

/// One tag of an <Event>, with its fields in file order.
struct SectionSpec {
    const char* tag;
    std::span<const FieldSpec> fields;
};

/// Occult4 writes 99 for a star magnitude it does not know.
inline constexpr double UNKNOWN_STAR_MAG = 99.0;
/// -1 marks a check or a value that was not set.
inline constexpr double NOT_SET = -1.0;
/// Occult4's default slope parameter G of the H,G magnitude system.
inline constexpr double DEFAULT_SLOPE_G = 0.15;

/// The <Errors> path-width field is stored with an offset of one: Occult4
/// writes 60.015 for the 59.015 its page shows, and OccultWatcher Cloud shows
/// our unshifted 0.020 as -0.980. Zero stays zero: it means "not computed".
inline constexpr double PATH_WIDTH_OFFSET = 1.0;

/// Occult4 ends every line with CRLF (StreamWriter.WriteLine on Windows), and
/// its reader -- the one OccultWatcher shares -- scans the file line by line.
inline constexpr const char* EOL = "\r\n";

/// A star magnitude is usable if it lies in this range and is not zero.
inline constexpr double MIN_USABLE_MAG = -2.0;
inline constexpr double MAX_USABLE_MAG = 30.0;
/// Occult4's relation between the magnitudes: V = (R + 0.54 B) / 1.54.
inline constexpr double BVR_V_FACTOR = 1.54;
inline constexpr double BVR_B_FACTOR = 0.54;

inline constexpr double FULL_TURN_DEG = 360.0;

/// Decimals of each field, as Occult4's OccultationElements.XML_Elements().
inline constexpr int DURATION_DECIMALS = 2;
inline constexpr int ELEMENTS_DECIMALS = 7;
inline constexpr int SUBSTELLAR_DECIMALS = 4;
inline constexpr int SUBSOLAR_DECIMALS = 2;
inline constexpr int STAR_RA_DECIMALS = 8;
inline constexpr int STAR_DEC_DECIMALS = 7;
inline constexpr int MAG_DECIMALS = 2;
inline constexpr int STAR_DIAMETER_DECIMALS = 1;
inline constexpr int OBJECT_DIAMETER_DECIMALS = 3;
inline constexpr int DISTANCE_DECIMALS = 4;
inline constexpr int RA_RATE_DECIMALS = 3;
inline constexpr int DEC_RATE_DECIMALS = 2;
inline constexpr int DIAMETER_UNCERTAINTY_DECIMALS = 1;
inline constexpr int ORBIT_ANGLE_DECIMALS = 4;
inline constexpr int ORBIT_SHAPE_DECIMALS = 5;
inline constexpr int H0_DECIMALS = 2;
inline constexpr int LOG_R_DECIMALS = 1;
inline constexpr int SLOPE_G_DECIMALS = 2;
inline constexpr int PATH_WIDTH_DECIMALS = 3;
inline constexpr int ELLIPSE_DECIMALS = 4;
inline constexpr int POSITION_ANGLE_DECIMALS = 0;
inline constexpr int RELIABILITY_DECIMALS = 2;
inline constexpr int PREDICTION_MJD_DECIMALS = 4;

/// <Elements> source, duration, y, m, d, UT, x, y, dX, dY, d2X, d2Y, d3X, d3Y
inline const FieldSpec ELEMENTS_FIELDS[] = {
    {&OccultationEvent::elements_source},
    {&OccultationEvent::duration_s},
    {&OccultationEvent::year},
    {&OccultationEvent::month},
    {&OccultationEvent::day},
    {&OccultationEvent::ut_closest_h},
    {&OccultationEvent::x},
    {&OccultationEvent::y},
    {&OccultationEvent::dx},
    {&OccultationEvent::dy},
    {&OccultationEvent::d2x},
    {&OccultationEvent::d2y},
    {&OccultationEvent::d3x},
    {&OccultationEvent::d3y},
};

/// <Earth> SubstellarLong, SubstellarLat, SubsolarLong, SubsolarLat, JWST
inline const FieldSpec EARTH_FIELDS[] = {
    {&OccultationEvent::substellar_lon_deg},
    {&OccultationEvent::substellar_lat_deg},
    {&OccultationEvent::subsolar_lon_deg},
    {&OccultationEvent::subsolar_lat_deg},
    {&OccultationEvent::jwst},
};

inline const FieldSpec STAR_FIELDS[] = {
    {&OccultationEvent::star_id},
    {&OccultationEvent::star_ra_h},
    {&OccultationEvent::star_dec_deg},
    {&OccultationEvent::mag_b, UNKNOWN_STAR_MAG},
    {&OccultationEvent::mag_v, UNKNOWN_STAR_MAG},
    {&OccultationEvent::mag_r, UNKNOWN_STAR_MAG},
    {&OccultationEvent::star_diameter_mas},
    {&OccultationEvent::double_star_code},
    {&OccultationEvent::k2_flag},
    {&OccultationEvent::star_app_ra_h},
    {&OccultationEvent::star_app_dec_deg},
    {&OccultationEvent::mag_drop_v},
    {&OccultationEvent::mag_drop_r},
    {&OccultationEvent::mag_drops_adjusted},
    {&OccultationEvent::bright_nearby_count, NOT_SET},
    {&OccultationEvent::total_nearby_count, NOT_SET},
};

inline const FieldSpec OBJECT_FIELDS[] = {
    {&OccultationEvent::object_number},
    {&OccultationEvent::object_name},
    {&OccultationEvent::object_mag},
    {&OccultationEvent::diameter_km},
    {&OccultationEvent::distance_au},
    {&OccultationEvent::n_rings},
    {&OccultationEvent::n_moons},
    {&OccultationEvent::d_ra_s_hr},
    {&OccultationEvent::d_dec_as_hr},
    {&OccultationEvent::taxonomy},
    {&OccultationEvent::diameter_uncertainty_km},
    {&OccultationEvent::moon_in_planet_shadow},
    {&OccultationEvent::mag_v_asteroid},
    {&OccultationEvent::mag_r_asteroid},
};

/// <Orbit> equinox, MA, yr, month, day, peri, node, i, e, a, q, H0, LogR, G
inline const FieldSpec ORBIT_FIELDS[] = {
    {&OccultationEvent::equinox},
    {&OccultationEvent::mean_anomaly_deg},
    {&OccultationEvent::epoch_year},
    {&OccultationEvent::epoch_month},
    {&OccultationEvent::epoch_day},
    {&OccultationEvent::peri_deg},
    {&OccultationEvent::node_deg},
    {&OccultationEvent::inclination_deg},
    {&OccultationEvent::eccentricity},
    {&OccultationEvent::semi_major_axis_au},
    {&OccultationEvent::perihelion_au},
    {&OccultationEvent::h0},
    {&OccultationEvent::coeff_log_r},
    {&OccultationEvent::g_param, DEFAULT_SLOPE_G},
};

/// The first field is the path-width record, offset by PATH_WIDTH_OFFSET.
inline const FieldSpec ERRORS_FIELDS[] = {
    {&OccultationEvent::err_path_widths},
    {&OccultationEvent::err_major_as},
    {&OccultationEvent::err_minor_as},
    {&OccultationEvent::err_pa_deg},
    {&OccultationEvent::err_1sigma_as},
    {&OccultationEvent::error_basis},
    {&OccultationEvent::reliability, NOT_SET},
    {&OccultationEvent::duplicate_source, NOT_SET},
    {&OccultationEvent::non_gaia_pm, NOT_SET},
    {&OccultationEvent::pm_added_from_ucac4, NOT_SET},
};

/// <ID> id, MJD of the prediction calculation
inline const FieldSpec ID_FIELDS[] = {
    {&OccultationEvent::event_id},
    {&OccultationEvent::prediction_mjd},
};

inline const SectionSpec EVENT_SECTIONS[] = {
    {"Elements", ELEMENTS_FIELDS},
    {"Earth", EARTH_FIELDS},
    {"Star", STAR_FIELDS},
    {"Object", OBJECT_FIELDS},
    {"Orbit", ORBIT_FIELDS},
    {"Errors", ERRORS_FIELDS},
    {"ID", ID_FIELDS},
};

}  // namespace astdyn::io::occelmnt

#endif  // ASTDYN_IO_OCCULTATION_XML_LAYOUT_HPP
