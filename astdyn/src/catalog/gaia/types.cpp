#include <astdyn/catalog/gaia/types.h>

#include <cmath>
#include <iomanip>
#include <sstream>
#include <vector>
#include <astdyn/math/Haversine.hpp>

namespace ioc {
namespace gaia {

namespace {

namespace k = type_constants;

bool is_in_sky(double ra, double dec) {
    return ra >= 0.0 && ra < k::FULL_TURN_DEG && dec >= -k::POLE_DEC_DEG &&
           dec <= k::POLE_DEC_DEG;
}

/// NaN fails every comparison, so it is never rejected here (as before).
bool is_outside_sky(double ra, double dec) {
    return ra < 0.0 || ra >= k::FULL_TURN_DEG || dec < -k::POLE_DEC_DEG ||
           dec > k::POLE_DEC_DEG;
}

bool is_implausible_magnitude(double g_mag) {
    return g_mag < k::BRIGHTEST_G_MAG || g_mag > k::FAINTEST_G_MAG;
}

void add_designation(std::vector<std::string>& designations,
                     const std::string& prefix, const std::string& value) {
    if (!value.empty()) designations.push_back(prefix + value);
}

std::string joined(const std::vector<std::string>& parts) {
    std::string result;
    for (size_t i = 0; i < parts.size(); ++i) {
        if (i > 0) result += " | ";
        result += parts[i];
    }
    return result;
}

/// Calendar day without the time.
struct CalendarDay {
    int year;
    int month;
    int day;
};

/// Calendar day that starts at the midnight numbered @p a (Meeus).
static CalendarDay calendar_day(int a) {
    const int b = a + k::CALENDAR_B_OFFSET;
    const int c = (b - k::CALENDAR_C_OFFSET) / k::DAYS_PER_JULIAN_YEAR;
    const int d = k::DAYS_PER_JULIAN_YEAR * c;
    const int e = (b - d) / k::MEAN_MONTH_DAYS;
    const int month =
        e - (e < k::FIRST_MONTH_OF_NEXT_YEAR ? 1 : k::MONTH_SHIFT_LATE);
    return {c - (month > k::JANUARY_FEBRUARY_END ? k::YEAR_OFFSET_EARLY
                                                 : k::YEAR_OFFSET_LATE),
            month, b - d - static_cast<int>(k::MEAN_MONTH_DAYS * e)};
}

}  // namespace

// =============================================================================
// GaiaStar Implementation
// =============================================================================

GaiaStar::GaiaStar() = default;

std::optional<GaiaStar> checked(const GaiaStar& star) {
    if (star.source_id <= 0 || is_outside_sky(star.ra, star.dec))
        return std::nullopt;
    if (is_implausible_magnitude(star.phot_g_mean_mag) ||
        star.parallax_error < 0.0)
        return std::nullopt;
    return star;
}

// uses-cert: ignore[CTF-011] deprecated signature, removed by 2027-03-01
bool GaiaStar::isValid() const { return checked(*this).has_value(); }

double GaiaStar::getBpRpColor() const {
    if (std::isnan(phot_bp_mean_mag) || std::isnan(phot_rp_mean_mag)) {
        return std::nan("");
    }
    return phot_bp_mean_mag - phot_rp_mean_mag;
}

std::string GaiaStar::getDesignation() const {
    std::ostringstream ss;
    ss << "Gaia DR3 " << source_id;
    return ss.str();
}

std::string GaiaStar::getAllDesignations() const {
    std::vector<std::string> designations{"Gaia DR3 " +
                                          std::to_string(source_id)};
    add_designation(designations, "SAO ", sao_designation);
    add_designation(designations, "TYC ", tycho2_designation);
    add_designation(designations, "HD ", hd_designation);
    add_designation(designations, "HIP ", hip_designation);
    add_designation(designations, "", common_name);
    return joined(designations);
}

// Gaia DR3 epoch is J2016.0 = JD 2457389.0 TCB, taken here as TDB.
GaiaStar GaiaStar::propagateToEpoch(double mjd_tdb) const {
    GaiaStar result = *this;
    const double MJD_GAIA_DR3 = k::JD_J2016 - k::JD_MINUS_MJD;
    double dt_years = (mjd_tdb - MJD_GAIA_DR3) / k::DAYS_PER_JULIAN_YEAR;
    if (std::abs(dt_years) < k::MIN_PROPAGATION_YEARS) return result;
    double cos_dec = std::cos(dec * M_PI / k::HALF_TURN_DEG);
    if (std::abs(cos_dec) > k::MIN_COS_DEC) {
        result.ra += (pmra * dt_years / k::MAS_PER_DEGREE) / cos_dec;
    }
    result.dec += (pmdec * dt_years / k::MAS_PER_DEGREE);
    return result;
}

// =============================================================================
// JulianDate Implementation
// =============================================================================

// Meeus algorithm; the JD starts at noon.
JulianDate JulianDate::fromCalendar(int year, int month, int day, double ut) {
    int a = (k::MEEUS_MONTH_SHIFT - month) / k::MONTHS_PER_YEAR;
    int y = year + k::MEEUS_YEAR_OFFSET - a;
    int m = month + k::MONTHS_PER_YEAR * a - k::MEEUS_MARCH_OFFSET;
    return JulianDate(
        static_cast<double>(
            day + (k::MEEUS_MONTH_DAYS * m + 2) / k::MEEUS_MONTH_DIVISOR +
            k::DAYS_PER_YEAR * y + y / k::LEAP_YEAR_EVERY - y / k::CENTURY +
            y / k::GREGORIAN_CYCLE - k::MEEUS_DAY_OFFSET) +
        ((ut / k::HOURS_PER_DAY) - k::HALF_DAY));
}

void JulianDate::toCalendar(int& year, int& month, int& day, double& ut) const {
    const double jd_midnight = jd + k::HALF_DAY;
    const CalendarDay date = calendar_day(static_cast<int>(jd_midnight));
    year = date.year;
    month = date.month;
    day = date.day;
    ut = (jd_midnight - static_cast<int>(jd_midnight)) * k::HOURS_PER_DAY;
}

// =============================================================================
// Utility Functions
// =============================================================================

GaiaRelease stringToRelease(const std::string& str) {
    if (str == "DR2") return GaiaRelease::DR2;
    if (str == "EDR3") return GaiaRelease::EDR3;
    if (str == "DR3") return GaiaRelease::DR3;
    throw GaiaException(ErrorCode::INVALID_PARAMS,
                        "Invalid Gaia release: " + str);
}

std::string releaseToString(GaiaRelease release) {
    switch (release) {
        case GaiaRelease::DR2:
            return "DR2";
        case GaiaRelease::EDR3:
            return "EDR3";
        case GaiaRelease::DR3:
            return "DR3";
        default:
            return "UNKNOWN";
    }
}

/// Haversine distance, in degrees.
double angularDistance(const EquatorialCoordinates& c1,
                       const EquatorialCoordinates& c2) {
    constexpr double DEG_TO_RAD = M_PI / k::HALF_TURN_DEG;
    const double dec1 = c1.dec * DEG_TO_RAD;
    const double dec2 = c2.dec * DEG_TO_RAD;
    return astdyn::math::haversine_rad(
               {c2.ra * DEG_TO_RAD - c1.ra * DEG_TO_RAD, dec2 - dec1}, dec1,
               dec2) /
           DEG_TO_RAD;
}

std::optional<EquatorialCoordinates> checked(
    const EquatorialCoordinates& coord) {
    if (!is_in_sky(coord.ra, coord.dec)) return std::nullopt;
    return coord;
}

std::optional<QueryParams> checked(const QueryParams& params) {
    if (params.radius <= 0.0 || params.radius > k::HALF_TURN_DEG)
        return std::nullopt;
    if (params.max_magnitude < 0.0 || params.max_magnitude > k::FAINTEST_G_MAG)
        return std::nullopt;
    if (!is_in_sky(params.ra_center, params.dec_center)) return std::nullopt;
    return params;
}

// Written so that NaN limits pass, as they always did.
std::optional<BoxRegion> checked(const BoxRegion& box) {
    if (box.ra_min < 0.0 || box.ra_max > k::FULL_TURN_DEG) return std::nullopt;
    if (box.dec_min < -k::POLE_DEC_DEG || box.dec_max > k::POLE_DEC_DEG)
        return std::nullopt;
    if (box.ra_min >= box.ra_max || box.dec_min >= box.dec_max)
        return std::nullopt;
    return box;
}

std::optional<CorridorQueryParams> checked(const CorridorQueryParams& params) {
    if (params.path.size() >= 2 && params.width > 0 && params.max_magnitude > 0)
        return params;
    return std::nullopt;
}

std::optional<OrbitQueryParams> checked(const OrbitQueryParams& params) {
    if (params.t_end > params.t_start && !params.polynomials.empty() &&
        params.width > 0)
        return params;
    return std::nullopt;
}

// uses-cert: ignore[CTF-011] deprecated signature, removed by 2027-03-01
bool isValidCoordinate(const EquatorialCoordinates& coord) {
    return checked(coord).has_value();
}

// uses-cert: ignore[CTF-011] deprecated signature, removed by 2027-03-01
bool isValidQueryParams(const QueryParams& params) {
    return checked(params).has_value();
}

// uses-cert: ignore[CTF-011] deprecated signature, removed by 2027-03-01
bool isValidBoxRegion(const BoxRegion& box) { return checked(box).has_value(); }

}  // namespace gaia
}  // namespace ioc
