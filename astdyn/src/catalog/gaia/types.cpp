#include <astdyn/catalog/gaia/types.h>

#include <cmath>
#include <iomanip>
#include <sstream>
#include <vector>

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

}  // namespace

// =============================================================================
// GaiaStar Implementation
// =============================================================================

GaiaStar::GaiaStar()
    : source_id(0),
      ra(0.0),
      dec(0.0),
      parallax(0.0),
      parallax_error(0.0),
      pmra(0.0),
      pmdec(0.0),
      pmra_error(0.0),
      pmdec_error(0.0),
      phot_g_mean_mag(0.0),
      phot_bp_mean_mag(0.0),
      phot_rp_mean_mag(0.0),
      bp_rp(0.0),
      astrometric_excess_noise(0.0),
      astrometric_chi2_al(0.0),
      visibility_periods_used(0),
      ruwe(0.0) {}

bool GaiaStar::isValid() const {
    return source_id > 0 && !is_outside_sky(ra, dec) &&
           !is_implausible_magnitude(phot_g_mean_mag) &&
           !(parallax_error < 0.0);
}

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
    double jd = day + (k::MEEUS_MONTH_DAYS * m + 2) / k::MEEUS_MONTH_DIVISOR +
                k::DAYS_PER_YEAR * y + y / k::LEAP_YEAR_EVERY - y / k::CENTURY +
                y / k::GREGORIAN_CYCLE - k::MEEUS_DAY_OFFSET;
    jd += (ut / k::HOURS_PER_DAY) - k::HALF_DAY;
    return JulianDate(jd);
}

void JulianDate::toCalendar(int& year, int& month, int& day, double& ut) const {
    double jd_midnight = jd + k::HALF_DAY;
    int a = static_cast<int>(jd_midnight);
    int b = a + k::CALENDAR_B_OFFSET;
    int c = (b - k::CALENDAR_C_OFFSET) / k::DAYS_PER_JULIAN_YEAR;
    int d = k::DAYS_PER_JULIAN_YEAR * c;
    int e = (b - d) / k::MEAN_MONTH_DAYS;
    day = b - d - static_cast<int>(k::MEAN_MONTH_DAYS * e);
    month = e - (e < k::FIRST_MONTH_OF_NEXT_YEAR ? 1 : k::MONTH_SHIFT_LATE);
    year = c - (month > k::JANUARY_FEBRUARY_END ? k::YEAR_OFFSET_EARLY
                                                : k::YEAR_OFFSET_LATE);
    ut = (jd_midnight - a) * k::HOURS_PER_DAY;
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
    double ra1 = c1.ra * DEG_TO_RAD;
    double dec1 = c1.dec * DEG_TO_RAD;
    double ra2 = c2.ra * DEG_TO_RAD;
    double dec2 = c2.dec * DEG_TO_RAD;
    double dra = ra2 - ra1;
    double ddec = dec2 - dec1;
    double a = std::sin(ddec / 2.0) * std::sin(ddec / 2.0) +
               std::cos(dec1) * std::cos(dec2) * std::sin(dra / 2.0) *
                   std::sin(dra / 2.0);
    double c = 2.0 * std::atan2(std::sqrt(a), std::sqrt(1.0 - a));
    return c / DEG_TO_RAD;
}

bool isValidCoordinate(const EquatorialCoordinates& coord) {
    return is_in_sky(coord.ra, coord.dec);
}

bool isValidQueryParams(const QueryParams& params) {
    if (params.radius <= 0.0 || params.radius > k::HALF_TURN_DEG) return false;
    if (params.max_magnitude < 0.0 || params.max_magnitude > k::FAINTEST_G_MAG)
        return false;
    EquatorialCoordinates center(params.ra_center, params.dec_center);
    return isValidCoordinate(center);
}

bool isValidBoxRegion(const BoxRegion& box) {
    if (box.ra_min < 0.0 || box.ra_max > k::FULL_TURN_DEG) return false;
    if (box.dec_min < -k::POLE_DEC_DEG || box.dec_max > k::POLE_DEC_DEG)
        return false;
    // Written as negations so that NaN limits pass, as they always did.
    return !(box.ra_min >= box.ra_max) && !(box.dec_min >= box.dec_max);
}

}  // namespace gaia
}  // namespace ioc
