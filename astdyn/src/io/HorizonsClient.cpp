#include "astdyn/io/HorizonsClient.hpp"

#include <curl/curl.h>

#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>

#include "HorizonsClientConstants.hpp"
#include "HorizonsText.hpp"
#include "HttpTransfer.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::io {

using namespace astdyn::io::horizons;

namespace {

/// Initializes libcurl, once per process: see its only (static) object.
struct CurlLibrary {
    CurlLibrary() { curl_global_init(CURL_GLOBAL_DEFAULT); }
};

size_t write_callback(void* contents, size_t size, size_t nmemb,
                      void* userp) {
    ((std::string*)userp)->append((char*)contents, size * nmemb);
    return size * nmemb;
}

std::string url_encode(const std::string& value) {
    CURL* curl = curl_easy_init();
    if (!curl) return value;
    char* output = curl_easy_escape(curl, value.c_str(), value.length());
    if (!output) {
        curl_easy_cleanup(curl);
        return value;
    }
    std::string res(output);
    curl_free(output);
    curl_easy_cleanup(curl);
    return res;
}

// Un numero secco puo' essere letto da Horizons come corpo maggiore:
// COMMAND='1' e' Mercurio, COMMAND='1;' e' (1) Ceres. Il punto e virgola
// finale forza la ricerca fra i corpi minori.
std::string format_command(const std::string& target) {
    if (!target.empty() &&
        target.find_first_not_of("0123456789") == std::string::npos) {
        return target + ";";
    }
    return target;
}

/// Base URL, JSON format and the target.
std::string command_query(const std::string& base_url,
                          const std::string& target) {
    return base_url + "?format=json&COMMAND='" +
           url_encode(format_command(target)) + "'";
}

/// One-step window starting at mjd.
std::string time_window(double mjd) {
    return "&START_TIME='" +
           HorizonsClient::format_julian_date(mjd + MJD_TO_JD_START) + "'" +
           "&STOP_TIME='" +
           HorizonsClient::format_julian_date(mjd + MJD_TO_JD_STOP) + "'";
}

/// GM of the centre: the Earth for geocentric vectors, else the Sun.
double center_gm_km3_s2(const std::string& center) {
    return (center.find("399") != std::string::npos) ? constants::GM_EARTH
                                                     : constants::GM_SUN;
}

}  // namespace

HorizonsRequests::HorizonsRequests(const Config& config) : config_(config) {
    static const CurlLibrary initialized;
}

HorizonsRequests::~HorizonsRequests() {}

std::expected<std::string, HorizonsError> HorizonsRequests::fetch_url(
    const std::string& url) {
    require_network_access("JPL Horizons");
    CURL* curl = curl_easy_init();
    if (!curl) return std::unexpected(HorizonsError::NetworkError);

    std::string readBuffer;
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, write_callback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &readBuffer);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, config_.timeout_seconds);

    const bool is_answered = is_transferred(curl, "JPL Horizons");
    curl_easy_cleanup(curl);

    if (!is_answered) return std::unexpected(HorizonsError::NetworkError);
    return readBuffer;
}

// --- Query Implementations ---

std::expected<physics::KeplerianStateTyped<core::ECLIPJ2000>, HorizonsError>
HorizonsClient::query_elements(const std::string& target,
                               const time::EpochTDB& epoch) {
    auto raw = fetch_url(build_elements_url(target, epoch));
    if (!raw) return std::unexpected(raw.error());
    try {
        auto block = soe_block(result_text(*raw));
        if (!block) return std::unexpected(block.error());
        auto elements = elements_in(*block);
        if (!elements) return std::unexpected(elements.error());
        return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            epoch, *elements, physics::GravitationalParameter::sun());
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

std::expected<physics::CartesianStateTyped<core::GCRF>, HorizonsError>
HorizonsClient::query_vectors(const std::string& target,
                              const time::EpochTDB& epoch,
                              const std::string& center) {
    auto raw = fetch_url(build_vectors_url(target, epoch, center));
    if (!raw) return std::unexpected(raw.error());
    try {
        auto block = soe_block(result_text(*raw));
        if (!block) return std::unexpected(block.error());
        auto components = vectors_in(*block);
        if (!components) return std::unexpected(components.error());
        return physics::CartesianStateTyped<core::GCRF>::from_si(
            epoch, *components,
            physics::GravitationalParameter::from_si(
                center_gm_km3_s2(center) * M3_PER_KM3));
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

std::expected<astrometry::AstrometricObservation, HorizonsError>
HorizonsClient::query_observation(const std::string& target,
                                  const time::EpochTDB& epoch,
                                  const std::string& observer) {
    auto raw = fetch_url(build_observer_url(target, epoch, observer));
    if (!raw) return std::unexpected(raw.error());
    try {
        auto values = observer_values(result_text(*raw));
        if (!values) return std::unexpected(values.error());
        return astrometry::AstrometricObservation(
            astrometry::RightAscension::from_rad(values->ra_rad),
            astrometry::Declination::from_rad(values->dec_rad),
            physics::Distance::from_au(values->delta_au));
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

std::expected<PhysicalProperties, HorizonsError>
HorizonsClient::query_physical_properties(const std::string& target) {
    auto raw = fetch_url(command_query(config_.base_url, target) +
                         "&OBJ_DATA='YES'&MAKE_EPHEM='NO'");
    if (!raw) return std::unexpected(raw.error());
    try {
        return physical_properties(result_text(*raw));
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

// --- URL Builders ---

std::string HorizonsRequests::format_julian_date(double julian_date) {
    std::ostringstream ss;
    ss << "JD" << std::fixed << std::setprecision(JULIAN_DATE_DIGITS)
       << julian_date;
    return ss.str();
}

std::string HorizonsRequests::build_elements_url(const std::string& target,
                                                 const time::EpochTDB& epoch) {
    return command_query(config_.base_url, target) +
           "&OBJ_DATA='NO'&MAKE_EPHEM='YES'&EPHEM_TYPE='ELEMENTS'"
           "&CENTER='500@10'" +
           time_window(epoch.mjd()) + "&STEP_SIZE='1d'&OUT_UNITS='AU-D'";
}

std::string HorizonsRequests::build_vectors_url(const std::string& target,
                                                const time::EpochTDB& epoch,
                                                const std::string& center) {
    std::string url = command_query(config_.base_url, target) +
                      "&OBJ_DATA='YES'&MAKE_EPHEM='YES'&EPHEM_TYPE='VECTORS'" +
                      "&CENTER='" + url_encode(center) + "'" +
                      time_window(epoch.mjd()) +
                      "&STEP_SIZE='1d'&REF_PLANE='FRAME'&REF_SYSTEM='ICRF'"
                      "&CSV_FORMAT='NO'&VEC_TABLE='2'";
    std::cout << "[Horizons] Query URL: " << url << "\n";
    return url;
}

std::string HorizonsRequests::build_observer_url(const std::string& target,
                                                 const time::EpochTDB& epoch,
                                                 const std::string& observer) {
    auto epoch_utc = time::to_utc(epoch);
    return command_query(config_.base_url, target) +
           "&OBJ_DATA='NO'&MAKE_EPHEM='YES'&EPHEM_TYPE='OBSERVER'&CENTER='" +
           observer + "'" + time_window(epoch_utc.mjd()) +
           "&STEP_SIZE='1d'&QUANTITIES='1,20'&EXTRA_PREC='YES'";
}

}  // namespace astdyn::io
