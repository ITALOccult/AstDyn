#include "astdyn/io/HorizonsClient.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/time/TimeScale.hpp"
#include <curl/curl.h>
#include <nlohmann/json.hpp>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <regex>
#include <cmath>
#include <mutex>

namespace astdyn::io {

static std::once_flag curl_init_flag;
static void global_curl_init() { curl_global_init(CURL_GLOBAL_DEFAULT); }

using json = nlohmann::json;

// --- CURL Helpers ---
static size_t write_callback(void* contents, size_t size, size_t nmemb,
                             void* userp) {
    ((std::string*)userp)->append((char*)contents, size * nmemb);
    return size * nmemb;
}

static std::string url_encode(const std::string& value) {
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

static std::string format_command(const std::string& target) {
    // Un numero secco puo' essere letto da Horizons come corpo maggiore:
    // COMMAND='1' e' Mercurio, COMMAND='1;' e' (1) Ceres. Il punto e virgola
    // finale forza la ricerca fra i corpi minori.
    if (!target.empty() &&
        target.find_first_not_of("0123456789") == std::string::npos) {
        return target + ";";
    }
    return target;
}

HorizonsClient::HorizonsClient(const Config& config) : config_(config) {
    std::call_once(curl_init_flag, global_curl_init);
}

HorizonsClient::~HorizonsClient() {}

std::expected<std::string, HorizonsError> HorizonsClient::fetch_url(
    const std::string& url) {
    require_network_access("JPL Horizons");
    CURL* curl = curl_easy_init();
    if (!curl) return std::unexpected(HorizonsError::NetworkError);

    std::string readBuffer;
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, write_callback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &readBuffer);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, config_.timeout_seconds);

    CURLcode res = curl_easy_perform(curl);
    curl_easy_cleanup(curl);

    if (res != CURLE_OK) return std::unexpected(HorizonsError::NetworkError);
    return readBuffer;
}

// --- Query Implementations ---

std::expected<physics::KeplerianStateTyped<core::ECLIPJ2000>, HorizonsError>
HorizonsClient::query_elements(const std::string& target,
                               const time::EpochTDB& epoch) {
    auto raw = fetch_url(build_elements_url(target, epoch));
    if (!raw) return std::unexpected(raw.error());
    try {
        auto res = json::parse(*raw)["result"].get<std::string>();
        size_t start = res.find("$$SOE");
        if (start == std::string::npos)
            return std::unexpected(HorizonsError::TargetNotFound);
        std::string block = res.substr(start);

        auto a = parse_token(block, "A =");
        auto ec = parse_token(block, "EC=");
        auto in_ = parse_token(block, "IN=");
        auto om = parse_token(block, "OM=");
        auto w = parse_token(block, "W =");
        auto ma = parse_token(block, "MA=");
        if (!a || !ec || !in_ || !om || !w || !ma)
            return std::unexpected(HorizonsError::ParsingError);
        return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            epoch, {*a, *ec, *in_, *om, *w, *ma},
            physics::GravitationalParameter::sun());
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

std::expected<double, HorizonsError> HorizonsClient::parse_token(
    const std::string& text, const std::string& token) {
    size_t pos = text.find(token);
    if (pos == std::string::npos)
        return std::unexpected(HorizonsError::ParsingError);
    size_t num_pos = text.find_first_of("0123456789+-.", pos + token.length());
    if (num_pos == std::string::npos)
        return std::unexpected(HorizonsError::ParsingError);
    try {
        return std::stod(text.substr(num_pos));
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
        auto res = json::parse(*raw)["result"].get<std::string>();
        size_t start = res.find("$$SOE");
        if (start == std::string::npos)
            return std::unexpected(HorizonsError::TargetNotFound);
        std::string block = res.substr(start);
        auto x = parse_token(block, " X =");
        auto y = parse_token(block, " Y =");
        auto z = parse_token(block, " Z =");
        auto vx = parse_token(block, " VX=");
        auto vy = parse_token(block, " VY=");
        auto vz = parse_token(block, " VZ=");
        if (!x || !y || !z || !vx || !vy || !vz)
            return std::unexpected(HorizonsError::ParsingError);
        double gm = (center.find("399") != std::string::npos)
                        ? constants::GM_EARTH
                        : constants::GM_SUN;
        return physics::CartesianStateTyped<core::GCRF>::from_si(
            epoch,
            {*x * 1000.0, *y * 1000.0, *z * 1000.0, *vx * 1000.0, *vy * 1000.0,
             *vz * 1000.0},
            physics::GravitationalParameter::from_si(gm * 1e9));
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

std::expected<astrometry::AstrometricObservation, HorizonsError>
HorizonsClient::query_observation(const std::string& target,
                                  const time::EpochTDB& epoch,
                                  const std::string& observer) {
    auto url = build_observer_url(target, epoch, observer);
    auto raw = fetch_url(url);
    if (!raw) return std::unexpected(raw.error());

    try {
        auto data = json::parse(*raw);
        std::string result = data["result"];

        size_t start = result.find("$$SOE");
        if (start == std::string::npos)
            return std::unexpected(HorizonsError::TargetNotFound);

        size_t line_start = result.find('\n', start);
        std::string line = result.substr(line_start + 1);
        std::istringstream iss(line);
        std::string date, time;
        iss >> date >> time;

        std::string ra_h, ra_m, ra_s;
        std::string dec_d, dec_m, dec_s;
        iss >> ra_h >> ra_m >> ra_s >> dec_d >> dec_m >> dec_s;

        double ra = (std::stod(ra_h) + std::stod(ra_m) / 60.0 +
                     std::stod(ra_s) / 3600.0) *
                    15.0 * constants::DEG_TO_RAD;

        bool negative = (dec_d.find('-') != std::string::npos);
        double d_deg = std::abs(std::stod(dec_d));
        double dec =
            (d_deg + std::stod(dec_m) / 60.0 + std::stod(dec_s) / 3600.0) *
            constants::DEG_TO_RAD;
        if (negative) dec = -dec;

        double delta;
        iss >> delta;

        return astrometry::AstrometricObservation(
            astrometry::RightAscension::from_rad(ra),
            astrometry::Declination::from_rad(dec),
            physics::Distance::from_au(delta));
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

// --- URL Builders ---

std::string HorizonsClient::format_julian_date(double julian_date) {
    std::ostringstream ss;
    ss << "JD" << std::fixed << std::setprecision(9) << julian_date;
    return ss.str();
}

std::string HorizonsClient::build_elements_url(const std::string& target,
                                               const time::EpochTDB& epoch) {
    std::stringstream ss;
    ss << config_.base_url << "?format=json&COMMAND='"
       << url_encode(format_command(target)) << "'"
       << "&OBJ_DATA='NO'&MAKE_EPHEM='YES'&EPHEM_TYPE='ELEMENTS'&CENTER='500@"
          "10'"
       << "&START_TIME='" << format_julian_date(epoch.mjd() + 2400000.5) << "'"
       << "&STOP_TIME='" << format_julian_date(epoch.mjd() + 2400000.6) << "'"
       << "&STEP_SIZE='1d'&OUT_UNITS='AU-D'";
    return ss.str();
}

std::string HorizonsClient::build_vectors_url(const std::string& target,
                                              const time::EpochTDB& epoch,
                                              const std::string& center) {
    std::stringstream ss;
    ss << config_.base_url << "?format=json&COMMAND='"
       << url_encode(format_command(target)) << "'"
       << "&OBJ_DATA='YES'&MAKE_EPHEM='YES'&EPHEM_TYPE='VECTORS'" << "&CENTER='"
       << url_encode(center) << "'" << "&START_TIME='"
       << format_julian_date(epoch.mjd() + 2400000.5) << "'" << "&STOP_TIME='"
       << format_julian_date(epoch.mjd() + 2400000.6) << "'"
       << "&STEP_SIZE='1d'&REF_PLANE='FRAME'&REF_SYSTEM='ICRF'&CSV_FORMAT='NO'&"
          "VEC_TABLE='2'";

    std::cout << "[Horizons] Query URL: " << ss.str() << "\n";
    return ss.str();
}

std::string HorizonsClient::build_observer_url(const std::string& target,
                                               const time::EpochTDB& epoch,
                                               const std::string& observer) {
    std::stringstream ss;
    auto epoch_utc = time::to_utc(epoch);
    ss << config_.base_url << "?format=json&COMMAND='"
       << url_encode(format_command(target)) << "'"
       << "&OBJ_DATA='NO'&MAKE_EPHEM='YES'&EPHEM_TYPE='OBSERVER'&CENTER='"
       << observer << "'" << "&START_TIME='"
       << format_julian_date(epoch_utc.mjd() + 2400000.5) << "'"
       << "&STOP_TIME='" << format_julian_date(epoch_utc.mjd() + 2400000.6)
       << "'" << "&STEP_SIZE='1d'&QUANTITIES='1,20'&EXTRA_PREC='YES'";
    return ss.str();
}

}  // namespace astdyn::io

namespace astdyn::io {

std::expected<PhysicalProperties, HorizonsError>
HorizonsClient::query_physical_properties(const std::string& target) {
    std::stringstream ss;
    ss << config_.base_url << "?format=json&COMMAND='"
       << url_encode(format_command(target)) << "'"
       << "&OBJ_DATA='YES'&MAKE_EPHEM='NO'";

    auto raw = fetch_url(ss.str());
    if (!raw) return std::unexpected(raw.error());

    try {
        auto data = json::parse(*raw);
        std::string result = data["result"];
        PhysicalProperties props;

        // Designation, from the header line:
        //   JPL/HORIZONS   820987 (2015 BK290)   2026-Jul-15 05:57:57
        // The parentheses are the anchor; the number alone is already known.
        {
            static const std::regex re_name(
                R"(JPL/HORIZONS\s+\S+\s+\(([^)]+)\))");
            std::smatch m;
            if (std::regex_search(result, m, re_name)) props.name = m[1].str();
        }

        // Use regex for robust finding.
        //
        // The \b matters: without it, "H\s*=" also matches inside "EPOCH=",
        // which appears earlier in the Horizons block, so regex_search returned
        // the osculating epoch (e.g. 2458898.5) as the absolute magnitude.
        std::regex h_regex(R"(\bH\s*=\s*([0-9.]+))");
        std::regex diam_regex(R"(Radius\s*\(km\)\s*=\s*([0-9.]+))");
        std::regex diam_regex2(R"(Diameter\s*\(km\)\s*=\s*([0-9.]+))");

        std::smatch match;
        if (std::regex_search(result, match, h_regex)) {
            props.h_mag = std::stod(match[1]);
        }
        if (std::regex_search(result, match, diam_regex)) {
            props.diameter_km =
                std::stod(match[1]) * 2.0;  // Radius to Diameter
        } else if (std::regex_search(result, match, diam_regex2)) {
            props.diameter_km = std::stod(match[1]);
        } else if (props.h_mag > 0.0) {
            // Horizons reports "RAD= n.a." for most small asteroids, which left
            // the diameter at zero and collapsed the shadow width and the event
            // duration to zero. Fall back to the standard photometric diameter,
            // which is what Occult4 reports as "Augmented":
            //
            //     D [km] = 1329 / sqrt(pV) * 10^(-H/5)
            //
            // with a default albedo pV = 0.15 in the absence of a measured one.
            constexpr double kDefaultAlbedo = 0.15;
            props.diameter_km = 1329.0 / std::sqrt(kDefaultAlbedo) *
                                std::pow(10.0, -0.2 * props.h_mag);
        }

        return props;
    } catch (...) {
        return std::unexpected(HorizonsError::ParsingError);
    }
}

}  // namespace astdyn::io
