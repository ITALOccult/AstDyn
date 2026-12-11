#include <astdyn/catalog/gaia/gaia_client.h>

#include "GaiaAdql.hpp"
#include "GaiaTapConstants.hpp"
#include "GaiaTapSession.hpp"

#include <curl/curl.h>

namespace ioc {
namespace gaia {

namespace {

void initialize_curl_once() {
    static const bool is_initialized =
        (curl_global_init(CURL_GLOBAL_DEFAULT), true);
    (void)is_initialized;
}

}  // namespace

GaiaClientSettings::GaiaClientSettings(GaiaRelease release)
    : session_(std::make_unique<GaiaTapSession>(release)) {
    initialize_curl_once();
}

GaiaClientSettings::~GaiaClientSettings() = default;
GaiaClientSettings::GaiaClientSettings(GaiaClientSettings&&) noexcept =
    default;
GaiaClientSettings& GaiaClientSettings::operator=(
    GaiaClientSettings&&) noexcept = default;

void GaiaClientSettings::setRateLimit(int queries_per_minute) {
    session_->rate_limiter.set_rate(queries_per_minute);
}

void GaiaClientSettings::setTimeout(int seconds) {
    session_->timeout_seconds = seconds;
}

void GaiaClientSettings::setTapUrl(const std::string& url) {
    session_->tap_url = url;
}

void GaiaClientSettings::setMaxRetries(int max_retries) {
    session_->max_retries = max_retries;
}

std::string GaiaClientSettings::getTapUrl() const {
    return session_->tap_url;
}

GaiaRelease GaiaClientSettings::getRelease() const {
    return session_->release;
}

std::string GaiaClientSettings::getTableName() const {
    return adql::table_name(session_->release);
}

std::vector<GaiaStar> GaiaClientSettings::stars_of_query(
    const std::string& adql) {
    return session_->stars_of_query(adql);
}

GaiaClient::GaiaClient(GaiaRelease release) : GaiaClientSettings(release) {}

std::vector<GaiaStar> GaiaClient::queryCone(double ra_center,
                                            double dec_center, double radius,
                                            double max_magnitude) {
    QueryParams cone;
    cone.ra_center = ra_center;
    cone.dec_center = dec_center;
    cone.radius = radius;
    cone.max_magnitude = max_magnitude;
    return stars_of_query(adql::cone_query(getRelease(), cone));
}

std::vector<GaiaStar> GaiaClient::queryBox(const BoxRegion& box,
                                           double max_magnitude) {
    return stars_of_query(
        adql::box_query(getRelease(), {box, max_magnitude}));
}

std::vector<GaiaStar> GaiaClient::queryADQL(const std::string& adql) {
    return stars_of_query(adql);
}

std::vector<GaiaStar> GaiaClient::queryBySourceIds(
    const std::vector<int64_t>& source_ids) {
    if (source_ids.empty()) return {};
    return stars_of_query(adql::source_id_query(getRelease(), source_ids));
}

std::vector<GaiaStar> GaiaClient::queryAsync(const QueryParams& params,
                                             ProgressCallback callback) {
    if (callback) callback(tap::PROGRESS_START, "Starting query...");
    auto stars = queryCone(params.ra_center, params.dec_center, params.radius,
                           params.max_magnitude);
    if (callback) callback(tap::PROGRESS_DONE, "Query complete");
    return stars;
}

}  // namespace gaia
}  // namespace ioc
